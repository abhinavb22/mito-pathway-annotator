#!/usr/bin/env python3
"""Yeast mito-pathway annotator.

Shows an SGD summary of each gene (from SGD's data service) next to a pathway picker and stores only
what you choose in annotations.csv. Run with:  python3 app.py

Inputs (read-only, never modified):
  genes.txt                        genes to annotate, one per line (blank lines and # comments ignored)
  all_scores.csv                   used only if genes.txt is missing:
                                   genes = sorted(list(set(gene_1 + gene_2)))
  human.mitopathways3.0.gmx_.txt   pathway hierarchy (row 2 = full paths)

Outputs (in this folder):
  annotations.csv        your annotations: gene,status,pathway,notes,timestamp
  custom_pathways.txt    pathways you create in the app (one full path per line)
  backups/               automatic copies of annotations.csv
  sgd_cache.json         cached SGD name lookups (safe to delete)

Only the Python 3 standard library is used.
"""

import argparse
import csv
import io
import json
import os
import re
import shutil
import sys
import tempfile
import threading
import urllib.parse
import urllib.request
import webbrowser
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime
from html.parser import HTMLParser
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path

HERE = Path(__file__).resolve().parent
GENES_TXT = HERE / "genes.txt"
SCORES_CSV = HERE / "all_scores.csv"
MASTER_GMX = HERE / "human.mitopathways3.0.gmx_.txt"
ANNOT_CSV = HERE / "annotations.csv"
CUSTOM_TXT = HERE / "custom_pathways.txt"
CACHE_JSON = HERE / "sgd_cache.json"
BACKUP_DIR = HERE / "backups"
INDEX_HTML = HERE / "index.html"

HOST = "127.0.0.1"
DEFAULT_PORT = 8765
MAX_SAVE_BACKUPS = 50
MAX_BODY = 100_000
MAX_NOTES = 2000

ANNOT_FIELDS = ["gene", "status", "pathway", "flagged", "mito_unclear", "notes", "timestamp"]
# Earlier layouts are still read and upgraded on the next save. A copy of the
# old file is kept in backups/ first (the transporter columns are dropped).
OLD_ANNOT_FIELDS = (
    ["gene", "status", "pathway", "flagged", "notes", "timestamp"],
    ["gene", "status", "pathway", "notes", "timestamp"],
    ["gene", "status", "pathway", "notes",
     "transporter", "membrane", "substrates_in", "substrates_out", "timestamp"],
    ["gene", "status", "pathway", "flagged", "notes",
     "transporter", "membrane", "substrates_in", "substrates_out", "timestamp"],
)
STATUSES = ("annotated", "unsure")
# "not_mitochondrial" was replaced by the mito_unclear flag. Old rows with it are
# still read and kept as they are, but it can no longer be saved.
LEGACY_STATUSES = ("not_mitochondrial",)
NAME_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_\-+()]*$")
SGD_LOCUS_API = "https://www.yeastgenome.org/backend/locus/"

LOCK = threading.Lock()        # guards annotations / custom pathways
CACHE_LOCK = threading.Lock()  # guards the SGD lookup cache


# ----------------------------------------------------------------- file helpers

def atomic_write(path, text):
    """Write to a temp file in the same folder, fsync, then rename over the target.
    A crash at any point leaves either the old file or the new file, never half."""
    fd, tmp = tempfile.mkstemp(dir=str(path.parent), prefix="." + path.name + ".", suffix=".tmp")
    try:
        with os.fdopen(fd, "w", newline="", encoding="utf-8") as f:
            f.write(text)
            f.flush()
            os.fsync(f.fileno())
        os.replace(tmp, path)
    except BaseException:
        try:
            os.unlink(tmp)
        except OSError:
            pass
        raise


def backup_annotations(tag):
    if not ANNOT_CSV.exists():
        return
    BACKUP_DIR.mkdir(exist_ok=True)
    stamp = datetime.now().strftime("%Y%m%d-%H%M%S-%f")
    shutil.copy2(ANNOT_CSV, BACKUP_DIR / f"annotations_{tag}_{stamp}.csv")
    if tag == "save":
        old = sorted(BACKUP_DIR.glob("annotations_save_*.csv"))
        for p in old[:-MAX_SAVE_BACKUPS]:
            try:
                p.unlink()
            except OSError:
                pass


def die(msg):
    sys.exit("ERROR: " + msg)


# ------------------------------------------------------------------ loading

def load_genes():
    if GENES_TXT.exists():
        lines = (l.strip() for l in GENES_TXT.read_text(encoding="utf-8").splitlines())
        genes = sorted({l for l in lines if l and not l.startswith("#")})
        if not genes:
            die(f"No genes found in {GENES_TXT.name}.")
        return genes
    if not SCORES_CSV.exists():
        die(f"Neither {GENES_TXT.name} nor {SCORES_CSV.name} found next to app.py.")
    raw = []
    with open(SCORES_CSV, newline="", encoding="utf-8") as f:
        reader = csv.DictReader(f)
        missing = {"gene_1", "gene_2"} - set(reader.fieldnames or [])
        if missing:
            die(f"{SCORES_CSV.name} is missing column(s): {', '.join(sorted(missing))}")
        for row in reader:
            raw.append((row["gene_1"] or "").strip())
            raw.append((row["gene_2"] or "").strip())
    genes = sorted(list(set(raw)))
    genes = [g for g in genes if g]
    if not genes:
        die(f"No genes found in {SCORES_CSV.name}.")
    return genes


def load_master():
    if not MASTER_GMX.exists():
        die(f"{MASTER_GMX.name} not found next to app.py.")
    with open(MASTER_GMX, encoding="utf-8") as f:
        f.readline()                      # row 1: short names
        row2 = f.readline().rstrip("\r\n")  # row 2: full hierarchical paths
    paths = [p.strip() for p in row2.split("\t") if p.strip()]
    if len(paths) != len(set(paths)):
        die("Duplicate pathway paths in row 2 of the master GMX.")
    return paths


def make_custom_path(parent, name, parent_set, taken_paths, taken_shorts):
    """Validate a user-created pathway and return its full path. Raises ValueError."""
    if not isinstance(parent, str) or not isinstance(name, str):
        raise ValueError("Invalid request.")
    name = re.sub(r"\s+", "_", name.strip())
    if not name:
        raise ValueError("Please enter a name.")
    if len(name) > 80:
        raise ValueError("Name is too long (max 80 characters).")
    if not NAME_RE.fullmatch(name):
        raise ValueError("Use only letters, numbers, spaces, _ - + ( ). It must start with a letter or number.")
    if parent != "" and parent not in parent_set:
        raise ValueError("Unknown parent pathway.")
    path = f"{parent}.{name}" if parent else name
    if path.lower() in taken_paths:
        raise ValueError("That pathway already exists.")
    if name.lower() in taken_shorts:
        raise ValueError(f"A pathway called '{name}' already exists elsewhere. "
                         "GMX row 1 names must be unique; please choose a more specific name.")
    return path


def load_annotations():
    ann = {}
    if not ANNOT_CSV.exists() or ANNOT_CSV.stat().st_size == 0:
        return ann
    with open(ANNOT_CSV, newline="", encoding="utf-8") as f:
        reader = csv.DictReader(f)
        if reader.fieldnames != ANNOT_FIELDS and reader.fieldnames not in OLD_ANNOT_FIELDS:
            die(f"{ANNOT_CSV.name} has columns {reader.fieldnames}, expected {ANNOT_FIELDS}. "
                "Refusing to touch it; please fix or move it.")
        old_layout = reader.fieldnames != ANNOT_FIELDS
        for row in reader:
            g = row["gene"]
            rec = ann.setdefault(g, {
                "status": row["status"],
                "pathways": [],
                "flagged": [],
                "mito_unclear": (row.get("mito_unclear") or "") == "yes",
                "notes": row["notes"] or "",
                "timestamp": row["timestamp"] or "",
            })
            if row["pathway"]:
                rec["pathways"].append(row["pathway"])
                if (row.get("flagged") or "") == "yes":
                    rec["flagged"].append(row["pathway"])
    if old_layout:
        backup_annotations("pre-upgrade")
        print(f"NOTE: {ANNOT_CSV.name} uses an older column layout; it will be upgraded on the next "
              f"save. The original is kept in {BACKUP_DIR.name}/annotations_pre-upgrade_*.csv")
    return ann


# -------------------------------------------------------------------- store

class Store:
    def __init__(self):
        self.genes = load_genes()
        self.gene_set = set(self.genes)
        self.master = load_master()
        self.master_parents = {p for p in self.master if any(q.startswith(p + ".") for q in self.master)}
        self.customs = []
        self._build()
        self._load_customs()
        self.annotations = load_annotations()
        self.warnings = self._check_annotations()

    # pathway tree ---------------------------------------------------------
    def _build(self):
        """Pathway tree in display order: each group, then its original sub-pathways,
        then yours. Every pathway can be ticked, groups included."""
        children = {}
        for p in self.master + self.customs:
            children.setdefault(parent_of(p), []).append(p)
        self.parent_set = {parent_of(p) for p in self.master + self.customs if "." in p}
        custom_set = set(self.customs)

        out = []

        def emit(node):
            out.append({
                "path": node,
                "short": node.rsplit(".", 1)[-1],
                "depth": node.count("."),
                "selectable": True,
                "kind": "parent" if node in self.parent_set else "leaf",
                "custom": node in custom_set,  # created by you in the app
            })
            for child in children.get(node, []):
                emit(child)

        for top in children.get("", []):
            emit(top)

        self.pathways = out
        self.selectable = {p["path"] for p in out}
        self.order = {p["path"]: i for i, p in enumerate(out)}

    def _allowed_parents(self):
        """Where a new pathway may go: an original group, or any pathway you created.
        (Original MitoPathways leaves are kept as they are.)"""
        return self.master_parents | set(self.customs)

    def _taken(self):
        return ({p["path"].lower() for p in self.pathways},
                {p["short"].lower() for p in self.pathways})

    def _load_customs(self):
        if not CUSTOM_TXT.exists():
            return
        for line in CUSTOM_TXT.read_text(encoding="utf-8").splitlines():
            line = line.strip()
            if not line:
                continue
            parent, name = line.rsplit(".", 1) if "." in line else ("", line)
            taken_paths, taken_shorts = self._taken()
            try:
                path = make_custom_path(parent, name, self._allowed_parents(), taken_paths, taken_shorts)
            except ValueError as e:
                print(f"WARNING: ignoring line in {CUSTOM_TXT.name}: {line!r} ({e})")
                continue
            self.customs.append(path)
            self._build()

    def _check_annotations(self):
        warns = []
        for g, rec in self.annotations.items():
            if g not in self.gene_set:
                warns.append(f"gene {g!r} in {ANNOT_CSV.name} is not in the gene list (kept as is)")
            if rec["status"] not in STATUSES + LEGACY_STATUSES:
                warns.append(f"gene {g!r} has unknown status {rec['status']!r} (kept as is)")
            for p in rec["pathways"]:
                if p not in self.selectable:
                    warns.append(f"gene {g!r} has unknown pathway {p!r} (kept as is)")
        return warns

    # API ------------------------------------------------------------------
    def state(self):
        with LOCK:
            return {
                "genes": self.genes,
                "pathways": self.pathways,
                "annotations": self.annotations,
            }

    def annotate(self, payload):
        gene = payload.get("gene")
        status = payload.get("status")
        pathways = payload.get("pathways", [])
        notes = payload.get("notes", "")
        if not isinstance(gene, str) or gene not in self.gene_set:
            raise ValueError("Unknown gene.")
        if status not in STATUSES:
            raise ValueError("Unknown status.")
        if not isinstance(pathways, list) or not all(isinstance(p, str) for p in pathways):
            raise ValueError("Invalid pathway list.")
        if not isinstance(notes, str):
            raise ValueError("Invalid notes.")
        notes = re.sub(r"[\r\n\t]+", " ", notes).strip()[:MAX_NOTES]
        flagged = payload.get("flagged", [])
        if not isinstance(flagged, list) or not all(isinstance(p, str) for p in flagged):
            raise ValueError("Invalid flagged list.")
        mito_unclear = payload.get("mito_unclear", False)
        if not isinstance(mito_unclear, bool):
            raise ValueError("Invalid mito_unclear value.")

        with LOCK:
            if status == "annotated":
                bad = [p for p in pathways if p not in self.selectable]
                if bad:
                    raise ValueError(f"Unknown pathway: {bad[0]}")
                pathways = sorted(set(pathways), key=self.order.__getitem__)
                if not pathways and not mito_unclear:
                    raise ValueError("Tick at least one pathway or 'Mito function unclear', or mark the gene Unsure.")
            elif pathways:
                raise ValueError("Unsure cannot be combined with pathways.")
            if set(flagged) - set(pathways):
                raise ValueError("Only ticked pathways can be flagged.")
            flagged = [p for p in pathways if p in set(flagged)]

            rec = {
                "status": status,
                "pathways": pathways,
                "flagged": flagged,
                "mito_unclear": mito_unclear,
                "notes": notes,
                "timestamp": datetime.now().isoformat(timespec="seconds"),
            }
            new = dict(self.annotations)
            new[gene] = rec
            self._write_annotations(new)
            self.annotations = new  # only after the file is safely on disk
            return {"ok": True, "annotation": rec}

    def _write_annotations(self, ann):
        buf = io.StringIO()
        w = csv.writer(buf, lineterminator="\n")
        w.writerow(ANNOT_FIELDS)
        for g in sorted(ann):
            rec = ann[g]
            flagged = set(rec.get("flagged") or [])
            for p in rec["pathways"] or [""]:
                w.writerow([g, rec["status"], p, "yes" if p in flagged else "",
                            "yes" if rec.get("mito_unclear") else "",
                            rec["notes"], rec["timestamp"]])
        backup_annotations("save")
        atomic_write(ANNOT_CSV, buf.getvalue())

    def add_pathway(self, payload):
        with LOCK:
            taken_paths, taken_shorts = self._taken()
            path = make_custom_path(payload.get("parent"), payload.get("name"), self._allowed_parents(),
                                    taken_paths, taken_shorts)
            customs = self.customs + [path]
            atomic_write(CUSTOM_TXT, "\n".join(customs) + "\n")
            self.customs = customs
            self._build()
            return {"ok": True, "path": path, "pathways": self.pathways}

    def delete_pathway(self, payload):
        """Delete a pathway you created. Refused while it has sub-pathways or any saved gene uses it."""
        path = payload.get("path")
        with LOCK:
            if not isinstance(path, str) or path not in self.customs:
                raise ValueError("Only pathways you created can be deleted.")
            if path in self.parent_set:
                raise ValueError("It has sub-pathways. Delete those first.")
            users = self._users(path)
            if users:
                raise ValueError(f"Still used by {_gene_list(users)}. Untick it on those genes and save first.")
            customs = [c for c in self.customs if c != path]
            atomic_write(CUSTOM_TXT, "\n".join(customs) + ("\n" if customs else ""))
            self.customs = customs
            self._build()
            return {"ok": True, "path": path, "pathways": self.pathways}

    def _users(self, path):
        return sorted(g for g, rec in self.annotations.items() if path in rec["pathways"])


def parent_of(path):
    return path.rsplit(".", 1)[0] if "." in path else ""


def _gene_list(genes):
    shown = ", ".join(genes[:10]) + (f" and {len(genes) - 10} more" if len(genes) > 10 else "")
    return f"{len(genes)} gene(s): {shown}"


# ------------------------------------------------------------------ SGD lookup

def _load_cache():
    try:
        data = json.loads(CACHE_JSON.read_text(encoding="utf-8"))
        return data if isinstance(data, dict) else {}
    except (OSError, ValueError):
        return {}


CACHE = _load_cache()


def fetch_json(url):
    req = urllib.request.Request(url, headers={"User-Agent": "gene-annotator/1.0",
                                               "Accept": "application/json"})
    with urllib.request.urlopen(req, timeout=20) as r:
        return json.loads(r.read().decode("utf-8"))


def resolve(gene, save=True):
    with CACHE_LOCK:
        if gene in CACHE:
            return CACHE[gene]
    try:
        data = fetch_json(SGD_LOCUS_API + urllib.parse.quote(gene, safe=""))
    except Exception as e:  # network trouble: report, don't cache
        return {"found": False, "error": f"SGD lookup failed: {e}"}
    if not isinstance(data, dict) or not data.get("sgdid"):
        return {"found": False, "error": "Gene name not found on SGD."}
    info = {
        "found": True,
        "sgdid": data["sgdid"],
        "standard": data.get("display_name") or "",
        "systematic": data.get("format_name") or "",
    }
    with CACHE_LOCK:
        CACHE[gene] = info
        if save:
            atomic_write(CACHE_JSON, json.dumps(CACHE, indent=1, sort_keys=True))
    return info


class _TextOnly(HTMLParser):
    def __init__(self):
        super().__init__(convert_charrefs=True)
        self.parts = []

    def handle_data(self, data):
        self.parts.append(data)


def plain(value):
    """SGD paragraphs contain HTML links; keep only the text."""
    if isinstance(value, dict):
        value = value.get("text") or value.get("paragraph") or ""
    if not isinstance(value, str):
        return ""
    p = _TextOnly()
    p.feed(value)
    p.close()
    return re.sub(r"\s+", " ", "".join(p.parts)).strip()


def _names(items, key="display_name"):
    out = []
    for it in items or []:
        if isinstance(it, dict):
            v = it.get(key)
            if isinstance(v, dict):
                v = v.get("display_name")
            if v and v not in out:
                out.append(v)
    return out


def _pmid(value):
    """'PMID:18728780' -> '18728780'; anything else -> ''."""
    m = re.fullmatch(r"(?:PMID:)?(\d+)", str(value or "").strip())
    return m.group(1) if m else ""


def _sgd_ref(link):
    """'/reference/S000127569' -> 'S000127569'; anything else -> ''."""
    m = re.fullmatch(r"/reference/(S\d+)", str(link or "").strip())
    return m.group(1) if m else ""


GO_ASPECTS = {"cellular component": "component", "biological process": "process",
              "molecular function": "function"}
TYPE_RANK = {"manual": 0, "high-throughput": 1, "computational": 2}
TYPE_NAME = {"manually curated": "manual"}


def build_summary(loc, go_details):
    go = {"component": {}, "process": {}, "function": {}}
    for a in go_details or []:
        try:
            aspect = GO_ASPECTS[a["go"]["go_aspect"]]
            term = a["go"]["display_name"]
        except (KeyError, TypeError):
            continue
        t = go[aspect].setdefault(term, {
            "term": term, "go_id": a["go"].get("go_id", ""),
            "qualifier": a.get("qualifier") or "", "evidence": [], "type": "computational",
            "refs": {},
        })
        ev = ((a.get("experiment") or {}).get("display_name")) or ""
        if ev and ev not in t["evidence"]:
            t["evidence"].append(ev)
        at = a.get("annotation_type") or "computational"
        at = TYPE_NAME.get(at, at)
        if TYPE_RANK.get(at, 3) < TYPE_RANK.get(t["type"], 3):
            t["type"] = at

        # The paper behind this annotation (one GO term can cite several).
        ref = a.get("reference") or {}
        citation = ref.get("citation") or ref.get("display_name") or ""
        if citation:
            key = ref.get("link") or citation
            r = t["refs"].setdefault(key, {
                "citation": citation,
                "pmid": _pmid(ref.get("pubmed_id")),
                "sgd_ref": _sgd_ref(ref.get("link")),
                "evidence": [], "with": [], "type": at,
            })
            if ev and ev not in r["evidence"]:
                r["evidence"].append(ev)
            for prop in a.get("properties") or []:
                if isinstance(prop, dict) and prop.get("role") == "With":
                    n = (prop.get("bioentity") or {}).get("display_name")
                    if n and n not in r["with"]:
                        r["with"].append(n)
            if TYPE_RANK.get(at, 3) < TYPE_RANK.get(r["type"], 3):
                r["type"] = at

    def ref_order(r):
        return (TYPE_RANK.get(r["type"], 3), r["pmid"] == "", r["citation"].lower())

    for terms in go.values():
        for t in terms.values():
            t["refs"] = sorted(t["refs"].values(), key=ref_order)
    go = {k: sorted(v.values(), key=lambda t: (TYPE_RANK.get(t["type"], 3), t["term"].lower()))
          for k, v in go.items()}

    ph = loc.get("phenotype_overview") or {}
    classical = []
    for mutant, items in (ph.get("classical_phenotypes") or {}).items():
        for n in _names(items):
            classical.append(f"{n} ({mutant})")
    reg = loc.get("regulation_overview") or {}
    lit = loc.get("literature_overview") or {}

    pathways = []
    for item in loc.get("pathways") or []:
        pw = (item or {}).get("pathway") or {}
        name, biocyc = pw.get("display_name"), pw.get("biocyc_id") or ""
        if name:
            pathways.append({"name": name,
                             "biocyc_id": biocyc if re.fullmatch(r"[A-Za-z0-9_.+-]+", biocyc) else ""})
    complexes = []
    for c in loc.get("complexes") or []:
        name, cpx = (c or {}).get("display_name"), (c or {}).get("format_name") or ""
        if name:
            complexes.append({"name": name, "id": cpx if re.fullmatch(r"CPX-\d+", cpx) else ""})

    aliases = [a for a in loc.get("aliases") or [] if isinstance(a, dict)]
    return {
        "found": True,
        # Overview
        "sgdid": loc.get("sgdid", ""),
        "standard": loc.get("display_name", ""),
        "systematic": loc.get("format_name", ""),
        "name_description": loc.get("name_description") or "",
        "qualifier": loc.get("qualifier") or "",
        "locus_type": loc.get("locus_type") or "",
        "aliases": _names(a for a in aliases if a.get("category") == "Alias"),
        "protein_name": ", ".join(_names(a for a in aliases if a.get("category") == "NCBI protein name")),
        "ec": _names(loc.get("ecnumbers")),
        "description": plain(loc.get("description")),
        # Gene Ontology
        "go_summary": plain((loc.get("go_overview") or {}).get("paragraph")),
        "go": go,
        "go_loaded": go_details is not None,
        # Phenotype
        "phenotype_summary": plain(ph.get("paragraph")),
        "phenotypes": classical,
        # Regulation
        "regulation_summary": plain(reg.get("paragraph")),
        "n_regulators": reg.get("regulator_count"),
        "n_targets": reg.get("target_count"),
        # Pathways / complexes / literature
        "pathways": pathways,
        "complexes": complexes,
        "literature": {k: lit.get(k) for k in
                       ("primary_count", "additional_count", "review_count", "total_count")},
    }


SUMMARIES = {}


def summary(gene):
    with CACHE_LOCK:
        if gene in SUMMARIES:
            return SUMMARIES[gene]
    info = resolve(gene)
    if not info.get("found"):
        return info
    try:
        loc = fetch_json(SGD_LOCUS_API + info["sgdid"])
    except Exception as e:
        return {"found": False, "error": f"SGD lookup failed: {e}"}
    if not isinstance(loc, dict):
        return {"found": False, "error": "Unexpected reply from SGD."}
    try:
        go_details = fetch_json(SGD_LOCUS_API + info["sgdid"] + "/go_details")
        if not isinstance(go_details, list):
            go_details = None
    except Exception:
        go_details = None  # show the rest; the page says GO could not be loaded
    result = build_summary(loc, go_details)
    if go_details is not None:
        with CACHE_LOCK:
            SUMMARIES[gene] = result
    return result


def check_sgd(store):
    print(f"Looking up {len(store.genes)} genes on SGD (cached results are reused)...")
    with ThreadPoolExecutor(max_workers=4) as ex:
        results = list(ex.map(lambda g: (g, resolve(g, save=False)), store.genes))
    with CACHE_LOCK:
        atomic_write(CACHE_JSON, json.dumps(CACHE, indent=1, sort_keys=True))
    bad = [(g, r.get("error")) for g, r in results if not r.get("found")]
    renamed = [(g, r["standard"]) for g, r in results if r.get("found") and r["standard"] != g]
    print(f"Resolved {len(results) - len(bad)} / {len(results)}.")
    if renamed:
        print("Names that SGD displays differently:")
        for g, s in renamed:
            print(f"  {g} -> {s}")
    if bad:
        print("NOT resolved (the app will fall back to SGD's name search):")
        for g, e in bad:
            print(f"  {g}: {e}")


# ----------------------------------------------------------------------- HTTP

STORE = None
PORT = DEFAULT_PORT


class Handler(BaseHTTPRequestHandler):
    server_version = "GeneAnnotator/1.0"

    def log_message(self, fmt, *args):
        pass

    def _send(self, code, body, ctype):
        self.send_response(code)
        self.send_header("Content-Type", ctype)
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Cache-Control", "no-store")
        self.end_headers()
        self.wfile.write(body)

    def _json(self, obj, code=200):
        self._send(code, json.dumps(obj).encode("utf-8"), "application/json; charset=utf-8")

    def _error(self, code, msg):
        self._json({"ok": False, "error": msg}, code)

    def do_GET(self):
        url = urllib.parse.urlsplit(self.path)
        if url.path in ("/", "/index.html"):
            try:
                self._send(200, INDEX_HTML.read_bytes(), "text/html; charset=utf-8")
            except OSError:
                self._error(500, "index.html is missing next to app.py.")
        elif url.path == "/api/state":
            self._json(STORE.state())
        elif url.path == "/api/summary":
            gene = urllib.parse.parse_qs(url.query).get("gene", [""])[0]
            if gene not in STORE.gene_set:
                return self._error(400, "Unknown gene.")
            self._json(summary(gene))
        else:
            self._error(404, "Not found.")

    def do_POST(self):
        # Only accept JSON from this app's own page (blocks other websites).
        origin = self.headers.get("Origin")
        if origin and origin not in (f"http://{HOST}:{PORT}", f"http://localhost:{PORT}"):
            return self._error(403, "Forbidden origin.")
        if not (self.headers.get("Content-Type") or "").startswith("application/json"):
            return self._error(415, "Expected JSON.")
        try:
            length = int(self.headers.get("Content-Length") or 0)
        except ValueError:
            length = -1
        if length <= 0 or length > MAX_BODY:
            return self._error(400, "Bad request size.")
        try:
            payload = json.loads(self.rfile.read(length).decode("utf-8"))
            if not isinstance(payload, dict):
                raise ValueError
        except ValueError:
            return self._error(400, "Invalid JSON.")

        routes = {
            "/api/annotate": STORE.annotate,
            "/api/pathway": STORE.add_pathway,
            "/api/pathway/delete": STORE.delete_pathway,
        }
        fn = routes.get(urllib.parse.urlsplit(self.path).path)
        if fn is None:
            return self._error(404, "Not found.")
        try:
            self._json(fn(payload))
        except ValueError as e:
            self._error(400, str(e))
        except Exception as e:  # nothing was changed in memory; report it
            self._error(500, f"{type(e).__name__}: {e}")


def main():
    global STORE, PORT
    ap = argparse.ArgumentParser(description="Annotate yeast genes with mito pathways.")
    ap.add_argument("--port", type=int, default=DEFAULT_PORT)
    ap.add_argument("--no-browser", action="store_true", help="don't open a browser tab")
    ap.add_argument("--check-sgd", action="store_true",
                    help="look up every gene on SGD, report problems, and exit")
    args = ap.parse_args()
    PORT = args.port

    STORE = Store()
    done = sum(1 for g in STORE.genes if g in STORE.annotations)
    n_custom = len(STORE.customs)
    print(f"{len(STORE.genes)} genes | {len(STORE.pathways)} pathways "
          f"({len(STORE.master)} MitoPathways + {n_custom} yours) | "
          f"{done} annotated")
    for w in STORE.warnings:
        print("WARNING:", w)

    if args.check_sgd:
        check_sgd(STORE)
        return

    backup_annotations("session")
    try:
        server = ThreadingHTTPServer((HOST, PORT), Handler)
    except OSError as e:
        die(f"Cannot use port {PORT} ({e}). Is the app already running? Try --port {PORT + 1}")
    server.daemon_threads = True
    url = f"http://{HOST}:{PORT}/"
    print(f"Open {url}   (Ctrl+C to stop)")
    if not args.no_browser:
        threading.Timer(0.8, webbrowser.open, [url]).start()
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        pass
    finally:
        server.server_close()
        print(f"\nStopped. Annotations are in {ANNOT_CSV.name}.")


if __name__ == "__main__":
    main()
