# mito-pathway-annotator

A small local web app for annotating yeast genes with mitochondrial pathways.

For each gene it shows a summary from [SGD](https://www.yeastgenome.org/): description, GO terms with references, phenotypes, pathways and complexes. Next to that is a pathway picker built on the MitoPathways hierarchy plus your own custom pathways. Only your choices are saved, to `annotations.csv`.

## Requirements

Python 3, standard library only (nothing to install), and an internet connection for SGD lookups.

## Run

```bash
python3 app.py              # opens http://127.0.0.1:8765/ in your browser
python3 app.py --port 8766  # use a different port
python3 app.py --no-browser
python3 app.py --check-sgd  # look up every gene on SGD, report problems, and exit
```

Stop it with Ctrl+C.

## Files

| File | Shared in repo | Purpose |
|---|---|---|
| `app.py`, `index.html` | yes | the app |
| `genes.txt` | yes | the genes to annotate, one per line (blank lines and `#` comments are ignored); edit it to change the list |
| `human.mitopathways3.0.gmx_.txt` | yes | MitoPathways hierarchy (row 2 holds the full dotted paths) |
| `custom_pathways.txt` | yes | extra pathways added in the app, one full path per line (e.g. `Non-mito` for proteins that are probably not mitochondrial) |
| `annotations.csv` | **no** | your annotations, created on your first save |
| `sgd_cache.json` | **no** | cached SGD name lookups (safe to delete) |
| `backups/` | **no** | automatic copies of `annotations.csv` |

`.gitignore` is an allowlist: only the files marked "yes" above can be committed. Your annotations stay on your machine.

## Annotating

- Tick one or more pathways and **Save**, or mark the gene **Unsure**.
- Use **flag** on a ticked pathway to mark an assignment you're less confident about.
- Tick **Mito function unclear** for mitochondrial proteins with no clear pathway.
- Use the custom pathway **Non-mito** for proteins that are probably not mitochondrial, so no MitoPathways category applies.
- New pathways can go under any MitoPathways group or under one of your custom pathways. They are written to `custom_pathways.txt`, so commit that file if the new pathway should be shared.

## Credits

The pathway hierarchy is MitoPathways from **MitoCarta3.0** (Rath et al., *Nucleic Acids Research* 2021; Broad Institute).
