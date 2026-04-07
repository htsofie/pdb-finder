# pdb-finder

`pdb_finder.py` reads a CSV of phosphosites (or similar data) with a UniProt ID column, looks up matching PDB entries via the [RCSB](https://www.rcsb.org/) APIs, writes an annotated CSV, and optionally downloads structure files.

## Requirements

- Python 3.9+
- Dependencies: `pip install -r requirements.txt` (needs [requests](https://requests.readthedocs.io/))
- Internet access while running (RCSB search, metadata, and downloads)

## How to run

Minimal usage (expects a column named `protein_id` with UniProt accessions):

```bash
python pdb_finder.py --input-csv your_input.csv
```

This writes `your_input_with_pdb.csv` next to the input file and downloads selected structures under `data/structures/rcsb/` by default.

### Common options

| Option | Description |
|--------|-------------|
| `--input-csv` | **Required.** Path to your input CSV. |
| `--id-column` | Column with UniProt IDs (default: `protein_id`). |
| `--output-csv` | Output path (default: `<input_stem>_with_pdb.csv`). |
| `--download-dir` | Where to save `.pdb` / `.cif` files (default: `data/structures/rcsb`). |
| `--selection` | `macro` (default), `best`, `first`, or `all` — how to pick PDBs when there are multiple hits. |
| `--file-format` | `pdb` or `cif` (default: `pdb`). |
| `--download-all-hits` | Download every hit, not only the selection. |
| `--sleep-seconds` | Delay between requests in seconds (default: `0.05`). |

Example with a custom column and output location:

```bash
python pdb_finder.py \
  --input-csv data/sites.csv \
  --id-column accession \
  --output-csv data/sites_with_pdb.csv \
  --download-dir data/structures
```

Full help:

```bash
python pdb_finder.py --help
```
