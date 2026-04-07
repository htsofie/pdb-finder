#!/usr/bin/env python3
"""Map UniProt IDs in a phosphosite CSV to RCSB PDB entries and download files.

This script:
1) Reads an input CSV containing a UniProt ID column (default: ``protein_id``).
2) Collects unique UniProt IDs.
3) Queries RCSB Search API for matching PDB entries for each UniProt ID.
4) Adds a ``pdb_id`` column to the CSV output (and optional helper columns).
5) Downloads selected PDB/mmCIF files to an output directory.

Example
-------
python scripts/download_pdbs.py \
  --input-csv  \
  --output-csv  \
  --download-dir \
  --id-column \
  --file-format 
"""

from __future__ import annotations

import argparse
import csv
import time
from pathlib import Path
from typing import Any

import requests


SEARCH_URL = "https://search.rcsb.org/rcsbsearch/v2/query"
ENTRY_URL_TEMPLATE = "https://data.rcsb.org/rest/v1/core/entry/{pdb_id}"
DOWNLOAD_PDB_URL = "https://files.rcsb.org/download/{pdb_id}.pdb"
DOWNLOAD_CIF_URL = "https://files.rcsb.org/download/{pdb_id}.cif"


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Map UniProt IDs in a phosphosite CSV to RCSB PDB IDs, annotate the CSV, "
            "and optionally download structures."
        )
    )
    parser.add_argument(
        "--input-csv",
        required=True,
        help="Input phosphosite CSV path (e.g. all_phosphorylations.csv).",
    )
    parser.add_argument(
        "--output-csv",
        default=None,
        help=(
            "Output CSV path. Default: <input_stem>_with_pdb.csv in the same directory."
        ),
    )
    parser.add_argument(
        "--id-column",
        default="protein_id",
        help="Column name containing UniProt accessions (default: protein_id).",
    )
    parser.add_argument(
        "--download-dir",
        default="data/structures/rcsb",
        help="Directory to download structures into (default: data/structures/rcsb).",
    )
    parser.add_argument(
        "--selection",
        choices=("macro", "best", "first", "all"),
        default="macro",
        help=(
            "How to handle multiple PDB hits per UniProt ID: "
            "macro (recommended), best, first, or all. "
            "macro = if all hits have same macromolecule composition pick best one; "
            "if compositions differ, keep one best hit per composition."
        ),
    )
    parser.add_argument(
        "--file-format",
        choices=("pdb", "cif"),
        default="pdb",
        help="Preferred structure file format to download (default: pdb).",
    )
    parser.add_argument(
        "--download-all-hits",
        action="store_true",
        help=(
            "Download every matching hit for each UniProt ID. "
            "Without this flag, only selected hit(s) from --selection are downloaded."
        ),
    )
    parser.add_argument(
        "--sleep-seconds",
        type=float,
        default=0.05,
        help="Small delay between API requests to be polite (default: 0.05).",
    )
    return parser.parse_args()


def read_rows(csv_path: Path) -> list[dict[str, str]]:
    with csv_path.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        if not reader.fieldnames:
            raise ValueError(f"Input CSV has no headers: {csv_path}")
        return list(reader)


def write_rows(
    output_path: Path, rows: list[dict[str, str]], fieldnames: list[str]
) -> None:
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def build_search_query(uniprot_id: str) -> dict[str, Any]:
    return {
        "query": {
            "type": "group",
            "logical_operator": "and",
            "nodes": [
                {
                    "type": "terminal",
                    "service": "text",
                    "parameters": {
                        "attribute": "rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_name",
                        "operator": "exact_match",
                        "value": "UniProt",
                    },
                },
                {
                    "type": "terminal",
                    "service": "text",
                    "parameters": {
                        "attribute": "rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession",
                        "operator": "exact_match",
                        "value": uniprot_id,
                    },
                },
            ],
        },
        "return_type": "entry",
        "request_options": {"return_all_hits": True},
    }


def search_pdb_ids_for_uniprot(uniprot_id: str, timeout: float = 30.0) -> list[str]:
    payload = build_search_query(uniprot_id)
    resp = requests.post(SEARCH_URL, json=payload, timeout=timeout)
    resp.raise_for_status()
    data = resp.json()
    result_set = data.get("result_set", [])
    pdb_ids = [item.get("identifier", "").upper() for item in result_set]
    pdb_ids = [x for x in pdb_ids if x]
    return sorted(set(pdb_ids))


def fetch_entry_metadata(pdb_id: str, timeout: float = 30.0) -> dict[str, Any]:
    url = ENTRY_URL_TEMPLATE.format(pdb_id=pdb_id)
    resp = requests.get(url, timeout=timeout)
    resp.raise_for_status()
    return resp.json()


def method_priority(methods: list[str]) -> int:
    # Lower value is better.
    joined = " | ".join(methods).upper()
    if "X-RAY DIFFRACTION" in joined:
        return 0
    if "ELECTRON MICROSCOPY" in joined or "CRYO-EM" in joined:
        return 1
    if "SOLUTION NMR" in joined or "SOLID-STATE NMR" in joined:
        return 2
    return 3


def resolution_value(meta: dict[str, Any]) -> float:
    info = meta.get("rcsb_entry_info", {})
    vals = info.get("resolution_combined", [])
    if not vals:
        return float("inf")
    try:
        return min(float(v) for v in vals)
    except (TypeError, ValueError):
        return float("inf")


def choose_best_pdb_id(pdb_ids: list[str], sleep_seconds: float) -> str:
    ranked: list[tuple[int, float, str]] = []
    for pdb_id in pdb_ids:
        try:
            meta = fetch_entry_metadata(pdb_id)
            methods = meta.get("exptl", [])
            method_names = [m.get("method", "") for m in methods if isinstance(m, dict)]
            ranked.append((method_priority(method_names), resolution_value(meta), pdb_id))
        except requests.RequestException:
            ranked.append((4, float("inf"), pdb_id))
        if sleep_seconds > 0:
            time.sleep(sleep_seconds)
    ranked.sort(key=lambda x: (x[0], x[1], x[2]))
    return ranked[0][2]


def macromolecule_signature(meta: dict[str, Any]) -> str:
    """Return a compact signature of entry macromolecule composition."""
    info = meta.get("rcsb_entry_info", {})
    protein = info.get("polymer_entity_count_protein", 0)
    dna = info.get("polymer_entity_count_DNA", 0)
    rna = info.get("polymer_entity_count_RNA", 0)
    na_hybrid = info.get("polymer_entity_count_nucleic_acid_hybrid", 0)
    total_poly = info.get("polymer_entity_count", 0)
    return (
        f"protein={protein}|dna={dna}|rna={rna}|hybrid={na_hybrid}|"
        f"poly_total={total_poly}"
    )


def rank_tuple_from_meta(pdb_id: str, meta: dict[str, Any]) -> tuple[int, float, str]:
    methods = meta.get("exptl", [])
    method_names = [m.get("method", "") for m in methods if isinstance(m, dict)]
    return (method_priority(method_names), resolution_value(meta), pdb_id)


def select_macro_aware(
    pdb_ids: list[str], sleep_seconds: float
) -> tuple[list[str], str]:
    """Select PDB IDs with macro-aware logic requested by user.

    - If all hits share one macromolecule signature: return one best hit.
    - If signatures differ: return one best hit per signature group.
    """
    grouped: dict[str, list[tuple[int, float, str]]] = {}
    for pdb_id in pdb_ids:
        try:
            meta = fetch_entry_metadata(pdb_id)
            sig = macromolecule_signature(meta)
            ranked = rank_tuple_from_meta(pdb_id, meta)
        except requests.RequestException:
            sig = "unknown"
            ranked = (4, float("inf"), pdb_id)
        grouped.setdefault(sig, []).append(ranked)
        if sleep_seconds > 0:
            time.sleep(sleep_seconds)

    signatures = sorted(grouped.keys())
    if len(signatures) <= 1:
        only_group = grouped[signatures[0]] if signatures else []
        only_group.sort(key=lambda x: (x[0], x[1], x[2]))
        selected = [only_group[0][2]] if only_group else []
        return selected, "same_macro_best_one"

    selected: list[str] = []
    for sig in signatures:
        group = grouped[sig]
        group.sort(key=lambda x: (x[0], x[1], x[2]))
        selected.append(group[0][2])
    selected = sorted(set(selected))
    return selected, f"different_macro_best_per_group:{len(signatures)}"


def download_structure(
    pdb_id: str,
    uniprot_id: str,
    out_dir: Path,
    file_format: str = "pdb",
    timeout: float = 60.0,
) -> tuple[bool, str]:
    out_dir.mkdir(parents=True, exist_ok=True)
    if file_format == "pdb":
        primary_url = DOWNLOAD_PDB_URL.format(pdb_id=pdb_id)
        fallback_url = DOWNLOAD_CIF_URL.format(pdb_id=pdb_id)
        primary_ext = ".pdb"
        fallback_ext = ".cif"
    else:
        primary_url = DOWNLOAD_CIF_URL.format(pdb_id=pdb_id)
        fallback_url = DOWNLOAD_PDB_URL.format(pdb_id=pdb_id)
        primary_ext = ".cif"
        fallback_ext = ".pdb"

    base_name = f"{pdb_id}|{uniprot_id}"
    primary_path = out_dir / f"{base_name}{primary_ext}"
    if primary_path.exists():
        return True, f"exists:{primary_path}"

    try:
        r = requests.get(primary_url, timeout=timeout)
        if r.status_code == 200 and r.text:
            primary_path.write_text(r.text, encoding="utf-8")
            return True, f"downloaded:{primary_path}"
    except requests.RequestException:
        pass

    fallback_path = out_dir / f"{base_name}{fallback_ext}"
    if fallback_path.exists():
        return True, f"exists:{fallback_path}"

    try:
        r = requests.get(fallback_url, timeout=timeout)
        if r.status_code == 200 and r.text:
            fallback_path.write_text(r.text, encoding="utf-8")
            return True, f"downloaded:{fallback_path}"
    except requests.RequestException as exc:
        return False, f"request_failed:{exc}"

    return False, f"not_found:{pdb_id}|{uniprot_id}"


def default_output_path(input_csv: Path) -> Path:
    return input_csv.with_name(f"{input_csv.stem}_with_pdb.csv")


def main() -> None:
    args = parse_args()
    input_csv = Path(args.input_csv)
    output_csv = Path(args.output_csv) if args.output_csv else default_output_path(input_csv)
    download_dir = Path(args.download_dir)

    rows = read_rows(input_csv)
    if not rows:
        raise ValueError("Input CSV is empty.")

    id_column = args.id_column
    if id_column not in rows[0]:
        raise ValueError(f"Column '{id_column}' not found in CSV headers.")

    unique_ids = sorted({(r.get(id_column) or "").strip() for r in rows if (r.get(id_column) or "").strip()})
    print(f"Found {len(unique_ids)} unique UniProt IDs in '{id_column}'.")

    uniprot_to_hits: dict[str, list[str]] = {}
    uniprot_to_selected: dict[str, list[str]] = {}
    uniprot_to_selection_note: dict[str, str] = {}

    for i, uniprot_id in enumerate(unique_ids, start=1):
        try:
            hits = search_pdb_ids_for_uniprot(uniprot_id)
        except requests.RequestException as exc:
            print(f"[{i}/{len(unique_ids)}] {uniprot_id}: search error: {exc}")
            hits = []
        uniprot_to_hits[uniprot_id] = hits

        if not hits:
            selected: list[str] = []
            selection_note = "no_hits"
        elif args.selection == "all":
            selected = hits
            selection_note = "all_hits"
        elif args.selection == "first":
            selected = [hits[0]]
            selection_note = "first_hit"
        elif args.selection == "macro":
            selected, selection_note = select_macro_aware(hits, args.sleep_seconds)
        else:
            selected = [choose_best_pdb_id(hits, args.sleep_seconds)]
            selection_note = "best_overall"
        uniprot_to_selected[uniprot_id] = selected
        uniprot_to_selection_note[uniprot_id] = selection_note

        print(
            f"[{i}/{len(unique_ids)}] {uniprot_id}: hits={len(hits)} "
            f"selected={';'.join(selected) if selected else 'NONE'} "
            f"mode={selection_note}"
        )
        if args.sleep_seconds > 0:
            time.sleep(args.sleep_seconds)

    # Annotate rows
    extra_cols = ["pdb_id", "pdb_ids_all", "pdb_hit_count", "pdb_selection_note"]
    fieldnames = list(rows[0].keys())
    for col in extra_cols:
        if col not in fieldnames:
            fieldnames.append(col)

    for row in rows:
        uniprot_id = (row.get(id_column) or "").strip()
        if not uniprot_id:
            row["pdb_id"] = ""
            row["pdb_ids_all"] = ""
            row["pdb_hit_count"] = "0"
            continue
        hits = uniprot_to_hits.get(uniprot_id, [])
        selected = uniprot_to_selected.get(uniprot_id, [])
        row["pdb_id"] = ";".join(selected)
        row["pdb_ids_all"] = ";".join(hits)
        row["pdb_hit_count"] = str(len(hits))
        row["pdb_selection_note"] = uniprot_to_selection_note.get(uniprot_id, "")

    write_rows(output_csv, rows, fieldnames)
    print(f"Wrote annotated CSV: {output_csv}")

    # Download structures
    to_download: set[tuple[str, str]] = set()
    for uniprot_id in unique_ids:
        hits = uniprot_to_hits.get(uniprot_id, [])
        selected = uniprot_to_selected.get(uniprot_id, [])
        if args.download_all_hits:
            for pdb_id in hits:
                to_download.add((uniprot_id, pdb_id))
        else:
            for pdb_id in selected:
                to_download.add((uniprot_id, pdb_id))

    if not to_download:
        print("No structures selected for download.")
        return

    ok = 0
    failed = 0
    for j, (uniprot_id, pdb_id) in enumerate(sorted(to_download), start=1):
        success, msg = download_structure(
            pdb_id=pdb_id,
            uniprot_id=uniprot_id,
            out_dir=download_dir,
            file_format=args.file_format,
        )
        if success:
            ok += 1
        else:
            failed += 1
        print(f"[download {j}/{len(to_download)}] {pdb_id}|{uniprot_id}: {msg}")
        if args.sleep_seconds > 0:
            time.sleep(args.sleep_seconds)

    print(
        f"Download summary: {ok} succeeded, {failed} failed, "
        f"{len(to_download)} attempted. Directory: {download_dir}"
    )


if __name__ == "__main__":
    main()

