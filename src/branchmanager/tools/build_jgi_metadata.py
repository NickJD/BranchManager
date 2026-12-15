#!/usr/bin/env python3
"""Build a JGI Microbial Metadata workbook from a BranchManager assessment TSV.

The assessment file is tab-delimited despite commonly having a .csv suffix.
Only fields supported by the source data (or explicit optional inputs) are
populated. Unknown JGI metadata is left blank and reported on a QC worksheet.

Default selection: rows marked COMMITTED or PRIMARY in SequencingSetRole.
"""
from __future__ import annotations

import argparse
import csv
import re
import sys
from collections import defaultdict
from copy import copy
from datetime import datetime
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Tuple

import pandas as pd
from openpyxl import load_workbook
from openpyxl.styles import Alignment, Border, Font, PatternFill, Side
from openpyxl.utils import get_column_letter

DEFAULT_ASSESSMENT = "sequence_assessment_AU.csv"
DEFAULT_TEMPLATE = "02_JGI_Isolate Metadata_Microbial_template.xlsx"
DEFAULT_SELECTION_ROLES = {"COMMITTED", "PRIMARY"}
SHEET_NAME = "DATA SHEET"


def clean(value) -> str:
    if value is None:
        return ""
    text = str(value).strip()
    return "" if text.lower() in {"", "na", "nan", "none", "null", "n/a"} else text


def read_assessment(path: Path) -> pd.DataFrame:
    """Read comma- or tab-delimited assessment data, detecting delimiter."""
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        sample = handle.read(65536)
    try:
        dialect = csv.Sniffer().sniff(sample, delimiters="\t,;")
        sep = dialect.delimiter
    except csv.Error:
        sep = "\t" if sample.splitlines() and sample.splitlines()[0].count("\t") > sample.splitlines()[0].count(",") else ","
    df = pd.read_csv(path, sep=sep, dtype=str, keep_default_na=False, encoding="utf-8-sig")
    df.columns = [str(c).strip() for c in df.columns]
    if "ID" not in df.columns:
        raise ValueError(f"Assessment must contain an 'ID' column; found: {list(df.columns[:12])}")
    if df["ID"].astype(str).str.strip().duplicated().any():
        duplicates = df.loc[df["ID"].astype(str).str.strip().duplicated(keep=False), "ID"].tolist()
        raise ValueError(f"Duplicate isolate IDs in assessment: {duplicates}")
    return df


def parse_gtdb_taxonomy(taxonomy: str) -> Dict[str, str]:
    parsed: Dict[str, str] = {}
    for token in clean(taxonomy).split(";"):
        token = token.strip()
        if "__" in token:
            prefix, value = token.split("__", 1)
            if value and value.lower() not in {"unclassified", "unknown", "na"}:
                parsed[prefix.lower()] = value.strip()
    return parsed


def assigned_taxon(row: dict) -> Tuple[str, str, str, str]:
    """Return genus, JGI species value, strain, and the rank-specific taxon key."""
    taxonomy = parse_gtdb_taxonomy(row.get("GTDBTaxonomy", ""))
    rank = clean(row.get("GTDBAssignedRank", "")).lower()
    isolate_id = clean(row.get("ID", ""))
    genus = taxonomy.get("g", "")
    family = taxonomy.get("f", "")
    species = taxonomy.get("s", "")

    if rank == "species" and genus and species:
        # Preserve the full GTDB species epithet as supplied.
        species_field = species
        taxon_key = species
    elif rank == "genus" and genus:
        # User's agreed convention: genus-only assignments use
        # "Genus sp. Strain" in the Species field.
        species_field = f"{genus} sp. {isolate_id}".strip()
        taxon_key = genus
    elif rank == "family" and family:
        genus = ""
        species_field = f"{family} bacterium {isolate_id}".strip()
        taxon_key = family
    else:
        genus = ""
        species_field = ""
        taxon_key = ""
    return genus, species_field, isolate_id, taxon_key


def read_taxid_map(path: Optional[Path]) -> Dict[str, str]:
    if path is None:
        return {}
    if not path.exists():
        raise FileNotFoundError(f"NCBI TaxID mapping file not found: {path}")
    # Mapping file can be TSV or CSV; required columns are taxon and taxid.
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        sample = handle.read(8192)
    sep = "\t" if sample.splitlines() and sample.splitlines()[0].count("\t") >= sample.splitlines()[0].count(",") else ","
    mapping_df = pd.read_csv(path, sep=sep, dtype=str, keep_default_na=False)
    mapping_df.columns = [str(c).strip().lower() for c in mapping_df.columns]
    if not {"taxon", "taxid"}.issubset(mapping_df.columns):
        raise ValueError("TaxID map must have columns named 'taxon' and 'taxid'.")
    result = {}
    for _, item in mapping_df.iterrows():
        taxon, taxid = clean(item["taxon"]), clean(item["taxid"])
        if taxon and taxid:
            result[taxon.casefold()] = taxid
    return result


def read_fasta(path: Optional[Path]) -> Dict[str, str]:
    if path is None:
        return {}
    if not path.exists():
        raise FileNotFoundError(f"16S FASTA file not found: {path}")
    sequences: Dict[str, str] = {}
    current_id = None
    chunks: List[str] = []
    def save():
        if current_id is not None:
            if current_id in sequences:
                raise ValueError(f"Duplicate FASTA identifier: {current_id}")
            sequences[current_id] = "".join(chunks).upper().replace(" ", "")
    with path.open("r", encoding="utf-8") as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                save()
                current_id = line[1:].split()[0]
                chunks = []
            else:
                if current_id is None:
                    raise ValueError("Invalid FASTA: sequence data appears before the first header.")
                chunks.append(line)
    save()
    return sequences


def select_rows(df: pd.DataFrame, mode: str, explicit_ids: Optional[Iterable[str]]) -> pd.DataFrame:
    if explicit_ids is not None:
        requested = [clean(x) for x in explicit_ids if clean(x)]
        missing = sorted(set(requested) - set(df["ID"]))
        if missing:
            raise ValueError(f"Requested isolate IDs are absent from assessment: {', '.join(missing)}")
        selected = df[df["ID"].isin(requested)].copy()
        # Keep caller-specified order.
        order = {isolate_id: i for i, isolate_id in enumerate(requested)}
        selected["__order"] = selected["ID"].map(order)
        return selected.sort_values("__order").drop(columns="__order")
    if mode == "all":
        return df.copy()
    if "SequencingSetRole" not in df.columns:
        raise ValueError("Assessment lacks SequencingSetRole; use --selection all or provide --isolate-ids.")
    if mode == "recommended":
        roles = DEFAULT_SELECTION_ROLES
    elif mode == "committed":
        roles = {"COMMITTED"}
    elif mode == "primary":
        roles = {"PRIMARY"}
    elif mode == "review":
        roles = {"REVIEW_EVIDENCE"}
    else:
        raise ValueError(f"Unknown selection mode: {mode}")
    return df[df["SequencingSetRole"].str.upper().isin(roles)].copy()


def set_cell(ws, row: int, col: int, value):
    ws.cell(row=row, column=col).value = value if value not in (None, "") else None


def copy_row_style(ws, source_row: int, target_row: int, max_col: int):
    if source_row == target_row:
        return
    for col in range(1, max_col + 1):
        source = ws.cell(source_row, col)
        target = ws.cell(target_row, col)
        if source.has_style:
            target._style = copy(source._style)
        if source.number_format:
            target.number_format = source.number_format
        if source.alignment:
            target.alignment = copy(source.alignment)
    if source_row in ws.row_dimensions:
        ws.row_dimensions[target_row].height = ws.row_dimensions[source_row].height


def build_record(row: dict, taxid_map: dict, fasta: dict) -> Tuple[dict, List[str], List[str]]:
    isolate_id = clean(row.get("ID"))
    genus, species, strain, taxon_key = assigned_taxon(row)
    taxid = taxid_map.get(taxon_key.casefold(), "") if taxon_key else ""
    seq = fasta.get(isolate_id, "")
    issues: List[str] = []
    notes: List[str] = []

    taxonomy_status = clean(row.get("GTDBGenomeAssignmentStatus", row.get("GTDBAssignmentStatus", ""))).upper()
    if taxonomy_status == "CONTESTED":
        issues.append("GTDB_TAXONOMY_CONTESTED")
    elif taxonomy_status == "PROVISIONAL":
        notes.append("GTDB_TAXONOMY_PROVISIONAL")
    if not genus or not species:
        issues.append("NO_SUPPORTED_GENUS_SPECIES_MAPPING")
    if not taxid:
        issues.append("MISSING_NCBI_TAXID")

    seq_valid = bool(seq) and bool(re.fullmatch(r"[ACGTN]+", seq))
    if not seq:
        issues.append("MISSING_16S_SEQUENCE")
    elif not seq_valid:
        issues.append("INVALID_16S_SEQUENCE_CHARACTERS")
    elif len(seq) <= 1300:
        issues.append(f"16S_SEQUENCE_TOO_SHORT_{len(seq)}BP")

    # These are required for a standard microbial draft submission but are
    # not supplied by the assessment table. They are intentionally not guessed.
    for label in [
        "ESTIMATED_GENOME_SIZE", "DNA_CONCENTRATION", "DNA_VOLUME",
        "TUBE_OR_PLATE_LABEL", "SAMPLE_CONTAINER", "SAMPLE_FORMAT",
        "SINGLE_COLONY_STATUS", "DNA_EXTRACTION_METHOD",
        "COLLECTION_YEAR", "COLLECTION_MONTH", "COLLECTION_DAY",
    ]:
        issues.append(f"MISSING_JGI_REQUIRED_{label}")

    sample_origin_parts = [clean(row.get("SampleLocation", ""))]
    host = clean(row.get("HostSpecies", ""))
    breed = clean(row.get("HostBreed", ""))
    production = clean(row.get("ProductionType", ""))
    diet = clean(row.get("RuminantDiet", ""))
    if host:
        sample_origin_parts.append(f"host: {host}" + (f" ({breed})" if breed else ""))
    if production:
        sample_origin_parts.append(f"production: {production}")
    if diet:
        sample_origin_parts.append(f"diet: {diet}")
    sample_origin = "; ".join(part for part in sample_origin_parts if part)

    record = {
        "Sample Name*": isolate_id,
        "Genus*": genus,
        "Species*": species,
        "Strain or cultivar*": strain,
        "Isolate": isolate_id,
        "NCBI Tax ID* (required for bacteria, archaea, virus)": taxid,
        "Biosafety Material Category*": "Bacteria" if clean(row.get("GTDBTaxonomy", "")).startswith("d__Bacteria") else "",
        "First ribosomal sequence* (required for all microbial and fungal genome projects)": seq if seq_valid else "",
        "First ribosomal sequence type* (required for microbial and fungal genome projects)": "16S" if seq_valid else "",
        "Sample Isolated From*": sample_origin,
    }
    # Host / husbandry metadata is included only where the JGI field has a
    # direct equivalent. It is not repurposed as collection location/date.
    return record, issues, notes


def add_qc_sheet(wb, qc_rows: List[dict]):
    name = "Metadata QC"
    if name in wb.sheetnames:
        del wb[name]
    ws = wb.create_sheet(name)
    headers = ["Isolate ID", "Selection role", "Marker QC", "Taxonomy status", "Taxon used", "NCBI TaxID", "16S length (bp)", "Status", "Issues / missing information", "Notes"]
    ws.append(headers)
    header_fill = PatternFill("solid", fgColor="1F4E78")
    for cell in ws[1]:
        cell.font = Font(bold=True, color="FFFFFF")
        cell.fill = header_fill
        cell.alignment = Alignment(wrap_text=True, vertical="center")
    for item in qc_rows:
        ws.append([item.get(h, "") for h in headers])
    ws.freeze_panes = "A2"
    ws.auto_filter.ref = ws.dimensions
    widths = [16, 20, 22, 20, 42, 14, 16, 16, 65, 40]
    for i, width in enumerate(widths, 1):
        ws.column_dimensions[get_column_letter(i)].width = width
    for row in ws.iter_rows(min_row=2):
        for cell in row:
            cell.alignment = Alignment(vertical="top", wrap_text=True)


def generate(assessment_path: Path, template_path: Path, output_path: Path,
             selection: str = "recommended", isolate_ids: Optional[List[str]] = None,
             taxid_map_path: Optional[Path] = None, fasta_path: Optional[Path] = None) -> Path:
    if not assessment_path.exists():
        raise FileNotFoundError(assessment_path)
    if not template_path.exists():
        raise FileNotFoundError(template_path)
    df = read_assessment(assessment_path)
    selected = select_rows(df, selection, isolate_ids)
    if selected.empty:
        raise ValueError("No isolates matched the requested selection.")

    taxid_map = read_taxid_map(taxid_map_path)
    fasta = read_fasta(fasta_path)
    wb = load_workbook(template_path)
    if SHEET_NAME not in wb.sheetnames:
        raise ValueError(f"Template does not contain required sheet '{SHEET_NAME}'.")
    ws = wb[SHEET_NAME]
    headers = [clean(ws.cell(1, c).value) for c in range(1, ws.max_column + 1)]
    header_to_col = {header: i + 1 for i, header in enumerate(headers) if header}
    if not header_to_col:
        raise ValueError("The JGI DATA SHEET has no headers in row 1.")

    # Remove example data rows while retaining the template header, guidance,
    # formatting, instructions and plate-location sheet.
    if ws.max_row > 3:
        # Preserve row 3 as the template's formatted data-row prototype.
        ws.delete_rows(4, ws.max_row - 3)

    qc_rows = []
    source_columns = selected.to_dict(orient="records")
    for output_row, row in enumerate(source_columns, start=3):
        copy_row_style(ws, 3, output_row, ws.max_column)
        record, issues, notes = build_record(row, taxid_map, fasta)
        for field, value in record.items():
            if field in header_to_col:
                set_cell(ws, output_row, header_to_col[field], value)
        # Keep the sheet's data region readable and avoid inherited example links.
        for col in range(1, ws.max_column + 1):
            ws.cell(output_row, col).hyperlink = None
        taxonomy = parse_gtdb_taxonomy(row.get("GTDBTaxonomy", ""))
        rank = clean(row.get("GTDBAssignedRank", "")).lower()
        taxon_key = (taxonomy.get("s", "") if rank == "species" else taxonomy.get("g", "") if rank == "genus" else taxonomy.get("f", ""))
        taxid = taxid_map.get(taxon_key.casefold(), "") if taxon_key else ""
        seq = fasta.get(clean(row.get("ID")), "")
        qc_rows.append({
            "Isolate ID": clean(row.get("ID")),
            "Selection role": clean(row.get("SequencingSetRole")),
            "Marker QC": clean(row.get("MarkerQCClass")),
            "Taxonomy status": clean(row.get("GTDBGenomeAssignmentStatus", row.get("GTDBAssignmentStatus", ""))),
            "Taxon used": taxon_key,
            "NCBI TaxID": taxid,
            "16S length (bp)": len(seq) if seq else "",
            "Status": "READY FOR METADATA REVIEW" if not issues else "INCOMPLETE - REVIEW REQUIRED",
            "Issues / missing information": "; ".join(issues),
            "Notes": "; ".join(notes),
        })

    add_qc_sheet(wb, qc_rows)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    wb.save(output_path)
    return output_path


def parse_id_file(path: Optional[Path]) -> Optional[List[str]]:
    if path is None:
        return None
    values = []
    for line in path.read_text(encoding="utf-8-sig").splitlines():
        value = line.strip()
        if value and not value.startswith("#"):
            values.append(value.split("\t")[0].split(",")[0].strip())
    return values


def main(argv: Optional[List[str]] = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--assessment", type=Path, default=Path(DEFAULT_ASSESSMENT), help="BranchManager assessment TSV/CSV")
    parser.add_argument("--template", type=Path, default=Path(DEFAULT_TEMPLATE), help="JGI microbial metadata XLSX template")
    parser.add_argument("--output", type=Path, default=None, help="Output XLSX path")
    parser.add_argument("--selection", choices=["recommended", "committed", "primary", "review", "all"], default="recommended",
                        help="Which SequencingSetRole rows to include (default: COMMITTED + PRIMARY)")
    parser.add_argument("--isolate-ids", type=Path, default=None, help="Text file containing explicit isolate IDs; overrides --selection")
    parser.add_argument("--taxid-map", type=Path, default=None, help="Optional CSV/TSV with columns taxon,taxid (exact taxon names)")
    parser.add_argument("--16s-fasta", dest="fasta", type=Path, default=None, help="Optional FASTA keyed by isolate ID, containing actual 16S sequences")
    args = parser.parse_args(argv)

    output = args.output or args.assessment.with_name(f"JGI_Metadata_{args.assessment.stem}_{datetime.now():%Y%m%d_%H%M%S}.xlsx")
    try:
        result = generate(args.assessment, args.template, output, args.selection,
                          parse_id_file(args.isolate_ids), args.taxid_map, args.fasta)
    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2
    print(f"Created: {result.resolve()}")
    print("Selection: explicit isolate list" if args.isolate_ids else f"Selection mode: {args.selection}")
    print("The workbook includes a 'Metadata QC' sheet listing missing or uncertain fields.")
    print("Do not submit until all required JGI fields are completed and reviewed.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())