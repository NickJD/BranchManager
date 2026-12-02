#!/usr/bin/env python3
"""
Create a BranchManager-compatible custom primer sequence file from Sanger AB1
filenames and a Rumen Gateway bulk metadata workbook.

The output primer file is plain text with one "PRIMER_NAME SEQUENCE" pair per
line. This is the format accepted by BranchManager/Sanger Studio's
custom-primer-sequences parser.

Example:
    python create_primer_sequences.py \
        --ab1-dir /path/to/all_ab1 \
        --metadata "UKZN ARC sample meta data 2.xlsm" \
        --outdir primer_sequence_output

Outputs:
    primer_sequences.txt       Two-column primer-name / IUPAC-sequence file
    manifest.csv               BranchManager AB1 read manifest
    ab1_primer_audit.tsv       AB1-to-isolate/primer matching audit
    primer_metadata_audit.tsv  Primer sequences and metadata evidence

Requires pandas and openpyxl:
    pip install pandas openpyxl
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import re
import sys
from collections import defaultdict
from pathlib import Path
from typing import Any

IUPAC = set("ACGTRYSWKMBDHVN")

# REDCap checkbox columns in the supplied Rumen Gateway bulk-upload template.
PRIMER_CHECKBOXES = {
    "primers_taxonomic_class___1": "27F",
    "primers_taxonomic_class___2": "63F",
    "primers_taxonomic_class___3": "515F",
    "primers_taxonomic_class___4": "806R",
    "primers_taxonomic_class___5": "907R",
    "primers_taxonomic_class___6": "1492R",
    "primers_taxonomic_class___7": "ITS1",
    "primers_taxonomic_class___8": "ITS2",
    "primers_taxonomic_class___9": "18S",
    "primers_taxonomic_class___10": "28S",
    "primers_taxonomic_class___11": "DS1",
    "primers_taxonomic_class___12": "DS2",
    "primers_taxonomic_class___88": "Other",
}

# Filename examples: SM_10_27F-0626_G04_3730XL.ab1
AB1_PRIMER_RE = re.compile(
    r"(?<![A-Za-z0-9])(27F|63F|515F|806R|907R|1492R|"
    r"ITS1|ITS2|18S|28S|DS1|DS2)(?![A-Za-z0-9])",
    re.IGNORECASE,
)
AB1_ISOLATE_RE = re.compile(r"^(?P<prefix>[A-Za-z][A-Za-z0-9-]*)_(?P<number>\d+)(?:_|$)")
SEQUENCE_RE = re.compile(r"^[ACGTRYSWKMBDHVN]+$", re.IGNORECASE)


def cell_text(value: Any) -> str:
    if value is None:
        return ""
    try:
        import pandas as pd
        if pd.isna(value):
            return ""
    except (TypeError, ValueError):
        pass
    return str(value).strip()


def normalise_isolate_id(value: str) -> str:
    """Normalise SM_01 and SM_1 to the same key, preserving any prefix."""
    value = cell_text(value).upper()
    match = re.fullmatch(r"([A-Z][A-Z0-9-]*?)_(\d+)", value)
    if match:
        return f"{match.group(1)}_{int(match.group(2))}"
    return re.sub(r"\s+", "", value)


def selected_checkbox(value: Any) -> bool:
    """Accept REDCap exports such as '1, Selected', 1, or 'Selected'."""
    text = cell_text(value)
    if not text:
        return False
    head = text.split(",", 1)[0].strip()
    return head == "1" or text.casefold() == "selected"


def parse_primer_sequence_field(value: Any) -> dict[str, str]:
    """
    Parse entries such as:
      27F (5'-3' AGAGTTTGATCCTGGCTAG), 1492R (GGTTACCGTTACGACTT)

    Primer names are read from the text itself, not inferred from ordering.
    """
    text = cell_text(value)
    if not text:
        return {}

    found: dict[str, str] = {}
    # Split at comma-delimited primer entries, then extract name and sequence.
    for part in re.split(r"\s*[,;]\s*", text):
        name_match = re.match(r"\s*([A-Za-z0-9]+)\s*", part)
        if not name_match:
            continue
        name = name_match.group(1).upper()
        # The sequence is the longest IUPAC-only token in the entry.
        candidates = re.findall(r"(?<![A-Za-z])([ACGTRYSWKMBDHVN]{12,})(?![A-Za-z])",
                                part, flags=re.IGNORECASE)
        if not candidates:
            continue
        sequence = max(candidates, key=len).upper()
        if set(sequence) <= IUPAC:
            if name in found and found[name] != sequence:
                raise ValueError(
                    f"Conflicting sequences for primer {name}: "
                    f"{found[name]} versus {sequence}"
                )
            found[name] = sequence
    return found


def infer_ab1(path: Path) -> tuple[str | None, str | None, str | None]:
    stem = path.stem
    primer_matches = list(AB1_PRIMER_RE.finditer(stem))
    primer = primer_matches[-1].group(1).upper() if primer_matches else None
    isolate_match = AB1_ISOLATE_RE.match(stem)
    isolate = None
    if isolate_match:
        isolate = f"{isolate_match.group('prefix')}_{int(isolate_match.group('number'))}"
    return isolate, primer, "filename" if isolate and primer else "incomplete_filename_parse"


def write_tsv(path: Path, fieldnames: list[str], rows: list[dict[str, Any]]) -> None:
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t",
                                extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Build a BranchManager custom primer sequence file from AB1 files and metadata."
    )
    parser.add_argument("--ab1-dir", required=True, type=Path,
                        help="Directory containing .ab1/.abi files (searched recursively).")
    parser.add_argument("--metadata", required=True, type=Path,
                        help="Rumen Gateway bulk metadata .xlsx/.xlsm workbook.")
    parser.add_argument("--sheet", default="Bulk Upload Template",
                        help="Metadata worksheet (default: Bulk Upload Template).")
    parser.add_argument("--outdir", type=Path, default=Path("primer_sequence_output"),
                        help="Output directory (default: ./primer_sequence_output).")
    parser.add_argument("--allow-unmatched", action="store_true",
                        help="Continue if AB1 files cannot be matched to metadata rows.")
    args = parser.parse_args()

    if not args.ab1_dir.is_dir():
        parser.error(f"AB1 directory does not exist: {args.ab1_dir}")
    if not args.metadata.is_file():
        parser.error(f"Metadata workbook does not exist: {args.metadata}")

    try:
        import pandas as pd
    except ImportError:
        print("ERROR: pandas and openpyxl are required. Install with: pip install pandas openpyxl",
              file=sys.stderr)
        return 2

    try:
        df = pd.read_excel(args.metadata, sheet_name=args.sheet, dtype=object)
    except Exception as exc:
        print(f"ERROR: Could not read worksheet {args.sheet!r}: {exc}", file=sys.stderr)
        return 2

    required = {"partner_id", "partner_culture_id", "primer_sequence"}
    missing = sorted(required - set(df.columns))
    if missing:
        print(f"ERROR: Missing required metadata columns: {', '.join(missing)}", file=sys.stderr)
        print(f"Available columns: {', '.join(map(str, df.columns))}", file=sys.stderr)
        return 2

    metadata_by_id: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for row_number, (_, row) in enumerate(df.iterrows(), start=2):
        culture_id = cell_text(row.get("partner_culture_id"))
        if not culture_id:
            continue
        selected = {
            primer for column, primer in PRIMER_CHECKBOXES.items()
            if column in df.columns and selected_checkbox(row.get(column))
        }
        if "Other" in selected:
            other = cell_text(row.get("primers_taxonomic_other"))
            if other:
                selected.discard("Other")
                selected.update(x.strip().upper() for x in re.split(r"[,;|]", other) if x.strip())

        sequences = parse_primer_sequence_field(row.get("primer_sequence"))
        metadata_by_id[normalise_isolate_id(culture_id)].append({
            "row": row_number,
            "culture_id": culture_id,
            "partner_id": cell_text(row.get("partner_id")),
            "selected_primers": selected,
            "sequences": sequences,
            "raw_primer_sequence": cell_text(row.get("primer_sequence")),
        })

    ab1_files = sorted(
        p for p in args.ab1_dir.rglob("*")
        if p.is_file() and p.suffix.lower() in {".ab1", ".abi"}
    )
    if not ab1_files:
        print(f"ERROR: No .ab1/.abi files found under {args.ab1_dir}", file=sys.stderr)
        return 2

    audit_rows: list[dict[str, Any]] = []
    manifest_rows: list[dict[str, Any]] = []
    metadata_audit: dict[str, dict[str, Any]] = {}
    sequence_sources: dict[str, list[tuple[str, str, str]]] = defaultdict(list)
    attempt_counts: dict[tuple[str, str], int] = defaultdict(int)
    unmatched = 0

    for path in ab1_files:
        isolate_id, primer, parse_status = infer_ab1(path)
        matches = metadata_by_id.get(normalise_isolate_id(isolate_id), []) if isolate_id else []
        status = "matched"

        # Build the same manifest schema used by BranchManager's primers-to-manifest
        # utility. Keep read_file as an absolute path so the manifest can point
        # directly to the user's existing AB1 directory; no chromatograms are copied.
        if isolate_id and primer:
            metadata_ids = sorted({m["culture_id"] for m in matches})
            sequence_id = metadata_ids[0] if len(metadata_ids) == 1 else isolate_id
            attempt_key = (sequence_id, primer)
            attempt_counts[attempt_key] += 1
            attempt_number = attempt_counts[attempt_key]
            direction = (
                "forward" if primer.endswith("F") else
                "reverse" if primer.endswith("R") else
                "unknown"
            )
            try:
                digest = hashlib.sha256(path.read_bytes()).hexdigest()
            except OSError:
                digest = ""
            manifest_rows.append({
                "sequence_id": sequence_id,
                "read_file": str(path.resolve()),
                "direction": direction,
                "primer": primer,
                "attempt_id": f"attempt{attempt_number:02d}",
                "attempt_group": path.parent.name if path.parent != args.ab1_dir else "source_root",
                "source_path": str(path.resolve()),
                "source_file": path.name,
                "source_sha256": digest,
                "spreadsheet_filename": path.name,
                "mapping_column": "AB1 filename (primer inferred)",
                "mapping_row": ",".join(str(m["row"]) for m in matches),
            })
        sequence = ""
        metadata_rows = ""

        if not isolate_id or not primer:
            status = "could_not_parse_filename"
        elif not matches:
            status = "no_metadata_match"
        else:
            metadata_rows = ",".join(str(m["row"]) for m in matches)
            candidates = []
            for record in matches:
                seq = record["sequences"].get(primer, "")
                selected_ok = not record["selected_primers"] or primer in record["selected_primers"]
                if seq and selected_ok:
                    candidates.append((seq, record))
            unique_sequences = sorted({seq for seq, _ in candidates})
            if len(unique_sequences) == 1:
                sequence = unique_sequences[0]
                for seq, record in candidates:
                    sequence_sources[primer].append(
                        (sequence, record["culture_id"], record["partner_id"])
                    )
                status = "matched_sequence"
            elif len(unique_sequences) > 1:
                status = "conflicting_metadata_sequences"
            else:
                # If primer sequence is present but checkbox selection is inconsistent,
                # report the discrepancy rather than silently accepting it.
                raw_candidates = sorted({
                    record["sequences"][primer]
                    for record in matches if primer in record["sequences"]
                })
                if len(raw_candidates) == 1:
                    sequence = raw_candidates[0]
                    status = "sequence_found_checkbox_not_selected"
                    for record in matches:
                        if record["sequences"].get(primer) == sequence:
                            sequence_sources[primer].append(
                                (sequence, record["culture_id"], record["partner_id"])
                            )
                elif len(raw_candidates) > 1:
                    status = "conflicting_metadata_sequences"
                else:
                    status = "primer_sequence_not_in_metadata"

        if status not in {"matched_sequence", "sequence_found_checkbox_not_selected"}:
            unmatched += 1
        if primer and status in {"matched_sequence", "sequence_found_checkbox_not_selected"}:
            metadata_audit.setdefault(primer, {
                "primer": primer, "sequence": sequence, "ab1_count": 0,
                "isolate_ids": set(), "metadata_rows": set(), "status": status,
            })
            metadata_audit[primer]["ab1_count"] += 1
            metadata_audit[primer]["isolate_ids"].add(isolate_id)
            metadata_audit[primer]["metadata_rows"].update(
                x for x in metadata_rows.split(",") if x
            )

        audit_rows.append({
            "ab1_file": str(path.resolve()),
            "isolate_id_from_filename": isolate_id or "",
            "primer_from_filename": primer or "",
            "metadata_rows": metadata_rows,
            "primer_sequence": sequence,
            "status": status,
        })

    # A primer must resolve to exactly one sequence across the metadata rows.
    final_sequences: dict[str, str] = {}
    for primer, entries in sequence_sources.items():
        distinct = sorted({seq for seq, _, _ in entries})
        if len(distinct) == 1:
            final_sequences[primer] = distinct[0]
        else:
            print(f"WARNING: Primer {primer} has conflicting sequences: {distinct}")

    args.outdir.mkdir(parents=True, exist_ok=True)
    primer_file = args.outdir / "primer_sequences.txt"
    if final_sequences:
        with primer_file.open("w", encoding="utf-8", newline="\n") as handle:
            for primer in sorted(final_sequences):
                handle.write(f"{primer}\t{final_sequences[primer]}\n")

    write_tsv(
        args.outdir / "ab1_primer_audit.tsv",
        ["ab1_file", "isolate_id_from_filename", "primer_from_filename",
         "metadata_rows", "primer_sequence", "status"],
        audit_rows,
    )
    manifest_path = args.outdir / "manifest.csv"
    with manifest_path.open("w", newline="", encoding="utf-8") as handle:
        manifest_fields = [
            "sequence_id", "read_file", "direction", "primer", "attempt_id",
            "attempt_group", "source_path", "source_file", "source_sha256",
            "spreadsheet_filename", "mapping_column", "mapping_row",
        ]
        writer = csv.DictWriter(handle, fieldnames=manifest_fields)
        writer.writeheader()
        writer.writerows(manifest_rows)
    summary_rows = []
    for primer in sorted(metadata_audit):
        item = metadata_audit[primer]
        summary_rows.append({
            "primer": primer,
            "sequence": item["sequence"],
            "ab1_file_count": item["ab1_count"],
            "isolate_count": len(item["isolate_ids"]),
            "isolate_ids": ",".join(sorted(item["isolate_ids"])),
            "metadata_rows": ",".join(sorted(item["metadata_rows"], key=int)),
            "status": item["status"],
        })
    write_tsv(
        args.outdir / "primer_metadata_audit.tsv",
        ["primer", "sequence", "ab1_file_count", "isolate_count",
         "isolate_ids", "metadata_rows", "status"],
        summary_rows,
    )

    print(f"AB1 files scanned: {len(ab1_files)}")
    print(f"Primer sequences recovered: {len(final_sequences)}")
    print(f"AB1 files requiring attention: {unmatched}")
    print(f"AB1 manifest entries created: {len(manifest_rows)}")
    print(f"BranchManager AB1 manifest: {manifest_path.resolve()}")
    if final_sequences:
        print(f"BranchManager primer file: {primer_file.resolve()}")
        for primer, sequence in sorted(final_sequences.items()):
            print(f"  {primer}: {sequence}")
    else:
        print("ERROR: No primer sequences could be recovered; no primer_sequences.txt was written.",
              file=sys.stderr)

    print(f"Audit reports: {args.outdir.resolve()}")
    if unmatched and not args.allow_unmatched:
        print("Review ab1_primer_audit.tsv. Re-run with --allow-unmatched to accept a partial result.",
              file=sys.stderr)
        return 1
    return 0 if final_sequences else 1


if __name__ == "__main__":
    raise SystemExit(main())