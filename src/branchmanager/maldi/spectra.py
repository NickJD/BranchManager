"""Bruker MALDI Biotyper XML parsing and isolate-identity reconciliation.

This first implementation deliberately stops at validated ingestion and
identity mapping. It does not perform spectral normalisation, clustering or
make taxonomic assignments.
"""

from __future__ import annotations

import csv
import hashlib
import math
import xml.etree.ElementTree as ET
from pathlib import Path


def _text(value: object) -> str:
    return str(value or "").strip()


def _normalise_id(value: object) -> str:
    return " ".join(_text(value).casefold().split())


def parse_bruker_xml(path: str | Path) -> dict:
    """Parse a Bruker ``MspMatchResult`` XML export without losing provenance.

    Each analyte remains a separate measurement. Repeated ``externId`` values
    are therefore retained (they may represent technical replicates).
    """
    source = Path(path).expanduser().resolve()
    if not source.is_file():
        raise FileNotFoundError(source)
    checksum = hashlib.sha256(source.read_bytes()).hexdigest()
    try:
        root = ET.parse(source).getroot()
    except ET.ParseError as exc:
        raise ValueError(f"Invalid Bruker XML {source}: {exc}") from exc
    if root.tag.rsplit("}", 1)[-1] != "MspMatchResult":
        raise ValueError(
            f"Unsupported XML root {root.tag!r}; expected 'MspMatchResult'"
        )

    project = root.find("ProjectInfo")
    project_info = dict(project.attrib) if project is not None else {}
    analytes = []
    for index, element in enumerate(root.findall("./Analytes/Analyte"), start=1):
        peaklist = element.find("Peaklist")
        peaks_element = peaklist.find("Peaks") if peaklist is not None else None
        peaks = []
        if peaks_element is not None:
            for peak_index, peak in enumerate(peaks_element.findall("Peak"), start=1):
                try:
                    mass = float(peak.attrib["mass"])
                    intensity = float(peak.attrib["intensity"])
                    profile = float(peak.attrib["profile"]) if "profile" in peak.attrib else None
                    sigma = float(peak.attrib["sigma"]) if "sigma" in peak.attrib else None
                except (KeyError, TypeError, ValueError) as exc:
                    raise ValueError(
                        f"Invalid peak {peak_index} in analyte {element.get('externId')!r}"
                    ) from exc
                optional_values = (profile, sigma)
                if (
                    not math.isfinite(mass)
                    or not math.isfinite(intensity)
                    or any(value is not None and not math.isfinite(value) for value in optional_values)
                    or mass <= 0
                    or intensity < 0
                    or (sigma is not None and sigma < 0)
                ):
                    raise ValueError(
                        f"Non-finite or out-of-range peak {peak_index} in analyte {element.get('externId')!r}"
                    )
                peaks.append({
                    "mass": mass,
                    "intensity": intensity,
                    "profile": profile,
                    "sigma": sigma,
                })

        analytes.append({
            "analyte_index": index,
            "extern_id": _text(element.get("externId")),
            "intern_id": _text(element.get("internId")),
            "name": _text(element.get("name")),
            "description": _text(element.get("description")),
            "type_name": _text(element.get("typeName")),
            "timestamp": _text(element.get("timestamp")),
            "target_chip": _text(element.get("targetChip")),
            "target_position": _text(element.get("targetPosition")),
            "peak_count": len(peaks),
            "peaks": peaks,
            "source_file": str(source),
            "source_sha256": checksum,
            "run_id": _text(project_info.get("name")),
            "run_timestamp": _text(project_info.get("timestamp")),
            "instrument_id": _text(project_info.get("instrumentId")),
            "external_target_id": _text(project_info.get("externalTargetId")),
        })
    return {
        "source_file": str(source),
        "source_sha256": checksum,
        "project_info": project_info,
        "analytes": analytes,
    }


def _workbook_identity_rows(workbook_rows):
    """Build exact-match keys from BranchManager's existing workbook parser."""
    index: dict[str, list[dict]] = {}
    for row in workbook_rows or []:
        source_id = _text(row.get("source_id"))
        metadata = row.get("project_metadata") or {}
        candidates = {
            source_id,
            _text(metadata.get("partner_culture_id")),
            _text(row.get("partner_culture_id")),
        }
        for candidate in candidates:
            key = _normalise_id(candidate)
            if key:
                index.setdefault(key, []).append(row)
    return index


def resolve_analyte_mappings(analytes, workbook_rows, db):
    """Resolve Bruker ``externId`` values to existing canonical isolate IDs.

    Matching is exact after whitespace/case normalisation. Candidate metadata
    comes from ``load_partner_workbook_rows``; canonical IDs are confirmed via
    the existing Database.resolve_sequence_id API. No isolate is created here.
    """
    workbook_index = _workbook_identity_rows(workbook_rows)
    database_metadata = db.get_sequencing_metadata_for_ids()
    source_id_to_canonical: dict[str, set[str]] = {}
    for canonical_id, metadata_row in (database_metadata or {}).items():
        project_metadata = metadata_row.get("project_metadata") or {}
        for identifier in (
            metadata_row.get("source_id"),
            project_metadata.get("partner_culture_id"),
        ):
            key = _normalise_id(identifier)
            if key:
                source_id_to_canonical.setdefault(key, set()).add(str(canonical_id))

    def resolve_workbook_source(source_id: str):
        resolved = db.resolve_sequence_id(source_id)
        if resolved:
            return resolved
        candidates = source_id_to_canonical.get(_normalise_id(source_id), set())
        return next(iter(candidates)) if len(candidates) == 1 else None

    results = []
    for analyte in analytes or []:
        external_id = _text(analyte.get("extern_id"))
        key = _normalise_id(external_id)
        candidates = workbook_index.get(key, []) if key else []

        # Deduplicate a workbook row that was indexed by more than one key.
        unique = {}
        for row in candidates:
            unique[(str(row.get("source_id") or ""), str(row.get("source_row") or ""))] = row
        candidates = list(unique.values())

        if not external_id:
            status, sequence_id, detail = "INVALID", "", "XML analyte has no externId"
        elif not candidates:
            # Direct canonical/alias resolution is allowed, but it still must
            # resolve to an isolate already present in the project database.
            sequence_id = db.resolve_sequence_id(external_id)
            if sequence_id:
                status, detail = "MATCHED", "exact BranchManager ID/alias match"
            else:
                status, sequence_id, detail = (
                    "UNMATCHED", "", "no exact match in workbook metadata or project database"
                )
        elif len(candidates) > 1:
            status, sequence_id, detail = (
                "AMBIGUOUS", "", "externId matches multiple workbook records"
            )
        else:
            row = candidates[0]
            source_id = _text(row.get("source_id"))
            sequence_id = resolve_workbook_source(source_id)
            if sequence_id:
                status, detail = "MATCHED", "exact partner workbook identifier match"
            else:
                status, sequence_id, detail = (
                    "UNMATCHED", "", "workbook record found but its source_id is not registered in the project database"
                )

        matched_row = candidates[0] if len(candidates) == 1 else {}
        matched_metadata = database_metadata.get(sequence_id, {}) if sequence_id else {}
        matched_project_metadata = matched_metadata.get("project_metadata") or {}
        workbook_project_metadata = matched_row.get("project_metadata") or {}
        results.append({
            "run_id": _text(analyte.get("run_id")),
            "extern_id": external_id,
            "intern_id": _text(analyte.get("intern_id")),
            "target_position": _text(analyte.get("target_position")),
            "sequence_id": sequence_id,
            "partner_id": _text(matched_row.get("partner_id") or matched_metadata.get("partner_id")),
            "metadata_source_file": _text(
                workbook_project_metadata.get("partner_workbook_source")
                or matched_project_metadata.get("partner_workbook_source")
                or matched_metadata.get("source_file")
            ),
            "metadata_source_row": _text(
                matched_row.get("source_row") or matched_project_metadata.get("partner_workbook_source_row")
            ),
            "source_xml": _text(analyte.get("source_file")),
            "source_sha256": _text(analyte.get("source_sha256")),
            "peak_count": int(analyte.get("peak_count") or 0),
            "mapping_status": status,
            "mapping_detail": detail,
        })
    return results


def write_mapping_report(path: str | Path, mappings) -> Path:
    """Write the auditable analyte-to-isolate mapping report."""
    destination = Path(path).expanduser().resolve()
    destination.parent.mkdir(parents=True, exist_ok=True)
    fields = [
        "run_id", "extern_id", "intern_id", "target_position", "sequence_id",
        "partner_id", "metadata_source_file", "metadata_source_row", "source_xml",
        "source_sha256", "peak_count", "mapping_status", "mapping_detail",
    ]
    with destination.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(mappings or [])
    return destination


def write_peak_report(path: str | Path, parsed_runs) -> Path:
    """Write the parsed peak observations without changing their measured values."""
    destination = Path(path).expanduser().resolve()
    destination.parent.mkdir(parents=True, exist_ok=True)
    fields = [
        "run_id", "extern_id", "intern_id", "target_position", "source_file",
        "source_sha256", "peak_index", "mass", "intensity", "profile", "sigma",
    ]
    with destination.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        for run in parsed_runs or []:
            for analyte in run.get("analytes", []):
                for peak_index, peak in enumerate(analyte.get("peaks", []), start=1):
                    writer.writerow({
                        "run_id": analyte.get("run_id", ""),
                        "extern_id": analyte.get("extern_id", ""),
                        "intern_id": analyte.get("intern_id", ""),
                        "target_position": analyte.get("target_position", ""),
                        "source_file": analyte.get("source_file", ""),
                        "source_sha256": analyte.get("source_sha256", ""),
                        "peak_index": peak_index, **peak,
                    })
    return destination
