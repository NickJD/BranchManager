"""Local browser UI for inspecting Sanger chromatograms and reviewing markers.

Studio is a thin interface over the existing Paper Trail/Merge Meeting engine:
it does not implement a second base-caller, trimmer, or assembler. It binds to
localhost, can load an Assistant cohort-preparation directory (pairing partner
*_onboarding maps with *_paper_trail taxonomy outputs) or standalone sample maps,
and writes inspections/review decisions to a user-selected directory.
"""

from __future__ import annotations

import csv
import copy
import hashlib
import json
import math
import mimetypes
import os
import re
import shutil
import threading
import urllib.parse
import uuid
import webbrowser
import zipfile
from datetime import datetime, timezone
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer

# Public alias retained for the Studio server test/integration seam.
HTTPServer = ThreadingHTTPServer
from pathlib import Path

from branchmanager.pipeline import paper_trail
from branchmanager.run_manifest import RunManifest


def _raw_ab1_index_for_trimmed_position(
    trimmed_position: int,
    direction: str,
    trim_start: int,
    trim_end: int,
    raw_length: int,
) -> int | None:
    """Translate a 1-based oriented trimmed-read position to a 0-based AB1 index.

    Paper Trail stores trim bounds in original AB1 coordinates. Forward reads
    advance from trim_start; reverse reads advance backwards from trim_end.
    """
    try:
        pos, start, end, length = map(int, (trimmed_position, trim_start, trim_end, raw_length))
    except (TypeError, ValueError):
        return None
    if pos < 1 or length < 1 or end <= start or pos > (end - start):
        return None
    raw_index = end - pos if str(direction or '').strip().lower().startswith('rev') else start + pos - 1
    return raw_index if 0 <= raw_index < length else None



_MAP_ID_KEYS = ('sequence_id', 'seq_id', 'id', 'isolate_id', 'sample_id', 'sample')
_MAP_FILE_KEYS = ('read_file', 'file', 'filename', 'path', 'file_path', 'ab1_file')
_MAP_PRIMER_KEYS = ('primer', 'primer_name')
_MAP_DIRECTION_KEYS = ('direction', 'orientation', 'read_direction')
_MAP_MODE_KEYS = ('processing_mode', 'mode', 'read_mode')
_READ_EXTENSIONS = {'.ab1', '.abi'}
_MAP_EXTENSIONS = {'.tsv', '.csv', '.txt'}
_REVIEW_DECISIONS = {'approve', 'approved', 'accept', 'accepted', 'pass', 'yes', 'reject', 'rejected', 'fail', 'failed', 'no'}

# Conservative starting points only: amplicon length varies substantially by assay.
# Users can edit both thresholds in the QC panel after choosing a profile.
_SEQUENCE_TYPE_PROFILES = {
    '16S': {'min_read_length': 300, 'min_final_length': 800, 'label': '16S rRNA'},
    'ITS': {'min_read_length': 100, 'min_final_length': 150, 'label': 'ITS'},
    '18S': {'min_read_length': 200, 'min_final_length': 300, 'label': '18S rRNA'},
    '28S_LSU': {'min_read_length': 200, 'min_final_length': 300, 'label': '28S / LSU rRNA'},
    'CUSTOM': {'min_read_length': None, 'min_final_length': None, 'label': 'Other / custom target'},
}

def _table_delimiter(path: str | Path, sample: str = '') -> str:
    """Choose a delimiter without allowing cell contents to override a TSV/CSV suffix.

    Paper Trail tables can contain comma-rich JSON fields (for example
    FallbackReadOptions). csv.Sniffer can misclassify those genuine TSV files
    as comma-separated and collapse the entire assembly row into one column.
    File extensions are authoritative for .tsv/.csv; sniff only ambiguous files.
    """
    name = str(path).lower()
    if name.endswith(('.tsv', '.tsv.gz', '.txt', '.txt.gz')):
        return '\t'
    if name.endswith(('.csv', '.csv.gz')):
        return ','
    try:
        return csv.Sniffer().sniff(sample, delimiters=',\t').delimiter
    except csv.Error:
        return '\t'


def _read_table_with_fields(path: str | Path) -> tuple[list[str], list[dict[str, str]]]:
    """Read a TSV/CSV while preserving the original column order."""
    source = Path(path).expanduser().resolve()
    if not source.is_file():
        raise ValueError(f'File does not exist: {source}')
    with open(source, newline='', encoding='utf-8-sig') as handle:
        sample = handle.read(8192)
        handle.seek(0)
        delimiter = _table_delimiter(source, sample)
        reader = csv.DictReader(handle, delimiter=delimiter)
        fields = list(reader.fieldnames or [])
        if not fields:
            raise ValueError(f'File has no header row: {source}')
        rows = [dict(row) for row in reader]
    return fields, rows


def _parse_custom_primer_sequences(value: object) -> dict[str, str]:
    """Parse optional two-column primer-name / IUPAC-sequence text."""
    text = str(value or '').strip()
    if not text:
        return {}
    allowed = set(paper_trail.IUPAC_BASES)
    parsed: dict[str, str] = {}
    for line_number, line in enumerate(text.splitlines(), start=1):
        line = line.strip()
        if not line or line.startswith('#'):
            continue
        fields = re.split(r'[\t, ]+', line, maxsplit=1)
        if len(fields) != 2:
            raise ValueError(
                f'Custom primer line {line_number} must contain a primer name and sequence separated by a tab, comma or space.'
            )
        name, sequence = fields[0].strip(), re.sub(r'\s+', '', fields[1]).upper()
        if not name or not sequence or set(sequence) - allowed:
            raise ValueError(
                f'Custom primer line {line_number} has an empty name/sequence or non-IUPAC nucleotide characters.'
            )
        key = name.upper()
        if key in parsed:
            raise ValueError(f'Custom primer {name!r} is defined more than once.')
        parsed[key] = sequence
    return parsed


def _normalise_key(value: object) -> str:
    return re.sub(r'[^a-z0-9]+', '_', str(value or '').strip().lstrip('\ufeff').lower()).strip('_')


def _is_within(path: Path, root: Path) -> bool:
    try:
        path.resolve().relative_to(root.resolve())
        return True
    except ValueError:
        return False


def _read_tsv(path: str | Path) -> list[dict[str, str]]:
    with open(path, newline='', encoding='utf-8-sig') as handle:
        sample = handle.read(4096)
        handle.seek(0)
        delimiter = _table_delimiter(path, sample)
        return [dict(row) for row in csv.DictReader(handle, delimiter=delimiter)]


def _write_tsv(path: Path, fieldnames: list[str], rows: list[dict[str, str]]) -> None:
    from branchmanager.utils.io import write_tsv
    write_tsv(path, fieldnames, rows)


def _atomic_write_tsv(path: Path, fieldnames: list[str], rows: list[dict[str, object]]) -> None:
    """Write a TSV atomically so a partially written review file is never exposed."""
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(f'.{path.name}.{uuid.uuid4().hex}.tmp')
    try:
        with temporary.open('w', newline='', encoding='utf-8') as handle:
            writer = csv.DictWriter(
                handle, fieldnames=fieldnames, delimiter='\t',
                extrasaction='ignore', lineterminator='\n',
            )
            writer.writeheader()
            writer.writerows(rows)
        os.replace(temporary, path)
    finally:
        temporary.unlink(missing_ok=True)


def _atomic_write_fasta(path: Path, records: list[tuple[str, str]]) -> None:
    """Write FASTA records atomically, retaining full canonical headers."""
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(f'.{path.name}.{uuid.uuid4().hex}.tmp')
    try:
        with temporary.open('w', encoding='utf-8') as handle:
            for header, sequence in records:
                handle.write(f'>{header}\n')
                sequence = ''.join(str(sequence).split()).upper()
                for offset in range(0, len(sequence), 70):
                    handle.write(sequence[offset:offset + 70] + '\n')
        os.replace(temporary, path)
    finally:
        temporary.unlink(missing_ok=True)


def _read_fasta_records(path: str | Path) -> list[tuple[str, str]]:
    """Read FASTA records without truncating canonical IDs containing spaces."""
    return [
        (str(header).strip(), ''.join(str(sequence).split()).upper())
        for header, sequence in paper_trail.read_fasta(str(path))
        if str(header).strip() and str(sequence).strip()
    ] if Path(path).is_file() else []


def _read_id_from_path(value: object) -> str:
    """Convert a normalised-read-map file path to the Paper Trail read ID.

    Paper Trail's read ID is the filename stem (for AB1/ABI inputs), which is
    also the ID written in read_taxonomy_screen/taxonomy.tsv.
    """
    raw = str(value or '').strip()
    name = Path(raw).name
    lowered = name.lower()
    for suffix in ('.ab1.gz', '.abi.gz', '.ab1', '.abi'):
        if lowered.endswith(suffix):
            return name[:-len(suffix)]
    return Path(name).stem


def _read_normalised_read_map(path: str | Path) -> tuple[dict[str, dict[str, str]], dict[str, list[str]]]:
    """Load the onboarding read map without requiring the raw AB1 files to exist.

    The map is used only to associate isolate IDs with read IDs; raw reads are
    independently loaded through the active Studio sample map.
    """
    source = Path(path).expanduser().resolve()
    if not source.is_file():
        raise ValueError(f'Normalised read map does not exist: {source}')
    by_read: dict[str, dict[str, str]] = {}
    by_sequence: dict[str, list[str]] = {}
    for line, row in enumerate(_read_tsv(source), start=2):
        sequence_id = _row_get(row, ('sequence_id', 'seq_id', 'isolate_id', 'sample_id'))
        read_file = _row_get(row, ('file', 'read_file', 'filename', 'path', 'file_path'))
        if not sequence_id or not read_file:
            if any(str(value or '').strip() for value in row.values()):
                raise ValueError(
                    f'Normalised read-map row {line} requires sequence_id and file/read_file columns'
                )
            continue
        read_id = _read_id_from_path(read_file)
        if not read_id:
            continue
        read_path = Path(read_file).expanduser()
        if not read_path.is_absolute():
            read_path = source.parent / read_path
        mode = _row_get(row, _MAP_MODE_KEYS).lower()
        if mode not in {'assemble', 'best_read'}:
            mode = ''
        entry = {
            'sequence_id': sequence_id,
            'read_id': read_id,
            'file': str(read_path.resolve()),
            'primer': _row_get(row, ('primer', 'primer_name')),
            'direction': _row_get(row, ('direction', 'orientation', 'read_direction')),
            'processing_mode': mode,
            'attempt_id': _row_get(row, ('attempt_id',)),
            'attempt_group': _row_get(row, ('attempt_group',)),
            'source_path': _row_get(row, ('source_path',)),
            'source_sha256': _row_get(row, ('source_sha256',)),
            'partner_id': _row_get(row, ('partner_id', 'partner')),
            'dataset': _row_get(row, ('dataset', 'cohort_dataset')),
        }
        previous = by_read.get(read_id)
        if previous and previous['sequence_id'] != sequence_id:
            raise ValueError(
                f'Read ID {read_id!r} maps to both {previous["sequence_id"]!r} and '
                f'{sequence_id!r} in {source}. Select a single onboarding cohort/partner folder.'
            )
        by_read[read_id] = entry
        by_sequence.setdefault(sequence_id, [])
        if read_id not in by_sequence[sequence_id]:
            by_sequence[sequence_id].append(read_id)

    # processing_mode is optional in Assistant's normalised_read_map.tsv.
    # Still populate it on every row because the Studio inspection handler
    # persists primer/direction/mode corrections by indexing all three keys.
    # When the source map has no mode, retain the same default shown in the UI:
    # assemble multiple reads, otherwise select the best single read.
    for sequence_id, read_ids in by_sequence.items():
        explicit_modes = {
            by_read[read_id]['processing_mode']
            for read_id in read_ids
            if by_read[read_id].get('processing_mode')
        }
        default_mode = (
            next(iter(explicit_modes)) if len(explicit_modes) == 1
            else ('assemble' if len(read_ids) > 1 else 'best_read')
        )
        for read_id in read_ids:
            if not by_read[read_id].get('processing_mode'):
                by_read[read_id]['processing_mode'] = default_mode

    if not by_read:
        raise ValueError(f'Normalised read map contains no usable isolate/read records: {source}')
    return by_read, by_sequence


def _find_onboarding_taxonomy_files(selected: Path) -> tuple[list[Path], list[Path]]:
    """Find per-read taxonomy summaries and their normalised read maps.

    No read_taxonomy_concordance.tsv is required. The isolate/read relationship
    comes from normalised_read_map.tsv; taxon assignments and hit evidence come
    from taxonomy.tsv and read_taxonomy_hits.tsv.
    """
    root = selected.expanduser().resolve()
    if not root.is_dir():
        raise ValueError(f'Cohort folder selection is not a directory: {root}')

    # The preferred selection is the single 00_cohort_preparation directory
    # containing matching *_onboarding and *_paper_trail siblings. Be forgiving
    # when a user selects one partner's child folder: resolve to its parent so
    # both sides of the pair are discovered automatically.
    if root.name.endswith(('_onboarding', '_paper_trail')):
        root = root.parent
    elif root.name == 'read_taxonomy_screen':
        root = root.parent.parent

    # Use the bounded directory walker so selecting a project-level folder
    # does not recursively inspect unrelated hidden/output directories.
    taxonomy_paths = _discover_taxonomy_tables(root)
    # Also support a Paper Trail screen directory whose taxonomy.tsv is
    # directly beneath a selected directory with a different name.
    if not taxonomy_paths and (root / 'taxonomy.tsv').is_file():
        taxonomy_paths = [root / 'taxonomy.tsv']
    if not taxonomy_paths:
        raise ValueError(
            f'No read_taxonomy_screen/taxonomy.tsv found beneath {root}. '
            'Select the relevant Assistant onboarding/Paper Trail output folder.'
        )

    map_paths = _discover_normalised_maps(root)
    # In some onboarding layouts the normalised map is one directory above the
    # selected Paper Trail folder. Search a short, deterministic ancestor chain.
    if not map_paths:
        for ancestor in list(root.parents)[:6]:
            candidate = ancestor / 'normalised_read_map.tsv'
            if candidate.is_file():
                map_paths = [candidate]
                break
    if not map_paths:
        raise ValueError(
            f'No normalised_read_map.tsv found beneath {root} or in its parent folders. '
            'The read map is needed to link each taxonomic read assignment to its isolate.'
        )

    return taxonomy_paths, map_paths


def _normalise_input_directory(selected: str | Path) -> Path:
    """Resolve common selected child folders to their containing input directory."""
    root = Path(selected).expanduser().resolve()
    if not root.is_dir():
        raise ValueError(f'Input selection is not a directory: {root}')
    if root.name.endswith(('_onboarding', '_paper_trail')):
        return root.parent
    if root.name == 'read_taxonomy_screen':
        return root.parent.parent
    return root


def _iter_input_files(root: Path, suffixes: set[str], *, limit: int = 50000):
    """Walk an input tree while avoiding generated output and development folders."""
    ignored = {
        '.git', '.svn', '.hg', '__pycache__', '.pytest_cache', '.mypy_cache',
        '.venv', 'venv', 'node_modules', 'sanger_studio_runs', 'inspections',
    }
    found = 0
    visited_directories = 0
    root = Path(root).expanduser().resolve()
    for current, directories, filenames in os.walk(root):
        visited_directories += 1
        if visited_directories > 10000:
            return
        relative_depth = len(Path(current).resolve().relative_to(root).parts)
        directories[:] = sorted(
            name for name in directories
            if name not in ignored and not name.startswith('.')
        )
        if relative_depth >= 10:
            directories[:] = []
        for filename in sorted(filenames):
            path = Path(current) / filename
            lower = filename.lower()
            if any(lower.endswith(suffix) for suffix in suffixes):
                yield path.resolve()
                found += 1
                if found >= limit:
                    return


def _discover_normalised_maps(root: Path) -> list[Path]:
    return sorted({
        path for path in _iter_input_files(root, {'.tsv'})
        if path.name.lower() == 'normalised_read_map.tsv'
    })


def _discover_taxonomy_tables(root: Path) -> list[Path]:
    return sorted({
        path for path in _iter_input_files(root, {'.tsv'})
        if path.name.lower() == 'taxonomy.tsv' and path.parent.name == 'read_taxonomy_screen'
    })


def _discover_standalone_maps(root: Path) -> list[Path]:
    """Find TSV/CSV/TXT files that actually have sample-map columns.

    Merely having a .tsv extension is not enough: report tables, taxonomy files,
    and QC manifests are ignored unless they expose both an isolate ID and a
    physical read-file column.
    """
    candidates = []
    for path in _iter_input_files(root, {'.tsv', '.csv', '.txt'}):
        if path.name.lower() == 'normalised_read_map.tsv':
            continue
        try:
            with open(path, newline='', encoding='utf-8-sig') as handle:
                sample = handle.read(8192)
                handle.seek(0)
                delimiter = _table_delimiter(path, sample)
                reader = csv.DictReader(handle, delimiter=delimiter)
                keys = {_normalise_key(field) for field in (reader.fieldnames or [])}
                if not (keys & set(_MAP_ID_KEYS)) or not (keys & set(_MAP_FILE_KEYS)):
                    continue
                # Only inspect a few initial records while discovering files;
                # the complete map is parsed once a candidate is selected.
                looks_like_map = False
                for index, row in enumerate(reader):
                    if index >= 20:
                        break
                    if (
                        _row_get(row, _MAP_ID_KEYS)
                        and Path(_row_get(row, _MAP_FILE_KEYS)).name.lower().endswith(('.ab1', '.abi'))
                    ):
                        looks_like_map = True
                        break
        except (OSError, ValueError, csv.Error, UnicodeError):
            continue
        if looks_like_map:
            candidates.append(path)
    return sorted(set(candidates))


def _combine_normalised_read_maps(paths: list[Path]) -> tuple[list[dict[str, str]], list[str]]:
    """Combine partner normalised maps without silently accepting ID conflicts."""
    by_read: dict[str, dict[str, str]] = {}
    source_paths = []
    for path in sorted(paths):
        current, _by_sequence = _read_normalised_read_map(path)
        source_paths.append(str(path))
        for read_id, row in current.items():
            previous = by_read.get(read_id)
            if previous and previous != row:
                raise ValueError(
                    f'Normalised read ID {read_id!r} occurs in multiple input maps with conflicting metadata. '
                    f'Check {path} and {previous.get("file", "the earlier map")}. '
                    'Select the specific partner folder or correct the duplicate read ID.'
                )
            by_read[read_id] = row
    if not by_read:
        raise ValueError('No usable records were found in the normalised read maps.')
    return list(by_read.values()), source_paths


def _discover_cohort_manifest_for_review(review_path: Path) -> tuple[Path | None, Path]:
    """Find a cohort-level partner manifest adjacent to a marker-review TSV.

    Review templates are normally stored in cohort/00_cohort_preparation;
    manifests are searched only within that cohort tree and its immediate parent.
    """
    review_dir = review_path.parent.resolve()
    cohort_root = review_dir.parent if review_dir.name == '00_cohort_preparation' else review_dir
    search_roots = [cohort_root, cohort_root.parent]
    candidate_names = {
        'partner_marker_cohort_manifest.csv', 'partner_marker_cohort_manifest.tsv',
        'partner_marker_cohort_manifest.txt', 'cohort_manifest.csv', 'cohort_manifest.tsv',
        'partner_marker_cohort_manifest_november.csv',
    }
    for root_index, root in enumerate(search_roots):
        if not root.is_dir():
            continue
        if root_index == 1:
            # Avoid accidentally finding a manifest from another release/cohort.
            candidates = [(root, sorted(root.iterdir()))]
        else:
            candidates = []
            for current, dirs, files in os.walk(root):
                dirs[:] = sorted(d for d in dirs if d not in {'.git', '__pycache__', 'sanger_studio_runs'} and not d.startswith('.'))
                candidates.append((Path(current), [Path(current) / name for name in files]))
        for current, items in candidates:
            for item in sorted(items, key=lambda x: x.name.lower()):
                if item.is_file() and item.name.lower() in candidate_names:
                    return item, cohort_root
    return None, cohort_root


def _read_cohort_manifest_for_review(path: Path, review_rows: list[dict]) -> list[dict]:
    """Read cohort manifest entries matching partner/dataset represented in review TSV."""
    with open(path, newline='', encoding='utf-8-sig') as handle:
        sample = handle.read(4096)
        handle.seek(0)
        delimiter = '\t' if path.suffix.lower() in {'.tsv', '.txt'} else ','
        raw_rows = csv.DictReader(handle, delimiter=delimiter)
        manifest_rows = list(raw_rows)
    wanted = {(str(r.get('partner_id') or '').strip().casefold(), str(r.get('dataset') or '').strip().casefold()) for r in review_rows}
    selected = []
    for raw in manifest_rows:
        row = {str(k or '').strip().lower().replace('-', '_').replace(' ', '_'): str(v or '').strip() for k, v in raw.items() if k}
        partner = row.get('partner_id') or row.get('partner') or row.get('partner_acronym')
        dataset = row.get('dataset') or row.get('batch_id')
        if (partner.casefold(), dataset.casefold()) not in wanted:
            continue
        sample_map = row.get('sample_map') or row.get('ab1_map') or row.get('mailroom_map')
        read_dir = row.get('read_dir') or ''
        if sample_map:
            mp = Path(sample_map).expanduser()
            if not mp.is_absolute():
                mp = path.parent / mp
            if mp.is_file():
                rd = Path(read_dir).expanduser() if read_dir else None
                if rd and not rd.is_absolute():
                    rd = path.parent / rd
                selected.append({'sample_map': mp.resolve(), 'read_dir': rd.resolve() if rd else None})
    return selected


def _combine_standalone_sample_maps(paths: list[Path], read_dirs: dict[Path, Path] | None = None) -> tuple[list[dict[str, str]], list[str]]:
    """Combine recognised standalone maps, deduplicating identical physical reads."""
    by_file: dict[str, dict[str, str]] = {}
    source_paths = []
    for path in sorted(paths):
        rows = _read_map(path, (read_dirs or {}).get(path))
        source_paths.append(str(path))
        for row in rows:
            key = str(Path(row['file']).resolve())
            previous = by_file.get(key)
            if previous and previous != row:
                raise ValueError(
                    f'Read file {key} is described differently in multiple sample maps. '
                    'Select one map or reconcile the duplicate rows before loading the folder.'
                )
            by_file[key] = row
    combined = list(by_file.values())
    if not combined:
        raise ValueError('The discovered standalone sample maps contain no usable read records.')
    return combined, source_paths


def _load_onboarding_taxonomy(selected: str | Path) -> dict[str, object]:
    """Load onboarding taxonomy outputs once into read- and isolate-indexed maps."""
    root = Path(selected).expanduser().resolve()
    taxonomy_paths, map_paths = _find_onboarding_taxonomy_files(root)

    read_map_by_id: dict[str, dict[str, str]] = {}
    read_ids_by_sequence: dict[str, list[str]] = {}
    used_map_paths: set[Path] = set()
    taxonomy_by_read: dict[str, dict[str, str]] = {}
    hits_by_read: dict[str, list[dict[str, str]]] = {}
    taxonomy_fields: list[str] = []
    hit_fields: list[str] = []
    policy_rows: list[dict[str, str]] = []
    policy_fields: list[str] = []
    loaded_files: list[str] = []
    trimmed_fasta_paths: list[str] = []
    trimmed_sequences_by_read: dict[str, str] = {}

    def map_for_screen(taxonomy_path: Path) -> Path | None:
        screen_dir = taxonomy_path.parent
        paper_trail_dir = screen_dir.parent if screen_dir.name == 'read_taxonomy_screen' else screen_dir

        # Assistant cohort PREPARE writes partner-specific sibling folders:
        #   01_<dataset>_onboarding/normalised_read_map.tsv
        #   01_<dataset>_paper_trail/read_taxonomy_screen/taxonomy.tsv
        # Pair these by the shared dataset prefix before considering a global
        # fallback. This is essential when several partners are selected.
        paper_name = paper_trail_dir.name
        if paper_name.endswith('_paper_trail'):
            onboarding_name = paper_name[:-len('_paper_trail')] + '_onboarding'
            sibling_map = paper_trail_dir.parent / onboarding_name / 'normalised_read_map.tsv'
            if sibling_map.is_file():
                return sibling_map.resolve()
        elif paper_name == '02_paper_trail_merge_meeting':
            sibling_map = paper_trail_dir.parent / '01_onboarding' / 'normalised_read_map.tsv'
            if sibling_map.is_file():
                return sibling_map.resolve()

        # Also support other layouts with exactly one onboarding sibling.
        sibling_maps = sorted(
            candidate / 'normalised_read_map.tsv'
            for candidate in paper_trail_dir.parent.iterdir()
            if candidate.is_dir() and candidate.name.endswith('_onboarding')
            and (candidate / 'normalised_read_map.tsv').is_file()
        ) if paper_trail_dir.parent.is_dir() else []
        if len(sibling_maps) == 1:
            return sibling_maps[0].resolve()

        for ancestor in (paper_trail_dir, *paper_trail_dir.parents):
            candidate = ancestor / 'normalised_read_map.tsv'
            if candidate.is_file():
                return candidate.resolve()
        return map_paths[0].resolve() if len(map_paths) == 1 else None

    # Associate each screen result directory with its nearest normalised map.
    screen_map_pairs = []
    for taxonomy_path in taxonomy_paths:
        mapped_path = map_for_screen(taxonomy_path)
        if mapped_path is None:
            raise ValueError(
                f'Could not associate {taxonomy_path} with a normalised_read_map.tsv. '
                'Select one partner/Paper Trail output folder at a time.'
            )
        screen_map_pairs.append((taxonomy_path.resolve(), mapped_path))

    for _taxonomy_path, map_path in screen_map_pairs:
        if map_path in used_map_paths:
            continue
        by_read, by_sequence = _read_normalised_read_map(map_path)
        for read_id, entry in by_read.items():
            previous = read_map_by_id.get(read_id)
            if previous and previous['sequence_id'] != entry['sequence_id']:
                raise ValueError(
                    f'Read ID {read_id!r} maps to multiple isolates across the selected onboarding outputs.'
                )
            read_map_by_id[read_id] = entry
        for sequence_id, ids in by_sequence.items():
            read_ids_by_sequence.setdefault(sequence_id, [])
            read_ids_by_sequence[sequence_id].extend(
                read_id for read_id in ids if read_id not in read_ids_by_sequence[sequence_id]
            )
        used_map_paths.add(map_path)
        loaded_files.append(str(map_path))

    for taxonomy_path, _map_path in screen_map_pairs:
        screen_dir = taxonomy_path.parent
        paper_trail_dir = screen_dir.parent if screen_dir.name == 'read_taxonomy_screen' else screen_dir
        fields, rows = _read_table_with_fields(taxonomy_path)
        if not taxonomy_fields:
            taxonomy_fields = fields
        elif taxonomy_fields != fields:
            raise ValueError('The selected onboarding taxonomy.tsv files have different column layouts.')
        for row in rows:
            read_id = _row_get(row, ('id', 'readid', 'read_id'))
            if not read_id:
                continue
            previous = taxonomy_by_read.get(read_id)
            if previous and previous != row:
                raise ValueError(
                    f'Multiple onboarding taxonomy assignments disagree for read {read_id!r}. '
                    'Select the intended onboarding run rather than combining different runs.'
                )
            taxonomy_by_read[read_id] = row
        loaded_files.append(str(taxonomy_path))

        hits_path = screen_dir / 'read_taxonomy_hits.tsv'
        if hits_path.is_file():
            fields, rows = _read_table_with_fields(hits_path)
            if not hit_fields:
                hit_fields = fields
            elif hit_fields != fields:
                raise ValueError('The selected onboarding read_taxonomy_hits.tsv files have different column layouts.')
            for row in rows:
                read_id = _row_get(row, ('readid', 'read_id'))
                if read_id:
                    hits_by_read.setdefault(read_id, []).append(row)
            loaded_files.append(str(hits_path))

        policy_path = screen_dir / 'taxonomy_screen_policy.tsv'
        if policy_path.is_file():
            fields, rows = _read_table_with_fields(policy_path)
            if not policy_fields:
                policy_fields = fields
            policy_rows.extend(rows)
            loaded_files.append(str(policy_path))

        trimmed_path = paper_trail_dir / 'trimmed_oriented_reads.fasta'
        if trimmed_path.is_file():
            trimmed_fasta_paths.append(str(trimmed_path.resolve()))
            try:
                for header, sequence in paper_trail.read_fasta(str(trimmed_path)):
                    read_id = str(header).split()[0]
                    sequence = ''.join(str(sequence).split()).upper()
                    previous = trimmed_sequences_by_read.get(read_id)
                    if previous and previous != sequence:
                        raise ValueError(
                            f'Conflicting onboarding trimmed sequences were found for read {read_id!r}. '
                            'Select the intended onboarding run.'
                        )
                    trimmed_sequences_by_read[read_id] = sequence
            except Exception as exc:
                raise ValueError(f'Could not read onboarding trimmed-read FASTA {trimmed_path}: {exc}') from exc
            loaded_files.append(str(trimmed_path.resolve()))

    mapped_taxonomy_reads = set(read_map_by_id) & set(taxonomy_by_read)
    if not mapped_taxonomy_reads:
        raise ValueError(
            'The normalised read map and taxonomy.tsv did not share any read IDs. '
            'Expected normalised_read_map.tsv file stems to match taxonomy.tsv ID values.'
        )

    # De-duplicate candidate hits while preserving their original table schema.
    for read_id, rows in list(hits_by_read.items()):
        seen = set()
        unique = []
        for row in rows:
            key = tuple(row.get(field, '') for field in hit_fields)
            if key not in seen:
                seen.add(key)
                unique.append(row)
        hits_by_read[read_id] = unique

    return {
        'root': str(root),
        'taxonomy_paths': [str(path) for path, _ in screen_map_pairs],
        'map_paths': sorted(str(path) for path in used_map_paths),
        'partner_names': sorted(
            Path(path).parent.name[:-len('_onboarding')]
            if Path(path).parent.name.endswith('_onboarding') else Path(path).parent.name
            for path in used_map_paths
        ),
        'onboarding_directory_count': len(used_map_paths),
        'paper_trail_directory_count': len(screen_map_pairs),
        'trimmed_fasta_paths': trimmed_fasta_paths,
        'trimmed_sequences_by_read': trimmed_sequences_by_read,
        'map_rows': list(read_map_by_id.values()),
        'loaded_files': loaded_files,
        'read_map_by_id': read_map_by_id,
        'read_ids_by_sequence': read_ids_by_sequence,
        'taxonomy_by_read': taxonomy_by_read,
        'hits_by_read': hits_by_read,
        'taxonomy_fields': taxonomy_fields,
        'hit_fields': hit_fields,
        'policy_rows': policy_rows,
        'policy_fields': policy_fields,
        'read_count': len(read_map_by_id),
        'taxonomy_read_count': len(mapped_taxonomy_reads),
        'hit_count': sum(len(rows) for rows in hits_by_read.values()),
        'isolate_count': len(read_ids_by_sequence),
    }


def _row_get(row: dict[str, str], names: tuple[str, ...]) -> str:
    values = {_normalise_key(key): str(value or '').strip() for key, value in row.items()}
    return next((values[name] for name in names if values.get(name)), '')


def _read_map(path: str | Path, read_dir: str | Path | None = None) -> list[dict[str, str]]:
    """Read a sample map; resolve relative AB1 paths against map then read_dir."""
    map_path = Path(path).expanduser().resolve()
    if not map_path.is_file():
        raise ValueError(f'Sample map does not exist: {map_path}')
    if map_path.suffix.lower() not in _MAP_EXTENSIONS:
        raise ValueError(f'Sample map must be TSV, CSV or TXT: {map_path}')
    rows = []
    for line, source in enumerate(_read_tsv(map_path), start=2):
        sequence_id = _row_get(source, _MAP_ID_KEYS)
        read_file = _row_get(source, _MAP_FILE_KEYS)
        if not sequence_id or not read_file:
            if any(str(value or '').strip() for value in source.values()):
                raise ValueError(f'Sample map row {line} requires sequence_id and read_file/file/path columns')
            continue
        if any(separator in read_file for separator in (';', '|')):
            raise ValueError(
                f'Sample map row {line} contains multiple reads in one field. Use one row per physical read '
                'so each primer and direction can be inspected separately.'
            )
        read_path = Path(read_file).expanduser()
        if not read_path.is_absolute():
            map_relative = (map_path.parent / read_path).resolve()
            read_relative = (Path(read_dir).expanduser().resolve() / read_path).resolve() if read_dir else map_relative
            read_path = map_relative if map_relative.is_file() else read_relative
        read_path = read_path.resolve()
        if not read_path.is_file():
            raise ValueError(f'Read file on row {line} does not exist: {read_path}')
        if read_path.suffix.lower() not in _READ_EXTENSIONS:
            raise ValueError(f'Row {line} does not refer to an AB1/ABI file: {read_path}')
        primer = _row_get(source, _MAP_PRIMER_KEYS)
        direction = _row_get(source, _MAP_DIRECTION_KEYS).lower()
        if direction not in {'forward', 'reverse'}:
            direction = ''
        mode = _row_get(source, _MAP_MODE_KEYS).lower()
        if mode not in {'assemble', 'best_read'}:
            mode = ''
        rows.append({
            'sequence_id': sequence_id,
            'file': str(read_path),
            'primer': primer,
            'direction': direction,
            'processing_mode': mode,
            'dataset': _row_get(source, ('dataset',)),
            'partner_id': _row_get(source, ('partner_id', 'partner')),
        })
    if not rows:
        raise ValueError(f'Sample map contains no usable read rows: {map_path}')
    return rows


def _batch_sample_review_statuses(rows: list[dict[str, str]]) -> list[dict[str, str | bool]]:
    """Return compact per-isolate QC outcomes for the Studio review list."""
    statuses = []
    for row in rows:
        sequence_id = str(row.get('SequenceID') or row.get('sequence_id') or '').strip()
        if not sequence_id:
            continue
        qc_class = str(row.get('QCClass') or row.get('qc_class') or 'UNKNOWN').strip().upper()
        statuses.append({
            'sequence_id': sequence_id,
            'qc_class': qc_class,
            'status': str(row.get('Status') or row.get('status') or '').strip(),
            'assembly_status': str(row.get('AssemblyStatus') or row.get('assembly_status') or '').strip(),
            'recommendation': str(row.get('Recommendation') or row.get('recommendation') or '').strip(),
            'output_length': str(row.get('OutputLength') or row.get('output_length') or '').strip(),
            'reasons': str(row.get('Reasons') or row.get('reasons') or '').strip(),
            'needs_review': qc_class != 'PASS_HIGH_CONFIDENCE',
        })
    return sorted(statuses, key=lambda item: item['sequence_id'].casefold())


def _samples_from_rows(rows: list[dict[str, str]]) -> list[dict]:
    grouped: dict[str, list[dict[str, str]]] = {}
    for row in rows:
        grouped.setdefault(row['sequence_id'], []).append(row)
    samples = []
    for sequence_id, reads in sorted(grouped.items()):
        modes = {row['processing_mode'] for row in reads if row.get('processing_mode')}
        mode = next(iter(modes)) if len(modes) == 1 else ('assemble' if len(reads) > 1 else 'best_read')
        samples.append({
            'sequence_id': sequence_id,
            'read_count': len(reads),
            'processing_mode': mode,
            'missing_files': sum(not Path(row['file']).is_file() for row in reads),
            'reads': reads,
        })
    return samples


def _write_map(path: Path, rows: list[dict[str, str]]) -> None:
    fields = ['sequence_id', 'file', 'primer', 'direction', 'processing_mode', 'dataset', 'partner_id', 'filename_match_method', 'workbook_filename']
    with open(path, 'w', newline='', encoding='utf-8') as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter='\t', extrasaction='ignore')
        writer.writeheader()
        writer.writerows(rows)


def _load_review_decisions(path: Path) -> dict[str, dict[str, str]]:
    if not path.is_file():
        return {}
    decisions = {}
    for row in _read_tsv(path):
        sequence_id = _row_get(row, ('sequence_id', 'isolate_id', 'id'))
        if sequence_id:
            decisions[sequence_id] = {
                'sequence_id': sequence_id,
                'decision': _row_get(row, ('decision', 'review_status')),
                'reviewer': _row_get(row, ('reviewer',)),
                'notes': _row_get(row, ('notes', 'detail')),
            }
    return decisions


def _read_report_row(path: str | Path, sequence_id: str) -> dict[str, str]:
    """Return one isolate's assembly report row or fail loudly on malformed input."""
    rows = _read_tsv(path)
    if not rows:
        raise ValueError(f'Paper Trail assembly report contains no isolate rows: {path}')
    first = rows[0]
    if not any(_normalise_key(key) in {'sequenceid', 'id'} for key in first):
        raise ValueError(
            f'Could not parse the Paper Trail assembly report header in {path}. '
            'The file may have been read with the wrong delimiter; TSV files must remain tab-delimited.'
        )
    match = next((row for row in rows if _row_get(row, ('sequenceid', 'id')) == sequence_id), None)
    if match is None:
        available = [_row_get(row, ('sequenceid', 'id')) for row in rows[:8]]
        raise ValueError(
            f'Paper Trail assembly report {path} has no row for isolate {sequence_id!r}. '
            f'First available isolate IDs: {", ".join(value for value in available if value) or "none"}.'
        )

    # Compatibility for inspections written by the immediately preceding
    # Paper Trail build: its assembly_report.tsv header included SelectionWarning
    # but the row writer omitted that value, shifting every subsequent field by
    # one column. Detect only that exact signature and repair the row in memory.
    keys = list(match)
    selection_warning_index = keys.index('SelectionWarning') if 'SelectionWarning' in keys else -1
    fallback_status = str(match.get('FallbackReadOptions') or '').strip()
    if (
        selection_warning_index >= 0
        and fallback_status in {
            'assembled', 'partial_no_overlap', 'single_read', 'best_read',
            'failed_no_reads', 'filtered_output_length_lt_800', 'filtered_output_qc',
        }
        and str(match.get('AssemblyStatus') or '').strip().lower() in {'yes', 'no'}
    ):
        values = [match.get(key) for key in keys]
        repaired = values[:selection_warning_index] + [''] + values[selection_warning_index:-1]
        match = dict(zip(keys, repaired))
    return match


def _resolve_config_path(value: object, *, config_dir: Path, project_dir: Path, fallback_dir: Path) -> Path | None:
    raw = str(value or '').strip()
    if not raw:
        return None
    candidate = Path(raw).expanduser()
    if candidate.is_absolute():
        return candidate.resolve() if candidate.is_file() else None
    for base in (project_dir, config_dir, fallback_dir):
        resolved = (base / candidate).resolve()
        if resolved.is_file():
            return resolved
    return None


def _taxonomy_database_safe_name(value: object) -> str:
    """Return the filesystem-safe database label used by the core classifier."""
    return re.sub(r'[^A-Za-z0-9]+', '_', str(value or '')).strip('_') or 'taxonomy_db'


def _taxonomy_database_requires_mapping_table(entry: dict[str, object]) -> bool:
    """Return whether a database is known to require an external taxonomy map.

    GG2 2024.09 FASTA headers identify reference sequences; they do not contain
    the lineage strings required by the classifier. Its companion taxonomy.id
    table is therefore mandatory. Identify it by both the database label and
    the distinctive reference filename/path so renaming the UI entry cannot
    accidentally enable FASTA-header fallback.
    """
    name = _taxonomy_database_safe_name(entry.get('name')).casefold()
    reference = str(entry.get('reference_fasta') or entry.get('ref') or '')
    reference_identity = reference.replace('\\', '/').casefold()
    filename = Path(reference_identity).name
    is_gg2_label = name == 'gg2' or name.startswith('gg2_')
    reference_parts = Path(reference_identity).parts
    is_gg2_reference = (
        'backbone.full-length' in filename
        and '2024.09' in filename
    ) or any(re.fullmatch(r'gg2(?:_[a-z0-9]+)*', part) for part in reference_parts)
    return is_gg2_label or is_gg2_reference


def _taxonomy_database_taxonomy_source(entry: dict[str, object]) -> str:
    """Describe the effective taxonomy source for one database."""
    if str(entry.get('taxonomy_table') or entry.get('taxa') or '').strip():
        return 'EXTERNAL_MAPPING_TABLE'
    if _taxonomy_database_requires_mapping_table(entry):
        return 'MISSING_REQUIRED_MAPPING_TABLE'
    return 'FASTA_HEADERS'


def _taxonomy_database_configuration_errors(
    entries: list[dict[str, object]],
    *,
    enabled_only: bool = True,
) -> list[str]:
    """Return actionable errors for database-specific taxonomy requirements."""
    errors: list[str] = []
    for entry in entries:
        if enabled_only and not bool(entry.get('enabled', True)):
            continue
        if not _taxonomy_database_requires_mapping_table(entry):
            continue
        name = str(entry.get('name') or 'GG2')
        table = str(entry.get('taxonomy_table') or '').strip()
        if not table:
            errors.append(
                f'{name} requires its external taxonomy mapping table. '
                'GG2 reference FASTA headers contain reference IDs, not taxonomy; '
                'FASTA-header fallback is disabled. Add the matching '
                '2024.09.taxonomy.id.tsv.gz file and save the database entry.'
            )
        elif not Path(table).expanduser().is_file():
            errors.append(
                f'{name} taxonomy mapping table does not exist: {table}. '
                'Re-upload the GG2 2024.09 taxonomy.id table and save the database entry.'
            )
    return errors


def _validate_taxonomy_database_configuration(
    entries: list[dict[str, object]],
    *,
    enabled_only: bool = True,
) -> None:
    """Raise before processing if an enabled database lacks its required map."""
    errors = _taxonomy_database_configuration_errors(entries, enabled_only=enabled_only)
    if errors:
        raise ValueError('Taxonomy database configuration is incomplete:\\n- ' + '\\n- '.join(errors))


def _discover_taxonomy_screen_settings(root: Path) -> dict[str, object]:
    """Discover the Assistant primary and alternative taxonomy databases.

    The configured primary database (normally GTDB r232) is enabled by default.
    Alternative databases are made available in Studio but start disabled so a
    normal Process All run does not unexpectedly multiply its runtime. Users
    can explicitly enable any combination in the taxonomy database selector.
    """
    candidates = [
        root / 'Rumen_Gateway_Assistant.json',
        root / 'configs' / 'Rumen_Gateway_Assistant.json',
        root / 'BranchManager.json',
        root / 'branchmanager.json',
    ]
    try:
        candidates.extend(sorted(root.glob('*Assistant*.json')))
    except OSError:
        pass
    seen = set()
    for config_path in candidates:
        config_path = config_path.resolve()
        if config_path in seen or not config_path.is_file():
            continue
        seen.add(config_path)
        try:
            config = json.loads(config_path.read_text(encoding='utf-8'))
        except (OSError, json.JSONDecodeError):
            continue
        defaults = config.get('defaults') if isinstance(config, dict) else {}
        assistant = defaults.get('assistant', {}) if isinstance(defaults, dict) else {}
        data = config.get('data', {}) if isinstance(config, dict) else {}
        if not isinstance(assistant, dict):
            assistant = {}
        if not isinstance(data, dict):
            data = {}
        project_raw = str(config.get('project_directory') or '').strip() if isinstance(config, dict) else ''
        project_dir = Path(project_raw).expanduser() if project_raw else config_path.parent
        if not project_dir.is_absolute():
            project_dir = (config_path.parent / project_dir).resolve()
        else:
            project_dir = project_dir.resolve()

        entries: list[dict[str, object]] = []
        primary = _resolve_config_path(
            assistant.get('ref') or data.get('primary_taxonomy_fasta'),
            config_dir=config_path.parent, project_dir=project_dir, fallback_dir=root,
        )
        primary_taxa = _resolve_config_path(
            assistant.get('taxa') or data.get('primary_taxonomy_table'),
            config_dir=config_path.parent, project_dir=project_dir, fallback_dir=root,
        )
        primary_name = str(assistant.get('ref_name') or '').strip()
        if primary and not primary_name:
            primary_name = Path(primary).stem
            primary_name = re.sub(r'_(reps?|ssu_?reps?|16[sS]|rna|nr\d*|seqs?)$', '', primary_name, flags=re.IGNORECASE)
            primary_name = _taxonomy_database_safe_name(primary_name)[:24] or 'GTDB_r232'
        if primary:
            entries.append({
                'name': primary_name or 'GTDB_r232',
                'reference_fasta': str(primary),
                'taxonomy_table': str(primary_taxa) if primary_taxa else '',
                'enabled': True,
                'primary': True,
                'source': 'assistant_primary',
            })

        alternatives = assistant.get('alt_databases')
        if isinstance(alternatives, list):
            alt_rows = alternatives
        else:
            refs = assistant.get('alt_ref') or []
            taxa_values = assistant.get('alt_taxa') or []
            names = assistant.get('alt_ref_name') or []
            if isinstance(refs, str): refs = [refs]
            if isinstance(taxa_values, str): taxa_values = [taxa_values]
            if isinstance(names, str): names = [names]
            alt_rows = [
                {'name': names[i] if i < len(names) else '',
                 'ref': ref,
                 'taxa': taxa_values[i] if i < len(taxa_values) else None}
                for i, ref in enumerate(refs)
            ]
        for index, row in enumerate(alt_rows):
            if not isinstance(row, dict):
                continue
            reference = _resolve_config_path(
                row.get('ref'), config_dir=config_path.parent,
                project_dir=project_dir, fallback_dir=root,
            )
            if not reference:
                continue
            taxa = _resolve_config_path(
                row.get('taxa'), config_dir=config_path.parent,
                project_dir=project_dir, fallback_dir=root,
            )
            name = str(row.get('name') or '').strip()
            if not name:
                name = Path(reference).stem
                name = re.sub(r'_(reps?|ssu_?reps?|16[sS]|rna|nr\d*|seqs?)$', '', name, flags=re.IGNORECASE)
                name = _taxonomy_database_safe_name(name)[:24] or f'taxonomy_db_{index + 1}'
            entries.append({
                'name': name,
                'reference_fasta': str(reference),
                'taxonomy_table': str(taxa) if taxa else '',
                'enabled': False,
                'primary': False,
                'source': 'assistant_alternative',
            })

        if entries:
            primary_entry = next((item for item in entries if item.get('enabled')), entries[0])
            return {
                'screen_ref': str(primary_entry.get('reference_fasta') or ''),
                'screen_taxa': str(primary_entry.get('taxonomy_table') or ''),
                'taxonomy_databases': entries,
                'config_path': str(config_path),
            }
    return {'screen_ref': '', 'screen_taxa': '', 'taxonomy_databases': [], 'config_path': ''}


def _normalise_taxonomy_database_entries(entries: object) -> list[dict[str, object]]:
    """Validate named database inputs and retain one explicit primary choice."""
    if not isinstance(entries, list):
        raise ValueError('Taxonomy databases must be submitted as a list.')
    normalised: list[dict[str, object]] = []
    seen_names: set[str] = set()
    for index, entry in enumerate(entries):
        if not isinstance(entry, dict):
            raise ValueError(f'Taxonomy database {index + 1} must be an object.')
        name = str(entry.get('name') or '').strip()
        reference_raw = str(entry.get('reference_fasta') or entry.get('ref') or '').strip()
        taxa_raw = str(entry.get('taxonomy_table') or entry.get('taxa') or '').strip()
        if not name:
            raise ValueError(f'Taxonomy database {index + 1} needs a display name.')
        safe_name = _taxonomy_database_safe_name(name).casefold()
        if safe_name in seen_names:
            raise ValueError(f'Database names must be unique after filename normalisation: {name!r}.')
        seen_names.add(safe_name)
        if not reference_raw:
            raise ValueError(f'{name}: select a reference FASTA.')
        reference = Path(reference_raw).expanduser().resolve()
        if not reference.is_file():
            raise ValueError(f'{name}: reference FASTA does not exist: {reference}')
        taxa = Path(taxa_raw).expanduser().resolve() if taxa_raw else None
        if taxa_raw and (taxa is None or not taxa.is_file()):
            raise ValueError(f'{name}: taxonomy mapping table does not exist: {taxa_raw}')
        enabled = bool(entry.get('enabled', True))
        normalised_entry = {
            'name': name,
            'reference_fasta': str(reference),
            'taxonomy_table': str(taxa) if taxa else '',
            'enabled': enabled,
            'primary': bool(entry.get('primary', False)) and enabled,
            'source': str(entry.get('source') or 'user'),
        }
        normalised_entry['taxonomy_mapping_required'] = _taxonomy_database_requires_mapping_table(normalised_entry)
        normalised_entry['taxonomy_source'] = _taxonomy_database_taxonomy_source(normalised_entry)
        normalised.append(normalised_entry)

    enabled_rows = [row for row in normalised if row['enabled']]
    primary_rows = [row for row in enabled_rows if row['primary']]
    if len(primary_rows) > 1:
        raise ValueError('Only one selected taxonomy database can be primary.')
    if enabled_rows and not primary_rows:
        enabled_rows[0]['primary'] = True
    if primary_rows:
        primary = primary_rows[0]
        normalised = [primary] + [row for row in normalised if row is not primary]
    return normalised


def _core_classify_fasta(
    input_fasta: str | Path,
    outdir: str | Path,
    databases: list[dict[str, object]],
    *,
    threads: int = 4,
) -> dict[str, object]:
    """Run Sanger sequences through BranchManager's authoritative classifier.

    This adapter deliberately contains no VSEARCH command, search thresholds,
    near-best resolver or taxonomic fallback. All those decisions belong to
    ``pipeline.classify`` and are shared with the core isolate workflow.
    """
    from branchmanager.pipeline import classify

    selected = _normalise_taxonomy_database_entries(databases)
    selected = [item for item in selected if item.get('enabled')]
    if not selected:
        raise ValueError('Select at least one taxonomy database before classification.')
    _validate_taxonomy_database_configuration(selected)
    if not shutil.which('vsearch'):
        raise RuntimeError('VSEARCH is required by the core BranchManager classifier but was not found on PATH.')
    output_dir = Path(outdir).expanduser().resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    primary = selected[0]
    input_fasta_path = Path(input_fasta).expanduser().resolve()
    if not input_fasta_path.is_file():
        raise FileNotFoundError(f'Taxonomy query FASTA does not exist: {input_fasta_path}')
    effective_threads = max(1, int(threads or 1))
    alt_refs = [
        (str(item['reference_fasta']), str(item['taxonomy_table']) or None, str(item['name']))
        for item in selected[1:]
    ]

    # Keep a self-contained record of the exact inputs used by this classifier
    # invocation. The parent Sanger batch manifest also records this directory.
    from branchmanager.run_manifest import RunManifest
    classification_manifest = RunManifest(output_dir, 'sanger_taxonomy_classification')
    classification_manifest.add_input(input_fasta_path, role='taxonomy_query_fasta')
    configuration_record = None
    configuration_path = ''
    for parent in (output_dir, *output_dir.parents):
        config_file = parent / 'taxonomy_databases.json'
        if config_file.is_file():
            configuration_path = str(config_file.resolve())
            configuration_record = classification_manifest.add_input(
                config_file, role='taxonomy_database_configuration', required=False,
            )
            break
    database_provenance = []
    for item in selected:
        safe_name = _taxonomy_database_safe_name(item['name'])
        reference_record = classification_manifest.add_input(
            item['reference_fasta'], role=f'taxonomy_reference:{safe_name}',
        )
        taxonomy_path = str(item.get('taxonomy_table') or '').strip()
        taxonomy_record = (
            classification_manifest.add_input(
                taxonomy_path, role=f'taxonomy_mapping:{safe_name}',
            ) if taxonomy_path else None
        )
        database_provenance.append({
            'name': str(item['name']),
            'enabled': bool(item.get('enabled', True)),
            'primary': bool(item.get('primary', False)),
            'source': str(item.get('source') or ''),
            'taxonomy_source': _taxonomy_database_taxonomy_source(item),
            'taxonomy_mapping_required': _taxonomy_database_requires_mapping_table(item),
            'reference_fasta': reference_record,
            'taxonomy_table': taxonomy_record,
        })
    classification_manifest.data['taxonomy_classification'] = {
        'classifier': 'branchmanager.pipeline.classify.run_all_classifications',
        'classifier_source_of_truth': 'core BranchManager classifier',
        'configuration_file': configuration_record or {
            'path': str(Path(configuration_path).expanduser().resolve()) if configuration_path else '',
            'source': 'in_memory_or_project_defaults',
            'exists': False,
        },
        'primary_database': str(primary['name']),
        'threads': effective_threads,
        'databases': database_provenance,
    }
    classification_manifest.write()
    classification_manifest.add_stage(
        'classification', 'RUNNING',
        detail=f'Core multi-database classification across {len(selected)} database(s); primary={primary["name"]}',
    )

    try:
        primary_tsv, all_results = classify.run_all_classifications(
            input_fasta=str(input_fasta_path),
            outdir=str(output_dir),
            primary_ref=str(primary['reference_fasta']),
            primary_taxa=str(primary['taxonomy_table']) or None,
            primary_name=str(primary['name']),
            alt_refs=alt_refs,
            threads=effective_threads,
            main_db=str(primary['name']),
        )
    except Exception as exc:
        classification_manifest.add_stage('classification', 'FAILED', detail=str(exc))
        classification_manifest.finish('FAILED', error=exc)
        raise
    query_ids = [str(header).strip() for header, _sequence in paper_trail.read_fasta(str(input_fasta))]
    assignment_rows: list[dict[str, object]] = []
    per_database: dict[str, dict[str, dict[str, object]]] = {}
    report_paths: dict[str, str] = {}
    potential_paths: dict[str, str] = {}
    for item in selected:
        name = str(item['name'])
        safe = _taxonomy_database_safe_name(name)
        results = all_results.get(name, {})
        per_database[name] = results
        rows = []
        for query_id in query_ids:
            result = results.get(query_id)
            if result is None:
                result = ('NA', 0.0, 'NA', None, None, None, None, None, None, None, None,
                          'UNRESOLVED', 0.0, 0.0, 'NA', 'NONE', 0, 'NOT_ASSESSED',
                          'UNRESOLVED', 'No classifier result was returned for this query.')
            values = list(result)
            values += [None] * max(0, 20 - len(values))
            row = {
                'sequence_id': query_id,
                'database': name,
                'best_hit': str(values[0] if values[0] is not None else 'NA'),
                'best_identity': values[1],
                'taxonomy': str(values[2] if values[2] is not None else 'NA'),
                'source_classifier_confidence': values[3],
                'query_coverage': values[4],
                'target_coverage': values[5],
                'alignment_length': values[6],
                'query_length': values[7],
                'target_length': values[8],
                'mismatches': values[9],
                'gaps': values[10],
                'assignment_status': str(values[11] or 'UNRESOLVED'),
                'taxonomy_support_pct': values[12],
                'taxonomy_lead_pct_points': values[13],
                'assigned_rank': str(values[14] or 'NA'),
                'evidence_tier': str(values[15] or 'NONE'),
                'candidate_count': values[16],
                'qualified_hit_count': 0,
                'near_best_hit_count': 0,
                'alignment_evidence_status': str(values[17] or 'NOT_ASSESSED'),
                'assignment_evidence_level': str(values[18] or 'UNRESOLVED'),
                'evidence_interpretation': str(values[19] or ''),
                'reference_fasta': str(item['reference_fasta']),
                'taxonomy_table': str(item['taxonomy_table'] or ''),
                'taxonomy_source': _taxonomy_database_taxonomy_source(item),
                'taxonomy_mapping_required': _taxonomy_database_requires_mapping_table(item),
            }
            rows.append(row)
            assignment_rows.append(row)
        report_path = output_dir / f'final_taxonomic_assignments_{safe}.tsv'
        _write_tsv(report_path, list(rows[0].keys()) if rows else [
            'sequence_id', 'database', 'best_hit', 'best_identity', 'taxonomy',
            'source_classifier_confidence', 'query_coverage', 'target_coverage',
            'alignment_length', 'query_length', 'target_length', 'mismatches',
            'gaps', 'assignment_status', 'taxonomy_support_pct',
            'taxonomy_lead_pct_points', 'assigned_rank', 'evidence_tier',
            'candidate_count', 'alignment_evidence_status',
            'assignment_evidence_level', 'evidence_interpretation',
            'reference_fasta', 'taxonomy_table', 'taxonomy_source',
            'taxonomy_mapping_required',
        ], rows)
        report_paths[name] = str(report_path)

        safe_support = output_dir / f'classification_supporting_hits_{safe}.tsv'
        support_rows = _read_tsv(safe_support) if safe_support.is_file() else []
        hit_counts: dict[str, dict[str, int]] = {}
        potential_rows = []
        for hit in support_rows:
            query_id = str(hit.get('Query') or '')
            evidence_tier = str(hit.get('EvidenceTier') or '')
            is_qualified = not evidence_tier.upper().startswith('DIAGNOSTIC_')
            counts = hit_counts.setdefault(query_id, {'qualified': 0, 'near_best': 0})
            if is_qualified:
                counts['qualified'] += 1
            if is_qualified and str(hit.get('NearBest') or '').upper() in {'YES', 'TRUE', '1'}:
                counts['near_best'] += 1
            potential_rows.append({
                'sequence_id': query_id,
                'database': name,
                'target_id': str(hit.get('Target') or ''),
                'identity_pct': hit.get('Identity', ''),
                'query_coverage_pct': hit.get('QueryCoverage', ''),
                'target_coverage_pct': hit.get('TargetCoverage', ''),
                'alignment_length': hit.get('AlignmentLength', ''),
                'taxonomy': hit.get('Taxonomy', ''),
                'near_best': hit.get('NearBest', ''),
                'evidence_tier': evidence_tier,
                'hit_rank': hit.get('Rank', ''),
                'taxonomy_source': _taxonomy_database_taxonomy_source(item),
                'taxonomy_mapping_required': _taxonomy_database_requires_mapping_table(item),
            })
        for row in rows:
            counts = hit_counts.get(str(row['sequence_id']), {})
            row['qualified_hit_count'] = counts.get('qualified', 0)
            row['near_best_hit_count'] = counts.get('near_best', 0)
        # Rewrite the per-database assignment report now that evidence hit counts
        # have been reconciled with the core classifier's persisted support table.
        _write_tsv(report_path, list(rows[0].keys()) if rows else [
            'sequence_id', 'database', 'best_hit', 'best_identity', 'taxonomy',
            'source_classifier_confidence', 'query_coverage', 'target_coverage',
            'alignment_length', 'query_length', 'target_length', 'mismatches',
            'gaps', 'assignment_status', 'taxonomy_support_pct',
            'taxonomy_lead_pct_points', 'assigned_rank', 'evidence_tier',
            'candidate_count', 'qualified_hit_count', 'near_best_hit_count',
            'alignment_evidence_status', 'assignment_evidence_level',
            'evidence_interpretation', 'reference_fasta', 'taxonomy_table',
            'taxonomy_source', 'taxonomy_mapping_required',
        ], rows)
        potential_path = output_dir / f'potential_taxonomic_assignments_{safe}.tsv'
        _write_tsv(potential_path, [
            'sequence_id', 'database', 'target_id', 'identity_pct',
            'query_coverage_pct', 'target_coverage_pct', 'alignment_length',
            'taxonomy', 'near_best', 'evidence_tier', 'hit_rank',
            'taxonomy_source', 'taxonomy_mapping_required',
        ], potential_rows)
        potential_paths[name] = str(potential_path)

    combined_path = output_dir / 'final_taxonomic_assignments_all_databases.tsv'
    combined_fields = list(assignment_rows[0].keys()) if assignment_rows else [
        'sequence_id', 'database', 'best_hit', 'best_identity', 'taxonomy',
        'source_classifier_confidence', 'query_coverage', 'target_coverage',
        'alignment_length', 'query_length', 'target_length', 'mismatches',
        'gaps', 'assignment_status', 'taxonomy_support_pct',
        'taxonomy_lead_pct_points', 'assigned_rank', 'evidence_tier',
        'candidate_count', 'alignment_evidence_status',
        'assignment_evidence_level', 'evidence_interpretation',
        'reference_fasta', 'taxonomy_table',
    ]
    _write_tsv(combined_path, combined_fields, assignment_rows)
    potential_combined = output_dir / 'potential_taxonomic_assignments_all_databases.tsv'
    all_potential_rows = []
    for name, path in potential_paths.items():
        all_potential_rows.extend(_read_tsv(path))
    _write_tsv(potential_combined, [
        'sequence_id', 'database', 'target_id', 'identity_pct',
        'query_coverage_pct', 'target_coverage_pct', 'alignment_length',
        'taxonomy', 'near_best', 'evidence_tier', 'hit_rank',
        'taxonomy_source', 'taxonomy_mapping_required',
    ], all_potential_rows)

    for name, path in report_paths.items():
        classification_manifest.add_output(path, role=f'final_taxonomic_assignments:{_taxonomy_database_safe_name(name)}')
    for name, path in potential_paths.items():
        classification_manifest.add_output(path, role=f'potential_taxonomic_assignments:{_taxonomy_database_safe_name(name)}')
    classification_manifest.add_output(combined_path, role='final_taxonomic_assignments_all_databases')
    classification_manifest.add_output(potential_combined, role='potential_taxonomic_assignments_all_databases')
    for evidence_path in sorted(output_dir.glob('*.tsv')):
        if evidence_path == input_fasta_path:
            continue
        if evidence_path in {Path(path) for path in report_paths.values()}:
            continue
        if evidence_path in {Path(path) for path in potential_paths.values()}:
            continue
        if evidence_path in {combined_path, potential_combined}:
            continue
        classification_manifest.add_output(evidence_path, role='classifier_evidence')
    classification_manifest.add_stage(
        'classification', 'COMPLETE',
        detail=f'{len(query_ids)} query sequence(s); {len(selected)} database(s)',
    )
    classification_manifest.finish('COMPLETE')

    return {
        'primary_database': str(primary['name']),
        'primary_taxonomy_tsv': str(primary_tsv),
        'all_results': all_results,
        'per_database': per_database,
        'assignment_rows': assignment_rows,
        'report_paths': report_paths,
        'potential_paths': potential_paths,
        'combined_report': str(combined_path),
        'combined_potential_report': str(potential_combined),
        'database_names': [str(item['name']) for item in selected],
        'classification_manifest': str(classification_manifest.json_path),
        'database_provenance': database_provenance,
    }


def _core_result_as_summary(result: object, database: dict[str, object]) -> dict[str, object]:
    """Convert a core-classifier result tuple to Sanger report field names."""
    values = list(result or [])
    values += [None] * max(0, 20 - len(values))
    return {
        'taxonomy': str(values[2] if values[2] is not None else 'NA'),
        'assigned_rank': str(values[14] or 'NA'),
        'status': str(values[11] or 'UNRESOLVED'),
        'support': str(values[19] or ''),
        'best_hit': str(values[0] if values[0] is not None else ''),
        'best_identity': values[1],
        'source_classifier_confidence': values[3],
        'best_query_coverage': values[4],
        'best_target_coverage': values[5],
        'alignment_length': values[6],
        'query_length': values[7],
        'target_length': values[8],
        'mismatches': values[9],
        'gaps': values[10],
        'candidate_count': values[16] or 0,
        # Core tuple field 16 is the classifier's candidate count, not a
        # qualified/near-best/supporting-reference count. These are populated
        # from the persisted supporting-hit table by the adapter.
        'qualified_hit_count': 0,
        'near_best_hit_count': 0,
        'assignment_confidence': str(values[18] or 'UNRESOLVED'),
        'assignment_basis': str(values[15] or ''),
        'best_guess_reason': str(values[19] or ''),
        'consensus_taxonomy': str(values[2] if values[2] is not None else ''),
        'consensus_assigned_rank': str(values[14] or 'NA'),
        'consensus_status': str(values[11] or 'UNRESOLVED'),
        'taxonomy_support_pct': values[12] or 0.0,
        'taxonomy_lead_pct_points': values[13] or 0.0,
        'best_guess_supporting_reference_count': '',
        'best_guess_reference_count': '',
        'evidence_tier': str(values[15] or 'NONE'),
        'alignment_evidence_status': str(values[17] or 'NOT_ASSESSED'),
        'assignment_evidence_level': str(values[18] or 'UNRESOLVED'),
        'reference_fasta': str(database.get('reference_fasta') or ''),
        'taxonomy_table': str(database.get('taxonomy_table') or ''),
        'taxonomy_source': _taxonomy_database_taxonomy_source(database),
        'taxonomy_mapping_required': _taxonomy_database_requires_mapping_table(database),
        'database': str(database.get('name') or ''),
    }


def _taxonomy_rank_value(taxonomy: str, rank: str) -> str:
    """Extract a GTDB-style rank value (for example ``g__Bacillus``)."""
    prefix = f'{rank}__'
    for item in str(taxonomy or '').split(';'):
        item = item.strip()
        if item.startswith(prefix):
            value = item[len(prefix):].strip()
            if value and value.lower() not in {'na', 'none', 'unknown', 'unclassified'}:
                return value
    return ''


def _derive_read_taxonomy_comparison(read_rows: list[dict[str, str]]) -> dict[str, str]:
    """Derive isolate-level concordance from per-read taxonomy.tsv rows.

    Assistant onboarding provides the per-read taxonomy table and read map;
    this calculation intentionally does not require a separate concordance TSV.
    It follows the same genus-first, family-fallback interpretation used by
    Paper Trail. A discordance with a single near-best hit is labelled potential.
    """
    genus = []
    family = []
    assignments = []
    for row in read_rows:
        read_id = _row_get(row, ('id', 'readid', 'read_id'))
        taxon = _row_get(row, ('taxon', 'taxonomy'))
        if not taxon or taxon.upper() == 'NA':
            taxon = ''
        if read_id:
            assignments.append(f'{read_id}={taxon or "unassigned"}')
        g = _taxonomy_rank_value(taxon, 'g')
        f = _taxonomy_rank_value(taxon, 'f')
        if read_id and g:
            genus.append((read_id, g))
        if read_id and f:
            family.append((read_id, f))

    genus_values = {taxon for _read_id, taxon in genus}
    family_values = {taxon for _read_id, taxon in family}
    if len(genus_values) > 1:
        compared = genus
        rank_name = 'genus'
        conflict = True
        reason = 'different genus assignments among pre-screened primer reads'
    elif len(family_values) > 1:
        compared = family
        rank_name = 'family'
        conflict = True
        reason = 'different family assignments among pre-screened primer reads'
    elif len(genus) >= 2:
        compared = genus
        rank_name = 'genus'
        conflict = False
        reason = f'concordant genus assignment: {genus[0][1]}'
    elif len(family) >= 2:
        compared = family
        rank_name = 'family'
        conflict = False
        reason = f'concordant family assignment: {family[0][1]}'
    else:
        compared = []
        rank_name = 'NA'
        conflict = False
        reason = 'fewer than two primer reads have genus/family assignments'

    def near_best_count(read_id: str) -> int:
        matching = next(
            (row for row in read_rows if _row_get(row, ('id', 'readid', 'read_id')) == read_id),
            {},
        )
        raw = _row_get(matching, ('nearbesthitcount', 'near_best_hit_count'))
        try:
            return int(float(raw or 0))
        except (TypeError, ValueError):
            return 0

    weak_support = bool(conflict) and any(near_best_count(read_id) < 2 for read_id, _taxon in compared)
    status = (
        'POTENTIAL_CONFLICT' if conflict and weak_support
        else 'CONFLICT' if conflict
        else 'CONCORDANT' if rank_name != 'NA'
        else 'INSUFFICIENT_CLASSIFICATION'
    )
    if conflict and weak_support:
        reason += '; at least one read has fewer than two near-best reference hits'
    return {
        'status': status,
        'compared_rank': rank_name,
        'assignments': ' | '.join(assignments),
        'reason': reason,
    }


def _attach_pre_screened_taxonomy(
    result: dict,
    sequence_id: str,
    job_dir: Path | None,
    output_root: Path | None,
    onboarding: dict[str, object],
    *,
    current_trimmed_fasta: str | Path | None = None,
) -> dict:
    """Attach cached Assistant onboarding taxonomy results to a fresh QC inspection.

    The only joins are:
      normalised_read_map.tsv: sequence_id + file basename -> read ID
      taxonomy.tsv: ID -> per-read assignment
      read_taxonomy_hits.tsv: ReadID -> candidate reference hits
    No concordance output file is needed or assumed.
    """
    taxonomy_by_read = onboarding.get('taxonomy_by_read') or {}
    hits_by_read = onboarding.get('hits_by_read') or {}
    read_map_by_id = onboarding.get('read_map_by_id') or {}
    expected_read_ids = list((onboarding.get('read_ids_by_sequence') or {}).get(sequence_id, []))
    current_read_ids = [
        str(row.get('ReadID') or '').strip()
        for row in result.get('reads', []) if str(row.get('ReadID') or '').strip()
    ]
    # Prefer actual IDs produced by the current inspection, but use the
    # normalised onboarding map to recover the intended linkage where useful.
    read_ids = current_read_ids or expected_read_ids
    if expected_read_ids and current_read_ids:
        expected = set(expected_read_ids)
        read_ids = [read_id for read_id in current_read_ids if read_id in expected]
        if not read_ids:
            read_ids = current_read_ids

    taxonomy_fields = list(onboarding.get('taxonomy_fields') or [])
    hit_fields = list(onboarding.get('hit_fields') or [])
    taxonomy_rows = []
    for read_id in read_ids:
        row = taxonomy_by_read.get(read_id)
        if row:
            taxonomy_rows.append(dict(row))
            continue
        # A read can be present in the normalised map but absent from the
        # taxonomy table (for example if it was omitted from an old screen run).
        if read_map_by_id.get(read_id):
            fallback = {field: '' for field in taxonomy_fields}
            fallback.update({
                'ID': read_id,
                'AssignedRank': 'NA',
                'Taxon': 'NA',
                'ReadClassificationStatus': 'NOT_FOUND_IN_ONBOARDING_TAXONOMY',
                'TaxonomySupport': 'READ_NOT_PRESENT_IN_TAXONOMY_TSV',
                'QualifiedHitCount': '0',
                'NearBestHitCount': '0',
            })
            taxonomy_rows.append(fallback)
    hit_rows = [
        dict(hit)
        for read_id in read_ids
        for hit in hits_by_read.get(read_id, [])
    ]
    comparison = _derive_read_taxonomy_comparison(taxonomy_rows)

    # Check the exact trimmed sequences screened during onboarding whenever its
    # trimmed FASTA is available. QC parameter changes can make cached taxonomy
    # stale even though the raw read IDs are unchanged.
    original_trimmed = onboarding.get('trimmed_sequences_by_read') or {}
    freshness = 'UNVERIFIED_TRIMMED_SEQUENCE_PROVENANCE'
    if current_trimmed_fasta and Path(current_trimmed_fasta).is_file() and original_trimmed:
        current_sequences = {}
        try:
            for header, sequence in paper_trail.read_fasta(str(current_trimmed_fasta)):
                current_sequences[str(header).split()[0]] = ''.join(str(sequence).split()).upper()
        except Exception:
            current_sequences = {}
        comparisons = []
        for read_id in read_ids:
            if read_id not in original_trimmed or read_id not in current_sequences:
                comparisons.append(False)
            else:
                comparisons.append(original_trimmed[read_id] == current_sequences[read_id])
        freshness = (
            'MATCHES_CURRENT_TRIMMED_READS'
            if comparisons and all(comparisons)
            else 'STALE_TRIMMED_SEQUENCE_CHANGED'
        )
    elif current_trimmed_fasta and not original_trimmed:
        freshness = 'UNVERIFIED_ONBOARDING_TRIMMED_FASTA_NOT_AVAILABLE'
    elif not current_trimmed_fasta:
        freshness = 'UNVERIFIED_CURRENT_TRIMMED_FASTA_NOT_AVAILABLE'

    # Materialise only the isolate-specific slice beside this inspection. This
    # keeps the review bundle self-contained without reloading large source TSVs.
    if job_dir is not None:
        screen_dir = job_dir / 'read_taxonomy_screen'
        screen_dir.mkdir(parents=True, exist_ok=True)
        if taxonomy_fields and taxonomy_rows:
            _write_tsv(screen_dir / 'taxonomy.tsv', taxonomy_fields, taxonomy_rows)
        if hit_fields:
            _write_tsv(screen_dir / 'read_taxonomy_hits.tsv', hit_fields, hit_rows)
        policy_fields = list(onboarding.get('policy_fields') or [])
        policy_rows = list(onboarding.get('policy_rows') or [])
        if policy_fields and policy_rows:
            _write_tsv(screen_dir / 'taxonomy_screen_policy.tsv', policy_fields, policy_rows[:1])
        source_manifest = screen_dir / 'taxonomy_source_manifest.tsv'
        _write_tsv(source_manifest, ['Key', 'Value'], [
            {'Key': 'Source', 'Value': 'Assistant onboarding pre-screened results'},
            {'Key': 'OnboardingRoot', 'Value': str(onboarding.get('root') or '')},
            {'Key': 'NormalisedReadMap', 'Value': ';'.join(onboarding.get('map_paths') or [])},
            {'Key': 'TaxonomyFiles', 'Value': ';'.join(onboarding.get('taxonomy_paths') or [])},
            {'Key': 'ReadIDsUsed', 'Value': ';'.join(read_ids)},
            {'Key': 'CurrentTrimmedFASTA', 'Value': str(current_trimmed_fasta or '')},
            {'Key': 'TaxonomyFreshness', 'Value': freshness},
            {'Key': 'VSEARCHRerun', 'Value': 'no'},
        ])
        if output_root is not None:
            known = {str(item.get('path') or '') for item in result.get('files', [])}
            for path, label in (
                (screen_dir / 'taxonomy.tsv', 'Pre-screened per-read taxonomy assignments'),
                (screen_dir / 'read_taxonomy_hits.tsv', 'Pre-screened candidate reference hits'),
                (screen_dir / 'taxonomy_screen_policy.tsv', 'Original onboarding taxonomy policy'),
                (source_manifest, 'Taxonomy source manifest'),
            ):
                if not path.is_file() or not _is_within(path, output_root):
                    continue
                relative = path.resolve().relative_to(output_root.resolve()).as_posix()
                if relative not in known:
                    result.setdefault('files', []).append({
                        'label': label,
                        'path': relative,
                        'url': '/artifact?path=' + urllib.parse.quote(relative),
                    })
                    known.add(relative)

    result['taxonomy_screen_requested'] = bool(taxonomy_rows)
    result['taxonomy_data_available'] = bool(taxonomy_rows)
    result['taxonomy_source'] = 'Assistant onboarding (pre-screened core-classifier results; no fresh classification)'
    result['taxonomy_source_root'] = str(onboarding.get('root') or '')
    result['taxonomy_freshness'] = freshness
    if freshness == 'STALE_TRIMMED_SEQUENCE_CHANGED':
        result['taxonomy_staleness_note'] = (
            'The current trimmed sequence differs from the sequence screened during onboarding. '
            'These assignments are historical evidence, not a fresh classification of the current reads. '
            'Enable optional fresh screening with the core BranchManager classifier to refresh them.'
        )
    elif freshness == 'MATCHES_CURRENT_TRIMMED_READS':
        result['taxonomy_staleness_note'] = 'The current trimmed read sequences match the sequences screened during Assistant onboarding.'
    else:
        result['taxonomy_staleness_note'] = (
            'The onboarding output did not contain enough trimmed-sequence provenance to verify freshness. '
            'Enable optional fresh screening with the core BranchManager classifier if QC/trimming settings have changed.'
        )
    result['taxonomy_concordance'] = comparison['status']
    result['read_taxonomy_assignments'] = comparison['assignments']
    result['taxonomy_comparison_reason'] = comparison['reason']
    result['taxonomy_reads'] = taxonomy_rows
    result['taxonomy_hits'] = hit_rows
    result['taxonomy_hit_count'] = len(hit_rows)
    result['taxonomy_read_ids'] = read_ids
    return result


def _parse_fallback_read_options(value: object) -> list[dict[str, object]]:
    """Parse the JSON-encoded QC-passing read candidates written by Paper Trail."""
    if isinstance(value, list):
        parsed = value
    else:
        raw = str(value or '').strip()
        if not raw:
            return []
        try:
            parsed = json.loads(raw)
        except (TypeError, ValueError, json.JSONDecodeError):
            return []
    if not isinstance(parsed, list):
        return []
    return [dict(item) for item in parsed if isinstance(item, dict) and str(item.get('read_id') or '').strip()]


def _serialise_inspection(output: dict, sequence_id: str, job_dir: Path, output_root: Path) -> dict:
    # Canonicalise the root once: macOS commonly resolves /var to /private/var,
    # so comparing resolved artefact paths against an unresolved root with
    # Path.relative_to() otherwise raises even when the paths are identical.
    output_root = Path(output_root).expanduser().resolve()
    assembly = _read_report_row(output['assembly_tsv'], sequence_id)
    read_rows = [row for row in _read_tsv(output['read_qc_tsv']) if row.get('SequenceID') == sequence_id]
    placement_rows = [row for row in _read_tsv(output['assembly_placements_tsv']) if row.get('SequenceID') == sequence_id]
    overlap_rows = [row for row in _read_tsv(output['overlap_candidates_tsv']) if row.get('SequenceID') == sequence_id] if output.get('overlap_candidates_tsv') else []
    candidate_rows = [row for row in _read_tsv(output['assembly_candidates_tsv']) if row.get('SequenceID') == sequence_id] if output.get('assembly_candidates_tsv') else []
    consensus_evidence_rows = [row for row in _read_tsv(output['consensus_evidence_tsv']) if row.get('SequenceID') == sequence_id] if output.get('consensus_evidence_tsv') else []
    # Attach the exact candidate sequence from the FASTA artifact. The browser
    # must not reconstruct candidate sequences from summary metrics or tables.
    candidate_sequences: dict[str, str] = {}
    candidate_fasta = Path(str(output.get('candidate_assemblies_fasta') or ''))
    if candidate_fasta.is_file():
        current_id = ''
        chunks: list[str] = []
        with candidate_fasta.open() as handle:
            for line in handle:
                line = line.strip()
                if line.startswith('>'):
                    if current_id:
                        candidate_sequences[current_id] = ''.join(chunks)
                    current_id = line[1:].split()[0]
                    chunks = []
                elif current_id:
                    chunks.append(line)
        if current_id:
            candidate_sequences[current_id] = ''.join(chunks)
    for candidate in candidate_rows:
        candidate['Sequence'] = candidate_sequences.get(str(candidate.get('CandidateID') or ''), '')

    # Build an explicit, coordinate-preserving alignment for the browser.
    # Reads without a stored placement are deliberately not projected onto the
    # consensus: the UI must not imply support where the assembler recorded none.
    trimmed_sequences: dict[str, str] = {}
    trimmed_path = Path(str(output.get('trimmed_fasta') or ''))
    if trimmed_path.is_file():
        try:
            from branchmanager.utils.fasta import read_fasta
            trimmed_sequences = {str(header).split()[0]: str(seq).upper()
                                 for header, seq in read_fasta(str(trimmed_path))}
        except Exception:
            trimmed_sequences = {}
    read_alignment = []
    for placement in placement_rows:
        read_id = str(placement.get('ReadID') or '')
        sequence = trimmed_sequences.get(read_id, '')
        if not sequence:
            continue
        aligned = ['-'] * max(0, int(assembly.get('OutputLength') or 0))
        segment_text = str(placement.get('AlignedSegments') or '')
        for segment in segment_text.split(';'):
            match = re.fullmatch(r'(\d+)-(\d+):(\d+)-(\d+)', segment.strip())
            if not match:
                continue
            c_start, c_end, r_start, r_end = map(int, match.groups())
            c_start -= 1
            r_start -= 1
            span = min(c_end - c_start, r_end - r_start)
            for offset in range(max(0, span)):
                cp, rp = c_start + offset, r_start + offset
                if 0 <= cp < len(aligned) and 0 <= rp < len(sequence):
                    aligned[cp] = sequence[rp]
        if any(base != '-' for base in aligned):
            read_alignment.append({
                'read_id': read_id,
                'primer': placement.get('Primer', ''),
                'direction': placement.get('Direction', ''),
                'status': placement.get('ReadStatus', ''),
                'contributes': placement.get('ContributesToConsensus', ''),
                'aligned_sequence': ''.join(aligned),
            })
    # Decode compact, review-focused trace data for the reads in this isolate.
    # Full AB1 arrays are deliberately not embedded in the page: each channel is
    # max-pooled to a bounded number of points while preserving peak amplitudes.
    trace_review: dict[str, dict[str, object]] = {}
    try:
        for row in read_rows:
            read_id = str(row.get('ReadID') or '')
            source_file = str(row.get('SourceFile') or '').strip()
            if not read_id or not source_file:
                continue
            trace_path = Path(source_file).expanduser()
            if not trace_path.is_file():
                trace_review[read_id] = {'available': False, 'reason': 'Original AB1/ABI file is not accessible at its recorded path.'}
                continue
            try:
                details = paper_trail._read_ab1_details(trace_path)
                if not details.get('trace_available'):
                    trace_review[read_id] = {
                        'available': False,
                        'reason': 'AB1 trace channels or peak locations could not be decoded; base calls/qualities may still be available.',
                    }
                    continue
                channels = details.get('trace_channels') or {}
                trace_length = max((len(v) for v in channels.values()), default=0)
                max_points = 1800
                bin_size = max(1, (trace_length + max_points - 1) // max_points)
                pooled = {}
                for base in 'ACGT':
                    values = channels.get(base) or []
                    pooled[base] = [
                        max(values[i:i + bin_size], default=0)
                        for i in range(0, len(values), bin_size)
                    ]
                trace_review[read_id] = {
                    'available': True,
                    'trace_length': trace_length,
                    'bin_size': bin_size,
                    'channels': pooled,
                    'peak_locations': details.get('peak_locations') or [],
                    'trim_start': int(row.get('TrimStart') or 0),
                    'trim_end': int(row.get('TrimEnd') or 0),
                    'direction': str(row.get('Direction') or ''),
                    'raw_length': len(details.get('sequence') or ''),
                    'qualities': details.get('qualities') or [],
                    'secondary_peak_ratios': details.get('secondary_peak_ratios') or [],
                    'secondary_peak_bases': details.get('secondary_peak_bases') or [],
                    'sequence': details.get('sequence') or '',
                }
            except Exception as exc:
                trace_review[read_id] = {'available': False, 'reason': f'Trace parsing failed: {type(exc).__name__}'}
    except Exception:
        # Trace review is an optional evidence layer; it must never prevent
        # sequence/QC inspection from loading.
        trace_review = {}

    # Candidate-specific read projections use the same global alignment
    # implementation and scoring policy as the core assembler. This keeps the
    # browser's candidate review coordinates consistent with Paper Trail rather
    # than introducing a separate local-alignment interpretation.
    candidate_read_alignments: dict[str, list[dict[str, str]]] = {}
    try:
        read_metadata = {str(row.get('ReadID') or ''): row for row in read_rows}
        for candidate in candidate_rows:
            candidate_id = str(candidate.get('CandidateID') or '')
            candidate_seq = str(candidate.get('Sequence') or '').upper()
            if not candidate_id or not candidate_seq:
                continue
            selected_ids = [x for x in str(candidate.get('ReadIDs') or '').split(';') if x]
            projected = []
            for read_id in selected_ids:
                read_seq = trimmed_sequences.get(read_id, '')
                if not read_seq:
                    continue
                aligned = ['-'] * len(candidate_seq)
                read_positions = [-1] * len(candidate_seq)
                try:
                    # _align_read_to_consensus delegates to Paper Trail's shared
                    # _pairwise_aligner(): global mode, identical scores, free
                    # terminal gaps and N wildcard handling.
                    blocks = paper_trail._align_read_to_consensus(candidate_seq, read_seq)
                    for t0, t1, q0, q1 in blocks:
                        span = min(int(t1 - t0), int(q1 - q0))
                        for offset in range(span):
                            tp, qp = int(t0) + offset, int(q0) + offset
                            if 0 <= tp < len(aligned) and 0 <= qp < len(read_seq):
                                aligned[tp] = read_seq[qp]
                                read_positions[tp] = qp + 1
                except Exception:
                    continue
                if any(base != '-' for base in aligned):
                    meta = read_metadata.get(read_id, {})
                    projected.append({
                        'read_id': read_id,
                        'primer': str(meta.get('Primer') or ''),
                        'direction': str(meta.get('Direction') or ''),
                        'status': str(meta.get('QCClass') or ''),
                        'contributes': 'yes',
                        'aligned_sequence': ''.join(aligned),
                        'read_positions': read_positions,
                    })
            candidate_read_alignments[candidate_id] = projected
    except Exception:
        candidate_read_alignments = {}

    read_ids = {str(row.get('ReadID') or '') for row in read_rows}
    taxonomy_dir = job_dir / 'read_taxonomy_screen'
    taxonomy_summary_path = taxonomy_dir / 'taxonomy.tsv'
    taxonomy_hits_path = taxonomy_dir / 'read_taxonomy_hits.tsv'
    taxonomy_policy_path = taxonomy_dir / 'taxonomy_screen_policy.tsv'
    taxonomy_reads = [
        row for row in _read_tsv(taxonomy_summary_path)
        if str(row.get('ID') or '') in read_ids
    ] if taxonomy_summary_path.is_file() else []
    taxonomy_hits = [
        row for row in _read_tsv(taxonomy_hits_path)
        if str(row.get('ReadID') or '') in read_ids
    ] if taxonomy_hits_path.is_file() else []
    taxonomy_hits.sort(key=lambda row: (
        str(row.get('ReadID') or ''),
        str(row.get('NearBest') or '').lower() != 'yes',
        str(row.get('Qualified') or '').lower() != 'yes',
        -float(row.get('Identity') or 0.0),
    ))
    artifacts = []
    for key, label in (
        ('assembly_pngs', 'Assembly overview'),
        ('chromatogram_pngs', 'Chromatogram'),
        ('read_error_pngs', 'Read quality profile'),
    ):
        for item in output.get(key, []):
            path = Path(item).resolve()
            if _is_within(path, output_root):
                artifacts.append({'label': label, 'path': path.relative_to(output_root).as_posix(), 'url': '/artifact?path=' + urllib.parse.quote(path.relative_to(output_root).as_posix())})
    files = []
    for key, label in (
        ('assembly_tsv', 'Assembly report'),
        ('read_qc_tsv', 'Read QC table'),
        ('per_base_error_tsv', 'Per-base error table'),
        ('assembly_placements_tsv', 'Assembly placements'),
        ('overlap_candidates_tsv', 'Candidate read overlaps'),
        ('recommendations_tsv', 'Resequencing recommendations'),
        ('marker_review_template_tsv', 'Review template'),
        ('qc_policy_tsv', 'QC policy'),
        ('taxonomy_screen_tsv', 'Primer-read taxonomy concordance'),
        ('summary', 'Run summary'),
    ):
        raw_path = str(output.get(key) or '').strip()
        if not raw_path:
            continue
        path = Path(raw_path).resolve()
        if path.is_file() and _is_within(path, output_root):
            relative = path.resolve().relative_to(output_root).as_posix()
            files.append({'label': label, 'path': relative, 'url': '/artifact?path=' + urllib.parse.quote(relative)})
    for path, label in (
        (taxonomy_summary_path, 'Primary-database per-read taxonomy assignments'),
        (taxonomy_hits_path, 'Primary-database per-read reference hits'),
        (taxonomy_policy_path, 'Taxonomy screen policy'),
        (taxonomy_dir / 'taxonomy_source_manifest.tsv', 'Taxonomy source manifest'),
    ):
        if path.is_file() and _is_within(path, output_root):
            relative = path.resolve().relative_to(output_root).as_posix()
            files.append({'label': label, 'path': relative, 'url': '/artifact?path=' + urllib.parse.quote(relative)})
    # Multi-database reads are classified by the same core engine. Expose each
    # database's assignment, reference-hit and read-concordance reports rather
    # than showing only the primary database in the inspection UI.
    database_root = taxonomy_dir / 'databases'
    if database_root.is_dir():
        for database_dir in sorted(path for path in database_root.iterdir() if path.is_dir()):
            database_name = database_dir.name
            for filename, label in (
                ('taxonomy.tsv', 'per-read assignments'),
                ('read_taxonomy_hits.tsv', 'per-read reference hits'),
                ('read_taxonomy_concordance.tsv', 'read concordance'),
                ('read_taxonomy_conflicts.tsv', 'taxonomy conflicts'),
            ):
                path = database_dir / filename
                if path.is_file() and _is_within(path, output_root):
                    relative = path.resolve().relative_to(output_root).as_posix()
                    files.append({
                        'label': f'{database_name}: {label}', 'path': relative,
                        'url': '/artifact?path=' + urllib.parse.quote(relative),
                    })
    return {
        'sequence_id': sequence_id,
        'status': assembly.get('Status', ''),
        'qc_class': assembly.get('QCClass', ''),
        'recommendation': assembly.get('Recommendation', ''),
        'reasons': assembly.get('Reasons', ''),
        'output_length': assembly.get('OutputLength', ''),
        'overlap_length': assembly.get('OverlapLength', ''),
        'overlap_identity': assembly.get('OverlapIdentity', ''),
        'used_reads': assembly.get('UsedReads', ''),
        'read_count': assembly.get('ReadCount', ''),
        'processing_mode': assembly.get('ProcessingMode', ''),
        'assembly_status': assembly.get('AssemblyStatus') or assembly.get('Status', ''),
        'selected_read_id': assembly.get('SelectedReadID', ''),
        'read_selection_source': assembly.get('SelectionSource', ''),
        'fallback_reason': assembly.get('FallbackReason', ''),
        'recommended_read_id': assembly.get('RecommendedReadID', ''),
        'fallback_read_options': _parse_fallback_read_options(assembly.get('FallbackReadOptions')),
        'taxonomy_concordance': assembly.get('TaxonomyConcordance', ''),
        'read_taxonomy_assignments': assembly.get('ReadTaxonomyAssignments', ''),
        'taxonomy_screen_requested': bool(
            output.get('taxonomy_screen_tsv') or output.get('taxonomy_preloaded')
        ),
        'taxonomy_data_available': bool(taxonomy_reads),
        'taxonomy_source': output.get('taxonomy_source') or (
            'Fresh core BranchManager classifier screening' if output.get('taxonomy_screen_tsv') else ''
        ),
        'taxonomy_staleness_note': output.get('taxonomy_staleness_note', ''),
        'taxonomy_comparison_reason': output.get('taxonomy_comparison_reason', ''),
        'taxonomy_reads': taxonomy_reads,
        'taxonomy_hits': taxonomy_hits,
        'taxonomy_hit_count': len(taxonomy_hits),
        'suggested_action': assembly.get('SuggestedAction', ''),
        'reads': read_rows,
        'placements': placement_rows,
        'overlap_candidates': overlap_rows,
        'assembly_candidates': candidate_rows,
        'consensus_evidence': consensus_evidence_rows,
        'read_alignment': read_alignment,
        'candidate_read_alignments': candidate_read_alignments,
        'trace_review': trace_review,
        'artifacts': artifacts,
        'files': files,
        'job_dir': str(job_dir),
    }


def _has_nonempty_manual_candidate(row: dict[str, str]) -> bool:
    """Determine whether a failed-QC review row describes a candidate sequence.

    New templates explicitly set eligible_for_manual_acceptance. Older saved
    Studio TSVs can contain a stale 'no' from the former length/N gate, so a
    positive output_length is also accepted as evidence that a candidate was
    generated. The downstream Assistant independently validates that the
    candidate is actually present in its prepared FASTA before resuming.
    """
    eligible = str(_row_get(row, ('eligible_for_manual_acceptance',))).strip().lower()
    if eligible in {'yes', 'true', '1'}:
        return True
    for length_field in ('candidate_length', 'output_length', 'length'):
        raw_length = _row_get(row, (length_field,))
        try:
            if float(raw_length) > 0:
                return True
        except (TypeError, ValueError):
            continue
    candidate_path = _row_get(row, ('candidate_fasta', 'fasta', 'sequence_fasta'))
    sequence_id = _row_get(row, ('sequence_id', 'id', 'isolate_id'))
    candidate = Path(candidate_path).expanduser() if candidate_path else None
    if candidate and candidate.is_file() and sequence_id:
        try:
            for header, sequence in paper_trail.read_fasta(str(candidate)):
                if str(header).split('|', 1)[0].split()[0] == sequence_id and str(sequence).strip():
                    return True
        except Exception:
            return False
    return False


def _review_decision_options(row: dict[str, str]) -> tuple[list[str], bool]:
    """Rebuild permitted decisions from the current QC/manual-review policy.

    In particular, do not trust stale allowed_decisions values stored by older
    Studio versions when eligible_for_manual_acceptance or output_length shows
    that a failed-QC candidate exists.
    """
    qc_class = str(_row_get(row, ('qc_class',))).upper()
    review_type = str(_row_get(row, ('review_type',))).upper()
    if qc_class == 'FAIL_QC':
        eligible = _has_nonempty_manual_candidate(row)
        options = (['APPROVE_FAIL_QC'] if eligible else []) + ['REJECT', 'RESEQUENCE']
        return options, eligible
    if qc_class == 'QUALITY_UNVERIFIED':
        eligible = str(_row_get(row, ('eligible_for_manual_acceptance',))).strip().lower() in {'yes', 'true', '1'}
        options = (['APPROVE_UNVERIFIED'] if eligible else []) + ['REJECT', 'RESEQUENCE']
        return options, eligible
    if qc_class == 'PASS_WITH_WARNINGS' or review_type == 'WARNING_REVIEW':
        return ['APPROVE', 'REJECT', 'RESEQUENCE'], True
    allowed = _row_get(row, ('allowed_decisions',))
    if allowed:
        return [value.strip().upper() for value in allowed.split('|') if value.strip()], False
    return ['REJECT', 'RESEQUENCE'], False


class SangerStudio:
    def __init__(self, root: str | Path | None = None, out: str | Path | None = None):
        # The launch directory is only a starting location for browser-upload staging;
        # it is not a read-path security boundary.
        self.root = Path(root or Path.cwd()).expanduser().resolve()
        if not self.root.is_dir():
            raise ValueError(f'Studio starting directory is not an existing directory: {self.root}')
        self.out = Path(out or (self.root / 'sanger_studio_runs')).expanduser().resolve()
        self.out.mkdir(parents=True, exist_ok=True)
        taxonomy_defaults = _discover_taxonomy_screen_settings(self.root)
        self.taxonomy_config_path = str(taxonomy_defaults.get('config_path') or '')
        self.taxonomy_databases_path = self.out / 'taxonomy_databases.json'
        self.taxonomy_databases = list(taxonomy_defaults.get('taxonomy_databases') or [])
        # A saved Studio selection takes precedence over discovered project defaults.
        try:
            saved_databases = json.loads(self.taxonomy_databases_path.read_text(encoding='utf-8'))
            if isinstance(saved_databases, list):
                self.taxonomy_databases = _normalise_taxonomy_database_entries(saved_databases)
        except (OSError, ValueError, json.JSONDecodeError):
            pass
        self.screen_ref = str(taxonomy_defaults.get('screen_ref') or '')
        self.screen_taxa = str(taxonomy_defaults.get('screen_taxa') or '')
        self._sync_legacy_taxonomy_reference()
        self.jobs = self.out / 'inspections'
        self.jobs.mkdir(parents=True, exist_ok=True)
        self.review_path = self.out / 'marker_review_decisions.tsv'
        self.manual_sequence_selection_path = self.out / 'manual_sequence_selections.tsv'
        self.manual_sequence_selection_history_path = self.out / 'manual_sequence_selection_history.tsv'
        self.manual_sequence_fasta_path = self.out / 'manual_sequence_selections.fasta'
        self.manual_sequence_evidence_path = self.out / 'manual_sequence_taxonomy_evidence.json'
        self.latest_batch_state_path = self.out / 'latest_batch.json'
        self.lock = threading.RLock()
        self.dialog_start = self.root
        self.map_path: Path | None = None
        self.map_rows: list[dict[str, str]] = []
        self.last_inspection: dict[str, dict] = {}
        self.last_batch: dict[str, dict] = {}
        self.latest_batch_info = self._load_latest_batch_info()
        self.manual_sequence_selections, self.manual_sequence_sequences, self.manual_sequence_evidence = (
            self._load_manual_sequence_selections()
        )
        self.decisions = _load_review_decisions(self.review_path)
        self.marker_review_source: Path | None = None
        self.marker_review_fields: list[str] = []
        self.marker_review_rows: list[dict[str, str]] = []
        self.marker_review_output_name = 'cohort_marker_review_decisions.tsv'
        self.onboarding_taxonomy: dict[str, object] | None = None
        self.pre_screen_taxonomy_by_isolate: dict[str, dict[str, str]] = {}
        self.input_source = 'none'
        self.input_directory = ''
        self.input_files: list[str] = []
        self.primer_mapping_manifest: dict[str, object] = {}

    def _load_latest_batch_info(self) -> dict[str, object]:
        """Load the last completed Process All batch, validating its location."""
        try:
            payload = json.loads(self.latest_batch_state_path.read_text(encoding='utf-8'))
        except (OSError, ValueError, json.JSONDecodeError):
            return {}
        relative = str(payload.get('job_dir') or '').strip()
        if not relative:
            return {}
        job_dir = (self.out / relative).resolve()
        if not _is_within(job_dir, self.jobs) or not (job_dir / 'final_taxonomic_assignments.tsv').is_file():
            return {}
        payload['resolved_job_dir'] = str(job_dir)
        return payload

    def _latest_batch_sample_review_statuses(self) -> list[dict[str, str | bool]]:
        """Return QC outcomes for the isolate list, including older completed batches."""
        saved = self.latest_batch_info.get('sample_review_statuses')
        if isinstance(saved, list):
            return [dict(row) for row in saved if isinstance(row, dict) and row.get('sequence_id')]
        raw_job_dir = str(self.latest_batch_info.get('resolved_job_dir') or '').strip()
        if not raw_job_dir:
            return []
        assembly_report = Path(raw_job_dir) / 'assembly_report.tsv'
        if not assembly_report.is_file():
            return []
        return _batch_sample_review_statuses(_read_tsv(assembly_report))

    def _load_manual_sequence_selections(self):
        """Load the durable selection register, exact FASTA sequences and taxonomy evidence."""
        rows = _read_tsv(self.manual_sequence_selection_path) if self.manual_sequence_selection_path.is_file() else []
        sequences = {}
        if self.manual_sequence_fasta_path.is_file():
            for header, sequence in _read_fasta_records(self.manual_sequence_fasta_path):
                sequences[header] = sequence
        try:
            evidence = json.loads(self.manual_sequence_evidence_path.read_text(encoding='utf-8'))
            if not isinstance(evidence, dict):
                evidence = {}
        except (OSError, ValueError, json.JSONDecodeError):
            evidence = {}
        selections = {}
        for row in rows:
            sid = str(row.get('sequence_id') or '').strip()
            if not sid:
                continue
            row = dict(row)
            row['_sequence'] = sequences.get(sid, '')
            row['_taxonomy_evidence'] = evidence.get(sid, {})
            selections[sid] = row
        return selections, sequences, evidence

    def _refresh_output_state_paths(self) -> None:
        """Rebind persistent Studio state files after the output directory changes."""
        self.jobs = self.out / 'inspections'
        self.jobs.mkdir(parents=True, exist_ok=True)
        self.review_path = self.out / 'marker_review_decisions.tsv'
        self.manual_sequence_selection_path = self.out / 'manual_sequence_selections.tsv'
        self.manual_sequence_selection_history_path = self.out / 'manual_sequence_selection_history.tsv'
        self.manual_sequence_fasta_path = self.out / 'manual_sequence_selections.fasta'
        self.manual_sequence_evidence_path = self.out / 'manual_sequence_taxonomy_evidence.json'
        self.latest_batch_state_path = self.out / 'latest_batch.json'
        self.decisions = _load_review_decisions(self.review_path)
        self.latest_batch_info = self._load_latest_batch_info()
        (self.manual_sequence_selections, self.manual_sequence_sequences,
         self.manual_sequence_evidence) = self._load_manual_sequence_selections()

    def _sample_input_signature(self, sequence_id: str) -> str:
        """Fingerprint the mapped source files and primer/direction assignments for an isolate."""
        records = []
        for row in self.map_rows:
            if str(row.get('sequence_id') or '') != sequence_id:
                continue
            path = Path(str(row.get('file') or '')).expanduser()
            try:
                resolved = str(path.resolve())
                stat = path.stat()
                size, modified = stat.st_size, stat.st_mtime_ns
                digest = hashlib.sha256()
                with path.open('rb') as handle:
                    for chunk in iter(lambda: handle.read(1024 * 1024), b''):
                        digest.update(chunk)
                content_sha256 = digest.hexdigest()
            except OSError:
                resolved, size, modified = str(path), -1, -1
                content_sha256 = ''
            records.append({
                'file': resolved,
                'size': size,
                'modified_ns': modified,
                'content_sha256': content_sha256,
                'primer': str(row.get('primer') or ''),
                'direction': str(row.get('direction') or ''),
            })
        if not records:
            return ''
        serialised = json.dumps(sorted(records, key=lambda item: item['file']), sort_keys=True, separators=(',', ':'))
        return hashlib.sha256(serialised.encode('utf-8')).hexdigest()

    def _latest_batch_job_dir(self) -> Path:
        """Return the most recent completed batch directory, never an arbitrary user path."""
        info = self.latest_batch_info or self._load_latest_batch_info()
        raw = str(info.get('resolved_job_dir') or '').strip()
        if not raw:
            raise ValueError('Process All has not produced a completed batch in this output directory.')
        job_dir = Path(raw).resolve()
        if not _is_within(job_dir, self.jobs):
            raise ValueError('The saved latest-batch location is outside the Sanger Studio inspections directory.')
        for required in ('final_taxonomic_assignments.tsv', 'assembly_report.tsv'):
            if not (job_dir / required).is_file():
                raise ValueError(f'The latest Process All batch is missing {required}; rerun Process All before rebuilding outputs.')
        return job_dir

    def _persist_manual_sequence_selections(self) -> None:
        """Persist the current per-isolate acceptance state and exact sequence records."""
        fields = [
            'sequence_id', 'batch_name', 'candidate_id', 'sequence_type', 'candidate_type',
            'selected_read_ids', 'selected_primers', 'source_files', 'candidate_qc_class',
            'original_assembly_status', 'sequence_length', 'sequence_sha256',
            'input_signature', 'reviewer', 'accepted_at', 'notes', 'taxonomy',
            'assigned_rank', 'taxonomy_status', 'taxonomy_support', 'best_hit',
            'best_identity', 'best_query_coverage', 'best_target_coverage',
            'qualified_hit_count', 'near_best_hit_count', 'taxonomy_error',
            'assignment_confidence', 'assignment_basis', 'best_guess_reason',
            'consensus_taxonomy', 'consensus_assigned_rank', 'consensus_status',
            'taxonomy_support_pct', 'taxonomy_lead_pct_points',
            'best_guess_supporting_reference_count', 'best_guess_reference_count',
        ]
        rows = []
        fasta_records = []
        for sid in sorted(self.manual_sequence_selections):
            record = self.manual_sequence_selections[sid]
            rows.append({field: record.get(field, '') for field in fields})
            sequence = str(record.get('_sequence') or self.manual_sequence_sequences.get(sid) or '')
            if sequence:
                fasta_records.append((sid, sequence))
        _atomic_write_tsv(self.manual_sequence_selection_path, fields, rows)
        _atomic_write_fasta(self.manual_sequence_fasta_path, fasta_records)
        evidence_payload = {
            sid: record.get('_taxonomy_evidence', {})
            for sid, record in self.manual_sequence_selections.items()
        }
        evidence_temp = self.manual_sequence_evidence_path.with_name(
            f'.{self.manual_sequence_evidence_path.name}.{uuid.uuid4().hex}.tmp'
        )
        try:
            evidence_temp.write_text(json.dumps(evidence_payload, indent=2, ensure_ascii=False) + '\n', encoding='utf-8')
            os.replace(evidence_temp, self.manual_sequence_evidence_path)
        finally:
            evidence_temp.unlink(missing_ok=True)

    def choose_and_load_map(self) -> dict:
        selected = _native_dialog('map', initialdir=self.map_path.parent if self.map_path else self.dialog_start)
        if not selected:
            return {'cancelled': True}
        return self.load_map(selected)

    def choose_and_quick_map(self) -> dict:
        selected = _native_dialog('reads', initialdir=self.dialog_start)
        if not selected:
            return {'cancelled': True}
        return self.quick_map(list(selected))

    def choose_output_directory(self) -> dict:
        selected = _native_dialog('output', initialdir=self.out)
        if not selected:
            return {'cancelled': True}
        return self.set_output_directory(selected)

    def _sync_legacy_taxonomy_reference(self) -> None:
        """Keep legacy one-reference attributes aligned with the selected primary database."""
        selected = [item for item in self.taxonomy_databases if item.get('enabled')]
        primary = next((item for item in selected if item.get('primary')), selected[0] if selected else {})
        self.screen_ref = str(primary.get('reference_fasta') or '')
        self.screen_taxa = str(primary.get('taxonomy_table') or '')

    def _reload_saved_taxonomy_databases(self) -> bool:
        """Refresh the saved database selection before a new classification run.

        Sanger Studio can remain open while ``taxonomy_databases.json`` is edited
        outside the application. Reloading this small configuration file avoids
        using a stale in-memory selection. Invalid saved configuration is raised
        explicitly instead of silently falling back to project defaults.
        """
        config_path = Path(getattr(self, 'taxonomy_databases_path', '') or '')
        if not config_path.is_file():
            return False
        try:
            saved_databases = json.loads(config_path.read_text(encoding='utf-8'))
        except (OSError, json.JSONDecodeError) as exc:
            raise ValueError(
                f'Could not read saved Sanger Studio taxonomy configuration: {config_path}: {exc}'
            ) from exc
        if not isinstance(saved_databases, list):
            raise ValueError(
                f'Saved Sanger Studio taxonomy configuration must contain a list: {config_path}'
            )
        self.taxonomy_databases = _normalise_taxonomy_database_entries(saved_databases)
        self._sync_legacy_taxonomy_reference()
        return True

    def selected_taxonomy_databases(self) -> list[dict[str, object]]:
        """Return the current enabled databases, refreshing saved selection first."""
        self._reload_saved_taxonomy_databases()
        configured = list(getattr(self, 'taxonomy_databases', []) or [])
        # Preserve compatibility with callers and older saved Studio state that
        # still set the former single-reference attributes directly.
        if not configured and str(getattr(self, 'screen_ref', '') or '').strip():
            reference = Path(str(self.screen_ref)).expanduser().resolve()
            if reference.is_file():
                taxa_raw = str(getattr(self, 'screen_taxa', '') or '').strip()
                taxa = Path(taxa_raw).expanduser().resolve() if taxa_raw else None
                configured = [{
                    'name': Path(str(reference)).stem or 'GTDB_r232',
                    'reference_fasta': str(reference),
                    'taxonomy_table': str(taxa) if taxa and taxa.is_file() else '',
                    'enabled': True,
                    'primary': True,
                    'source': 'legacy_primary_reference',
                }]
        selected = [dict(item) for item in configured if item.get('enabled')]
        return _normalise_taxonomy_database_entries(selected)

    def set_taxonomy_databases(self, entries: object) -> dict:
        """Save all configured databases and their enabled/disabled selection state."""
        normalised = _normalise_taxonomy_database_entries(entries)
        self.taxonomy_databases = normalised
        self._sync_legacy_taxonomy_reference()
        self.taxonomy_databases_path.parent.mkdir(parents=True, exist_ok=True)
        temporary = self.taxonomy_databases_path.with_name(
            f'.{self.taxonomy_databases_path.name}.{uuid.uuid4().hex}.tmp'
        )
        try:
            temporary.write_text(json.dumps(normalised, indent=2, ensure_ascii=False) + '\n', encoding='utf-8')
            os.replace(temporary, self.taxonomy_databases_path)
        finally:
            temporary.unlink(missing_ok=True)
        return {
            'taxonomy_databases': [dict(item) for item in self.taxonomy_databases],
            'screen_ref': self.screen_ref,
            'screen_taxa': self.screen_taxa,
            'enabled': bool(self.selected_taxonomy_databases()),
            'selected_database_count': len(self.selected_taxonomy_databases()),
        }

    def add_taxonomy_database(self, data: dict) -> dict:
        """Add or update a configured database using the current editor fields."""
        name = str(data.get('name') or '').strip()
        reference = str(data.get('reference_fasta') or data.get('ref') or '').strip()
        taxa = str(data.get('taxonomy_table') or data.get('taxa') or '').strip()
        if not name:
            raise ValueError('Enter a database name before adding it.')
        safe_name = _taxonomy_database_safe_name(name).casefold()
        entries = [item for item in self.taxonomy_databases
                   if _taxonomy_database_safe_name(item.get('name')).casefold() != safe_name]
        entries.append({
            'name': name, 'reference_fasta': reference, 'taxonomy_table': taxa,
            'enabled': bool(data.get('enabled', True)), 'primary': bool(data.get('primary', not any(item.get('primary') and item.get('enabled') for item in entries))), 'source': 'user',
        })
        return self.set_taxonomy_databases(entries)

    def set_taxonomy_screen(self, screen_ref: str | Path | None, screen_taxa: str | Path | None = None) -> dict:
        """Backward-compatible setter for the first/primary taxonomy database."""
        reference_text = str(screen_ref or '').strip()
        taxa_text = str(screen_taxa or '').strip()
        reference = Path(reference_text).expanduser().resolve() if reference_text else None
        taxa = Path(taxa_text).expanduser().resolve() if taxa_text else None
        if reference_text and (reference is None or not reference.is_file()):
            raise ValueError(f'Taxonomy reference FASTA does not exist: {reference_text}')
        if taxa_text and (taxa is None or not taxa.is_file()):
            raise ValueError(f'Taxonomy mapping file does not exist: {taxa_text}')
        if not reference and taxa:
            raise ValueError('Select a taxonomy reference FASTA before supplying a taxonomy mapping file.')
        if reference:
            name = str(self.taxonomy_databases[0].get('name') if self.taxonomy_databases else '') or 'GTDB_r232'
            existing = [item for item in self.taxonomy_databases if _taxonomy_database_safe_name(item.get('name')).casefold() != _taxonomy_database_safe_name(name).casefold()]
            existing.insert(0, {
                'name': name, 'reference_fasta': str(reference),
                'taxonomy_table': str(taxa) if taxa else '', 'enabled': True, 'primary': True,
                'source': 'legacy_primary_editor',
            })
            self.taxonomy_databases = _normalise_taxonomy_database_entries(existing)
            self._sync_legacy_taxonomy_reference()
            self.taxonomy_databases_path.parent.mkdir(parents=True, exist_ok=True)
            self.taxonomy_databases_path.write_text(
                json.dumps(self.taxonomy_databases, indent=2, ensure_ascii=False) + '\n', encoding='utf-8',
            )
        return {
            'screen_ref': self.screen_ref,
            'screen_taxa': self.screen_taxa,
            'enabled': bool(self.selected_taxonomy_databases()),
            'taxonomy_databases': [dict(item) for item in self.taxonomy_databases],
            'selected_database_count': len(self.selected_taxonomy_databases()),
        }

    def choose_taxonomy_reference(self) -> dict:
        start = Path(self.screen_ref).parent if self.screen_ref else self.root
        selected = _native_dialog('taxonomy_ref', initialdir=start)
        if not selected:
            return {'cancelled': True}
        return self.set_taxonomy_screen(selected, self.screen_taxa)

    def choose_taxonomy_table(self) -> dict:
        start = Path(self.screen_taxa).parent if self.screen_taxa else (
            Path(self.screen_ref).parent if self.screen_ref else self.root
        )
        selected = _native_dialog('taxonomy_taxa', initialdir=start)
        if not selected:
            return {'cancelled': True}
        return self.set_taxonomy_screen(self.screen_ref, selected)

    def choose_and_load_input_folder(self) -> dict:
        """Choose a directory and automatically detect cohort, sample-map, or AB1/ABI input."""
        selected = _native_dialog('input_folder', initialdir=self.dialog_start)
        if not selected:
            return {'cancelled': True}
        return self.load_input_directory(selected)

    def choose_and_load_cohort_folder(self) -> dict:
        """Backward-compatible alias for the generic input-folder picker."""
        return self.choose_and_load_input_folder()

    def choose_and_load_onboarding_output(self) -> dict:
        """Backward-compatible alias for the generic input-folder picker."""
        return self.choose_and_load_input_folder()

    def save_browser_uploads(self, purpose: str, files: list[tuple[str, bytes]]) -> list[str]:
        """Store browser-selected files safely, preserving relative folder paths."""
        import re
        if purpose not in {'reads', 'folder', 'map', 'primer_workbook', 'review', 'taxonomy_ref', 'taxonomy_taxa'}:
            raise ValueError('Unsupported browser upload purpose.')
        root = (self.out / 'browser_uploads' / purpose).resolve()
        if purpose == 'folder' and root.exists():
            import shutil
            shutil.rmtree(root)
        root.mkdir(parents=True, exist_ok=True)
        saved = []
        for name, content in files:
            if not content:
                continue
            # webkitRelativePath is relative; strip unsafe path components and reject traversal.
            raw = str(name or '').replace('\\', '/')
            parts = [part for part in raw.split('/') if part not in {'', '.', '..'}]
            if not parts:
                continue
            safe_parts = [re.sub(r'[^A-Za-z0-9._ -]', '_', part) for part in parts]
            destination = (root.joinpath(*safe_parts)).resolve()
            if not _is_within(destination, root):
                raise ValueError('Upload path escaped the upload staging directory.')
            destination.parent.mkdir(parents=True, exist_ok=True)
            destination.write_bytes(content)
            saved.append(str(destination))
        if not saved:
            raise ValueError('No files were uploaded.')
        return saved

    def load_browser_uploads(self, purpose: str, files: list[tuple[str, bytes]]) -> dict:
        """Load browser uploads for a selected input type."""
        saved = self.save_browser_uploads(purpose, files)
        if purpose == 'reads':
            paths = [p for p in saved if Path(p).suffix.lower() in _READ_EXTENSIONS]
            if not paths:
                raise ValueError('No .ab1 or .abi chromatograms were included in the selection.')
            return self.quick_map(paths)
        if purpose == 'folder':
            staged = (self.out / 'browser_uploads' / 'folder').resolve()
            return self.load_input_directory(staged)
        if purpose == 'map':
            path = next((p for p in saved if Path(p).suffix.lower() in _MAP_EXTENSIONS), None)
            if not path:
                raise ValueError('Select a TSV, CSV or TXT sample map.')
            return self.load_map(path)
        if purpose == 'primer_workbook':
            path = next((p for p in saved if Path(p).suffix.lower() in {'.xlsx', '.xlsm'}), None)
            if not path:
                raise ValueError('Select a primer-mapping Excel workbook (.xlsx or .xlsm).')
            return self.load_primer_workbook(path)
        if purpose == 'review':
            path = next((p for p in saved if Path(p).suffix.lower() in _MAP_EXTENSIONS), None)
            if not path:
                raise ValueError('Select a TSV, CSV or TXT marker-review file.')
            return self.load_marker_review(path)
        if purpose == 'taxonomy_ref':
            path = next((p for p in saved if Path(p).suffix.lower() in {'.fasta', '.fa', '.fna', '.fas', '.gz'}), None)
            if not path:
                raise ValueError('Select a FASTA reference file.')
            return {'selected_reference_fasta': path}
        if purpose == 'taxonomy_taxa':
            path = next((p for p in saved if Path(p).suffix.lower() in _MAP_EXTENSIONS | {'.gz'}), None)
            if not path:
                raise ValueError('Select a taxonomy mapping table.')
            return {'selected_taxonomy_table': path}
        raise ValueError('Unsupported upload purpose.')

    def load_uploaded_ab1_zip(self, archive_bytes: bytes, filename: str = 'sanger_reads.zip') -> dict:
        """Safely extract AB1/ABI files from a browser-uploaded ZIP and load them."""
        import io
        import shutil

        if not archive_bytes:
            raise ValueError('The uploaded ZIP file is empty.')
        if len(archive_bytes) > 500 * 1024 * 1024:
            raise ValueError('ZIP upload exceeds the 500 MB limit.')
        if not str(filename or '').lower().endswith('.zip'):
            raise ValueError('Please upload a .zip archive.')

        upload_root = self.out / 'input_uploads'
        upload_root.mkdir(parents=True, exist_ok=True)
        destination = upload_root / uuid.uuid4().hex
        destination.mkdir(parents=True, exist_ok=False)
        extracted_bytes = 0
        extracted_count = 0
        try:
            with zipfile.ZipFile(io.BytesIO(archive_bytes), 'r') as archive:
                members = archive.infolist()
                if len(members) > 20000:
                    raise ValueError('ZIP contains too many entries (maximum 20,000).')
                for member in members:
                    if member.is_dir():
                        continue
                    name = member.filename.replace('\\\\', '/')
                    parts = [part for part in name.split('/') if part not in {'', '.'}]
                    if not parts or any(part == '..' for part in parts):
                        raise ValueError(f'Unsafe path in ZIP archive: {member.filename!r}')
                    if Path(parts[-1]).suffix.lower() not in _READ_EXTENSIONS:
                        continue
                    extracted_bytes += int(member.file_size)
                    if extracted_bytes > 2 * 1024 * 1024 * 1024:
                        raise ValueError('Uncompressed chromatogram data exceeds the 2 GB limit.')
                    target = destination.joinpath(*parts)
                    target.parent.mkdir(parents=True, exist_ok=True)
                    with archive.open(member, 'r') as source, open(target, 'wb') as output:
                        while True:
                            chunk = source.read(1024 * 1024)
                            if not chunk:
                                break
                            output.write(chunk)
                    extracted_count += 1
                    if extracted_count > 20000:
                        raise ValueError('ZIP contains too many AB1/ABI files (maximum 20,000).')
            if not extracted_count:
                raise ValueError('No .ab1 or .abi chromatogram files were found in the ZIP archive.')
            result = self.load_input_directory(destination)
            result['input_kind'] = 'raw_chromatograms'
            result['uploaded_archive'] = Path(filename).name
            result['status_message'] = (
                f'Loaded {result.get("read_count", extracted_count)} AB1/ABI read(s) from '
                f'{Path(filename).name}. Check inferred isolate IDs, primers and directions before processing.'
            )
            return result
        except Exception:
            shutil.rmtree(destination, ignore_errors=True)
            raise

    def load_input_directory(self, path: str | Path) -> dict:
        """Detect and load the best Sanger input route in a selected directory.

        Priority:
          1. Assistant cohort/Paper Trail pair (read maps plus cached taxonomy).
          2. One or more normalised read maps without taxonomy.
          3. One or more standalone sample maps.
          4. Raw AB1/ABI chromatograms, converted to a quick map.

        No Assistant cohort mode or cached taxonomy is required.
        """
        selected = _normalise_input_directory(path)
        self.primer_mapping_manifest = {}
        taxonomy_paths = _discover_taxonomy_tables(selected)
        normalised_maps = _discover_normalised_maps(selected)

        # A complete pre-screened cohort has priority, so map/taxonomy pairing
        # remains dataset-aware and is validated by the existing cohort loader.
        if taxonomy_paths:
            result = self.load_onboarding_output(selected)
            result.update({
                'input_kind': 'assistant_cohort',
                'input_directory': str(selected),
                'status_message': (
                    f'Assistant cohort detected: loaded {result.get("isolate_count", 0)} isolates, '
                    f'{result.get("mapped_read_count", 0)} reads and pre-screened taxonomy from '
                    f'{result.get("partner_count", 0)} paired partner dataset(s).'
                ),
            })
            return result

        # An Assistant-style read map can also be used without the cohort
        # taxonomy stage. This is a legitimate standalone route and remains
        # NOT_SCREENED until core-classifier screening is deliberately requested.
        if normalised_maps:
            rows, source_paths = _combine_normalised_read_maps(normalised_maps)
            with self.lock:
                self.onboarding_taxonomy = None
                self.pre_screen_taxonomy_by_isolate = {}
                self.map_rows = [dict(row) for row in rows]
                self.map_path = Path(source_paths[0]).resolve() if len(source_paths) == 1 else None
                self.dialog_start = selected
                self.input_source = 'normalised_read_map_without_taxonomy'
                self.input_directory = str(selected)
                self.input_files = source_paths
            samples = _samples_from_rows(self.map_rows)
            return {
                'cancelled': False, 'input_kind': 'normalised_read_map',
                'input_directory': str(selected), 'path': str(self.map_path) if self.map_path else '',
                'map_paths': source_paths, 'samples': samples, 'read_count': len(rows),
                'taxonomy_loaded': False, 'taxonomy_status': 'NOT_SCREENED',
                'onboarding_taxonomy': self.onboarding_taxonomy_state(),
                'status_message': (
                    f'Loaded {len(samples)} isolates and {len(rows)} reads from '
                    f'{len(source_paths)} normalised read map(s). No pre-screened taxonomy was found '
                    '(NOT_SCREENED); select taxonomy databases to enable optional core-classifier screening.'
                ),
            }

        standalone_maps = _discover_standalone_maps(selected)
        if standalone_maps:
            rows, source_paths = _combine_standalone_sample_maps(standalone_maps)
            with self.lock:
                self.onboarding_taxonomy = None
                self.pre_screen_taxonomy_by_isolate = {}
                self.map_rows = [dict(row) for row in rows]
                self.map_path = Path(source_paths[0]).resolve() if len(source_paths) == 1 else None
                self.dialog_start = selected
                self.input_source = 'standalone_sample_map'
                self.input_directory = str(selected)
                self.input_files = source_paths
            samples = _samples_from_rows(self.map_rows)
            return {
                'cancelled': False, 'input_kind': 'standalone_sample_map',
                'input_directory': str(selected), 'path': str(self.map_path) if self.map_path else '',
                'map_paths': source_paths, 'samples': samples, 'read_count': len(rows),
                'taxonomy_loaded': False, 'taxonomy_status': 'NOT_SCREENED',
                'onboarding_taxonomy': self.onboarding_taxonomy_state(),
                'status_message': (
                    f'Loaded {len(samples)} isolates and {len(rows)} reads from '
                    f'{len(source_paths)} standalone sample map(s). No Assistant onboarding taxonomy '
                    'was found (NOT_SCREENED); optional VSEARCH can be configured below.'
                ),
            }

        chromatograms = sorted(_iter_input_files(selected, {'.ab1', '.abi'}))
        if chromatograms:
            result = self.quick_map([str(item) for item in chromatograms])
            self.input_source = 'raw_chromatogram_directory'
            self.input_directory = str(selected)
            self.input_files = [str(item) for item in chromatograms]
            result.update({
                'cancelled': False, 'input_kind': 'raw_chromatograms',
                'input_directory': str(selected), 'taxonomy_loaded': False,
                'taxonomy_status': 'NOT_SCREENED',
                'status_message': (
                    f'No Assistant cohort or sample map was found. Created a quick map from '
                    f'{len(chromatograms)} AB1/ABI file(s) across {len(result.get("samples", []))} isolates. '
                    'Review inferred isolate IDs, primers and directions. Taxonomy is NOT_SCREENED; '
                    'select taxonomy databases to enable optional core-classifier screening.'
                ),
            })
            return result

        raise ValueError(
            f'No recognised Sanger inputs were found beneath {selected}. Expected one of: '
            'an Assistant *_onboarding/*_paper_trail structure, normalised_read_map.tsv, '
            'a standalone TSV/CSV/TXT sample map with isolate and read-file columns, '
            'or AB1/ABI chromatograms.'
        )

    def load_onboarding_output(self, path: str | Path) -> dict:
        """Load pre-screened read taxonomy once from an Assistant output folder."""
        loaded = _load_onboarding_taxonomy(path)
        with self.lock:
            self.onboarding_taxonomy = loaded
            self.input_source = 'assistant_cohort'
            self.input_directory = str(Path(path).expanduser().resolve())
            self.input_files = list(loaded.get('loaded_files') or [])
            # The normalised onboarding map is also a valid Studio read map.
            # Populate it without rejecting records whose AB1 path is currently
            # unavailable; the sample list will mark missing files, while the
            # read-ID/taxonomy relationship remains available for review.
            self.map_rows = [dict(row) for row in (loaded.get('map_rows') or [])]
            map_paths = list(loaded.get('map_paths') or [])
            self.map_path = Path(map_paths[0]).resolve() if len(map_paths) == 1 else None
            self.dialog_start = Path(self.map_path).parent if self.map_path else Path(loaded['root'])
            self.pre_screen_taxonomy_by_isolate = {}
            for sequence_id, read_ids in (loaded.get('read_ids_by_sequence') or {}).items():
                rows = [
                    loaded.get('taxonomy_by_read', {}).get(read_id, {})
                    for read_id in read_ids
                    if loaded.get('taxonomy_by_read', {}).get(read_id)
                ]
                comparison = _derive_read_taxonomy_comparison(rows)
                self.pre_screen_taxonomy_by_isolate[sequence_id] = {
                    'TaxonomyConcordance': comparison['status'],
                    'TaxonomyComparedRank': comparison['compared_rank'],
                    'ReadTaxonomyAssignments': comparison['assignments'],
                    'Reason': comparison['reason'],
                    'ReadIDs': ';'.join(read_ids),
                }
            # Reuse the recorded reference path for optional re-screening only.
            # Loading/displaying cached assignments never opens the GTDB FASTA.
            policy_rows = loaded.get('policy_rows') or []
            if policy_rows:
                policy = policy_rows[0]
                reference_path = str(_row_get(policy, ('referencefasta', 'reference_fasta')) or '').strip()
                taxa_path = str(_row_get(policy, ('taxonomyfile', 'taxonomy_file')) or '').strip()
                if reference_path and Path(reference_path).is_file():
                    self.screen_ref = str(Path(reference_path).resolve())
                if taxa_path and taxa_path.lower() not in {'reference fasta headers', 'none', 'na'} and Path(taxa_path).is_file():
                    self.screen_taxa = str(Path(taxa_path).resolve())
                elif taxa_path.lower() == 'reference fasta headers':
                    self.screen_taxa = ''
        result = self.onboarding_taxonomy_state()
        result.update({
            'input_kind': 'assistant_cohort',
            'onboarding_taxonomy': self.onboarding_taxonomy_state(),
            'input_directory': str(Path(path).expanduser().resolve()),
            'path': str(self.map_path) if self.map_path else '',
            'samples': _samples_from_rows(self.map_rows),
            'primer_mapping': self.primer_mapping_manifest,
            'read_count': len(self.map_rows),
            'taxonomy_loaded': True,
            'taxonomy_status': 'PRE_SCREENED_ONBOARDING',
        })
        return result

    # Backwards-compatible plural spelling used by earlier Studio development
    # builds and by saved local workflows.
    def load_onboarding_outputs(self, path: str | Path) -> dict:
        return self.load_onboarding_output(path)

    def _attach_prescreened_taxonomy(self, inspection: dict, sequence_id: str, output: dict) -> dict:
        """Attach cached onboarding assignments and verify trimmed-sequence freshness."""
        if not self.onboarding_taxonomy:
            return inspection
        job_value = output.get('job_dir') or output.get('_job_dir')
        job_dir = Path(job_value) if job_value else None
        return _attach_pre_screened_taxonomy(
            inspection,
            sequence_id,
            job_dir,
            self.out,
            self.onboarding_taxonomy,
            current_trimmed_fasta=output.get('trimmed_fasta'),
        )

    def onboarding_taxonomy_state(self) -> dict:
        loaded = self.onboarding_taxonomy
        if not loaded:
            return {
                'loaded': False, 'root': '', 'read_count': 0, 'taxonomy_read_count': 0,
                'hit_count': 0, 'isolate_count': 0, 'status': 'NOT_SCREENED',
                'message': (
                    'No pre-screened taxonomy is loaded. This is expected for standalone Sanger runs; '
                    'taxonomy can remain NOT_SCREENED or be generated with the core BranchManager classifier.'
                ),
            }
        return {
            'loaded': True,
            'root': str(loaded.get('root') or ''),
            'read_count': int(loaded.get('read_count') or 0),
            'taxonomy_read_count': int(loaded.get('taxonomy_read_count') or 0),
            'hit_count': int(loaded.get('hit_count') or 0),
            'taxonomy_hit_count': int(loaded.get('hit_count') or 0),
            'isolate_count': int(loaded.get('isolate_count') or 0),
            'mapped_read_count': int(loaded.get('read_count') or 0),
            'map_loaded': bool(self.map_rows),
            'map_path': str(self.map_path) if self.map_path else '',
            'input_source': self.input_source,
            'input_directory': self.input_directory,
            'input_files': list(self.input_files),
            'samples': _samples_from_rows(self.map_rows),
            'map_paths': list(loaded.get('map_paths') or []),
            'taxonomy_paths': list(loaded.get('taxonomy_paths') or []),
            'partner_count': len(loaded.get('map_paths') or []),
            'partner_names': list(loaded.get('partner_names') or []),
            'message': (
                f'Loaded {len(loaded.get("map_paths") or [])} paired onboarding/Paper Trail dataset(s). '
                'Read maps and pre-screened taxonomy are available together; routine inspections will use these cached results unless fresh core-classifier screening is explicitly requested.'
            ),
        }

    def choose_and_load_marker_review(self) -> dict:
        selected = _native_dialog('review', initialdir=self.marker_review_source.parent if self.marker_review_source else self.dialog_start)
        if not selected:
            return {'cancelled': True}
        return self.load_marker_review(selected)

    def set_output_directory(self, path: str | Path) -> dict:
        resolved = Path(path).expanduser().resolve()
        if not resolved.exists() or not resolved.is_dir():
            raise ValueError(f'Output directory does not exist or is not a directory: {resolved}')
        with self.lock:
            self.out = resolved
            self._refresh_output_state_paths()
        latest_batch_name = str(self.latest_batch_info.get('batch_name') or '')
        latest_selections = [
            {key: value for key, value in row.items() if not str(key).startswith('_')}
            for _, row in sorted(self.manual_sequence_selections.items())
            if str(row.get('batch_name') or '') == latest_batch_name
        ]
        return {
            'out': str(self.out),
            'marker_review_output': str(self.out / self.marker_review_output_name),
            'latest_batch_available': bool(self.latest_batch_info),
            'latest_batch_name': latest_batch_name,
            'manual_sequence_selection_count': len(latest_selections),
            'manual_sequence_selections': latest_selections,
        }

    def load_primer_workbook(self, path: str | Path) -> dict:
        """Resolve a partner primer-mapping workbook against the loaded AB1 directory.

        Workbook filenames are matched exactly first. A conservative O/0
        normalisation is used only when it identifies exactly one AB1 file;
        that decision is retained in the mapping manifest.
        """
        from openpyxl import load_workbook

        workbook_path = Path(path).expanduser().resolve()
        if not workbook_path.is_file() or workbook_path.suffix.lower() not in {'.xlsx', '.xlsm'}:
            raise ValueError(f'Primer mapping workbook does not exist or is not Excel: {workbook_path}')
        read_root = Path(self.input_directory).expanduser().resolve() if self.input_directory else None
        if not read_root or not read_root.is_dir():
            raise ValueError('Load the directory containing the AB1/ABI files before loading the primer workbook.')

        read_files = sorted(
            (p.resolve() for p in read_root.rglob('*') if p.is_file() and p.suffix.lower() in _READ_EXTENSIONS),
            key=lambda p: str(p).lower(),
        )
        if not read_files:
            raise ValueError(f'No AB1/ABI files were found under {read_root}')

        exact = {}
        normalised = {}
        for read_path in read_files:
            exact.setdefault(read_path.stem.casefold(), []).append(read_path)
            key = read_path.stem.casefold().replace('o', '0')
            normalised.setdefault(key, []).append(read_path)

        book = load_workbook(workbook_path, read_only=True, data_only=True)
        try:
            sheet = book['Primer file mapping'] if 'Primer file mapping' in book.sheetnames else book.active
            values = list(sheet.iter_rows(values_only=True))
        finally:
            book.close()
        if not values:
            raise ValueError('The primer mapping workbook is empty.')

        header_idx = None
        for idx, row in enumerate(values[:10]):
            headers = [str(v or '').strip() for v in row]
            if headers and 'partner culture collection isolate id' in ' '.join(headers).casefold():
                header_idx = idx
                break
        if header_idx is None:
            raise ValueError("Could not find the 'Partner culture collection isolate ID' header in the workbook.")

        headers = [str(v or '').replace('\n', ' ').strip() for v in values[header_idx]]
        id_col = next((i for i, h in enumerate(headers)
                       if 'partner culture collection isolate id' in h.casefold()), None)
        if id_col is None:
            raise ValueError('Primer workbook has no isolate ID column.')

        rows = []
        unmatched = []
        ambiguous = []
        used_files = set()
        match_counts = {'EXACT': 0, 'O_ZERO_NORMALISED': 0}
        for excel_row, cells in enumerate(values[header_idx + 1:], start=header_idx + 2):
            isolate_id = str(cells[id_col] or '').strip() if id_col < len(cells) else ''
            if (not isolate_id or isolate_id.casefold() in {'nan', 'none'}
                    or 'ensure that the id' in isolate_id.casefold()):
                continue
            for col_idx, header in enumerate(headers):
                if col_idx == id_col or col_idx >= len(cells):
                    continue
                raw_stem = str(cells[col_idx] or '').strip()
                if not raw_stem or raw_stem.casefold() in {'nan', 'none'}:
                    continue
                match = re.search(r'\(([^()]*)\)\s*$', header)
                primer = match.group(1).strip() if match else ''
                key = Path(raw_stem).stem.casefold()
                candidates = exact.get(key, [])
                method = 'EXACT'
                if not candidates:
                    candidates = normalised.get(key.replace('o', '0'), [])
                    method = 'O_ZERO_NORMALISED'
                if len(candidates) != 1:
                    detail = {'excel_row': excel_row, 'sequence_id': isolate_id,
                              'primer': primer, 'workbook_filename': raw_stem,
                              'candidate_count': len(candidates)}
                    (ambiguous if candidates else unmatched).append(detail)
                    continue
                read_path = candidates[0]
                if read_path in used_files:
                    raise ValueError(
                        f'Workbook maps chromatogram {read_path.name} more than once. '
                        'Resolve the duplicate mapping in the Excel workbook before processing.'
                    )
                used_files.add(read_path)
                direction_match = re.search(r'([FR])$', primer, re.IGNORECASE)
                direction = ('forward' if direction_match.group(1).upper() == 'F'
                             else 'reverse' if direction_match else '')
                rows.append({
                    'sequence_id': isolate_id,
                    'file': str(read_path),
                    'primer': primer,
                    'direction': direction,
                    'processing_mode': 'assemble',
                    'dataset': 'SangerStudio',
                    'partner_id': '',
                    'filename_match_method': method,
                    'workbook_filename': raw_stem,
                })
                match_counts[method] = match_counts.get(method, 0) + 1

        if not rows:
            raise ValueError('No workbook entries could be matched to chromatograms in the loaded directory.')
        grouped = {}
        for row in rows:
            grouped.setdefault(row['sequence_id'], []).append(row)
        for group in grouped.values():
            for row in group:
                row['processing_mode'] = 'assemble' if len(group) > 1 else 'best_read'

        self.map_path = workbook_path
        self.map_rows = rows
        self.onboarding_taxonomy = None
        self.pre_screen_taxonomy_by_isolate = {}
        self.input_source = 'primer_workbook_and_ab1_directory'
        self.input_files = [str(workbook_path), *[str(p) for p in read_files]]
        self.primer_mapping_manifest = {
            'workbook': str(workbook_path),
            'read_directory': str(read_root),
            'mapped_isolate_count': len(grouped),
            'mapped_read_count': len(rows),
            'unmapped_ab1_files': [str(p) for p in read_files if p not in used_files],
            'unmatched_workbook_entries': unmatched,
            'ambiguous_workbook_entries': ambiguous,
            'filename_match_counts': match_counts,
        }
        return {
            'path': str(workbook_path),
            'samples': _samples_from_rows(rows),
            'read_count': len(rows),
            'input_kind': 'primer_workbook_and_ab1_directory',
            'taxonomy_loaded': False,
            'taxonomy_status': 'NOT_SCREENED',
            'primer_mapping': self.primer_mapping_manifest,
            'status_message': (
                f"Loaded {len(grouped)} isolate(s) and mapped {len(rows)} AB1 read(s) "
                f"from the primer workbook ({match_counts.get('EXACT', 0)} exact; "
                f"{match_counts.get('O_ZERO_NORMALISED', 0)} O/0-normalised). "
                f"{len(self.primer_mapping_manifest['unmapped_ab1_files'])} AB1 file(s) were not listed in the workbook."
            ),
        }

    def load_map(self, path: str | Path) -> dict:
        resolved = Path(path).expanduser().resolve()
        rows = _read_map(resolved)
        self.map_path = resolved
        self.map_rows = rows
        self.primer_mapping_manifest = {}
        self.onboarding_taxonomy = None
        self.pre_screen_taxonomy_by_isolate = {}
        self.input_source = 'standalone_sample_map'
        self.input_directory = str(resolved.parent)
        self.input_files = [str(resolved)]
        self.dialog_start = resolved.parent
        return {
            'path': str(resolved), 'samples': _samples_from_rows(rows), 'read_count': len(rows),
            'input_kind': 'standalone_sample_map', 'taxonomy_loaded': False,
            'taxonomy_status': 'NOT_SCREENED', 'onboarding_taxonomy': self.onboarding_taxonomy_state(),
            'status_message': 'Standalone sample map loaded. No pre-screened taxonomy is available (NOT_SCREENED).',
        }

    def load_marker_review(self, path: str | Path) -> dict:
        source = Path(path).expanduser().resolve()
        fields, rows = _read_table_with_fields(source)
        required = {'sequence_id', 'decision', 'review_type', 'qc_class'}
        missing = sorted(required - {str(field).strip().lower() for field in fields})
        if missing:
            raise ValueError(
                'This is not a cohort marker review template. Missing columns: ' + ', '.join(missing)
            )
        seen = set()
        normalised = []
        for line, row in enumerate(rows, start=2):
            sid = _row_get(row, ('sequence_id',))
            if not sid:
                continue
            if sid in seen:
                raise ValueError(f'Duplicate sequence_id {sid!r} in marker review file (around line {line})')
            seen.add(sid)
            row['sequence_id'] = sid
            candidate_value = _row_get(row, ('candidate_fasta', 'fasta', 'sequence_fasta'))
            if candidate_value:
                candidate_path = Path(candidate_value).expanduser()
                if not candidate_path.is_absolute():
                    candidate_path = source.parent / candidate_path
                row['candidate_fasta'] = str(candidate_path.resolve())
            qc = str(_row_get(row, ('qc_class',))).upper()
            fallback_options = _parse_fallback_read_options(row.get('fallback_read_options'))
            row['fallback_read_options_list'] = fallback_options
            option_ids = {str(option.get('read_id') or '') for option in fallback_options}
            recommended_id = str(row.get('recommended_read_id') or (fallback_options[0].get('read_id') if fallback_options else '')).strip()
            selected_id = str(row.get('selected_read_id') or '').strip()
            selection_source = str(row.get('read_selection_source') or '').strip().upper()
            if selected_id and (selection_source != 'MANUAL' or selected_id not in option_ids):
                selected_id = ''
                selection_source = ''
            if not selected_id and recommended_id and option_ids:
                selected_id = recommended_id
                selection_source = 'AUTO_LONGEST_USABLE_READ'
            row['recommended_read_id'] = recommended_id
            row['selected_read_id'] = selected_id
            row['read_selection_source'] = selection_source
            decisions, eligible = _review_decision_options(row)
            if qc == 'FAIL_QC':
                # Upgrade stale saved review TSVs generated before the human
                # override policy. A positive candidate length is sufficient to
                # restore approval eligibility; Assistant resume still validates
                # the candidate FASTA independently.
                row['eligible_for_manual_acceptance'] = 'yes' if eligible else 'no'
                if eligible and 'manual_acceptance_basis' in row:
                    row['manual_acceptance_basis'] = 'HUMAN_REVIEW_OVERRIDE'
            row['allowed_decisions'] = '|'.join(decisions)
            row['_allowed_decisions'] = decisions
            row['_review_eligible'] = eligible
            row['_original_decision'] = str(row.get('decision') or '').strip().upper()
            normalised.append(row)
        if not normalised:
            raise ValueError(
                'Marker review file contains no sequence records. The file has a valid header but no review rows; '
                'check that Assistant PREPARE produced a populated cohort_marker_review_template.tsv, then rerun PREPARE.'
            )
        self.marker_review_source = source
        self.marker_review_fields = fields
        self.marker_review_rows = normalised
        self.dialog_start = source.parent
        review_state = self.marker_review_state()
        # Review-first cohort workflow: discover cohort manifest and load mapped AB1s
        # without prompting the user to manually browse for chromatograms.
        manifest_path, cohort_root = _discover_cohort_manifest_for_review(source)
        auto_load_status = 'No cohort manifest discovered; review loaded without reads.'
        if manifest_path:
            try:
                manifest_entries = _read_cohort_manifest_for_review(manifest_path, normalised)
                maps = [entry['sample_map'] for entry in manifest_entries]
                read_dirs = {entry['sample_map']: entry['read_dir'] for entry in manifest_entries if entry.get('read_dir')}
                if maps:
                    rows, source_paths = _combine_standalone_sample_maps(maps, read_dirs)
                    with self.lock:
                        self.map_rows = [dict(row) for row in rows]
                        self.map_path = maps[0] if len(maps) == 1 else None
                        self.input_source = 'cohort_manifest'
                        self.input_directory = str(cohort_root)
                        self.input_files = source_paths
                        self.onboarding_taxonomy = None
                        self.pre_screen_taxonomy_by_isolate = {}
                    samples = _samples_from_rows(rows)
                    review_state.update({
                        'samples': samples, 'read_count': len(rows), 'input_kind': 'standalone_sample_map',
                        'path': str(self.map_path) if self.map_path else '', 'map_paths': source_paths,
                        'taxonomy_loaded': False, 'taxonomy_status': 'NOT_SCREENED',
                        'onboarding_taxonomy': self.onboarding_taxonomy_state(),
                        'status_message': f'Automatically loaded {len(samples)} isolate(s) and {len(rows)} read(s) from {len(source_paths)} cohort manifest map(s).',
                        'auto_loaded_from_manifest': True,
                    })
                    auto_load_status = review_state['status_message']
                else:
                    auto_load_status = 'Cohort manifest found, but no matching Sanger sample maps were listed for review partner/dataset values.'
            except Exception as exc:
                auto_load_status = f'Cohort manifest was found, but automatic read loading failed: {exc}'
        review_state['auto_load_status'] = auto_load_status
        return review_state

    def marker_review_state(self) -> dict:
        rows = []
        decided = 0
        for source_row in self.marker_review_rows:
            row = {key: value for key, value in source_row.items() if not key.startswith('_')}
            row['allowed_decisions_list'] = list(source_row.get('_allowed_decisions') or [])
            if str(row.get('decision') or '').strip():
                decided += 1
            rows.append(row)
        return {
            'source': str(self.marker_review_source) if self.marker_review_source else '',
            'output': str(self.out / self.marker_review_output_name),
            'total': len(rows),
            'decided': decided,
            'rows': rows,
        }

    def save_marker_review(self, data: dict) -> dict:
        """Validate and persist a complete review atomically.

        Work on a deep copy so an invalid row cannot partially mutate the
        in-memory review. The TSV is replaced only after every row validates
        and the temporary file has been written successfully.
        """
        if not isinstance(data, dict):
            raise ValueError('Invalid save request: expected a JSON object.')
        submitted = data.get('rows') or []
        if not isinstance(submitted, list):
            raise ValueError('Invalid save request: rows must be a list.')
        reviewer_default = str(data.get('reviewer') or '').strip()
        updates = {}
        for index, item in enumerate(submitted, start=1):
            if not isinstance(item, dict):
                raise ValueError(f'Invalid review row at submitted position {index}: expected an object.')
            sid = str(item.get('sequence_id') or '').strip()
            if not sid:
                raise ValueError(f'Invalid review row at submitted position {index}: sequence_id is missing.')
            if sid in updates:
                raise ValueError(f'Duplicate submitted review decision for {sid}')
            updates[sid] = item

        today = datetime.now().astimezone().date().isoformat()
        with self.lock:
            working_rows = copy.deepcopy(self.marker_review_rows)
            row_lookup = {str(row.get('sequence_id')): row for row in working_rows}
            unknown = sorted(set(updates) - set(row_lookup))
            if unknown:
                raise ValueError(
                    'Review contains sequence IDs not present in the attached template: '
                    + ', '.join(unknown[:10])
                )

            for sid, item in updates.items():
                row = row_lookup[sid]
                decision = str(item.get('decision') or '').strip().upper()
                reviewer = str(item.get('reviewer') or reviewer_default or row.get('reviewer') or '').strip()
                raw_notes = item.get('notes')
                notes = str(raw_notes if raw_notes is not None else (row.get('notes') or '')).strip()
                manual_selection_changed = False
                candidate_selection_changed = False

                # Persist the explicit retained assembly/read candidate separately
                # from the legacy individual-read fallback selector.
                selected_candidate_id = str(item.get('selected_candidate_id') or '').strip()
                if selected_candidate_id:
                    previous_candidate_id = str(row.get('selected_candidate_id') or '').strip()
                    candidate_selection_changed = previous_candidate_id != selected_candidate_id
                    if candidate_selection_changed:
                        # Only a newly changed selection must be validated against
                        # the current inspection. An unchanged candidate imported
                        # from a saved review is historical evidence and should be
                        # retained across Studio sessions without requiring that
                        # the candidate be regenerated in this session.
                        inspection_for_candidate = self.last_inspection.get(sid)
                        # Assemblies and individual-read fallback candidates are
                        # stored separately in an inspection. Validate against both;
                        # otherwise valid fallback selections are falsely reported stale.
                        inspection = inspection_for_candidate or {}
                        valid_candidates = list(inspection.get('assembly_candidates') or [])
                        fallback_options = _parse_fallback_read_options(inspection.get('fallback_read_options'))
                        candidate = next((c for c in valid_candidates if str(c.get('CandidateID') or '').strip() == selected_candidate_id), None)
                        fallback = next((c for c in fallback_options if str(c.get('read_id') or '').strip() == selected_candidate_id), None)
                        if candidate is None and fallback is None:
                            raise ValueError(
                                f'{sid}: newly selected candidate {selected_candidate_id!r} is not in the latest inspection '
                                '(neither an assembly candidate nor an individual-read fallback). '
                                'Re-inspect this isolate and select a candidate from the current results.'
                            )
                        if candidate is not None:
                            read_ids = [x.strip() for x in str(candidate.get('ReadIDs') or '').split(';') if x.strip()]
                            row['selected_candidate_type'] = 'INDIVIDUAL_READ' if len(read_ids) <= 1 else 'ASSEMBLY'
                            row['selected_candidate_length'] = str(candidate.get('OutputLength') or candidate.get('SequenceLength') or len(str(candidate.get('Sequence') or '')))
                        else:
                            row['selected_candidate_type'] = 'INDIVIDUAL_READ'
                            row['selected_candidate_length'] = str(fallback.get('length') or fallback.get('trimmed_length') or '')
                        row['selected_candidate_source'] = 'MANUAL'
                        manual_selection_changed = manual_selection_changed or candidate_selection_changed
                        if not reviewer:
                            raise ValueError(f'{sid}: reviewer identity is required when selecting a retained assembly/read candidate.')
                        row['reviewer'] = reviewer
                    # Preserve the ID and its stored metadata for an unchanged
                    # candidate from an attached review file.
                    row['selected_candidate_id'] = selected_candidate_id
                elif 'selected_candidate_id' in item:
                    row['selected_candidate_id'] = ''
                    row['selected_candidate_type'] = ''
                    row['selected_candidate_length'] = ''
                    row['selected_candidate_source'] = ''

                if 'selected_read_id' in item:
                    selected_read_id = str(item.get('selected_read_id') or '').strip()
                    # If a final candidate (assembly or individual read) is
                    # selected, it supersedes the legacy fallback-read selector.
                    # Clear any stale dropdown value before QC validation.
                    if selected_candidate_id:
                        selected_read_id = ''

                    # An inspection may have been run after the cohort review TSV
                    # was attached. In that workflow the browser receives the
                    # fallback options from the inspection response and adds them
                    # to its local review row, but the server's review row still
                    # reflects the original PREPARE template (which may not contain
                    # any fallback columns). Use the latest server-generated
                    # inspection as the authoritative source, and persist its
                    # evidence into the working review row before validating the
                    # submitted choice. Never trust candidate IDs supplied by the
                    # browser itself.
                    inspection = self.last_inspection.get(sid)
                    if inspection is not None:
                        fallback_options = _parse_fallback_read_options(
                            inspection.get('fallback_read_options')
                        )
                        recommended_read_id = str(
                            inspection.get('recommended_read_id') or ''
                        ).strip()
                        row['fallback_read_options_list'] = fallback_options
                        row['fallback_read_options'] = json.dumps(
                            fallback_options, ensure_ascii=False, separators=(',', ':')
                        ) if fallback_options else ''
                        row['recommended_read_id'] = recommended_read_id
                        row['fallback_reason'] = str(inspection.get('fallback_reason') or '')
                        row['processing_mode'] = str(inspection.get('processing_mode') or row.get('processing_mode') or '')
                        row['assembly_status'] = str(inspection.get('assembly_status') or row.get('assembly_status') or '')
                    else:
                        fallback_options = row.get('fallback_read_options_list') or _parse_fallback_read_options(
                            row.get('fallback_read_options')
                        )
                        recommended_read_id = str(row.get('recommended_read_id') or '').strip()

                    option_ids = {
                        str(option.get('read_id') or '').strip() for option in fallback_options
                    }
                    previous_selected = str(row.get('selected_read_id') or '').strip()
                    previous_source = str(row.get('read_selection_source') or '').strip().upper()
                    if selected_read_id and selected_read_id not in option_ids:
                        raise ValueError(
                            f'{sid}: selected fallback read {selected_read_id!r} is not among '
                            'the reads that passed individual QC.'
                        )
                    if selected_read_id and selected_read_id != recommended_read_id:
                        if not reviewer:
                            raise ValueError(
                                f'{sid}: reviewer identity is required when selecting a '
                                'non-default fallback read.'
                            )
                        row['selected_read_id'] = selected_read_id
                        row['read_selection_source'] = 'MANUAL'
                        row['reviewer'] = reviewer
                        manual_selection_changed = (
                            previous_selected != selected_read_id or previous_source != 'MANUAL'
                        )
                    elif selected_read_id:
                        row['selected_read_id'] = selected_read_id
                        row['read_selection_source'] = 'AUTO_LONGEST_USABLE_READ'
                        manual_selection_changed = previous_source == 'MANUAL'
                    else:
                        row['selected_read_id'] = (
                            recommended_read_id if recommended_read_id in option_ids else ''
                        )
                        row['read_selection_source'] = (
                            'AUTO_LONGEST_USABLE_READ' if row['selected_read_id'] else ''
                        )
                        manual_selection_changed = previous_source == 'MANUAL'

                if decision:
                    allowed = row.get('_allowed_decisions') or []
                    if decision not in allowed:
                        raise ValueError(
                            f'{sid}: {decision} is not permitted. Allowed: '
                            f'{", ".join(allowed) or "none"}'
                        )
                    qc_class = str(row.get('qc_class') or '').strip().upper()
                    expected_qc = {
                        'APPROVE': 'PASS_WITH_WARNINGS',
                        'APPROVE_FAIL_QC': 'FAIL_QC',
                        'APPROVE_UNVERIFIED': 'QUALITY_UNVERIFIED',
                    }.get(decision)
                    if expected_qc and qc_class != expected_qc:
                        raise ValueError(
                            f'{sid}: {decision} requires qc_class {expected_qc}, '
                            f'not {qc_class or "unknown"}.'
                        )
                    if not reviewer:
                        raise ValueError(
                            f'{sid}: reviewer is required when recording a decision. '
                            'Enter a reviewer name or initials above the review table.'
                        )
                    if decision.startswith('APPROVE') and not notes:
                        raise ValueError(
                            f'{sid}: explanatory notes are required for an approval. '
                            'Add a short rationale in the Reviewer notes column.'
                        )
                    if decision.startswith('APPROVE') and str(
                        row.get('eligible_for_manual_acceptance') or ''
                    ).strip().lower() not in {'yes', 'true', '1'}:
                        raise ValueError(f'{sid}: this record is not eligible for manual acceptance.')
                    row['decision'] = decision
                    row['reviewer'] = reviewer
                    row['notes'] = notes
                    if 'reviewed_at' in self.marker_review_fields and (
                        decision != str(row.get('_original_decision') or '').upper()
                        or manual_selection_changed
                    ):
                        row['reviewed_at'] = today
                    row['_original_decision'] = decision
                else:
                    # A blank decision may still carry reviewer notes as a saved draft.
                    row['decision'] = ''
                    row['reviewer'] = reviewer or str(row.get('reviewer') or '').strip()
                    row['notes'] = notes
                    if 'reviewed_at' in self.marker_review_fields:
                        if manual_selection_changed:
                            row['reviewed_at'] = (
                                today if row.get('read_selection_source') == 'MANUAL' else ''
                            )
                        elif candidate_selection_changed:
                            row['reviewed_at'] = today
                        elif row.get('read_selection_source') != 'MANUAL':
                            row['reviewed_at'] = ''
                    row['_original_decision'] = ''

            fields = list(self.marker_review_fields)
            for required_field in (
                'sequence_id', 'decision', 'reviewer', 'reviewed_at', 'notes',
                'eligible_for_manual_acceptance', 'allowed_decisions',
                'fallback_read_options', 'recommended_read_id', 'selected_read_id',
                'read_selection_source', 'fallback_reason', 'processing_mode',
                'assembly_status', 'output_type', 'selected_candidate_id',
                'selected_candidate_type', 'selected_candidate_length',
                'selected_candidate_source',
            ):
                if required_field not in fields:
                    fields.append(required_field)

            target = self.out / self.marker_review_output_name
            if self.marker_review_source and target.resolve() == self.marker_review_source.resolve():
                suffix = datetime.now().astimezone().strftime('%Y%m%dT%H%M%S')
                target = self.out / f'cohort_marker_review_decisions_{suffix}.tsv'
            target.parent.mkdir(parents=True, exist_ok=True)
            temp = target.with_name(target.name + f'.{threading.get_ident()}.tmp')
            try:
                with open(temp, 'w', newline='', encoding='utf-8') as handle:
                    writer = csv.DictWriter(
                        handle, fieldnames=fields, delimiter='\t',
                        extrasaction='ignore', lineterminator='\n',
                    )
                    writer.writeheader()
                    for row in working_rows:
                        row['allowed_decisions'] = '|'.join(row.get('_allowed_decisions') or [])
                        if str(row.get('qc_class') or '').upper() == 'FAIL_QC':
                            row['eligible_for_manual_acceptance'] = (
                                'yes' if row.get('_review_eligible') else 'no'
                            )
                            if row.get('_review_eligible') and 'manual_acceptance_basis' in row:
                                row['manual_acceptance_basis'] = 'HUMAN_REVIEW_OVERRIDE'
                        output_row = {field: row.get(field, '') for field in fields}
                        writer.writerow(output_row)
                temp.replace(target)
            except OSError as exc:
                try:
                    temp.unlink() if temp.exists() else None
                except OSError:
                    pass
                raise ValueError(
                    f'Could not write the review file to {target}: {exc}. '
                    'Check that the Sanger Studio output directory is writable and that the disk has space.'
                ) from exc
            except Exception:
                try:
                    temp.unlink() if temp.exists() else None
                except OSError:
                    pass  # cleanup of temp file failed
                raise

            # Commit the new in-memory state only after the TSV has been replaced.
            self.marker_review_rows = working_rows

        result = self.marker_review_state()
        result['saved'] = str(target)
        result['download_url'] = '/artifact?path=' + urllib.parse.quote(target.name)
        return result
    def state(self) -> dict:
        policy = paper_trail.DEFAULT_QC_POLICY
        return {
            'root': str(self.root),
            'out': str(self.out),
            'map_path': str(self.map_path) if self.map_path else '',
            'samples': _samples_from_rows(self.map_rows),
            'primer_mapping': self.primer_mapping_manifest,
            'screen_ref': self.screen_ref,
            'screen_taxa': self.screen_taxa,
            'taxonomy_config_path': self.taxonomy_config_path,
            'taxonomy_databases': [dict(item) for item in self.taxonomy_databases],
            'taxonomy_screen_enabled': bool(self.selected_taxonomy_databases()),
            'selected_taxonomy_database_count': len(self.selected_taxonomy_databases()),
            'onboarding_taxonomy': self.onboarding_taxonomy_state(),
            'review_decisions': list(self.decisions.values()),
            'marker_review': self.marker_review_state() if self.marker_review_rows else None,
            'latest_batch_available': bool(self.latest_batch_info),
            'latest_batch_name': str(self.latest_batch_info.get('batch_name') or ''),
            'latest_batch_sample_review_statuses': self._latest_batch_sample_review_statuses(),
            'manual_sequence_selection_count': sum(
                1 for row in self.manual_sequence_selections.values()
                if str(row.get('batch_name') or '') == str(self.latest_batch_info.get('batch_name') or '')
            ),
            'manual_sequence_selections': [
                {key: value for key, value in row.items() if not str(key).startswith('_')}
                for _, row in sorted(self.manual_sequence_selections.items())
                if str(row.get('batch_name') or '') == str(self.latest_batch_info.get('batch_name') or '')
            ],
            'policy': {
                'min_quality': policy.min_quality,
                'min_read_length': policy.min_read_length,
                'min_final_length': policy.min_final_length,
                'min_mean_quality': policy.min_mean_quality,
                'max_output_expected_errors': policy.max_output_expected_errors,
                'warn_n_percent': policy.warn_n_percent,
                'max_n_percent': policy.max_n_percent,
                'min_overlap': policy.min_overlap,
                'min_overlap_identity': policy.min_overlap_identity,
            },
        }

    def browse(self, relative: str = '.') -> dict:
        path = (self.root / relative).resolve()
        if not _is_within(path, self.root) or not path.is_dir():
            raise ValueError('Browse path must be a directory inside the configured root')
        entries = []
        try:
            children = sorted(path.iterdir(), key=lambda item: (not item.is_dir(), item.name.lower()))
        except OSError as exc:
            raise ValueError(f'Could not read directory: {exc}') from exc
        for child in children[:5000]:
            if child.name.startswith('.'):
                continue
            if child.is_dir():
                entries.append({'name': child.name, 'path': child.relative_to(self.root).as_posix(), 'kind': 'directory'})
            elif child.suffix.lower() in _MAP_EXTENSIONS:
                entries.append({'name': child.name, 'path': child.relative_to(self.root).as_posix(), 'kind': 'map'})
            elif child.suffix.lower() in _READ_EXTENSIONS:
                entries.append({'name': child.name, 'path': child.relative_to(self.root).as_posix(), 'kind': 'read'})
        return {'current': path.relative_to(self.root).as_posix() or '.', 'entries': entries}

    def quick_map(self, paths: list[str]) -> dict:
        if not paths:
            raise ValueError('Select at least one AB1/ABI file')
        rows = []
        for raw_path in paths:
            path = Path(raw_path).expanduser().resolve()
            if not path.is_file() or path.suffix.lower() not in _READ_EXTENSIONS:
                raise ValueError(f'Not an existing AB1/ABI file: {path}')
            sequence_id, primer, direction = paper_trail.infer_read_info(path.name, paper_trail.DEFAULT_PRIMERS)
            rows.append({
                'sequence_id': sequence_id,
                'file': str(path),
                'primer': '' if primer == 'unknown' else primer,
                'direction': direction if primer != 'unknown' else '',
                'processing_mode': '',
                'dataset': 'SangerStudio',
                'partner_id': '',
            })
        grouped: dict[str, list[dict]] = {}
        for row in rows:
            grouped.setdefault(row['sequence_id'], []).append(row)
        for group in grouped.values():
            mode = 'assemble' if len(group) > 1 else 'best_read'
            for row in group:
                row['processing_mode'] = mode
        self.map_path = None
        self.map_rows = rows
        self.primer_mapping_manifest = {}
        self.onboarding_taxonomy = None
        self.pre_screen_taxonomy_by_isolate = {}
        self.input_source = 'selected_raw_chromatograms'
        self.input_directory = str(Path(rows[0]['file']).parent) if rows else ''
        self.input_files = [str(row['file']) for row in rows]
        if rows:
            self.dialog_start = Path(rows[0]['file']).parent
        return {
            'path': '', 'samples': _samples_from_rows(rows), 'read_count': len(rows),
            'input_kind': 'raw_chromatograms', 'taxonomy_loaded': False,
            'taxonomy_status': 'NOT_SCREENED', 'onboarding_taxonomy': self.onboarding_taxonomy_state(),
            'status_message': 'Raw AB1/ABI files loaded. No pre-screened taxonomy is available (NOT_SCREENED).',
        }

    def _persist_review_decisions(self) -> None:
        fields = ['sequence_id', 'decision', 'reviewer', 'notes']
        with open(self.review_path, 'w', newline='', encoding='utf-8') as handle:
            writer = csv.DictWriter(handle, fieldnames=fields, delimiter='\t', extrasaction='ignore')
            writer.writeheader()
            writer.writerows(self.decisions[key] for key in sorted(self.decisions))

    def save_review(self, data: dict) -> dict:
        sequence_id = str(data.get('sequence_id') or '').strip()
        decision = str(data.get('decision') or '').strip().lower()
        reviewer = str(data.get('reviewer') or '').strip()
        notes = str(data.get('notes') or '').strip()
        inspection = self.last_inspection.get(sequence_id)
        if not inspection:
            raise ValueError(f'Run QC for {sequence_id!r} before recording a review')
        if inspection.get('qc_class') != 'PASS_WITH_WARNINGS' or inspection.get('recommendation') != 'MANUAL_REVIEW':
            raise ValueError('Manual approval/rejection is only available for PASS_WITH_WARNINGS markers. FAIL_QC markers require resequencing.')
        if decision not in _REVIEW_DECISIONS:
            raise ValueError('Decision must be approve or reject')
        if decision in {'approve', 'accepted', 'accept', 'pass', 'yes'}:
            decision = 'approve'
        else:
            decision = 'reject'
        if not reviewer:
            raise ValueError('Enter the reviewer name or initials')
        self.decisions[sequence_id] = {
            'sequence_id': sequence_id,
            'decision': decision,
            'reviewer': reviewer,
            'notes': notes,
        }
        self._persist_review_decisions()
        return {'path': str(self.review_path), 'decisions': list(self.decisions.values())}

    def inspect(self, data: dict) -> dict:
        if not self.map_rows:
            raise ValueError('Load a Mailroom sample map or create a quick map from selected AB1 files first')
        sequence_id = str(data.get('sequence_id') or '').strip()
        sample_reads = [dict(row) for row in self.map_rows if row['sequence_id'] == sequence_id]
        if not sample_reads:
            raise ValueError(f'Isolate {sequence_id!r} is not in the loaded map')
        overrides = data.get('reads') or []
        override_by_file = {str(row.get('file') or ''): row for row in overrides}
        for row in sample_reads:
            update = override_by_file.get(row['file'], {})
            primer = str(update.get('primer') or '').strip()
            direction = str(update.get('direction') or '').strip().lower()
            if primer:
                row['primer'] = primer
            if direction:
                if direction not in {'forward', 'reverse'}:
                    raise ValueError(f'Invalid read direction for {row["file"]}: {direction}')
                row['direction'] = direction
        mode = str(data.get('processing_mode') or 'map').lower()
        if mode not in {'map', 'assemble', 'best_read'}:
            raise ValueError('processing_mode must be map, assemble, or best_read')
        if mode != 'map':
            for row in sample_reads:
                row['processing_mode'] = mode
        manual_read_selection = {}
        review_row = next(
            (row for row in self.marker_review_rows if str(row.get('sequence_id') or '') == sequence_id),
            None,
        ) if self.marker_review_rows else None
        if review_row and str(review_row.get('read_selection_source') or '').strip().upper() == 'MANUAL':
            selected_read_id = str(review_row.get('selected_read_id') or '').strip()
            if selected_read_id:
                manual_read_selection[sequence_id] = selected_read_id
        # Keep corrections in the active Studio session so batch processing
        # uses the same primer, direction, and mode choices as individual QC.
        for stored in self.map_rows:
            updated = next((row for row in sample_reads if row['file'] == stored['file']), None)
            if updated:
                stored.update({key: updated[key] for key in ('primer', 'direction', 'processing_mode')})
        if any(not row.get('primer') or row.get('direction') not in {'forward', 'reverse'} for row in sample_reads):
            raise ValueError('Every selected read needs a primer name and forward/reverse direction. Correct the mapping before QC.')

        allowed_settings = {
            'min_quality': int, 'min_read_length': int, 'min_final_length': int,
            'min_mean_quality': float, 'max_output_expected_errors': float,
            'warn_n_percent': float, 'max_n_percent': float,
            'min_overlap': int, 'min_overlap_identity': float,
        }
        defaults = self.state()['policy']
        submitted = data.get('settings') or {}
        settings = {}
        for name, kind in allowed_settings.items():
            value = submitted.get(name, defaults[name])
            try:
                settings[name] = kind(value)
            except (TypeError, ValueError) as exc:
                raise ValueError(f'Invalid QC setting {name}: {value!r}') from exc
        sequence_type = str(data.get('sequence_type') or '16S').strip().upper()
        if sequence_type not in _SEQUENCE_TYPE_PROFILES:
            raise ValueError(f'Unsupported sequence type profile: {sequence_type!r}')
        custom_primer_sequences = _parse_custom_primer_sequences(data.get('custom_primer_sequences'))
        if not (100 <= settings['min_read_length'] <= 5000):
            raise ValueError('Minimum usable read length must be between 100 and 5000 bp')
        if not (100 <= settings['min_final_length'] <= 10000):
            raise ValueError('Minimum final consensus length must be between 100 and 10000 bp')
        if not (0 <= settings['min_quality'] <= 60):
            raise ValueError('Phred trimming cutoff must be between 0 and 60')
        if not (0 <= settings['min_overlap_identity'] <= 1):
            raise ValueError('Minimum overlap identity must be between 0 and 1')
        if not (0 <= settings['warn_n_percent'] <= settings['max_n_percent'] <= 100):
            raise ValueError('N-percent warning/failure thresholds must satisfy 0 <= warning <= failure <= 100')
        if settings['min_overlap'] < 1:
            raise ValueError('Minimum overlap must be at least 1 bp')

        # Individual inspection is deliberately QC/assembly-only. Read-level
        # taxonomy screening is available only as an explicit Process All
        # option; never let a stale browser checkbox or legacy request trigger
        # a classifier run for every reviewed isolate.
        rerun_taxonomy = False
        selected_taxonomy_databases: list[dict[str, object]] = []

        with self.lock:
            stamp = datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ')
            job_dir = self.jobs / f'{stamp}_{re.sub(r"[^A-Za-z0-9_.-]+", "_", sequence_id)}_{uuid.uuid4().hex[:6]}'
            job_dir.mkdir(parents=True, exist_ok=False)
            map_path = job_dir / 'selected_read_map.tsv'
            _write_map(map_path, sample_reads)
            manifest = RunManifest(job_dir, 'sanger_studio_inspection')
            manifest.data['settings'] = dict(
                settings, processing_mode=mode, sequence_id=sequence_id, sequence_type=sequence_type, custom_primer_sequences=custom_primer_sequences,
                taxonomy_screen_requested=rerun_taxonomy,
                manual_fallback_read_id=manual_read_selection.get(sequence_id, ''),
            )
            if self.map_path and self.map_path.is_file():
                manifest.add_input(self.map_path, role='source_sample_map')
            if self.review_path.is_file():
                manifest.add_input(self.review_path, role='manual_review_decisions')
            if rerun_taxonomy:
                for database in selected_taxonomy_databases:
                    manifest.add_input(database['reference_fasta'], role=f'taxonomy_reference:{_taxonomy_database_safe_name(database["name"])}')
                    if database.get('taxonomy_table'):
                        manifest.add_input(database['taxonomy_table'], role=f'taxonomy_mapping:{_taxonomy_database_safe_name(database["name"])}')
            manifest.data['taxonomy_screen'] = {
                'mode': 'fresh_core_classifier' if rerun_taxonomy else (
                    'assistant_onboarding_cache' if self.onboarding_taxonomy else 'disabled'
                ),
                'enabled': rerun_taxonomy,
                'reference': self.screen_ref if rerun_taxonomy else None,
                'taxonomy_table': self.screen_taxa or None if rerun_taxonomy else None,
                'pre_screened_source': (self.onboarding_taxonomy or {}).get('root') if not rerun_taxonomy else None,
            }
            if not rerun_taxonomy and self.onboarding_taxonomy:
                for source_path in self.onboarding_taxonomy.get('loaded_files', []):
                    if Path(source_path).is_file():
                        manifest.add_input(source_path, role='pre_screened_onboarding_taxonomy')
            manifest.add_input(map_path, role='resolved_read_map')
            for row in sample_reads:
                manifest.add_input(row['file'], role=f'raw_trace:{row["sequence_id"]}')
            manifest.write()
            manifest.add_stage('paper_trail', 'RUNNING', detail='Per-read QC, trimming, primer orientation and read inspection')
            if rerun_taxonomy:
                manifest.add_stage(
                    'taxonomy_screen', 'RUNNING',
                    detail=f'Core classifier screening of current trimmed reads against {len(selected_taxonomy_databases)} selected database(s); primary={Path(self.screen_ref).name}',
                )
            try:
                output = paper_trail.run_paper_trail(
                    [], job_dir, sample_map=map_path,
                    primers=paper_trail.DEFAULT_PRIMERS,
                    primer_sequences=custom_primer_sequences,
                    min_quality=settings['min_quality'],
                    min_read_length=settings['min_read_length'],
                    min_length=settings['min_final_length'],
                    min_mean_quality=settings['min_mean_quality'],
                    max_output_expected_errors=settings['max_output_expected_errors'],
                    warn_n_percent=settings['warn_n_percent'],
                    max_n_percent=settings['max_n_percent'],
                    min_overlap=settings['min_overlap'],
                    min_overlap_identity=settings['min_overlap_identity'],
                    screen_ref=self.screen_ref or None if rerun_taxonomy else None,
                    screen_taxa=self.screen_taxa or None if rerun_taxonomy else None,
                    taxonomy_databases=selected_taxonomy_databases if rerun_taxonomy else None,
                    threads=4,
                    selected_read_ids=manual_read_selection,
                    assemble=True,
                )
                taxonomy_summary_path = job_dir / 'read_taxonomy_screen' / 'taxonomy_all_databases.tsv'
                if not taxonomy_summary_path.is_file():
                    taxonomy_summary_path = job_dir / 'read_taxonomy_screen' / 'taxonomy.tsv'
                taxonomy_hits_path = job_dir / 'read_taxonomy_screen' / 'read_taxonomy_hits_all_databases.tsv'
                if not taxonomy_hits_path.is_file():
                    taxonomy_hits_path = job_dir / 'read_taxonomy_screen' / 'read_taxonomy_hits.tsv'
                taxonomy_assignment_count = max(0, len(_read_tsv(taxonomy_summary_path))) if taxonomy_summary_path.is_file() else 0
                taxonomy_hit_count = max(0, len(_read_tsv(taxonomy_hits_path))) if taxonomy_hits_path.is_file() else 0
                if rerun_taxonomy:
                    manifest.add_stage(
                        'taxonomy_screen', 'COMPLETE',
                        detail=(f'Core classifier completed across {len(selected_taxonomy_databases)} selected database(s); primary: {Path(self.screen_ref).name}. '
                                f'{taxonomy_assignment_count} read assignment(s), {taxonomy_hit_count} candidate hit(s)'),
                    )
                for key in (
                    'assembled_fasta', 'read_qc_tsv', 'per_base_error_tsv', 'assembly_tsv',
                    'assembly_placements_tsv', 'recommendations_tsv', 'marker_review_template_tsv',
                    'failed_review_candidates_fasta', 'qc_policy_tsv', 'summary',
                ):
                    manifest.add_output(output[key], role=key)
                for key in ('read_error_pngs', 'chromatogram_pngs', 'assembly_pngs'):
                    for artifact in output.get(key, []):
                        manifest.add_output(artifact, role=key)
                manifest.add_stage('paper_trail', 'COMPLETE')
                manifest.add_stage('merge_meeting', 'COMPLETE', detail='Used existing quality-aware assembler and consensus-level QC')
                manifest.finish('COMPLETE')
            except Exception as exc:
                manifest.finish('FAILED', error=exc)
                raise

        result = _serialise_inspection(output, sequence_id, job_dir, self.out)
        if rerun_taxonomy:
            result['taxonomy_source'] = 'Fresh core BranchManager classification using the current trimmed reads'
            result['taxonomy_data_available'] = bool(result.get('taxonomy_reads'))
            result['taxonomy_freshness'] = 'FRESH_CORE_CLASSIFIER'
            result['taxonomy_staleness_note'] = ''
            result['taxonomy_screen_message'] = (
                f'Core BranchManager classifier completed across {len(selected_taxonomy_databases)} selected database(s); primary: {Path(self.screen_ref).name}. '
                f'{taxonomy_assignment_count} per-read assignment(s), {taxonomy_hit_count} candidate hit(s).'
            )
        elif self.onboarding_taxonomy:
            output['_job_dir'] = str(job_dir)
            result = self._attach_prescreened_taxonomy(result, sequence_id, output)
        else:
            result['taxonomy_source'] = ''
            result['taxonomy_data_available'] = False
        self.last_inspection[sequence_id] = result
        return result

    def assign_candidate_taxonomy(self, data: dict) -> dict:
        """Classify the exact selected candidate with the shared core multi-DB engine."""
        sequence_id = str(data.get('sequence_id') or '').strip()
        candidate_id = str(data.get('candidate_id') or '').strip()
        inspection = self.last_inspection.get(sequence_id)
        if not inspection:
            raise ValueError(f'No current inspection is available for {sequence_id!r}. Inspect the isolate first.')
        databases = self.selected_taxonomy_databases()
        if not databases:
            raise ValueError('Select at least one taxonomy database before assigning candidate taxonomy.')
        _validate_taxonomy_database_configuration(databases)
        candidate = next((row for row in inspection.get('assembly_candidates', [])
                          if str(row.get('CandidateID') or '') == candidate_id), None)
        if not candidate:
            raise ValueError(f'Candidate {candidate_id!r} is not part of the current inspection.')
        sequence = ''.join(str(candidate.get('Sequence') or '').split()).upper()
        if not sequence or any(base not in 'ACGTNRYKMSWBDHV-' for base in sequence):
            raise ValueError('The selected candidate does not contain a valid nucleotide sequence.')
        if '-' in sequence:
            raise ValueError('Candidate sequence contains alignment gaps and cannot be taxonomically screened.')

        run_id = uuid.uuid4().hex[:12]
        safe_candidate_id = re.sub(r'[^A-Za-z0-9_.-]+', '_', candidate_id).strip('._')[:100] or 'candidate'
        run_dir = self.jobs / sequence_id / 'candidate_taxonomy' / f'{safe_candidate_id}_{run_id}'
        run_dir.mkdir(parents=True, exist_ok=False)
        query_fasta = run_dir / 'selected_candidate.fasta'
        query_id = f'candidate_{run_id}'
        _atomic_write_fasta(query_fasta, [(query_id, sequence)])
        core_result = _core_classify_fasta(query_fasta, run_dir / 'core_classification', databases, threads=4)
        primary_name = str(core_result['primary_database'])
        primary_raw = core_result['per_database'].get(primary_name, {}).get(query_id)
        primary_db = next(item for item in databases if str(item['name']) == primary_name)
        summary = _core_result_as_summary(primary_raw, primary_db)
        primary_assignment_row = next((row for row in core_result['assignment_rows'] if row.get('database') == primary_name), {})
        summary['qualified_hit_count'] = primary_assignment_row.get('qualified_hit_count', summary['qualified_hit_count'])
        summary['near_best_hit_count'] = primary_assignment_row.get('near_best_hit_count', summary['near_best_hit_count'])

        hits: list[dict[str, object]] = []
        database_assignments = []
        for db_name in core_result['database_names']:
            db_results = core_result['per_database'].get(db_name, {})
            db_raw = db_results.get(query_id)
            db_config = next(item for item in databases if str(item['name']) == db_name)
            db_summary = _core_result_as_summary(db_raw, db_config)
            db_assignment_row = next((row for row in core_result['assignment_rows'] if row.get('database') == db_name), {})
            db_summary['qualified_hit_count'] = db_assignment_row.get('qualified_hit_count', db_summary['qualified_hit_count'])
            db_summary['near_best_hit_count'] = db_assignment_row.get('near_best_hit_count', db_summary['near_best_hit_count'])
            db_summary['database'] = db_name
            database_assignments.append(db_summary)
            potential_path = core_result['potential_paths'].get(db_name)
            if potential_path and Path(potential_path).is_file():
                for hit in _read_tsv(potential_path):
                    if str(hit.get('sequence_id') or '') != query_id:
                        continue
                    hits.append({
                        'ReadID': query_id,
                        'TargetID': str(hit.get('target_id') or ''),
                        'Identity': str(hit.get('identity_pct') or ''),
                        'QueryCoverage': str(hit.get('query_coverage_pct') or ''),
                        'TargetCoverage': str(hit.get('target_coverage_pct') or ''),
                        'AlignmentLength': str(hit.get('alignment_length') or ''),
                        'Taxonomy': str(hit.get('taxonomy') or ''),
                        'Qualified': 'yes' if not str(hit.get('evidence_tier') or '').upper().startswith('DIAGNOSTIC_') else 'no',
                        'NearBest': str(hit.get('near_best') or ''),
                        'EvidenceTier': str(hit.get('evidence_tier') or ''),
                        'Database': db_name,
                    })

        database_report_urls = {}
        database_potential_urls = {}
        artifact_root = Path(getattr(self, 'out', self.jobs)).expanduser().resolve()
        for db_name, path_value in core_result['report_paths'].items():
            path = Path(path_value).expanduser().resolve()
            if _is_within(path, artifact_root) and path.is_file():
                relative = path.relative_to(artifact_root).as_posix()
                database_report_urls[db_name] = '/artifact?path=' + urllib.parse.quote(relative)
        for db_name, path_value in core_result['potential_paths'].items():
            path = Path(path_value).expanduser().resolve()
            if _is_within(path, artifact_root) and path.is_file():
                relative = path.relative_to(artifact_root).as_posix()
                database_potential_urls[db_name] = '/artifact?path=' + urllib.parse.quote(relative)

        result = {
            'sequence_id': sequence_id,
            'candidate_id': candidate_id,
            'candidate_type': ('INDIVIDUAL_READ' if len([x for x in str(candidate.get('ReadIDs') or '').split(';') if x]) <= 1 else 'ASSEMBLY'),
            'sequence_length': len(sequence),
            'sequence_sha256': hashlib.sha256(sequence.encode('ascii')).hexdigest(),
            **summary,
            'taxonomy_database': primary_name,
            'database_assignments': database_assignments,
            'hits': hits,
            'run_directory': str(run_dir),
            'report_path': str(core_result['report_paths'].get(primary_name) or ''),
            'database_report_paths': core_result['report_paths'],
            'database_potential_paths': core_result['potential_paths'],
            'classification_manifest': core_result.get('classification_manifest', ''),
            'database_provenance': core_result.get('database_provenance', []),
            'database_report_urls': database_report_urls,
            'database_potential_urls': database_potential_urls,
            'reference': str(primary_db['reference_fasta']),
        }
        (run_dir / 'candidate_taxonomy_result.json').write_text(
            json.dumps(result, indent=2, ensure_ascii=False) + '\n', encoding='utf-8',
        )
        return result

    def accept_selected_sequence(self, data: dict) -> dict:
        """Persist one explicitly reviewed candidate for the current Process All cohort.

        This is an inclusion decision only. It never changes Paper Trail's QC or
        assembly status, and it never substitutes a manually selected fragment
        for a genuine assembled consensus.
        """
        sequence_id = str(data.get('sequence_id') or '').strip()
        candidate_id = str(data.get('candidate_id') or '').strip()
        reviewer = str(data.get('reviewer') or '').strip()
        notes = str(data.get('notes') or '').strip()
        if not sequence_id or not candidate_id:
            raise ValueError('Choose an isolate and a sequence candidate before accepting it.')
        if not reviewer:
            raise ValueError('Reviewer name or initials are required for manual sequence acceptance.')
        if not notes:
            raise ValueError('Add a short rationale explaining why this sequence is suitable for inclusion.')

        with self.lock:
            batch_dir = self._latest_batch_job_dir()
            batch_name = str(self.latest_batch_info.get('batch_name') or batch_dir.name)
            batch_signatures = self.latest_batch_info.get('sample_input_signatures') or {}
            expected_signature = str(batch_signatures.get(sequence_id) or '') if isinstance(batch_signatures, dict) else ''
            current_signature = self._sample_input_signature(sequence_id)
            if not expected_signature or not current_signature or expected_signature != current_signature:
                raise ValueError(
                    f'{sequence_id}: the currently loaded read map does not match the latest Process All batch. '
                    'Reload the same AB1 inputs and primer mapping, or run Process All again before accepting a candidate.'
                )

            final_rows = _read_tsv(batch_dir / 'final_taxonomic_assignments.tsv')
            base_row = next((row for row in final_rows if str(row.get('sequence_id') or '') == sequence_id), None)
            if base_row is None:
                raise ValueError(f'{sequence_id}: this isolate is not present in the latest Process All batch.')
            assembled = {
                str(header).strip().split('|', 1)[0]: sequence
                for header, sequence in _read_fasta_records(batch_dir / 'all_assembled_isolates.fasta')
            }
            if sequence_id in assembled:
                raise ValueError(
                    f'{sequence_id}: a final consensus already exists. Manual partial acceptance is only for isolates '
                    'without an assembled consensus; the assembled FASTA must remain unchanged.'
                )

            inspection = self.last_inspection.get(sequence_id)
            if not inspection:
                raise ValueError(f'Inspect {sequence_id!r} and select a candidate before accepting it.')
            candidate = next((
                row for row in inspection.get('assembly_candidates', [])
                if str(row.get('CandidateID') or '').strip() == candidate_id
            ), None)
            if not candidate:
                raise ValueError(
                    f'{candidate_id!r} is not a sequence-bearing candidate from the latest inspection of {sequence_id}. '
                    'Re-inspect the isolate and select one of the candidates shown by Studio.'
                )
            sequence = ''.join(str(candidate.get('Sequence') or '').split()).upper()
            allowed_bases = set('ACGTNRYKMSWBDHV')
            if not sequence or set(sequence) - allowed_bases:
                raise ValueError('The selected candidate has no sequence or contains invalid nucleotide characters.')

            read_ids = [value.strip() for value in str(candidate.get('ReadIDs') or '').split(';') if value.strip()]
            if not read_ids:
                raise ValueError('The selected candidate has no recorded component read IDs; it cannot be accepted safely.')
            read_lookup = {
                str(row.get('ReadID') or '').strip(): row
                for row in inspection.get('reads', []) if str(row.get('ReadID') or '').strip()
            }
            missing_reads = [read_id for read_id in read_ids if read_id not in read_lookup]
            if missing_reads:
                raise ValueError(
                    'The selected candidate refers to read(s) missing from the inspection evidence: '
                    + ', '.join(missing_reads[:5])
                )
            source_rows = [read_lookup[read_id] for read_id in read_ids]
            source_files = sorted({str(row.get('SourceFile') or row.get('SourcePath') or '').strip()
                                   for row in source_rows if str(row.get('SourceFile') or row.get('SourcePath') or '').strip()})
            primers = sorted({str(row.get('Primer') or '').strip() for row in source_rows if str(row.get('Primer') or '').strip()})
            candidate_type = 'INDIVIDUAL_READ' if len(read_ids) == 1 else 'ASSEMBLY_CANDIDATE'
            sequence_type = 'MANUAL_PARTIAL_READ' if len(read_ids) == 1 else 'MANUAL_ASSEMBLY_CANDIDATE'
            original_assembly_status = str(
                base_row.get('assembly_status') or inspection.get('assembly_status') or inspection.get('status') or 'UNKNOWN'
            )
            sequence_sha256 = hashlib.sha256(sequence.encode('ascii')).hexdigest()

            # Acceptance is an inclusion decision only. Persist the exact
            # sequence and review provenance now; taxonomy is deferred to one
            # multi-query classification during final cohort rebuilding.
            taxonomy_evidence: dict[str, object] = {}
            taxonomy_error = ''
            batch_manifest = {}
            try:
                batch_manifest = json.loads(
                    (batch_dir / 'run_manifest.json').read_text(encoding='utf-8')
                )
            except (OSError, ValueError, json.JSONDecodeError):
                batch_manifest = {}
            taxonomy_snapshot = (
                batch_manifest.get('final_consensus_taxonomy') or {}
            ).get('databases') or (
                batch_manifest.get('taxonomy_database_selection') or {}
            ).get('selected_databases') or []
            taxonomy_enabled = any(
                isinstance(item, dict) and bool(item.get('enabled', True))
                for item in taxonomy_snapshot
            )
            taxonomy_status = (
                'PENDING_BATCH_CLASSIFICATION' if taxonomy_enabled else 'NOT_SCREENED'
            )
            taxonomy_support = (
                'Candidate accepted; taxonomy will be assigned in the final cohort batch.'
                if taxonomy_enabled else
                'No taxonomy databases were selected in the source Process All batch.'
            )

            accepted_at = datetime.now().astimezone().isoformat(timespec='seconds')
            record = {
                'sequence_id': sequence_id,
                'batch_name': batch_name,
                'candidate_id': candidate_id,
                'sequence_type': sequence_type,
                'candidate_type': candidate_type,
                'selected_read_ids': ';'.join(read_ids),
                'selected_primers': ';'.join(primers),
                'source_files': ';'.join(source_files),
                'candidate_qc_class': str(candidate.get('QCClass') or ''),
                'original_assembly_status': original_assembly_status,
                'sequence_length': str(len(sequence)),
                'sequence_sha256': sequence_sha256,
                'input_signature': current_signature,
                'reviewer': reviewer,
                'accepted_at': accepted_at,
                'notes': notes,
                'taxonomy': 'NA',
                'assigned_rank': 'NA',
                'taxonomy_status': taxonomy_status,
                'taxonomy_support': taxonomy_support,
                'best_hit': str(taxonomy_evidence.get('best_hit') or ''),
                'best_identity': str(taxonomy_evidence.get('best_identity') if taxonomy_evidence.get('best_identity') is not None else ''),
                'best_query_coverage': str(taxonomy_evidence.get('best_query_coverage') if taxonomy_evidence.get('best_query_coverage') is not None else ''),
                'best_target_coverage': str(taxonomy_evidence.get('best_target_coverage') if taxonomy_evidence.get('best_target_coverage') is not None else ''),
                'qualified_hit_count': str(taxonomy_evidence.get('qualified_hit_count') or 0),
                'near_best_hit_count': str(taxonomy_evidence.get('near_best_hit_count') or 0),
                'assignment_confidence': str(taxonomy_evidence.get('assignment_confidence') or 'NONE'),
                'assignment_basis': str(taxonomy_evidence.get('assignment_basis') or ''),
                'best_guess_reason': str(taxonomy_evidence.get('best_guess_reason') or ''),
                'consensus_taxonomy': str(taxonomy_evidence.get('consensus_taxonomy') or ''),
                'consensus_assigned_rank': str(taxonomy_evidence.get('consensus_assigned_rank') or 'NA'),
                'consensus_status': str(taxonomy_evidence.get('consensus_status') or 'UNRESOLVED'),
                'taxonomy_support_pct': str(taxonomy_evidence.get('taxonomy_support_pct') or 0.0),
                'taxonomy_lead_pct_points': str(taxonomy_evidence.get('taxonomy_lead_pct_points') or 0.0),
                'best_guess_supporting_reference_count': str(taxonomy_evidence.get('best_guess_supporting_reference_count') or 0),
                'best_guess_reference_count': str(taxonomy_evidence.get('best_guess_reference_count') or 0),
                'taxonomy_error': taxonomy_error,
                '_sequence': sequence,
                '_taxonomy_evidence': taxonomy_evidence,
            }

            previous = self.manual_sequence_selections.get(sequence_id)
            self.manual_sequence_selections[sequence_id] = record
            self.manual_sequence_sequences[sequence_id] = sequence
            self.manual_sequence_evidence[sequence_id] = taxonomy_evidence
            try:
                self._persist_manual_sequence_selections()
                history = _read_tsv(self.manual_sequence_selection_history_path) if self.manual_sequence_selection_history_path.is_file() else []
                history.append({
                    'sequence_id': sequence_id, 'batch_name': batch_name,
                    'candidate_id': candidate_id, 'decision': 'ACCEPTED',
                    'sequence_sha256': sequence_sha256, 'reviewer': reviewer,
                    'accepted_at': accepted_at, 'notes': notes,
                    'replaced_candidate_id': str((previous or {}).get('candidate_id') or ''),
                })
                history_fields = [
                    'sequence_id', 'batch_name', 'candidate_id', 'decision',
                    'sequence_sha256', 'reviewer', 'accepted_at', 'notes',
                    'replaced_candidate_id',
                ]
                _atomic_write_tsv(self.manual_sequence_selection_history_path, history_fields, history)
            except Exception:
                if previous is None:
                    self.manual_sequence_selections.pop(sequence_id, None)
                    self.manual_sequence_sequences.pop(sequence_id, None)
                    self.manual_sequence_evidence.pop(sequence_id, None)
                else:
                    self.manual_sequence_selections[sequence_id] = previous
                    self.manual_sequence_sequences[sequence_id] = str(previous.get('_sequence') or '')
                    self.manual_sequence_evidence[sequence_id] = previous.get('_taxonomy_evidence') or {}
                self._persist_manual_sequence_selections()
                raise

            return {
                'accepted': True,
                'sequence_id': sequence_id,
                'batch_name': batch_name,
                'candidate_id': candidate_id,
                'sequence_type': sequence_type,
                'sequence_length': len(sequence),
                'candidate_qc_class': record['candidate_qc_class'],
                'original_assembly_status': original_assembly_status,
                'selected_read_ids': record['selected_read_ids'],
                'selected_primers': record['selected_primers'],
                'reviewer': reviewer,
                'accepted_at': accepted_at,
                'notes': notes,
                'manual_sequence_selection_count': sum(
                    1 for item in self.manual_sequence_selections.values()
                    if str(item.get('batch_name') or '') == batch_name
                ),
                'taxonomy': record['taxonomy'],
                'assigned_rank': record['assigned_rank'],
                'taxonomy_status': record['taxonomy_status'],
                'taxonomy_error': taxonomy_error,
                'taxonomy_deferred': taxonomy_status == 'PENDING_BATCH_CLASSIFICATION',
                'saved_to': str(self.manual_sequence_selection_path),
            }


    @staticmethod
    def _manual_taxonomy_database_fingerprint(databases: list[dict[str, object]]) -> str:
        """Fingerprint the exact reference and taxonomy files used for manual candidates."""
        entries = []
        for database in databases:
            item = {
                'name': str(database.get('name') or ''),
                'taxonomy_source': _taxonomy_database_taxonomy_source(database),
                'taxonomy_mapping_required': _taxonomy_database_requires_mapping_table(database),
            }
            for field in ('reference_fasta', 'taxonomy_table'):
                raw = str(database.get(field) or '').strip()
                if not raw:
                    item[field] = {'path': '', 'sha256': ''}
                    continue
                path = Path(raw).expanduser().resolve()
                if not path.is_file():
                    raise FileNotFoundError(
                        f'{database.get("name")}: taxonomy input does not exist: {path}'
                    )
                digest = hashlib.sha256()
                with path.open('rb') as handle:
                    for chunk in iter(lambda: handle.read(1024 * 1024), b''):
                        digest.update(chunk)
                item[field] = {'path': str(path), 'sha256': digest.hexdigest()}
            entries.append(item)
        payload = json.dumps(entries, sort_keys=True, separators=(',', ':'), ensure_ascii=False)
        return hashlib.sha256(payload.encode('utf-8')).hexdigest()

    def _classify_manual_candidates_batch(
        self,
        rebuild_dir: Path,
        included_manual: list[tuple[str, dict[str, object], str]],
        taxonomy_databases: list[dict[str, object]],
    ) -> dict[str, object]:
        """Classify all pending accepted manual sequences in one shared multi-query run.

        Successful evidence is cached per accepted sequence and exact database
        fingerprint. A later rebuild reuses unchanged results and submits only
        new or invalidated candidates to the core classifier.
        """
        stage: dict[str, object] = {
            'status': 'NOT_REQUIRED',
            'candidate_count': len(included_manual),
            'classified_count': 0,
            'cached_count': 0,
            'failed_count': 0,
            'query_fasta': '',
            'classification_directory': '',
            'manifest': '',
            'error': '',
        }
        if not included_manual:
            return stage

        taxonomy_dir = rebuild_dir / 'manual_candidate_taxonomy'
        taxonomy_dir.mkdir(parents=True, exist_ok=True)
        stage_manifest_path = taxonomy_dir / 'manual_candidate_taxonomy_manifest.json'
        manifest_payload: dict[str, object] = {
            'created_at': datetime.now(timezone.utc).isoformat(timespec='seconds'),
            'candidate_count': len(included_manual),
            'database_names': [],
            'database_fingerprint': '',
            'cache_hits': [],
            'queries': [],
            'status': 'PENDING',
        }

        if not taxonomy_databases:
            for _sid, record, _sequence in included_manual:
                record.update({
                    'taxonomy': 'NA',
                    'assigned_rank': 'NA',
                    'taxonomy_status': 'NOT_SCREENED',
                    'taxonomy_support': 'No taxonomy databases were recorded in the source Process All batch.',
                    'taxonomy_error': '',
                    '_taxonomy_evidence': {},
                })
                self.manual_sequence_evidence[_sid] = {}
            self._persist_manual_sequence_selections()
            stage.update({'status': 'NOT_SCREENED', 'failed_count': 0})
            manifest_payload['status'] = 'NOT_SCREENED'
            manifest_payload['error'] = 'No taxonomy databases were recorded in the source Process All batch.'
            stage_manifest_path.write_text(
                json.dumps(manifest_payload, indent=2, ensure_ascii=False) + '\n',
                encoding='utf-8',
            )
            stage['manifest'] = str(stage_manifest_path)
            return stage

        pending: list[tuple[str, dict[str, object], str, str, str]] = []
        try:
            databases = _normalise_taxonomy_database_entries(taxonomy_databases)
            databases = [item for item in databases if item.get('enabled')]
            if not databases:
                raise ValueError('The source Process All batch recorded no enabled taxonomy databases.')
            _validate_taxonomy_database_configuration(databases)
            database_names = [str(item['name']) for item in databases]
            database_fingerprint = self._manual_taxonomy_database_fingerprint(databases)
            manifest_payload['database_names'] = database_names
            manifest_payload['database_fingerprint'] = database_fingerprint

            for index, (sequence_id, record, sequence) in enumerate(included_manual, start=1):
                sequence_sha256 = hashlib.sha256(sequence.encode('ascii')).hexdigest()
                cache_payload = {
                    'sequence_sha256': sequence_sha256,
                    'database_fingerprint': database_fingerprint,
                    'database_names': database_names,
                }
                cache_key = hashlib.sha256(json.dumps(
                    cache_payload, sort_keys=True, separators=(',', ':'),
                ).encode('utf-8')).hexdigest()
                existing_evidence = record.get('_taxonomy_evidence') or self.manual_sequence_evidence.get(sequence_id) or {}
                existing_names = [
                    str(item.get('database') or '')
                    for item in existing_evidence.get('database_assignments', [])
                    if isinstance(item, dict)
                ]
                if (
                    existing_evidence.get('_manual_batch_cache_key') == cache_key
                    and existing_evidence.get('_manual_batch_cache_status') == 'COMPLETE'
                    and existing_names == database_names
                ):
                    record.update({
                        'taxonomy': str(existing_evidence.get('taxonomy') or 'NA'),
                        'assigned_rank': str(existing_evidence.get('assigned_rank') or 'NA'),
                        'taxonomy_status': str(existing_evidence.get('status') or 'UNRESOLVED'),
                        'taxonomy_support': str(existing_evidence.get('support') or ''),
                        'taxonomy_error': '',
                        '_taxonomy_evidence': existing_evidence,
                    })
                    self.manual_sequence_evidence[sequence_id] = existing_evidence
                    stage['cached_count'] = int(stage['cached_count']) + 1
                    manifest_payload['cache_hits'].append({
                        'sequence_id': sequence_id,
                        'candidate_id': str(record.get('candidate_id') or ''),
                        'sequence_sha256': sequence_sha256,
                        'cache_key': cache_key,
                    })
                    continue

                query_id = f'manual_candidate_{index:05d}_{sequence_sha256[:10]}'
                pending.append((sequence_id, record, sequence, query_id, cache_key))
                manifest_payload['queries'].append({
                    'query_id': query_id,
                    'sequence_id': sequence_id,
                    'candidate_id': str(record.get('candidate_id') or ''),
                    'sequence_sha256': sequence_sha256,
                    'cache_key': cache_key,
                })

            stage['candidate_count'] = len(included_manual)
            if not pending:
                stage['status'] = 'CACHED'
                manifest_payload['status'] = 'CACHED'
                self._persist_manual_sequence_selections()
                stage_manifest_path.write_text(
                    json.dumps(manifest_payload, indent=2, ensure_ascii=False) + '\n',
                    encoding='utf-8',
                )
                stage['manifest'] = str(stage_manifest_path)
                return stage

            query_fasta = taxonomy_dir / 'manual_candidates.fasta'
            _atomic_write_fasta(query_fasta, [(query_id, sequence) for _, _, sequence, query_id, _ in pending])
            classification_dir = taxonomy_dir / 'core_classification'
            stage['query_fasta'] = str(query_fasta)
            stage['classification_directory'] = str(classification_dir)
            stage['status'] = 'RUNNING'

            core_result = _core_classify_fasta(
                query_fasta, classification_dir, databases, threads=4,
            )
            primary_name = str(core_result.get('primary_database') or databases[0]['name'])
            database_by_name = {str(item['name']): item for item in databases}
            primary_database = database_by_name.get(primary_name, databases[0])
            assignment_rows = [
                dict(row) for row in core_result.get('assignment_rows', [])
                if isinstance(row, dict)
            ]
            potential_paths = core_result.get('potential_paths') or {}
            report_paths = core_result.get('report_paths') or {}

            for sequence_id, record, sequence, query_id, cache_key in pending:
                primary_raw = (core_result.get('per_database') or {}).get(primary_name, {}).get(query_id)
                summary = _core_result_as_summary(primary_raw, primary_database)
                primary_assignment_row = next((
                    row for row in assignment_rows
                    if str(row.get('database') or '') == primary_name
                    and str(row.get('sequence_id') or '') == query_id
                ), {})
                summary['qualified_hit_count'] = primary_assignment_row.get(
                    'qualified_hit_count', summary.get('qualified_hit_count', 0),
                )
                summary['near_best_hit_count'] = primary_assignment_row.get(
                    'near_best_hit_count', summary.get('near_best_hit_count', 0),
                )

                hits: list[dict[str, object]] = []
                database_assignments: list[dict[str, object]] = []
                for database_name in core_result.get('database_names', [str(item['name']) for item in databases]):
                    db_config = database_by_name.get(str(database_name))
                    if db_config is None:
                        continue
                    db_raw = (core_result.get('per_database') or {}).get(str(database_name), {}).get(query_id)
                    db_summary = _core_result_as_summary(db_raw, db_config)
                    db_assignment_row = next((
                        row for row in assignment_rows
                        if str(row.get('database') or '') == str(database_name)
                        and str(row.get('sequence_id') or '') == query_id
                    ), {})
                    db_summary['qualified_hit_count'] = db_assignment_row.get(
                        'qualified_hit_count', db_summary.get('qualified_hit_count', 0),
                    )
                    db_summary['near_best_hit_count'] = db_assignment_row.get(
                        'near_best_hit_count', db_summary.get('near_best_hit_count', 0),
                    )
                    database_assignments.append({'database': str(database_name), **db_summary})
                    potential_path = potential_paths.get(str(database_name))
                    if potential_path and Path(potential_path).is_file():
                        for hit in _read_tsv(Path(potential_path)):
                            if str(hit.get('sequence_id') or '') != query_id:
                                continue
                            evidence_tier = str(hit.get('evidence_tier') or '')
                            hits.append({
                                'ReadID': query_id,
                                'TargetID': str(hit.get('target_id') or ''),
                                'Identity': str(hit.get('identity_pct') or ''),
                                'QueryCoverage': str(hit.get('query_coverage_pct') or ''),
                                'TargetCoverage': str(hit.get('target_coverage_pct') or ''),
                                'AlignmentLength': str(hit.get('alignment_length') or ''),
                                'Taxonomy': str(hit.get('taxonomy') or ''),
                                'Qualified': 'no' if evidence_tier.upper().startswith('DIAGNOSTIC_') else 'yes',
                                'NearBest': str(hit.get('near_best') or ''),
                                'EvidenceTier': evidence_tier,
                                'Database': str(database_name),
                            })

                evidence = {
                    **summary,
                    'sequence_id': sequence_id,
                    'candidate_id': str(record.get('candidate_id') or ''),
                    'candidate_type': str(record.get('candidate_type') or ''),
                    'sequence_length': len(sequence),
                    'sequence_sha256': hashlib.sha256(sequence.encode('ascii')).hexdigest(),
                    'taxonomy_database': primary_name,
                    'database_assignments': database_assignments,
                    'hits': hits,
                    'run_directory': str(taxonomy_dir),
                    'report_path': str(report_paths.get(primary_name) or ''),
                    'database_report_paths': dict(report_paths),
                    'database_potential_paths': dict(potential_paths),
                    'classification_manifest': str(core_result.get('classification_manifest') or ''),
                    'database_provenance': core_result.get('database_provenance', []),
                    'reference': str(primary_database.get('reference_fasta') or ''),
                    '_manual_batch_cache_key': cache_key,
                    '_manual_batch_cache_status': 'COMPLETE',
                    '_manual_batch_query_id': query_id,
                }
                record.update({
                    'taxonomy': str(evidence.get('taxonomy') or 'NA'),
                    'assigned_rank': str(evidence.get('assigned_rank') or 'NA'),
                    'taxonomy_status': str(evidence.get('status') or 'UNRESOLVED'),
                    'taxonomy_support': str(evidence.get('support') or ''),
                    'best_hit': str(evidence.get('best_hit') or ''),
                    'best_identity': '' if evidence.get('best_identity') is None else str(evidence.get('best_identity')),
                    'best_query_coverage': '' if evidence.get('best_query_coverage') is None else str(evidence.get('best_query_coverage')),
                    'best_target_coverage': '' if evidence.get('best_target_coverage') is None else str(evidence.get('best_target_coverage')),
                    'qualified_hit_count': str(evidence.get('qualified_hit_count') or 0),
                    'near_best_hit_count': str(evidence.get('near_best_hit_count') or 0),
                    'assignment_confidence': str(evidence.get('assignment_confidence') or 'NONE'),
                    'assignment_basis': str(evidence.get('assignment_basis') or ''),
                    'best_guess_reason': str(evidence.get('best_guess_reason') or ''),
                    'consensus_taxonomy': str(evidence.get('consensus_taxonomy') or ''),
                    'consensus_assigned_rank': str(evidence.get('consensus_assigned_rank') or 'NA'),
                    'consensus_status': str(evidence.get('consensus_status') or 'UNRESOLVED'),
                    'taxonomy_support_pct': str(evidence.get('taxonomy_support_pct') or 0.0),
                    'taxonomy_lead_pct_points': str(evidence.get('taxonomy_lead_pct_points') or 0.0),
                    'best_guess_supporting_reference_count': str(evidence.get('best_guess_supporting_reference_count') or 0),
                    'best_guess_reference_count': str(evidence.get('best_guess_reference_count') or 0),
                    'taxonomy_error': '',
                    '_taxonomy_evidence': evidence,
                })
                self.manual_sequence_evidence[sequence_id] = evidence
                stage['classified_count'] = int(stage['classified_count']) + 1

            stage['status'] = 'COMPLETE'
            manifest_payload.update({
                'status': 'COMPLETE',
                'classification_manifest': str(core_result.get('classification_manifest') or ''),
                'database_provenance': core_result.get('database_provenance', []),
                'report_paths': dict(report_paths),
                'potential_paths': dict(potential_paths),
            })
        except Exception as exc:
            error = f'{type(exc).__name__}: {exc}'
            stage.update({
                'status': 'FAILED',
                'error': error,
                'failed_count': len(pending) if 'pending' in locals() else len(included_manual),
            })
            manifest_payload.update({'status': 'FAILED', 'error': error})
            if 'pending' in locals() and pending:
                affected = [(sid, record, sequence) for sid, record, sequence, _qid, _key in pending]
            elif not int(stage.get('cached_count') or 0):
                affected = included_manual
            else:
                affected = []
            stage['failed_count'] = len(affected)
            for sequence_id, record, _sequence in affected:
                record.update({
                    'taxonomy': 'NA',
                    'assigned_rank': 'NA',
                    'taxonomy_status': 'SCREEN_FAILED',
                    'taxonomy_support': 'Manual candidate taxonomy batch failed: ' + error,
                    'taxonomy_error': error,
                    '_taxonomy_evidence': {},
                })
                self.manual_sequence_evidence[sequence_id] = {}
        finally:
            self._persist_manual_sequence_selections()
            stage_manifest_path.write_text(
                json.dumps(manifest_payload, indent=2, ensure_ascii=False) + '\n',
                encoding='utf-8',
            )
            stage['manifest'] = str(stage_manifest_path)
        return stage

    def rebuild_final_cohort_outputs(self, data: dict | None = None) -> dict:
        """Rebuild cohort exports, adding accepted candidate sequences without relabelling assemblies."""
        import shutil

        with self.lock:
            batch_dir = self._latest_batch_job_dir()
            batch_name = str(self.latest_batch_info.get('batch_name') or batch_dir.name)
            signatures = self.latest_batch_info.get('sample_input_signatures') or {}
            original_rows = _read_tsv(batch_dir / 'final_taxonomic_assignments.tsv')
            if not original_rows:
                raise ValueError('The latest Process All taxonomy report is empty; rerun Process All before rebuilding.')
            row_by_id = {str(row.get('sequence_id') or ''): dict(row) for row in original_rows}
            assembled_records = _read_fasta_records(batch_dir / 'all_assembled_isolates.fasta')
            assembled_by_id = {header.split('|', 1)[0]: seq for header, seq in assembled_records}
            batch_manifest = {}
            try:
                batch_manifest = json.loads((batch_dir / 'run_manifest.json').read_text(encoding='utf-8'))
            except (OSError, ValueError, json.JSONDecodeError):
                batch_manifest = {}
            taxonomy_manifest = batch_manifest.get('final_consensus_taxonomy') or {}
            taxonomy_databases = [dict(row) for row in taxonomy_manifest.get('databases', []) if isinstance(row, dict)]
            if not taxonomy_databases:
                selection_snapshot = batch_manifest.get('taxonomy_database_selection') or {}
                selected_snapshot = selection_snapshot.get('selected_databases') or []
                taxonomy_databases = [
                    dict(row) for row in selected_snapshot if isinstance(row, dict)
                ]
            taxonomy_source_dir = batch_dir / 'assembled_taxonomy_screen'
            if not taxonomy_databases:
                # Older batches may not have recorded the database list in the
                # manifest. Recover names from the explicit per-database reports.
                for report_path in sorted(taxonomy_source_dir.glob('final_taxonomic_assignments_*.tsv')):
                    report_rows = _read_tsv(report_path)
                    name = str(report_rows[0].get('database') or '') if report_rows else ''
                    if name:
                        taxonomy_databases.append({'name': name})

            included_manual = []
            skipped_manual = []
            for sid, record in sorted(self.manual_sequence_selections.items()):
                if str(record.get('batch_name') or '') != batch_name:
                    continue
                if sid not in row_by_id:
                    skipped_manual.append({'sequence_id': sid, 'reason': 'Isolate is absent from the latest batch report.'})
                    continue
                expected_signature = str(signatures.get(sid) or '') if isinstance(signatures, dict) else ''
                if not expected_signature or str(record.get('input_signature') or '') != expected_signature:
                    skipped_manual.append({'sequence_id': sid, 'reason': 'Input-read signature does not match the latest batch.'})
                    continue
                if sid in assembled_by_id:
                    skipped_manual.append({'sequence_id': sid, 'reason': 'A final consensus exists; manual candidate not added as a duplicate.'})
                    continue
                sequence = str(record.get('_sequence') or self.manual_sequence_sequences.get(sid) or '').upper()
                if not sequence or hashlib.sha256(sequence.encode('ascii')).hexdigest() != str(record.get('sequence_sha256') or ''):
                    skipped_manual.append({'sequence_id': sid, 'reason': 'Persisted candidate sequence is missing or fails its SHA-256 check.'})
                    continue
                included_manual.append((sid, record, sequence))

            stamp = datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ') + '_' + uuid.uuid4().hex[:6]
            rebuild_dir = batch_dir / 'final_cohort_rebuilds' / stamp
            rebuild_dir.mkdir(parents=True, exist_ok=False)

            # Manual-candidate taxonomy is deferred until all review decisions
            # have been saved, then submitted as one multi-query FASTA.
            manual_taxonomy_stage = self._classify_manual_candidates_batch(
                rebuild_dir, included_manual, taxonomy_databases,
            )

            assembled_fasta = rebuild_dir / 'all_assembled_isolates.fasta'
            source_assembled_fasta = batch_dir / 'all_assembled_isolates.fasta'
            if source_assembled_fasta.is_file():
                shutil.copy2(source_assembled_fasta, assembled_fasta)
            else:
                assembled_fasta.write_text('', encoding='utf-8')

            combined_records = [
                (f'{sid}|sequence_type=ASSEMBLED_CONSENSUS', sequence)
                for sid, sequence in assembled_by_id.items()
            ]
            for sid, record, sequence in included_manual:
                combined_records.append((
                    f'{sid}|sequence_type={record.get("sequence_type")}|candidate={record.get("candidate_id")}',
                    sequence,
                ))
            combined_fasta = rebuild_dir / 'all_accepted_marker_sequences.fasta'
            _atomic_write_fasta(combined_fasta, combined_records)

            final_fields = list(original_rows[0].keys())
            additional_fields = [
                'sequence_included', 'sequence_type', 'manual_acceptance_status',
                'selected_candidate_id', 'selected_read_ids', 'selected_primers',
                'selected_source_files', 'candidate_qc_class', 'manual_reviewer',
                'manual_accepted_at', 'manual_acceptance_notes',
                'original_assembly_status', 'manual_taxonomy_error',
                'assignment_confidence', 'assignment_basis', 'best_guess_reason',
                'consensus_taxonomy', 'consensus_assigned_rank', 'consensus_status',
                'taxonomy_support_pct', 'taxonomy_lead_pct_points',
                'best_guess_supporting_reference_count', 'best_guess_reference_count',
                'database_assignments',
            ]
            for field in additional_fields:
                if field not in final_fields:
                    final_fields.append(field)

            final_rows = []
            manual_ids = {sid for sid, _, _ in included_manual}
            manual_lookup = {sid: record for sid, record, _ in included_manual}
            for sid, row in row_by_id.items():
                if sid in assembled_by_id:
                    row.update({
                        'sequence_included': 'YES',
                        'sequence_type': 'ASSEMBLED_CONSENSUS',
                        'manual_acceptance_status': 'NOT_APPLICABLE',
                    })
                else:
                    row.update({
                        'sequence_included': 'NO',
                        'sequence_type': 'NONE',
                        'manual_acceptance_status': 'NOT_ACCEPTED',
                    })
                if sid in manual_ids:
                    record = manual_lookup[sid]
                    evidence = record.get('_taxonomy_evidence') or self.manual_sequence_evidence.get(sid) or {}
                    row.update({
                        'sequence_length': str(record.get('sequence_length') or ''),
                        'taxonomy': str(evidence.get('taxonomy') or record.get('taxonomy') or 'NA'),
                        'assigned_rank': str(evidence.get('assigned_rank') or record.get('assigned_rank') or 'NA'),
                        'taxonomy_status': str(evidence.get('status') or record.get('taxonomy_status') or 'NOT_SCREENED'),
                        'primary_assignment_method': 'CORE_BRANCHMANAGER_CLASSIFIER_MANUAL_SEQUENCE' if evidence else 'MANUAL_SEQUENCE_NOT_SCREENED',
                        'taxonomy_support': str(evidence.get('support') or record.get('taxonomy_support') or ''),
                        'assignment_confidence': str(evidence.get('assignment_confidence') or record.get('assignment_confidence') or 'NONE'),
                        'assignment_basis': str(evidence.get('assignment_basis') or record.get('assignment_basis') or ''),
                        'best_guess_reason': str(evidence.get('best_guess_reason') or record.get('best_guess_reason') or ''),
                        'consensus_taxonomy': str(evidence.get('consensus_taxonomy') or record.get('consensus_taxonomy') or ''),
                        'consensus_assigned_rank': str(evidence.get('consensus_assigned_rank') or record.get('consensus_assigned_rank') or 'NA'),
                        'consensus_status': str(evidence.get('consensus_status') or record.get('consensus_status') or 'UNRESOLVED'),
                        'taxonomy_support_pct': str(evidence.get('taxonomy_support_pct') or record.get('taxonomy_support_pct') or 0.0),
                        'taxonomy_lead_pct_points': str(evidence.get('taxonomy_lead_pct_points') or record.get('taxonomy_lead_pct_points') or 0.0),
                        'best_guess_supporting_reference_count': str(evidence.get('best_guess_supporting_reference_count') or record.get('best_guess_supporting_reference_count') or 0),
                        'best_guess_reference_count': str(evidence.get('best_guess_reference_count') or record.get('best_guess_reference_count') or 0),
                        'best_hit': str(evidence.get('best_hit') or record.get('best_hit') or ''),
                        'best_identity': str(evidence.get('best_identity') if evidence.get('best_identity') is not None else record.get('best_identity') or ''),
                        'best_query_coverage': str(evidence.get('best_query_coverage') if evidence.get('best_query_coverage') is not None else record.get('best_query_coverage') or ''),
                        'best_target_coverage': str(evidence.get('best_target_coverage') if evidence.get('best_target_coverage') is not None else record.get('best_target_coverage') or ''),
                        'qualified_hit_count': str(evidence.get('qualified_hit_count') or record.get('qualified_hit_count') or 0),
                        'near_best_hit_count': str(evidence.get('near_best_hit_count') or record.get('near_best_hit_count') or 0),
                        'sequence_sha256': str(record.get('sequence_sha256') or ''),
                        'sequence_included': 'YES',
                        'sequence_type': str(record.get('sequence_type') or 'MANUAL_PARTIAL_READ'),
                        'manual_acceptance_status': 'ACCEPTED',
                        'selected_candidate_id': str(record.get('candidate_id') or ''),
                        'selected_read_ids': str(record.get('selected_read_ids') or ''),
                        'selected_primers': str(record.get('selected_primers') or ''),
                        'selected_source_files': str(record.get('source_files') or ''),
                        'candidate_qc_class': str(record.get('candidate_qc_class') or ''),
                        'manual_reviewer': str(record.get('reviewer') or ''),
                        'manual_accepted_at': str(record.get('accepted_at') or ''),
                        'manual_acceptance_notes': str(record.get('notes') or ''),
                        'original_assembly_status': str(record.get('original_assembly_status') or row.get('assembly_status') or ''),
                        'manual_taxonomy_error': str(record.get('taxonomy_error') or ''),
                        'database_assignments': json.dumps(evidence.get('database_assignments') or [], ensure_ascii=False),
                    })
                elif sid not in assembled_by_id:
                    row.update({
                        'selected_candidate_id': '', 'selected_read_ids': '',
                        'selected_primers': '', 'selected_source_files': '',
                        'candidate_qc_class': '', 'manual_reviewer': '',
                        'manual_accepted_at': '', 'manual_acceptance_notes': '',
                        'original_assembly_status': str(row.get('assembly_status') or ''),
                        'manual_taxonomy_error': '',
                    })
                final_rows.append(row)
            final_taxonomy_tsv = rebuild_dir / 'final_taxonomic_assignments.tsv'
            _atomic_write_tsv(final_taxonomy_tsv, final_fields, final_rows)

            potential_source = batch_dir / 'potential_taxonomic_assignments.tsv'
            potential_rows = _read_tsv(potential_source) if potential_source.is_file() else []
            potential_fields = list(potential_rows[0].keys()) if potential_rows else [
                'sequence_id', 'query_id', 'target_id', 'taxonomy', 'identity_pct',
                'query_coverage_pct', 'target_coverage_pct', 'alignment_length',
                'qualified', 'near_best', 'identity_delta_pct', 'primary_taxonomy',
                'primary_assigned_rank', 'review_flag',
            ]
            for field in ('database', 'sequence_type', 'selected_candidate_id'):
                if field not in potential_fields:
                    potential_fields.append(field)
            for sid, record, _ in included_manual:
                evidence = record.get('_taxonomy_evidence') or self.manual_sequence_evidence.get(sid) or {}
                for hit in evidence.get('hits') or []:
                    potential_rows.append({
                        'sequence_id': sid,
                        'database': str(hit.get('Database') or hit.get('database') or ''),
                        'query_id': str(hit.get('ReadID') or ''),
                        'target_id': str(hit.get('TargetID') or ''),
                        'taxonomy': str(hit.get('Taxonomy') or ''),
                        'identity_pct': str(hit.get('Identity') or ''),
                        'query_coverage_pct': str(hit.get('QueryCoverage') or ''),
                        'target_coverage_pct': str(hit.get('TargetCoverage') or ''),
                        'alignment_length': str(hit.get('AlignmentLength') or ''),
                        'qualified': str(hit.get('Qualified') or ''),
                        'near_best': str(hit.get('NearBest') or ''),
                        'identity_delta_pct': str(hit.get('IdentityDelta') or ''),
                        'primary_taxonomy': str(evidence.get('taxonomy') or record.get('taxonomy') or 'NA'),
                        'primary_assigned_rank': str(evidence.get('assigned_rank') or record.get('assigned_rank') or 'NA'),
                        'taxonomy_status': str(evidence.get('status') or record.get('taxonomy_status') or 'NOT_SCREENED'),
                        'assignment_confidence': str(evidence.get('assignment_confidence') or record.get('assignment_confidence') or 'NONE'),
                        'assignment_basis': str(evidence.get('assignment_basis') or record.get('assignment_basis') or ''),
                        'best_guess_reason': str(evidence.get('best_guess_reason') or record.get('best_guess_reason') or ''),
                        'review_flag': 'MANUALLY_ACCEPTED_CANDIDATE',
                        'sequence_type': str(record.get('sequence_type') or ''),
                        'selected_candidate_id': str(record.get('candidate_id') or ''),
                    })
            potential_taxonomy_tsv = rebuild_dir / 'potential_taxonomic_assignments.tsv'
            _atomic_write_tsv(potential_taxonomy_tsv, potential_fields, potential_rows)

            # Recreate a report for every database used by the original batch.
            # Accepted manual candidates replace that isolate's NOT_ASSEMBLED
            # row without altering the source assembly/QC status.
            database_assignment_reports: dict[str, Path] = {}
            database_potential_reports: dict[str, Path] = {}
            all_database_assignment_rows: list[dict[str, object]] = []
            all_database_potential_rows: list[dict[str, object]] = []
            for database in taxonomy_databases:
                db_name = str(database.get('name') or '').strip()
                if not db_name:
                    continue
                safe_db = _taxonomy_database_safe_name(db_name)
                source_report = taxonomy_source_dir / f'final_taxonomic_assignments_{safe_db}.tsv'
                report_rows = _read_tsv(source_report) if source_report.is_file() else []
                report_fields = list(report_rows[0].keys()) if report_rows else [
                    'sequence_id', 'database', 'best_hit', 'best_identity', 'taxonomy',
                    'source_classifier_confidence', 'query_coverage', 'target_coverage',
                    'alignment_length', 'query_length', 'target_length', 'mismatches',
                    'gaps', 'assignment_status', 'taxonomy_support_pct',
                    'taxonomy_lead_pct_points', 'assigned_rank', 'evidence_tier',
                    'candidate_count', 'qualified_hit_count', 'near_best_hit_count',
                    'alignment_evidence_status', 'assignment_evidence_level',
                    'evidence_interpretation', 'reference_fasta', 'taxonomy_table',
                ]
                for extra in (
                    'sequence_type', 'manual_acceptance_status', 'selected_candidate_id',
                    'selected_read_ids', 'selected_primers', 'selected_source_files',
                    'manual_reviewer', 'manual_accepted_at', 'manual_acceptance_notes',
                    'original_assembly_status', 'sequence_sha256',
                ):
                    if extra not in report_fields:
                        report_fields.append(extra)
                for existing_row in report_rows:
                    for field in report_fields:
                        existing_row.setdefault(field, '')
                report_index = {str(row.get('sequence_id') or ''): index for index, row in enumerate(report_rows)}
                db_potential_source = taxonomy_source_dir / f'potential_taxonomic_assignments_{safe_db}.tsv'
                potential_db_rows = _read_tsv(db_potential_source) if db_potential_source.is_file() else []
                potential_db_fields = list(potential_db_rows[0].keys()) if potential_db_rows else [
                    'sequence_id', 'database', 'target_id', 'identity_pct',
                    'query_coverage_pct', 'target_coverage_pct', 'alignment_length',
                    'taxonomy', 'near_best', 'evidence_tier', 'hit_rank',
                ]
                for extra in ('sequence_type', 'selected_candidate_id', 'review_flag'):
                    if extra not in potential_db_fields:
                        potential_db_fields.append(extra)
                for existing_hit in potential_db_rows:
                    for field in potential_db_fields:
                        existing_hit.setdefault(field, '')

                for sid, record, _sequence in included_manual:
                    evidence = record.get('_taxonomy_evidence') or self.manual_sequence_evidence.get(sid) or {}
                    summary = next((
                        dict(item) for item in evidence.get('database_assignments', [])
                        if str(item.get('database') or '') == db_name
                    ), None)
                    if summary is None:
                        summary = {
                            'taxonomy': 'NA', 'assigned_rank': 'NA', 'status': 'NOT_SCREENED',
                            'best_hit': '', 'best_identity': '', 'best_query_coverage': '',
                            'best_target_coverage': '', 'qualified_hit_count': 0,
                            'near_best_hit_count': 0, 'assignment_confidence': 'NONE',
                            'assignment_basis': 'NOT_SCREENED',
                            'best_guess_reason': str(evidence.get('taxonomy_error') or 'No result for this database.'),
                        }
                    manual_row = {
                        'sequence_id': sid,
                        'database': db_name,
                        'best_hit': summary.get('best_hit', ''),
                        'best_identity': summary.get('best_identity', ''),
                        'taxonomy': summary.get('taxonomy', 'NA'),
                        'source_classifier_confidence': summary.get('source_classifier_confidence', ''),
                        'query_coverage': summary.get('best_query_coverage', ''),
                        'target_coverage': summary.get('best_target_coverage', ''),
                        'alignment_length': summary.get('alignment_length', ''),
                        'query_length': summary.get('query_length', ''),
                        'target_length': summary.get('target_length', ''),
                        'mismatches': summary.get('mismatches', ''),
                        'gaps': summary.get('gaps', ''),
                        'assignment_status': summary.get('status', 'NOT_SCREENED'),
                        'taxonomy_support_pct': summary.get('taxonomy_support_pct', ''),
                        'taxonomy_lead_pct_points': summary.get('taxonomy_lead_pct_points', ''),
                        'assigned_rank': summary.get('assigned_rank', 'NA'),
                        'evidence_tier': summary.get('evidence_tier', summary.get('assignment_basis', 'NONE')),
                        'candidate_count': summary.get('candidate_count', summary.get('best_guess_reference_count', 0)),
                        'qualified_hit_count': summary.get('qualified_hit_count', 0),
                        'near_best_hit_count': summary.get('near_best_hit_count', 0),
                        'alignment_evidence_status': summary.get('alignment_evidence_status', 'NOT_ASSESSED'),
                        'assignment_evidence_level': summary.get('assignment_evidence_level', summary.get('assignment_confidence', 'UNRESOLVED')),
                        'evidence_interpretation': summary.get('best_guess_reason', summary.get('support', '')),
                        'reference_fasta': summary.get('reference_fasta', database.get('reference_fasta', '')),
                        'taxonomy_table': summary.get('taxonomy_table', database.get('taxonomy_table', '')),
                        'sequence_type': record.get('sequence_type', 'MANUAL_PARTIAL_READ'),
                        'manual_acceptance_status': 'ACCEPTED',
                        'selected_candidate_id': record.get('candidate_id', ''),
                        'selected_read_ids': record.get('selected_read_ids', ''),
                        'selected_primers': record.get('selected_primers', ''),
                        'selected_source_files': record.get('source_files', ''),
                        'manual_reviewer': record.get('reviewer', ''),
                        'manual_accepted_at': record.get('accepted_at', ''),
                        'manual_acceptance_notes': record.get('notes', ''),
                        'original_assembly_status': record.get('original_assembly_status', ''),
                        'sequence_sha256': record.get('sequence_sha256', ''),
                    }
                    if sid in report_index:
                        report_rows[report_index[sid]] = manual_row
                    else:
                        report_index[sid] = len(report_rows)
                        report_rows.append(manual_row)

                    for hit in evidence.get('hits') or []:
                        hit_db = str(hit.get('Database') or hit.get('database') or '')
                        if hit_db != db_name:
                            continue
                        potential_db_rows.append({
                            'sequence_id': sid,
                            'database': db_name,
                            'target_id': str(hit.get('TargetID') or ''),
                            'identity_pct': str(hit.get('Identity') or ''),
                            'query_coverage_pct': str(hit.get('QueryCoverage') or ''),
                            'target_coverage_pct': str(hit.get('TargetCoverage') or ''),
                            'alignment_length': str(hit.get('AlignmentLength') or ''),
                            'taxonomy': str(hit.get('Taxonomy') or ''),
                            'near_best': str(hit.get('NearBest') or ''),
                            'evidence_tier': str(hit.get('EvidenceTier') or ''),
                            'hit_rank': '',
                            'sequence_type': str(record.get('sequence_type') or ''),
                            'selected_candidate_id': str(record.get('candidate_id') or ''),
                            'review_flag': 'MANUALLY_ACCEPTED_CANDIDATE',
                        })

                report_path = rebuild_dir / f'final_taxonomic_assignments_{safe_db}.tsv'
                _atomic_write_tsv(report_path, report_fields, report_rows)
                potential_path = rebuild_dir / f'potential_taxonomic_assignments_{safe_db}.tsv'
                _atomic_write_tsv(potential_path, potential_db_fields, potential_db_rows)
                database_assignment_reports[db_name] = report_path
                database_potential_reports[db_name] = potential_path
                all_database_assignment_rows.extend(report_rows)
                all_database_potential_rows.extend(potential_db_rows)

            if database_assignment_reports:
                combined_db_report = rebuild_dir / 'final_taxonomic_assignments_all_databases.tsv'
                combined_db_fields = list(all_database_assignment_rows[0].keys()) if all_database_assignment_rows else ['sequence_id', 'database']
                _atomic_write_tsv(combined_db_report, combined_db_fields, all_database_assignment_rows)
                combined_db_potential = rebuild_dir / 'potential_taxonomic_assignments_all_databases.tsv'
                combined_potential_fields = list(all_database_potential_rows[0].keys()) if all_database_potential_rows else [
                    'sequence_id', 'database', 'target_id', 'identity_pct', 'query_coverage_pct',
                    'target_coverage_pct', 'alignment_length', 'taxonomy', 'near_best', 'evidence_tier', 'hit_rank',
                ]
                _atomic_write_tsv(combined_db_potential, combined_potential_fields, all_database_potential_rows)
                # The long-format all-database table is also the canonical combined
                # potential-hit report in a rebuilt bundle.
                _atomic_write_tsv(potential_taxonomy_tsv, combined_potential_fields, all_database_potential_rows)
            else:
                combined_db_report = None
                combined_db_potential = None

            selection_rows = [
                {key: value for key, value in record.items() if not str(key).startswith('_')}
                for sid, record in sorted(self.manual_sequence_selections.items())
                if str(record.get('batch_name') or '') == batch_name
            ]
            selection_fields = list(selection_rows[0].keys()) if selection_rows else [
                'sequence_id', 'batch_name', 'candidate_id', 'sequence_type', 'candidate_type',
                'selected_read_ids', 'selected_primers', 'source_files', 'candidate_qc_class',
                'original_assembly_status', 'sequence_length', 'sequence_sha256',
                'input_signature', 'reviewer', 'accepted_at', 'notes', 'taxonomy',
                'assigned_rank', 'taxonomy_status', 'taxonomy_support', 'best_hit',
                'best_identity', 'best_query_coverage', 'best_target_coverage',
                'qualified_hit_count', 'near_best_hit_count', 'taxonomy_error',
                'assignment_confidence', 'assignment_basis', 'best_guess_reason',
                'consensus_taxonomy', 'consensus_assigned_rank', 'consensus_status',
                'taxonomy_support_pct', 'taxonomy_lead_pct_points',
                'best_guess_supporting_reference_count', 'best_guess_reference_count',
            ]
            selections_tsv = rebuild_dir / 'manual_sequence_selections.tsv'
            _atomic_write_tsv(selections_tsv, selection_fields, selection_rows)
            manual_fasta = rebuild_dir / 'manual_sequence_selections.fasta'
            _atomic_write_fasta(manual_fasta, [(sid, sequence) for sid, _, sequence in included_manual])

            rebuild_manifest = {
                'batch_name': batch_name,
                'source_batch_directory': str(batch_dir),
                'created_at': datetime.now(timezone.utc).isoformat(timespec='seconds'),
                'assembled_consensus_count': len(assembled_records),
                'manually_accepted_sequence_count': len(included_manual),
                'combined_accepted_sequence_count': len(combined_records),
                'skipped_manual_selections': skipped_manual,
                'assembly_statuses_preserved': True,
                'assembled_fasta_is_original_consensus_only': True,
                'manual_sequences_are_separate_records': True,
                'taxonomy_databases': [str(item.get('name') or '') for item in taxonomy_databases],
                'manual_candidate_taxonomy': manual_taxonomy_stage,
                'per_database_assignment_reports': {name: str(path) for name, path in database_assignment_reports.items()},
                'per_database_potential_reports': {name: str(path) for name, path in database_potential_reports.items()},
            }
            (rebuild_dir / 'cohort_rebuild_manifest.json').write_text(
                json.dumps(rebuild_manifest, indent=2, ensure_ascii=False) + '\n', encoding='utf-8',
            )
            bundle = self.out / f'{batch_name}_final_cohort_outputs_{stamp}.zip'
            with zipfile.ZipFile(bundle, 'w', compression=zipfile.ZIP_DEFLATED) as archive:
                for path in sorted(rebuild_dir.rglob('*')):
                    if path.is_file():
                        archive.write(path, path.relative_to(rebuild_dir).as_posix())

            relative = lambda path: '/artifact?path=' + urllib.parse.quote(path.relative_to(self.out).as_posix())
            return {
                'batch_name': batch_name,
                'rebuild_directory': str(rebuild_dir),
                'bundle': bundle.name,
                'bundle_url': '/artifact?path=' + urllib.parse.quote(bundle.name),
                'final_taxonomic_assignments_url': relative(final_taxonomy_tsv),
                'potential_taxonomic_assignments_url': relative(potential_taxonomy_tsv),
                'all_assembled_isolates_fasta_url': relative(assembled_fasta),
                'all_accepted_marker_sequences_fasta': str(combined_fasta),
                'all_accepted_marker_sequences_url': relative(combined_fasta),
                'manual_sequence_selections_url': relative(selections_tsv),
                'database_assignment_reports': {
                    name: {'path': str(path), 'url': relative(path)}
                    for name, path in database_assignment_reports.items()
                },
                'database_potential_reports': {
                    name: {'path': str(path), 'url': relative(path)}
                    for name, path in database_potential_reports.items()
                },
                'all_databases_assignment_report_url': relative(combined_db_report) if combined_db_report else '',
                'all_databases_potential_report_url': relative(combined_db_potential) if combined_db_potential else '',
                'assembled_consensus_count': len(assembled_records),
                'manually_accepted_sequence_count': len(included_manual),
                'combined_accepted_sequence_count': len(combined_records),
                'skipped_manual_selections': skipped_manual,
                'manual_taxonomy_stage': manual_taxonomy_stage,
            }

    def process_all(self, data: dict) -> dict:
        """Run Paper Trail, assign taxonomy to final consensuses and bundle results."""
        import shutil
        if not self.map_rows:
            raise ValueError('Load a Mailroom sample map or create a quick map from selected AB1 files first')
        missing = [row['file'] for row in self.map_rows if not Path(row['file']).is_file()]
        if missing:
            raise ValueError(f'{len(missing)} mapped read file(s) are missing; first missing file: {missing[0]}')
        if any(not row.get('primer') or row.get('direction') not in {'forward', 'reverse'} for row in self.map_rows):
            raise ValueError('Every read needs a primer name and forward/reverse direction before batch processing')

        active_id = str(data.get('sequence_id') or '').strip()
        if active_id and data.get('reads'):
            overrides = {str(row.get('file') or ''): row for row in data['reads']}
            for row in self.map_rows:
                if row['sequence_id'] != active_id:
                    continue
                update = overrides.get(row['file'], {})
                primer = str(update.get('primer') or '').strip()
                direction = str(update.get('direction') or '').strip().lower()
                if primer:
                    row['primer'] = primer
                if direction in {'forward', 'reverse'}:
                    row['direction'] = direction
            mode = str(data.get('processing_mode') or 'map').lower()
            if mode in {'assemble', 'best_read'}:
                for row in self.map_rows:
                    if row['sequence_id'] == active_id:
                        row['processing_mode'] = mode

        allowed_settings = {
            'min_quality': int, 'min_read_length': int, 'min_final_length': int,
            'min_mean_quality': float, 'max_output_expected_errors': float,
            'warn_n_percent': float, 'max_n_percent': float,
            'min_overlap': int, 'min_overlap_identity': float,
        }
        defaults = self.state()['policy']
        submitted = data.get('settings') or {}
        settings = {}
        for name, kind in allowed_settings.items():
            try:
                settings[name] = kind(submitted.get(name, defaults[name]))
            except (TypeError, ValueError) as exc:
                raise ValueError(f'Invalid QC setting {name}: {submitted.get(name)!r}') from exc
        sequence_type = str(data.get('sequence_type') or '16S').strip().upper()
        if sequence_type not in _SEQUENCE_TYPE_PROFILES:
            raise ValueError(f'Unsupported sequence type profile: {sequence_type!r}')
        custom_primer_sequences = _parse_custom_primer_sequences(data.get('custom_primer_sequences'))
        if not (100 <= settings['min_read_length'] <= 5000):
            raise ValueError('Minimum usable read length must be between 100 and 5000 bp')
        if not (100 <= settings['min_final_length'] <= 10000):
            raise ValueError('Minimum final sequence length must be between 100 and 10000 bp')
        if not (0 <= settings['min_quality'] <= 60):
            raise ValueError('Phred trimming cutoff must be between 0 and 60')
        if not (0 <= settings['min_overlap_identity'] <= 1):
            raise ValueError('Minimum overlap identity must be between 0 and 1')
        if settings['min_overlap'] < 1:
            raise ValueError('Minimum read overlap must be at least 1 bp')
        if not (0 <= settings['warn_n_percent'] <= settings['max_n_percent'] <= 100):
            raise ValueError('N-percent warning/failure thresholds must satisfy 0 <= warning <= failure <= 100')

        rerun_taxonomy = bool(data.get('rerun_taxonomy'))
        selected_taxonomy_databases = self.selected_taxonomy_databases()
        if rerun_taxonomy and not selected_taxonomy_databases:
            raise ValueError(
                'Fresh read-level screening was requested, but no taxonomy databases are selected. '
                'Select at least one database in the taxonomy database panel.'
            )

        with self.lock:
            # Refresh again inside the execution lock so a configuration edit
            # made while this request was waiting cannot be missed. The returned
            # list is then held as this batch's immutable database snapshot.
            selected_taxonomy_databases = self.selected_taxonomy_databases()
            if rerun_taxonomy and not selected_taxonomy_databases:
                raise ValueError(
                    'Fresh read-level screening was requested, but no taxonomy databases are selected. '
                    'Select at least one database in the taxonomy database panel.'
                )
            # Process All always performs final-consensus classification when
            # databases are selected, even when optional read-level screening is
            # disabled. Validate mappings before base-calling/QC/assembly begins.
            _validate_taxonomy_database_configuration(selected_taxonomy_databases)
            stamp = datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ')
            batch_name = f'{stamp}_batch_{uuid.uuid4().hex[:6]}'
            job_dir = self.jobs / batch_name
            job_dir.mkdir(parents=True, exist_ok=False)
            map_path = job_dir / 'resolved_read_map.tsv'
            _write_map(map_path, self.map_rows)
            sample_ids = {row['sequence_id'] for row in self.map_rows}
            sample_input_signatures = {
                sid: self._sample_input_signature(sid) for sid in sorted(sample_ids)
            }
            batch_decisions = [self.decisions[key] for key in sorted(sample_ids) if key in self.decisions]
            batch_review_path = job_dir / 'marker_review_decisions.tsv'
            if batch_decisions:
                with open(batch_review_path, 'w', newline='', encoding='utf-8') as handle:
                    writer = csv.DictWriter(handle, fieldnames=['sequence_id', 'decision', 'reviewer', 'notes'], delimiter='\t')
                    writer.writeheader()
                    writer.writerows(batch_decisions)
            manual_read_selections = {
                str(row.get('sequence_id') or ''): str(row.get('selected_read_id') or '').strip()
                for row in self.marker_review_rows
                if str(row.get('read_selection_source') or '').strip().upper() == 'MANUAL'
                and str(row.get('selected_read_id') or '').strip()
            } if self.marker_review_rows else {}
            manifest = RunManifest(job_dir, 'sanger_studio_batch')
            manifest.data['settings'] = dict(
                settings, sequence_type=sequence_type, custom_primer_sequences=custom_primer_sequences,
                manual_fallback_read_selections=manual_read_selections,
            )
            manifest.data['sample_count'] = len({row['sequence_id'] for row in self.map_rows})
            manifest.data['sample_input_signatures'] = sample_input_signatures
            taxonomy_config_record = None
            taxonomy_config_path = Path(getattr(self, 'taxonomy_databases_path', '') or '')
            if taxonomy_config_path.is_file():
                taxonomy_config_record = manifest.add_input(
                    taxonomy_config_path, role='taxonomy_database_configuration', required=False,
                )
            manifest.data['taxonomy_database_selection'] = {
                'configuration_path': str(taxonomy_config_path.resolve()) if taxonomy_config_record else '',
                'configuration_sha256': (taxonomy_config_record or {}).get('sha256', ''),
                'selected_databases': [dict(item) for item in selected_taxonomy_databases],
                'selection_captured_at': datetime.now(timezone.utc).isoformat(timespec='seconds'),
            }
            if self.map_path and self.map_path.is_file():
                manifest.add_input(self.map_path, role='source_sample_map')
            if self.review_path.is_file():
                manifest.add_input(self.review_path, role='manual_review_decisions')
            manifest.data['taxonomy_screen'] = {
                'mode': 'fresh_core_classifier' if rerun_taxonomy else (
                    'assistant_onboarding_cache' if self.onboarding_taxonomy else 'disabled'
                ),
                'enabled': rerun_taxonomy,
                'reference': self.screen_ref if rerun_taxonomy else None,
                'taxonomy_table': (self.screen_taxa or None) if rerun_taxonomy else None,
                'pre_screened_source': (self.onboarding_taxonomy or {}).get('root') if not rerun_taxonomy else None,
            }
            if not rerun_taxonomy and self.onboarding_taxonomy:
                for source_path in self.onboarding_taxonomy.get('loaded_files', []):
                    if Path(source_path).is_file():
                        manifest.add_input(source_path, role='pre_screened_onboarding_taxonomy')
            manifest.add_input(map_path, role='resolved_read_map')
            for row in self.map_rows:
                manifest.add_input(row['file'], role=f'raw_trace:{row["sequence_id"]}')
            manifest.write()
            manifest.add_stage('paper_trail', 'RUNNING', detail='Batch base-calling, trimming, QC and assembly')
            if rerun_taxonomy:
                manifest.add_stage(
                    'taxonomy_screen', 'RUNNING',
                    detail=f'Core classifier screening of current trimmed reads against {len(selected_taxonomy_databases)} selected database(s); primary={Path(self.screen_ref).name}',
                )
            try:
                output = paper_trail.run_paper_trail(
                    [], job_dir, sample_map=map_path,
                    primers=paper_trail.DEFAULT_PRIMERS,
                    primer_sequences=custom_primer_sequences,
                    min_quality=settings['min_quality'],
                    min_read_length=settings['min_read_length'],
                    min_length=settings['min_final_length'],
                    min_mean_quality=settings['min_mean_quality'],
                    max_output_expected_errors=settings['max_output_expected_errors'],
                    warn_n_percent=settings['warn_n_percent'],
                    max_n_percent=settings['max_n_percent'],
                    min_overlap=settings['min_overlap'],
                    min_overlap_identity=settings['min_overlap_identity'],
                    screen_ref=self.screen_ref or None if rerun_taxonomy else None,
                    screen_taxa=self.screen_taxa or None if rerun_taxonomy else None,
                    taxonomy_databases=selected_taxonomy_databases if rerun_taxonomy else None,
                    selected_read_ids=manual_read_selections,
                    threads=4,
                    assemble=True,
                )
                taxonomy_summary_path = job_dir / 'read_taxonomy_screen' / 'taxonomy_all_databases.tsv'
                if not taxonomy_summary_path.is_file():
                    taxonomy_summary_path = job_dir / 'read_taxonomy_screen' / 'taxonomy.tsv'
                taxonomy_hits_path = job_dir / 'read_taxonomy_screen' / 'read_taxonomy_hits_all_databases.tsv'
                if not taxonomy_hits_path.is_file():
                    taxonomy_hits_path = job_dir / 'read_taxonomy_screen' / 'read_taxonomy_hits.tsv'
                taxonomy_assignment_count = max(0, len(_read_tsv(taxonomy_summary_path))) if taxonomy_summary_path.is_file() else 0
                taxonomy_hit_count = max(0, len(_read_tsv(taxonomy_hits_path))) if taxonomy_hits_path.is_file() else 0
                if rerun_taxonomy:
                    manifest.add_stage(
                        'taxonomy_screen', 'COMPLETE',
                        detail=(f'Core classifier completed across {len(selected_taxonomy_databases)} selected database(s); primary: {Path(self.screen_ref).name}. '
                                f'{taxonomy_assignment_count} read assignment(s), {taxonomy_hit_count} candidate hit(s)'),
                    )
                batch_taxonomy_freshness = 'NOT_USED'
                if not rerun_taxonomy and self.onboarding_taxonomy:
                    batch_taxonomy_freshness = self._write_pre_screened_batch_taxonomy(
                        job_dir, current_trimmed_fasta=output.get('trimmed_fasta'),
                    )
                # Taxonomic assignment is delegated to the same core BranchManager
                # classifier used by Assistant. Sanger-specific assembly/QC remains
                # in Paper Trail; no local Sanger resolver is used here.
                assembled_records = []
                assembled_fasta_path = Path(output.get('assembled_fasta') or '')
                if assembled_fasta_path.is_file():
                    for header, sequence in paper_trail.read_fasta(str(assembled_fasta_path)):
                        sequence_id = str(header).strip()
                        sequence = ''.join(str(sequence).split()).upper()
                        if sequence:
                            assembled_records.append((sequence_id, sequence))
                final_fasta = job_dir / 'all_assembled_isolates.fasta'
                final_taxonomy_tsv = job_dir / 'final_taxonomic_assignments.tsv'
                final_rows: list[dict[str, object]] = []
                # Use the database snapshot captured under the run lock above;
                # do not reload configuration midway through this batch.
                core_taxonomy_result = None
                taxonomy_dir = job_dir / 'assembled_taxonomy_screen'
                if assembled_records:
                    _atomic_write_fasta(final_fasta, assembled_records)
                    if selected_taxonomy_databases:
                        query_fasta = taxonomy_dir / 'assembled_isolates.fasta'
                        taxonomy_dir.mkdir(parents=True, exist_ok=True)
                        _atomic_write_fasta(query_fasta, assembled_records)
                        core_taxonomy_result = _core_classify_fasta(
                            query_fasta, taxonomy_dir, selected_taxonomy_databases, threads=4,
                        )
                        primary_name = str(core_taxonomy_result['primary_database'])
                        primary_rows = {
                            str(row['sequence_id']): row
                            for row in core_taxonomy_result['assignment_rows']
                            if str(row.get('database')) == primary_name
                        }
                        all_database_rows = list(core_taxonomy_result['assignment_rows'])
                        conflicts_by_database: dict[str, dict[str, int]] = {}
                        for db in selected_taxonomy_databases:
                            name = str(db['name'])
                            safe = _taxonomy_database_safe_name(name)
                            conflict_path = taxonomy_dir / f'taxonomy_conflicts_{safe}.tsv'
                            conflict_counts: dict[str, int] = {}
                            if conflict_path.is_file():
                                for conflict in _read_tsv(conflict_path):
                                    query_id = str(conflict.get('Query') or '').strip()
                                    if query_id:
                                        conflict_counts[query_id] = conflict_counts.get(query_id, 0) + 1
                            conflicts_by_database[name] = conflict_counts

                        for sequence_id, sequence in assembled_records:
                            row = primary_rows.get(sequence_id, {})
                            status = str(row.get('assignment_status') or 'UNRESOLVED')
                            taxonomy = str(row.get('taxonomy') or 'NA')
                            assigned_rank = str(row.get('assigned_rank') or 'NA')
                            flags = []
                            if status not in {'CONFIDENT'}:
                                flags.append(f'CORE_CLASSIFIER_{status}')
                            if str(row.get('evidence_tier') or '').startswith('DIAGNOSTIC_'):
                                flags.append('DIAGNOSTIC_ONLY_EVIDENCE')
                            conflict_count = conflicts_by_database.get(primary_name, {}).get(sequence_id, 0)
                            if conflict_count:
                                flags.append('TAXONOMY_CONFLICTS_REPORTED_BY_CORE_CLASSIFIER')
                            assignments_for_isolate = [
                                item for item in all_database_rows
                                if str(item.get('sequence_id')) == sequence_id
                            ]
                            final_rows.append({
                                'sequence_id': sequence_id,
                                'assembly_status': 'ASSEMBLED',
                                'sequence_length': str(len(sequence)),
                                'taxonomy': taxonomy,
                                'assigned_rank': assigned_rank,
                                'taxonomy_status': status,
                                'primary_assignment_method': 'CORE_BRANCHMANAGER_CLASSIFIER',
                                'assignment_confidence': str(row.get('assignment_evidence_level') or 'UNRESOLVED'),
                                'assignment_basis': str(row.get('evidence_tier') or ''),
                                'best_guess_reason': str(row.get('evidence_interpretation') or ''),
                                'best_guess_supporting_reference_count': '',
                                'best_guess_reference_count': str(row.get('candidate_count') or 0),
                                'consensus_taxonomy': taxonomy,
                                'consensus_assigned_rank': assigned_rank,
                                'consensus_status': status,
                                'lca_taxonomy': '', 'lca_rank': 'NA',
                                'near_best_lca_taxonomy': '', 'near_best_lca_rank': 'NA',
                                'all_qualified_lca_taxonomy': '', 'all_qualified_lca_rank': 'NA',
                                'taxonomy_support': str(row.get('evidence_interpretation') or ''),
                                'taxonomy_support_pct': str(row.get('taxonomy_support_pct') if row.get('taxonomy_support_pct') is not None else ''),
                                'taxonomy_lead_pct_points': str(row.get('taxonomy_lead_pct_points') if row.get('taxonomy_lead_pct_points') is not None else ''),
                                'near_best_supporting_hit_count': '',
                                'near_best_conflicting_hit_count': str(conflict_count),
                                'near_best_conflicting_target_ids': '',
                                'best_hit': str(row.get('best_hit') or ''),
                                'best_identity': str(row.get('best_identity') if row.get('best_identity') is not None else ''),
                                'best_query_coverage': str(row.get('query_coverage') if row.get('query_coverage') is not None else ''),
                                'best_target_coverage': str(row.get('target_coverage') if row.get('target_coverage') is not None else ''),
                                'qualified_hit_count': str(row.get('qualified_hit_count') or 0),
                                'near_best_hit_count': str(row.get('near_best_hit_count') or 0),
                                'review_flags': ';'.join(flags),
                                'review_recommended': 'yes' if flags else 'no',
                                'sequence_sha256': hashlib.sha256(sequence.encode('ascii')).hexdigest(),
                                'reference_fasta': str(row.get('reference_fasta') or self.screen_ref or ''),
                                'primary_taxonomy_database': primary_name,
                                'database_assignments': json.dumps(assignments_for_isolate, ensure_ascii=False),
                            })

                        # Extend each per-database report with explicit NOT_ASSEMBLED
                        # rows so all selected databases share the same isolate set.
                        assembled_ids = {sid for sid, _sequence in assembled_records}
                        all_isolate_ids = [
                            str(row.get('SequenceID') or row.get('sequence_id') or '').strip()
                            for row in _read_tsv(output['assembly_tsv'])
                            if str(row.get('SequenceID') or row.get('sequence_id') or '').strip()
                        ]
                        for db in selected_taxonomy_databases:
                            name = str(db['name'])
                            safe = _taxonomy_database_safe_name(name)
                            report_path = Path(core_taxonomy_result['report_paths'][name])
                            report_rows = _read_tsv(report_path)
                            for sid in all_isolate_ids:
                                if sid not in assembled_ids:
                                    report_rows.append({
                                        'sequence_id': sid, 'database': name,
                                        'best_hit': 'NA', 'best_identity': '0',
                                        'taxonomy': 'NA', 'source_classifier_confidence': '',
                                        'query_coverage': '', 'target_coverage': '',
                                        'alignment_length': '', 'query_length': '', 'target_length': '',
                                        'mismatches': '', 'gaps': '', 'assignment_status': 'NOT_ASSEMBLED',
                                        'taxonomy_support_pct': '0', 'taxonomy_lead_pct_points': '0',
                                        'assigned_rank': 'NA', 'evidence_tier': 'NONE',
                                        'candidate_count': '0', 'alignment_evidence_status': 'NOT_ASSESSED',
                                        'assignment_evidence_level': 'UNRESOLVED',
                                        'evidence_interpretation': 'No final consensus sequence was available.',
                                        'reference_fasta': str(db['reference_fasta']),
                                        'taxonomy_table': str(db.get('taxonomy_table') or ''),
                                    })
                            _write_tsv(report_path, list(report_rows[0].keys()) if report_rows else ['sequence_id', 'database'], report_rows)
                        combined_rows = []
                        for db in selected_taxonomy_databases:
                            safe = _taxonomy_database_safe_name(db['name'])
                            combined_rows.extend(_read_tsv(taxonomy_dir / f'final_taxonomic_assignments_{safe}.tsv'))
                        combined_fields = list(combined_rows[0].keys()) if combined_rows else [
                            'sequence_id', 'database', 'taxonomy', 'assigned_rank', 'assignment_status',
                        ]
                        _write_tsv(taxonomy_dir / 'final_taxonomic_assignments_all_databases.tsv', combined_fields, combined_rows)
                    else:
                        for sequence_id, sequence in assembled_records:
                            final_rows.append({
                                'sequence_id': sequence_id, 'assembly_status': 'ASSEMBLED',
                                'sequence_length': str(len(sequence)), 'taxonomy': 'NA',
                                'assigned_rank': 'NA', 'taxonomy_status': 'NOT_SCREENED',
                                'primary_assignment_method': 'NOT_SCREENED',
                                'assignment_confidence': 'NONE', 'assignment_basis': 'NOT_SCREENED',
                                'best_guess_reason': 'No taxonomy databases are selected.',
                                'best_guess_supporting_reference_count': '0', 'best_guess_reference_count': '0',
                                'consensus_taxonomy': '', 'consensus_assigned_rank': 'NA',
                                'consensus_status': 'NOT_SCREENED', 'lca_taxonomy': '', 'lca_rank': 'NA',
                                'taxonomy_support': 'No taxonomy databases are selected.',
                                'best_hit': '', 'best_identity': '', 'best_query_coverage': '',
                                'best_target_coverage': '', 'qualified_hit_count': '0',
                                'near_best_hit_count': '0',
                                'sequence_sha256': hashlib.sha256(sequence.encode('ascii')).hexdigest(),
                                'reference_fasta': '',
                            })
                taxonomy_fields = [
                    'sequence_id', 'assembly_status', 'sequence_length', 'taxonomy',
                    'assigned_rank', 'taxonomy_status', 'primary_assignment_method',
                    'assignment_confidence', 'assignment_basis', 'best_guess_reason',
                    'best_guess_supporting_reference_count', 'best_guess_reference_count',
                    'consensus_taxonomy', 'consensus_assigned_rank', 'consensus_status',
                    'lca_taxonomy', 'lca_rank', 'near_best_lca_taxonomy',
                    'near_best_lca_rank', 'all_qualified_lca_taxonomy',
                    'all_qualified_lca_rank', 'taxonomy_support', 'taxonomy_support_pct',
                    'taxonomy_lead_pct_points', 'near_best_supporting_hit_count',
                    'near_best_conflicting_hit_count', 'near_best_conflicting_target_ids',
                    'best_hit', 'best_identity', 'best_query_coverage', 'best_target_coverage',
                    'qualified_hit_count', 'near_best_hit_count', 'review_flags',
                    'review_recommended', 'sequence_sha256', 'reference_fasta',
                    'primary_taxonomy_database', 'database_assignments',
                ]
                assembled_ids = {sid for sid, _sequence in assembled_records}
                for assembly_row in _read_tsv(output['assembly_tsv']):
                    sid = str(assembly_row.get('SequenceID') or assembly_row.get('sequence_id') or '').strip()
                    if not sid or sid in assembled_ids or any(str(item.get('sequence_id')) == sid for item in final_rows):
                        continue
                    status_text = str(assembly_row.get('AssemblyStatus') or assembly_row.get('Status') or assembly_row.get('QCClass') or 'NOT_ASSEMBLED')
                    per_database_unassembled = [{
                        'sequence_id': sid, 'database': str(db['name']),
                        'best_hit': 'NA', 'best_identity': '0', 'taxonomy': 'NA',
                        'source_classifier_confidence': '', 'query_coverage': '', 'target_coverage': '',
                        'alignment_length': '', 'query_length': '', 'target_length': '',
                        'mismatches': '', 'gaps': '', 'assignment_status': 'NOT_ASSEMBLED',
                        'taxonomy_support_pct': '0', 'taxonomy_lead_pct_points': '0',
                        'assigned_rank': 'NA', 'evidence_tier': 'NONE', 'candidate_count': '0',
                        'alignment_evidence_status': 'NOT_ASSESSED', 'assignment_evidence_level': 'UNRESOLVED',
                        'evidence_interpretation': 'No final consensus sequence was available.',
                        'reference_fasta': str(db['reference_fasta']),
                        'taxonomy_table': str(db.get('taxonomy_table') or ''),
                    } for db in selected_taxonomy_databases]
                    final_rows.append({
                        'sequence_id': sid,
                        'assembly_status': status_text,
                        'sequence_length': str(assembly_row.get('ConsensusLength') or assembly_row.get('FinalLength') or ''),
                        'taxonomy': 'NA', 'assigned_rank': 'NA',
                        'taxonomy_status': 'NOT_ASSEMBLED',
                        'primary_assignment_method': 'NOT_ASSEMBLED',
                        'assignment_confidence': 'NONE', 'assignment_basis': 'NOT_ASSEMBLED',
                        'best_guess_reason': 'No final consensus sequence was present in assembled FASTA.',
                        'best_guess_supporting_reference_count': '0', 'best_guess_reference_count': '0',
                        'consensus_taxonomy': '', 'consensus_assigned_rank': 'NA',
                        'consensus_status': 'NOT_ASSEMBLED',
                        'lca_taxonomy': '', 'lca_rank': 'NA',
                        'near_best_lca_taxonomy': '', 'near_best_lca_rank': 'NA',
                        'all_qualified_lca_taxonomy': '', 'all_qualified_lca_rank': 'NA',
                        'taxonomy_support': 'No final consensus sequence was present in assembled FASTA.',
                        'taxonomy_support_pct': '0', 'taxonomy_lead_pct_points': '0',
                        'near_best_supporting_hit_count': '0',
                        'near_best_conflicting_hit_count': '0', 'near_best_conflicting_target_ids': '',
                        'best_hit': '', 'best_identity': '', 'best_query_coverage': '', 'best_target_coverage': '',
                        'qualified_hit_count': '0', 'near_best_hit_count': '0',
                        'review_flags': '', 'review_recommended': 'no', 'sequence_sha256': '',
                        'reference_fasta': '', 'primary_taxonomy_database': core_taxonomy_result.get('primary_database', '') if core_taxonomy_result else '',
                        'database_assignments': json.dumps(per_database_unassembled, ensure_ascii=False),
                    })
                _write_tsv(final_taxonomy_tsv, taxonomy_fields, final_rows)
                potential_taxonomy_tsv = job_dir / 'potential_taxonomic_assignments.tsv'
                potential_taxonomy_all = (
                    Path(core_taxonomy_result['combined_potential_report'])
                    if core_taxonomy_result else None
                )
                if potential_taxonomy_all and potential_taxonomy_all.is_file():
                    shutil.copy2(potential_taxonomy_all, potential_taxonomy_tsv)
                else:
                    _write_tsv(potential_taxonomy_tsv, [
                        'sequence_id', 'database', 'target_id', 'identity_pct',
                        'query_coverage_pct', 'target_coverage_pct', 'alignment_length',
                        'taxonomy', 'near_best', 'evidence_tier', 'hit_rank',
                    ], [])
                if selected_taxonomy_databases and core_taxonomy_result is None:
                    # Even an all-unassembled batch gets one explicit per-database report
                    # with every isolate represented as NOT_ASSEMBLED.
                    empty_rows = []
                    empty_potential_fields = [
                        'sequence_id', 'database', 'target_id', 'identity_pct',
                        'query_coverage_pct', 'target_coverage_pct', 'alignment_length',
                        'taxonomy', 'near_best', 'evidence_tier', 'hit_rank',
                    ]
                    report_paths: dict[str, str] = {}
                    potential_paths: dict[str, str] = {}
                    for database in selected_taxonomy_databases:
                        db_name = str(database['name'])
                        safe_db = _taxonomy_database_safe_name(db_name)
                        rows_for_db = [{
                            'sequence_id': str(row.get('sequence_id') or ''), 'database': db_name,
                            'best_hit': 'NA', 'best_identity': '0', 'taxonomy': 'NA',
                            'source_classifier_confidence': '', 'query_coverage': '', 'target_coverage': '',
                            'alignment_length': '', 'query_length': '', 'target_length': '',
                            'mismatches': '', 'gaps': '', 'assignment_status': 'NOT_ASSEMBLED',
                            'taxonomy_support_pct': '0', 'taxonomy_lead_pct_points': '0',
                            'assigned_rank': 'NA', 'evidence_tier': 'NONE', 'candidate_count': '0',
                            'qualified_hit_count': '0', 'near_best_hit_count': '0',
                            'alignment_evidence_status': 'NOT_ASSESSED', 'assignment_evidence_level': 'UNRESOLVED',
                            'evidence_interpretation': 'No final consensus sequence was available.',
                            'reference_fasta': str(database['reference_fasta']),
                            'taxonomy_table': str(database.get('taxonomy_table') or ''),
                        } for row in final_rows]
                        report_path = taxonomy_dir / f'final_taxonomic_assignments_{safe_db}.tsv'
                        _write_tsv(report_path, list(rows_for_db[0].keys()) if rows_for_db else ['sequence_id', 'database'], rows_for_db)
                        potential_path = taxonomy_dir / f'potential_taxonomic_assignments_{safe_db}.tsv'
                        _write_tsv(potential_path, empty_potential_fields, [])
                        report_paths[db_name] = str(report_path)
                        potential_paths[db_name] = str(potential_path)
                        empty_rows.extend(rows_for_db)
                    combined_path = taxonomy_dir / 'final_taxonomic_assignments_all_databases.tsv'
                    _write_tsv(combined_path, list(empty_rows[0].keys()) if empty_rows else ['sequence_id', 'database'], empty_rows)
                    potential_combined = taxonomy_dir / 'potential_taxonomic_assignments_all_databases.tsv'
                    _write_tsv(potential_combined, empty_potential_fields, [])
                    core_taxonomy_result = {
                        'primary_database': str(selected_taxonomy_databases[0]['name']),
                        'assignment_rows': empty_rows,
                        'report_paths': report_paths,
                        'potential_paths': potential_paths,
                        'combined_report': str(combined_path),
                        'combined_potential_report': str(potential_combined),
                        'classifier_ran': False,
                    }
                    potential_taxonomy_all = potential_combined
                    shutil.copy2(potential_combined, potential_taxonomy_tsv)
                manifest.add_output(potential_taxonomy_tsv, role='potential_taxonomic_assignments')
                manifest.add_output(final_fasta, role='all_assembled_isolates_fasta') if final_fasta.is_file() else None
                manifest.add_output(final_taxonomy_tsv, role='final_taxonomic_assignments')
                if core_taxonomy_result:
                    combined_final = Path(core_taxonomy_result['combined_report'])
                    if combined_final.is_file():
                        manifest.add_output(combined_final, role='final_taxonomic_assignments_all_databases')
                    manifest.add_output(potential_taxonomy_all, role='potential_taxonomic_assignments_all_databases')
                    for name, path in core_taxonomy_result['report_paths'].items():
                        manifest.add_output(path, role=f'final_taxonomic_assignments:{_taxonomy_database_safe_name(name)}')
                    for name, path in core_taxonomy_result['potential_paths'].items():
                        manifest.add_output(path, role=f'potential_taxonomic_assignments:{_taxonomy_database_safe_name(name)}')
                    # Include the raw core classifier outputs (matches, support,
                    # conflicts and per-database diagnostics) in the run bundle.
                    for artifact in taxonomy_dir.glob('*'):
                        if artifact.is_file() and artifact.name not in {
                            'final_taxonomic_assignments_all_databases.tsv',
                            'potential_taxonomic_assignments_all_databases.tsv',
                        }:
                            manifest.add_output(artifact, role='core_classifier_evidence')
                manifest.data['primer_mapping'] = self.primer_mapping_manifest
                manifest.data['final_consensus_taxonomy'] = {
                    'classifier': 'branchmanager.pipeline.classify.run_all_classifications',
                    'classifier_source_of_truth': 'core BranchManager classifier',
                    'databases': selected_taxonomy_databases,
                    'primary_database': core_taxonomy_result.get('primary_database') if core_taxonomy_result else None,
                    'status': ('CORE_CLASSIFIER_COMPLETED' if core_taxonomy_result.get('classifier_ran', True) else 'NO_ASSEMBLED_SEQUENCES') if core_taxonomy_result else 'NOT_SCREENED',
                    'same_search_tiers_as_core_branchmanager': True,
                    'independent_sanger_taxonomy_resolver': False,
                    'classification_manifest': (
                        core_taxonomy_result.get('classification_manifest')
                        if core_taxonomy_result else None
                    ),
                    'database_provenance': (
                        core_taxonomy_result.get('database_provenance', [])
                        if core_taxonomy_result else []
                    ),
                }
                if self.primer_mapping_manifest:
                    mapping_audit = job_dir / 'primer_mapping_audit.json'
                    mapping_audit.write_text(json.dumps(self.primer_mapping_manifest, indent=2, ensure_ascii=False) + '\n', encoding='utf-8')
                    manifest.add_output(mapping_audit, role='primer_mapping_audit')
                if batch_decisions:
                    manifest.add_output(batch_review_path, role='marker_review_decisions')
                manifest.add_stage('paper_trail', 'COMPLETE')
                manifest.add_stage('merge_meeting', 'COMPLETE', detail='Batch assembly and consensus-level QC complete')
                manifest.finish('COMPLETE')
                bundle = self.out / f'{batch_name}.zip'
                manifest.write()
                with zipfile.ZipFile(bundle, 'w', compression=zipfile.ZIP_DEFLATED) as archive:
                    for path in sorted(job_dir.rglob('*')):
                        if path.is_file():
                            archive.write(path, path.relative_to(job_dir).as_posix())
            except Exception as exc:
                manifest.finish('FAILED', error=exc)
                raise

        report_rows = _read_tsv(output['assembly_tsv'])
        sample_review_statuses = _batch_sample_review_statuses(report_rows)
        qc_counts: dict[str, int] = {}
        for row in report_rows:
            qc_class = row.get('QCClass') or 'UNKNOWN'
            qc_counts[qc_class] = qc_counts.get(qc_class, 0) + 1
        result = {
            'job_dir': str(job_dir),
            'bundle': bundle.name,
            'bundle_url': '/artifact?path=' + urllib.parse.quote(bundle.name),
            'sample_count': len({row['sequence_id'] for row in self.map_rows}),
            'output': {key: output[key] for key in (
                'assembled_fasta', 'assembly_tsv', 'read_qc_tsv', 'per_base_error_tsv',
                'recommendations_tsv', 'marker_review_template_tsv', 'failed_review_candidates_fasta',
                'taxonomy_screen_tsv', 'summary',
            )},
            'qc_counts': qc_counts,
            'sample_review_statuses': sample_review_statuses,
            'final_taxonomic_assignments': str(final_taxonomy_tsv),
            'final_taxonomic_assignments_url': '/artifact?path=' + urllib.parse.quote(final_taxonomy_tsv.relative_to(self.out).as_posix()),
            'taxonomy_databases': [str(item.get('name') or '') for item in selected_taxonomy_databases],
            'primary_taxonomy_database': core_taxonomy_result.get('primary_database', '') if core_taxonomy_result else '',
            'database_assignment_reports': ({
                name: {'path': path, 'url': '/artifact?path=' + urllib.parse.quote(Path(path).relative_to(self.out).as_posix())}
                for name, path in core_taxonomy_result['report_paths'].items()
            } if core_taxonomy_result else {}),
            'database_potential_reports': ({
                name: {'path': path, 'url': '/artifact?path=' + urllib.parse.quote(Path(path).relative_to(self.out).as_posix())}
                for name, path in core_taxonomy_result['potential_paths'].items()
            } if core_taxonomy_result else {}),
            'all_databases_assignment_report_url': (
                '/artifact?path=' + urllib.parse.quote(Path(core_taxonomy_result['combined_report']).relative_to(self.out).as_posix())
                if core_taxonomy_result and Path(core_taxonomy_result['combined_report']).is_file() else ''
            ),
            'all_databases_potential_report_url': (
                '/artifact?path=' + urllib.parse.quote(Path(core_taxonomy_result['combined_potential_report']).relative_to(self.out).as_posix())
                if core_taxonomy_result and Path(core_taxonomy_result['combined_potential_report']).is_file() else ''
            ),
            'potential_taxonomic_assignments': str(potential_taxonomy_tsv),
            'potential_taxonomic_assignments_url': '/artifact?path=' + urllib.parse.quote(potential_taxonomy_tsv.relative_to(self.out).as_posix()),
            'all_assembled_isolates_fasta': str(final_fasta) if final_fasta.is_file() else '',
            'all_assembled_isolates_fasta_url': ('/artifact?path=' + urllib.parse.quote(final_fasta.relative_to(self.out).as_posix())) if final_fasta.is_file() else '',
            'final_taxonomy_counts': {status: sum(1 for row in final_rows if row.get('taxonomy_status') == status) for status in sorted({row.get('taxonomy_status') for row in final_rows})},
            'taxonomy_classification_manifest': (
                core_taxonomy_result.get('classification_manifest')
                if core_taxonomy_result else ''
            ),
            'taxonomy_mode': 'fresh_core_classifier' if rerun_taxonomy else (
                'assistant_onboarding_cache' if self.onboarding_taxonomy else 'disabled'
            ),
            'taxonomy_freshness': (
                'FRESH_CORE_CLASSIFIER' if rerun_taxonomy else batch_taxonomy_freshness
            ),
            'taxonomy_screen_message': (
                f'Core BranchManager classifier completed across {len(selected_taxonomy_databases)} selected database(s); primary: {Path(self.screen_ref).name}. '
                f'{taxonomy_assignment_count} read assignment(s), {taxonomy_hit_count} candidate hit(s).'
                if rerun_taxonomy else ''
            ),
        }
        self.last_batch[batch_name] = result
        latest_payload = {
            'batch_name': batch_name,
            'job_dir': job_dir.relative_to(self.out).as_posix(),
            'processed_at': datetime.now(timezone.utc).isoformat(timespec='seconds'),
            'sample_input_signatures': sample_input_signatures,
            'sample_review_statuses': sample_review_statuses,
        }
        latest_temp = self.latest_batch_state_path.with_name(
            f'.{self.latest_batch_state_path.name}.{uuid.uuid4().hex}.tmp'
        )
        try:
            latest_temp.write_text(json.dumps(latest_payload, indent=2, ensure_ascii=False) + '\n', encoding='utf-8')
            os.replace(latest_temp, self.latest_batch_state_path)
        finally:
            latest_temp.unlink(missing_ok=True)
        latest_payload['resolved_job_dir'] = str(job_dir.resolve())
        self.latest_batch_info = latest_payload
        result['latest_batch_available'] = True
        result['manual_sequence_selection_count'] = 0
        return result

    def _write_pre_screened_batch_taxonomy(
        self, job_dir: Path, *, current_trimmed_fasta: str | Path | None = None,
    ) -> str:
        """Copy pre-screened taxonomy into the batch bundle and check sequence freshness."""
        if not self.onboarding_taxonomy:
            return 'NOT_LOADED'
        onboarding = self.onboarding_taxonomy
        read_ids = {
            _read_id_from_path(row.get('file'))
            for row in self.map_rows if row.get('file')
        }
        taxonomy_rows = [
            dict(onboarding['taxonomy_by_read'][read_id])
            for read_id in sorted(read_ids)
            if read_id in onboarding.get('taxonomy_by_read', {})
        ]
        hit_rows = [
            dict(hit)
            for read_id in sorted(read_ids)
            for hit in onboarding.get('hits_by_read', {}).get(read_id, [])
        ]
        original_trimmed = onboarding.get('trimmed_sequences_by_read') or {}
        current_trimmed = {}
        if current_trimmed_fasta and Path(current_trimmed_fasta).is_file():
            try:
                for header, sequence in paper_trail.read_fasta(str(current_trimmed_fasta)):
                    current_trimmed[str(header).split()[0]] = ''.join(str(sequence).split()).upper()
            except Exception:
                current_trimmed = {}
        if not original_trimmed or not current_trimmed:
            freshness = 'UNVERIFIED_TRIMMED_SEQUENCE_PROVENANCE'
        else:
            comparisons = [
                read_id in original_trimmed
                and read_id in current_trimmed
                and original_trimmed[read_id] == current_trimmed[read_id]
                for read_id in read_ids
            ]
            freshness = (
                'MATCHES_CURRENT_TRIMMED_READS'
                if comparisons and all(comparisons)
                else 'STALE_TRIMMED_SEQUENCE_CHANGED'
            )

        screen_dir = job_dir / 'read_taxonomy_screen'
        if taxonomy_rows and onboarding.get('taxonomy_fields'):
            _write_tsv(screen_dir / 'taxonomy.tsv', list(onboarding['taxonomy_fields']), taxonomy_rows)
        if onboarding.get('hit_fields'):
            _write_tsv(screen_dir / 'read_taxonomy_hits.tsv', list(onboarding['hit_fields']), hit_rows)
        if onboarding.get('policy_fields') and onboarding.get('policy_rows'):
            _write_tsv(screen_dir / 'taxonomy_screen_policy.tsv', list(onboarding['policy_fields']), list(onboarding['policy_rows'])[:1])
        _write_tsv(screen_dir / 'taxonomy_source_manifest.tsv', ['Key', 'Value'], [
            {'Key': 'Source', 'Value': 'Assistant onboarding pre-screened results'},
            {'Key': 'OnboardingRoot', 'Value': str(onboarding.get('root') or '')},
            {'Key': 'VSEARCHRerun', 'Value': 'no'},
            {'Key': 'ReadIDsIncluded', 'Value': str(len(taxonomy_rows))},
            {'Key': 'CurrentTrimmedFASTA', 'Value': str(current_trimmed_fasta or '')},
            {'Key': 'TaxonomyFreshness', 'Value': freshness},
        ])
        return freshness


def serve(*, port: int = 8765, open_browser: bool = True) -> None:
    """Start Sanger Studio; all input and output selection happens in the browser UI."""
    from importlib.resources import files
    start_dir = Path.cwd().resolve()
    studio = SangerStudio(start_dir, start_dir / 'sanger_studio_runs')
    html = files('branchmanager').joinpath('data/sanger_studio.html').read_text(encoding='utf-8')

    class Handler(BaseHTTPRequestHandler):
        server_version = 'BranchManagerSangerStudio/1'

        def _send(self, status: int, body: bytes, content_type: str) -> None:
            self.send_response(status)
            self.send_header('Content-Type', content_type)
            self.send_header('Content-Length', str(len(body)))
            self.send_header('Cache-Control', 'no-store')
            self.end_headers()
            self.wfile.write(body)

        def _json(self, status: int, value: dict) -> None:
            self._send(status, json.dumps(value, ensure_ascii=False).encode('utf-8'), 'application/json; charset=utf-8')

        def _body(self) -> dict:
            size = int(self.headers.get('Content-Length') or '0')
            if size > 2_000_000:
                raise ValueError('Request is too large')
            raw = self.rfile.read(size)
            return json.loads(raw.decode('utf-8') or '{}')

        def do_GET(self):  # noqa: N802 - stdlib handler name
            parsed = urllib.parse.urlparse(self.path)
            params = urllib.parse.parse_qs(parsed.query)
            if parsed.path == '/':
                self._send(200, html.encode('utf-8'), 'text/html; charset=utf-8')
                return
            try:
                if parsed.path == '/api/state':
                    self._json(200, studio.state())
                elif parsed.path == '/api/browse':
                    self._json(200, studio.browse((params.get('path') or ['.'])[0]))
                elif parsed.path == '/artifact':
                    relative = (params.get('path') or [''])[0]
                    path = (studio.out / relative).resolve()
                    if not _is_within(path, studio.out) or not path.is_file():
                        raise ValueError('Artifact not found or is outside the Studio output directory')
                    content_type = mimetypes.guess_type(path.name)[0] or 'application/octet-stream'
                    self._send(200, path.read_bytes(), content_type)
                else:
                    self._json(404, {'error': 'Not found'})
            except Exception as exc:
                self._json(400, {'error': str(exc)})

        def _multipart_upload(self):
            from email.parser import BytesParser
            from email.policy import default
            length = int(self.headers.get('Content-Length') or '0')
            if length <= 0 or length > 1024 * 1024 * 1024:
                raise ValueError('Upload must be between 1 byte and 1 GB.')
            body = self.rfile.read(length)
            if len(body) != length:
                raise ValueError('Upload was incomplete.')
            message = BytesParser(policy=default).parsebytes(
                b'Content-Type: ' + self.headers.get('Content-Type', '').encode('ascii', 'replace') + b'\r\nMIME-Version: 1.0\r\n\r\n' + body
            )
            purpose = ''
            uploads = []
            for part in message.iter_parts():
                field = part.get_param('name', header='content-disposition')
                filename = part.get_filename()
                payload = part.get_payload(decode=True) or b''
                if field == 'purpose':
                    purpose = payload.decode('utf-8', 'replace').strip()
                elif filename:
                    relative = part.get_param('filename', header='content-disposition') or filename
                    uploads.append((relative, payload))
            return purpose, uploads

        def do_POST(self):  # noqa: N802 - stdlib handler name
            try:
                if self.path == '/api/browser-upload':
                    purpose, uploads = self._multipart_upload()
                    self._json(200, studio.load_browser_uploads(purpose, uploads))
                    return
                if self.path == '/api/upload-ab1-zip':
                    size = int(self.headers.get('Content-Length') or '0')
                    if size <= 0 or size > 500 * 1024 * 1024:
                        raise ValueError('ZIP upload must be between 1 byte and 500 MB.')
                    content_type = self.headers.get('Content-Type', '').split(';', 1)[0].strip().lower()
                    if content_type not in {'application/zip', 'application/x-zip-compressed', 'application/octet-stream'}:
                        raise ValueError('Upload must be a ZIP archive.')
                    archive_bytes = self.rfile.read(size)
                    if len(archive_bytes) != size:
                        raise ValueError('ZIP upload was incomplete.')
                    filename = urllib.parse.unquote(
                        self.headers.get('X-Filename', 'sanger_reads.zip')
                    )
                    self._json(200, studio.load_uploaded_ab1_zip(archive_bytes, filename))
                    return
                payload = self._body()
                if self.path == '/api/pick-map':
                    self._json(200, studio.choose_and_load_map())
                elif self.path == '/api/load-map':
                    self._json(200, studio.load_map(payload.get('path', '')))
                elif self.path == '/api/pick-reads':
                    self._json(200, studio.choose_and_quick_map())
                elif self.path == '/api/quick-map':
                    self._json(200, studio.quick_map(payload.get('paths') or []))
                elif self.path == '/api/pick-output':
                    self._json(200, studio.choose_output_directory())
                elif self.path == '/api/set-output':
                    self._json(200, studio.set_output_directory(payload.get('path', '')))
                elif self.path == '/api/pick-taxonomy-reference':
                    self._json(200, studio.choose_taxonomy_reference())
                elif self.path == '/api/pick-taxonomy-table':
                    self._json(200, studio.choose_taxonomy_table())
                elif self.path == '/api/set-taxonomy-databases':
                    self._json(200, studio.set_taxonomy_databases(payload.get('taxonomy_databases', [])))
                elif self.path == '/api/set-taxonomy-screen':
                    self._json(200, studio.set_taxonomy_screen(
                        payload.get('screen_ref', ''), payload.get('screen_taxa', ''),
                    ))
                elif self.path == '/api/pick-input-folder':
                    self._json(200, studio.choose_and_load_input_folder())
                elif self.path == '/api/load-input-folder':
                    self._json(200, studio.load_input_directory(payload.get('path', '')))
                elif self.path == '/api/pick-cohort-folder':
                    self._json(200, studio.choose_and_load_input_folder())
                elif self.path == '/api/load-cohort-folder':
                    self._json(200, studio.load_onboarding_output(payload.get('path', '')))
                elif self.path == '/api/pick-onboarding-results':
                    self._json(200, studio.choose_and_load_cohort_folder())
                elif self.path == '/api/load-onboarding-results':
                    self._json(200, studio.load_onboarding_output(payload.get('path', '')))
                elif self.path == '/api/pick-marker-review':
                    self._json(200, studio.choose_and_load_marker_review())
                elif self.path == '/api/load-marker-review':
                    self._json(200, studio.load_marker_review(payload.get('path', '')))
                elif self.path == '/api/save-marker-review':
                    self._json(200, studio.save_marker_review(payload))
                elif self.path == '/api/inspect':
                    self._json(200, studio.inspect(payload))
                elif self.path == '/api/assign-candidate-taxonomy':
                    self._json(200, studio.assign_candidate_taxonomy(payload))
                elif self.path == '/api/accept-sequence-candidate':
                    self._json(200, studio.accept_selected_sequence(payload))
                elif self.path == '/api/process-all':
                    self._json(200, studio.process_all(payload))
                elif self.path == '/api/rebuild-final-cohort-outputs':
                    self._json(200, studio.rebuild_final_cohort_outputs(payload))
                elif self.path == '/api/review':
                    self._json(200, studio.save_review(payload))
                elif self.path == '/api/shutdown':
                    if self.client_address[0] not in {'127.0.0.1', '::1'}:
                        self._json(403, {'error': 'Shutdown is available only from the local machine.'})
                        return
                    self._json(200, {
                        'stopping': True,
                        'message': 'Sanger Studio is shutting down. Your output files and saved decisions remain on disk.',
                    })
                    # shutdown() must run outside the serve_forever thread.
                    threading.Thread(
                        target=self.server.shutdown,
                        name='sanger-studio-shutdown', daemon=True,
                    ).start()
                else:
                    self._json(404, {'error': 'Not found'})
            except Exception as exc:
                if self.path == '/api/save-marker-review':
                    print(
                        f'[sanger-studio] save-marker-review rejected: '
                        f'{type(exc).__name__}: {exc}',
                        flush=True,
                    )
                self._json(400, {'error': str(exc)})

        def log_message(self, format, *args):  # noqa: A003 - stdlib handler signature
            print(f'[sanger-studio] {self.address_string()} - {format % args}')

    try:
        # Sanger Studio uses browser-native file selection; no GUI toolkit is opened from server handlers.
        server = HTTPServer(('127.0.0.1', int(port)), Handler)
    except OSError as exc:
        raise SystemExit(f'[sanger-studio] Could not bind to 127.0.0.1:{port}: {exc}') from exc
    url = f'http://127.0.0.1:{server.server_port}/'
    print(f'[sanger-studio] Local GUI: {url}\n[sanger-studio] Starting directory: {studio.root}\n[sanger-studio] Choose an input folder, standalone map, or AB1/ABI files in the browser.\nUse Shut down Studio in the page or press Ctrl+C to stop.')
    if open_browser:
        try:
            webbrowser.open(url)
        except Exception:
            logging.getLogger(__name__).debug('Could not open browser at %s', url)
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        print('\n[sanger-studio] Stopped from the browser or terminal.')
    finally:
        server.server_close()
