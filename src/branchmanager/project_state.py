"""Operational isolate and genome state for BranchManager's rolling project."""

from __future__ import annotations

import csv
import logging
from pathlib import Path
from typing import Iterable, Optional

from branchmanager.utils.io import open_text, sha256sum
from branchmanager.utils.text import normalise_header


ISOLATE_STATES = (
    'RECEIVED',
    'TRACE_REVIEW',
    'MARKER_QC_FAILED',
    'MARKER_QC_PASSED',
    'MARKER_QC_PASSED_WITH_WARNINGS',
    'PROPOSED',
    'SAB_APPROVED',
    'SAB_DECLINED',
    'SAB_DEFERRED',
    'DNA_EXTRACTION_PENDING',
    'DNA_EXTRACTION_FAILED',
    'LIBRARY_PENDING',
    'SEQUENCED',
    'GENOME_QC_FAILED',
    'GENOME_QC_PASSED',
    'WITHDRAWN',
)

TRUE_VALUES = {'1', 'true', 't', 'yes', 'y', 'pass', 'passed'}
FALSE_VALUES = {'0', 'false', 'f', 'no', 'n', 'fail', 'failed'}


def _read_rows(path: str | Path) -> list[dict[str, str]]:
    with open_text(path) as handle:
        sample = handle.read(4096)
        handle.seek(0)
        delimiter = '\t' if str(path).lower().endswith(('.tsv', '.tsv.gz', '.txt', '.txt.gz')) else ','
        try:
            delimiter = csv.Sniffer().sniff(sample, delimiters=',\t').delimiter
        except Exception:
            logging.getLogger(__name__).debug('Could not sniff CSV delimiter for %r; using default', path)
        return [
            {normalise_header(key): str(value or '').strip() for key, value in row.items() if key is not None}
            for row in csv.DictReader(handle, delimiter=delimiter)
        ]


def _value(row: dict[str, str], *names: str) -> str:
    for name in names:
        value = row.get(normalise_header(name), '')
        if value:
            return value
    return ''


def _optional_float(value: object) -> Optional[float]:
    if value in (None, '', 'NA', 'N/A', 'None'):
        return None
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def _optional_bool(value: object) -> Optional[bool]:
    text = str(value or '').strip().lower()
    if not text:
        return None
    if text in TRUE_VALUES:
        return True
    if text in FALSE_VALUES:
        return False
    return None


def _sha256(path: str | Path) -> str:
    return sha256sum(path)


def normalise_state(value: object, *, default: str = 'RECEIVED') -> str:
    state = str(value or default).strip().upper().replace('-', '_').replace(' ', '_')
    aliases = {
        'APPROVED': 'SAB_APPROVED',
        'DNA_FAILED': 'DNA_EXTRACTION_FAILED',
        'DNA_PENDING': 'DNA_EXTRACTION_PENDING',
        'QC_PASSED': 'GENOME_QC_PASSED',
        'QC_FAILED': 'GENOME_QC_FAILED',
        'GENOME_AVAILABLE': 'GENOME_QC_PASSED',
    }
    state = aliases.get(state, state)
    if state not in ISOLATE_STATES:
        raise ValueError(f'Unknown isolate status {value!r}; expected one of {", ".join(ISOLATE_STATES)}')
    return state


def import_status_updates(db, path: str | Path) -> list[dict]:
    rows = _read_rows(path)
    known = set(db.get_all_ids())
    results = []
    for line_number, row in enumerate(rows, start=2):
        sequence_id = _value(row, 'sequence_id', 'sequenceid', 'isolate_id', 'isolateid', 'sample_id', 'sampleid', 'id')
        state_text = _value(row, 'status', 'operational_status', 'isolate_status')
        sab_decision = _value(row, 'SABDecision', 'SAB decision', 'board_decision')
        detail = _value(row, 'detail', 'status_detail', 'notes')
        if not sequence_id:
            results.append({'line': line_number, 'sequence_id': '', 'result': 'REJECTED', 'detail': 'missing sequence_id'})
            continue
        if sequence_id not in known:
            results.append({'line': line_number, 'sequence_id': sequence_id, 'result': 'REJECTED', 'detail': 'sequence ID is not in the project database'})
            continue
        # The SAB can return the generated selection_summary.tsv directly:
        # fill SABDecision with APPROVE / REJECT / DEFER and import that file.
        if not state_text and sab_decision:
            decision = sab_decision.strip().upper().replace('-', '_').replace(' ', '_')
            decision_states = {
                'APPROVE': 'SAB_APPROVED', 'APPROVED': 'SAB_APPROVED',
                'YES': 'SAB_APPROVED', 'SELECT': 'SAB_APPROVED',
                'SELECTED': 'SAB_APPROVED', 'TAKE_FORWARD': 'SAB_APPROVED',
                'REJECT': 'SAB_DECLINED', 'REJECTED': 'SAB_DECLINED',
                'NO': 'SAB_DECLINED', 'DO_NOT_SELECT': 'SAB_DECLINED',
                'DEFER': 'SAB_DEFERRED', 'DEFERRED': 'SAB_DEFERRED',
                'REVIEW': 'SAB_DEFERRED',
            }
            state_text = decision_states.get(decision, '')
            if not state_text:
                results.append({
                    'line': line_number, 'sequence_id': sequence_id, 'result': 'REJECTED',
                    'detail': f'unknown SABDecision {sab_decision!r}; use APPROVE, REJECT, or DEFER',
                })
                continue
        if not state_text:
            results.append({'line': line_number, 'sequence_id': sequence_id, 'result': 'SKIPPED', 'detail': 'no status or SABDecision supplied'})
            continue
        try:
            state = normalise_state(state_text)
        except ValueError as exc:
            results.append({'line': line_number, 'sequence_id': sequence_id, 'result': 'REJECTED', 'detail': str(exc)})
            continue
        db.update_isolate_status(sequence_id, state, detail=detail, source_file=str(Path(path).resolve()))
        # SAB approval/decline is an explicit selection decision. Persist it
        # in the rolling metadata consumed by subsequent Performance Reviews.
        if state in {'SAB_APPROVED', 'SAB_DECLINED', 'SAB_DEFERRED'}:
            current = db.get_sequencing_metadata_for_ids([sequence_id]).get(sequence_id, {})
            db.upsert_sequencing_metadata([{
                'id': sequence_id,
                'partner_id': current.get('partner_id', sequence_id),
                'dataset': current.get('dataset', ''),
                'selected_for_sequencing': state == 'SAB_APPROVED',
                'selected_for_wgs': current.get('selected_for_wgs', False),
                'source_id': sequence_id,
                'source_file': str(Path(path).resolve()),
                'raw_selected_value': state,
                'raw_commitment_value': current.get('raw_commitment_value', ''),
                'project_metadata': current.get('project_metadata', {}),
            }])
        results.append({'line': line_number, 'sequence_id': sequence_id, 'result': 'IMPORTED', 'detail': state})
    return results


def import_partner_catalogue(db, path: str | Path) -> list[dict]:
    """Register/update isolates from the cumulative partner catalogue.

    New records are created as markerless candidate isolates. Existing dataset and
    lifecycle state are retained; catalogue flags are merged monotonically with
    existing genome availability and reviewer commitments.
    """
    import json
    from branchmanager.partner_metadata import load_partner_sequencing_metadata, merge_partner_project_metadata

    source_file = str(Path(path).expanduser().resolve())
    rows = load_partner_sequencing_metadata(source_file)
    existing_ids = set(db.get_all_ids())
    existing_metadata = db.get_sequencing_metadata_for_ids()
    with db.connect() as conn:
        dataset_by_id = {str(sid): str(ds or '') for sid, ds in conn.execute('SELECT id, dataset FROM sequences')}
    roles = db.get_dataset_roles()
    isolate_statuses = db.get_isolate_statuses()
    inserts, metadata_rows, report = [], [], []
    for row in rows:
        sequence_id = str(row['source_id'])
        partner = str(row.get('partner_id') or '').strip()
        metadata = existing_metadata.get(sequence_id, {})
        dataset = dataset_by_id.get(sequence_id) or metadata.get('dataset') or f'{partner}_01'
        if roles.get(dataset, {}).get('role') == 'baseline':
            report.append({
                'sequence_id': sequence_id, 'partner_id': partner, 'partner_own_id': '',
                'result': 'REJECTED',
                'detail': f'Catalogue row maps to baseline dataset {dataset!r}',
            })
            continue
        existing_project_meta = dict(metadata.get('project_metadata') or {})
        incoming_project_meta = dict(row.get('project_metadata') or {})
        incoming_project_meta.update({
            'partner_catalogue_source_file': Path(source_file).name,
        })
        project_metadata, _protected = merge_partner_project_metadata(existing_project_meta, incoming_project_meta)
        # Partner IDs and catalogue taxon remain authoritative, while identifiers
        # and operational commitments are not allowed to regress on re-import.
        lifecycle = str(isolate_statuses.get(sequence_id, {}).get('status') or '').upper()
        selected = bool(row.get('selected_for_sequencing')) or bool(metadata.get('selected_for_sequencing'))
        if lifecycle == 'SAB_APPROVED':
            selected = True
        elif lifecycle in {'SAB_DECLINED', 'SAB_DEFERRED'}:
            selected = False
        sequenced = bool(row.get('selected_for_wgs')) or bool(metadata.get('selected_for_wgs'))
        if sequence_id not in existing_ids:
            inserts.append((sequence_id, ''))
        metadata_rows.append({
            'id': sequence_id, 'partner_id': partner, 'dataset': dataset,
            'selected_for_sequencing': selected, 'selected_for_wgs': sequenced,
            'source_id': sequence_id, 'source_file': source_file,
            'raw_selected_value': row.get('raw_selected_value', ''),
            'raw_commitment_value': row.get('raw_commitment_value', ''),
            'project_metadata': project_metadata,
        })
        report.append({
            'sequence_id': sequence_id, 'partner_id': partner,
            'partner_own_id': project_metadata.get('partner_own_id', ''),
            'result': 'UPDATED' if sequence_id in existing_ids else 'INSERTED',
            'detail': (
                'Cumulative catalogue metadata reconciled; existing sequence, review, status '
                'and genome evidence retained.'
            ),
        })
        roles[dataset] = {'role': 'candidate'}
    for dataset in sorted({row['dataset'] for row in metadata_rows}):
        # Catalogue reconciliation must never clear genome availability that
        # was established by the genome-results import earlier in continuation.
        existing_role = roles.get(dataset, {})
        has_genome_records = any(
            bool(row.get('selected_for_wgs'))
            for row in metadata_rows if row.get('dataset') == dataset
        )
        genomes_available = bool(existing_role.get('genomes_available')) or has_genome_records
        db.upsert_dataset_role(
            dataset, 'candidate', genomes_available=genomes_available,
        )
    if inserts:
        dataset_by_new_id = {row['id']: row['dataset'] for row in metadata_rows}
        grouped_inserts = {}
        for sequence_id, sequence in inserts:
            target_dataset = dataset_by_new_id.get(sequence_id, 'candidate')
            grouped_inserts.setdefault(target_dataset, []).append((sequence_id, sequence))
        for dataset, records in grouped_inserts.items():
            db.insert_sequences(records, dataset=dataset)
    if metadata_rows:
        db.upsert_sequencing_metadata(metadata_rows)
    return report


def write_partner_catalogue_import_report(path: str | Path, rows: Iterable[dict]) -> str:
    output = Path(path)
    output.parent.mkdir(parents=True, exist_ok=True)
    fields = ['sequence_id', 'partner_id', 'partner_own_id', 'result', 'detail']
    with open(output, 'w', newline='', encoding='utf-8') as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter='\t', extrasaction='ignore')
        writer.writeheader()
        writer.writerows(rows)
    return str(output)


def import_genome_results(
    db, path: str | Path, *, min_completeness: float = 90.0,
    max_contamination: float = 5.0,
) -> list[dict]:
    """Import completed genome evidence without equating sequencing with QC success."""
    rows = _read_rows(path)
    known = set(db.get_all_ids())
    accepted = []
    results = []
    for line_number, row in enumerate(rows, start=2):
        sequence_id = _value(row, 'sequence_id', 'isolate_id', 'sample_id', 'id')
        genome_id = _value(row, 'genome_id', 'assembly_id', 'accession', 'genome_accession')
        if not sequence_id:
            results.append({'line': line_number, 'sequence_id': '', 'genome_id': genome_id, 'result': 'REJECTED', 'detail': 'missing sequence_id'})
            continue
        if sequence_id not in known:
            results.append({'line': line_number, 'sequence_id': sequence_id, 'genome_id': genome_id, 'result': 'REJECTED', 'detail': 'sequence ID is not in the project database'})
            continue
        if not genome_id:
            results.append({'line': line_number, 'sequence_id': sequence_id, 'genome_id': '', 'result': 'REJECTED', 'detail': 'missing genome_id/accession'})
            continue

        status_text = _value(row, 'genome_status', 'status') or 'SEQUENCED'
        try:
            status = normalise_state(status_text, default='SEQUENCED')
        except ValueError as exc:
            results.append({'line': line_number, 'sequence_id': sequence_id, 'genome_id': genome_id, 'result': 'REJECTED', 'detail': str(exc)})
            continue
        if status not in {'SEQUENCED', 'GENOME_QC_FAILED', 'GENOME_QC_PASSED'}:
            results.append({'line': line_number, 'sequence_id': sequence_id, 'genome_id': genome_id, 'result': 'REJECTED', 'detail': 'genome_status must be SEQUENCED, GENOME_QC_FAILED, or GENOME_QC_PASSED'})
            continue

        completeness = _optional_float(_value(row, 'completeness', 'genome_completeness'))
        contamination = _optional_float(_value(row, 'contamination', 'genome_contamination'))
        explicit_pass = _optional_bool(_value(row, 'genome_qc_pass', 'qc_pass', 'passed_qc'))
        metrics_available = completeness is not None and contamination is not None
        metrics_pass = bool(
            metrics_available
            and completeness >= float(min_completeness)
            and contamination <= float(max_contamination)
        )
        if explicit_pass is None and status == 'SEQUENCED' and metrics_available:
            qc_pass = metrics_pass
            status = 'GENOME_QC_PASSED' if metrics_pass else 'GENOME_QC_FAILED'
            qc_basis = f'automatic:{min_completeness:g}% completeness/{max_contamination:g}% contamination'
        else:
            qc_pass = (
                True if explicit_pass is None and status == 'GENOME_QC_PASSED'
                else False if explicit_pass is None and status == 'GENOME_QC_FAILED'
                else None if explicit_pass is None
                else explicit_pass
            )
            qc_basis = 'explicit_status_or_qc_flag'
        if status == 'GENOME_QC_FAILED' and qc_pass:
            results.append({'line': line_number, 'sequence_id': sequence_id, 'genome_id': genome_id, 'result': 'REJECTED', 'detail': 'GENOME_QC_FAILED conflicts with genome_qc_pass=yes'})
            continue
        if status == 'GENOME_QC_PASSED' and not qc_pass:
            results.append({'line': line_number, 'sequence_id': sequence_id, 'genome_id': genome_id, 'result': 'REJECTED', 'detail': 'GENOME_QC_PASSED conflicts with genome_qc_pass=no'})
            continue
        if qc_pass and metrics_available and not metrics_pass:
            results.append({
                'line': line_number, 'sequence_id': sequence_id, 'genome_id': genome_id,
                'result': 'REJECTED',
                'detail': (
                    f'QC pass conflicts with completeness={completeness}, contamination={contamination}; '
                    f'thresholds are >= {min_completeness} and <= {max_contamination}'
                ),
            })
            continue

        genome_path = _value(row, 'genome_path', 'assembly_path', 'fasta_path')
        genome_sha256 = ''
        if genome_path:
            candidate = Path(genome_path).expanduser()
            if not candidate.is_absolute():
                candidate = Path(path).resolve().parent / candidate
            if not candidate.is_file():
                results.append({'line': line_number, 'sequence_id': sequence_id, 'genome_id': genome_id, 'result': 'REJECTED', 'detail': f'genome file not found: {candidate}'})
                continue
            genome_path = str(candidate.resolve())
            genome_sha256 = _sha256(candidate)

        accepted.append({
            'genome_id': genome_id,
            'sequence_id': sequence_id,
            'accession': _value(row, 'accession', 'genome_accession'),
            'genome_status': status,
            'genome_qc_pass': qc_pass,
            'completeness': completeness,
            'contamination': contamination,
            'gtdb_taxonomy': _value(row, 'gtdb_taxonomy', 'gtdbtk_taxonomy', 'taxonomy'),
            'ani_cluster': _value(row, 'ani_cluster', 'species_cluster', 'ani_species'),
            'genome_path': genome_path,
            'genome_sha256': genome_sha256,
            'notes': '; '.join(filter(None, (_value(row, 'notes', 'detail'), f'qc_basis={qc_basis}'))),
            'source_file': str(Path(path).resolve()),
        })
        results.append({'line': line_number, 'sequence_id': sequence_id, 'genome_id': genome_id, 'result': 'IMPORTED', 'detail': status})

    db.upsert_genome_records(accepted)
    for row in accepted:
        sequence_id = row['sequence_id']
        state = 'GENOME_QC_PASSED' if row['genome_qc_pass'] else row['genome_status']
        db.update_isolate_status(sequence_id, state, detail=row.get('notes', ''), source_file=str(Path(path).resolve()))
        # A registered genome means sequencing has occurred, irrespective of
        # whether the assembly subsequently passes genome QC. Keep QC status
        # separate from the factual sequencing-completed flag.
        current = db.get_sequencing_metadata_for_ids([sequence_id]).get(sequence_id, {})
        db.upsert_sequencing_metadata([{
            'id': sequence_id,
            'partner_id': current.get('partner_id', ''),
            'dataset': current.get('dataset', ''),
            'selected_for_sequencing': current.get('selected_for_sequencing', False),
            'selected_for_wgs': True,
            'source_id': sequence_id,
            'source_file': str(Path(path).resolve()),
            'raw_selected_value': current.get('raw_selected_value', ''),
            'raw_commitment_value': current.get('raw_commitment_value', ''),
            'project_metadata': current.get('project_metadata', {}),
        }])
    return results


def import_external_genomes(
    db, path: str | Path, *, marker_fasta: str | Path | None = None,
    default_dataset: str = 'ExternalGenomeBaseline', default_tier: str = 'secondary',
) -> list[dict]:
    """Register genomes acquired outside the candidate-selection workflow.

    A marker sequence is optional. Genome-only records receive an empty marker
    slot, remain available for genome-coverage/taxonomy context, and are
    excluded from marker similarity searches and trees.
    """
    from branchmanager.taxonomy import canonicalise_sequence_id
    from branchmanager.utils.fasta import read_fasta

    rows = _read_rows(path)
    markers = {}
    if marker_fasta:
        for header, sequence in read_fasta(str(marker_fasta)):
            markers[canonicalise_sequence_id(header)] = sequence
    results = []
    sequences_by_dataset = {}
    tax_entries = []
    genome_entries = []
    metadata_entries = []
    role_entries = {}
    known = db.get_all_ids()
    existing_metadata = db.get_sequencing_metadata_for_ids()
    for line_number, row in enumerate(rows, start=2):
        sequence_id = _value(row, 'sequence_id', 'isolate_id', 'sample_id', 'id')
        genome_id = _value(row, 'genome_id', 'assembly_id', 'accession', 'genome_accession')
        if not sequence_id or not genome_id:
            results.append({'line': line_number, 'sequence_id': sequence_id, 'genome_id': genome_id,
                            'result': 'REJECTED', 'detail': 'sequence_id and genome_id/accession are required'})
            continue
        dataset = _value(row, 'dataset', 'collection', 'baseline_dataset') or default_dataset
        tier = (_value(row, 'baseline_tier', 'tier') or default_tier).strip().lower()
        if tier not in {'priority', 'secondary'}:
            results.append({'line': line_number, 'sequence_id': sequence_id, 'genome_id': genome_id,
                            'result': 'REJECTED', 'detail': 'baseline_tier must be priority or secondary'})
            continue
        marker = markers.get(canonicalise_sequence_id(sequence_id), '')
        if sequence_id not in known:
            sequences_by_dataset.setdefault(dataset, []).append((sequence_id, marker))
            role_entries[dataset] = tier
            known.add(sequence_id)
        elif marker:
            with db.connect() as conn:
                conn.execute(
                    "UPDATE sequences SET sequence=?, length=? WHERE id=? AND (sequence IS NULL OR sequence='')",
                    (marker, len(marker), sequence_id),
                )
        taxonomy = _value(row, 'gtdb_taxonomy', 'gtdbtk_taxonomy', 'taxonomy')
        old = existing_metadata.get(sequence_id, {})
        if taxonomy:
            confidence = _optional_float(_value(row, 'taxonomy_confidence', 'confidence'))
            tax_entries.append((sequence_id, taxonomy, confidence, old.get('dataset') or dataset))
        metadata_entries.append({
            'id': sequence_id, 'partner_id': _value(row, 'partner_id', 'partner') or old.get('partner_id', 'external'),
            'dataset': old.get('dataset') or dataset,
            'selected_for_sequencing': bool(old.get('selected_for_sequencing')),
            'selected_for_wgs': True, 'source_id': sequence_id, 'source_file': str(Path(path).resolve()),
            'raw_selected_value': 'external_genome_available',
            'raw_commitment_value': old.get('raw_commitment_value', ''),
            'project_metadata': {
                key: value for key, value in row.items()
                if key not in {
                    'sequence_id', 'isolate_id', 'sample_id', 'id', 'genome_id',
                    'assembly_id', 'accession', 'genome_accession', 'dataset',
                    'collection', 'baseline_dataset', 'baseline_tier', 'tier',
                    'gtdb_taxonomy', 'gtdbtk_taxonomy', 'taxonomy',
                    'taxonomy_confidence', 'confidence', 'genome_status',
                    'genome_qc_pass', 'qc_pass', 'completeness', 'genome_completeness',
                    'contamination', 'genome_contamination', 'ani_cluster',
                    'species_cluster', 'genome_path', 'assembly_path', 'notes', 'detail',
                }
            },
        })
        genome_status = _value(row, 'genome_status') or 'SEQUENCED'
        genome_qc = _optional_bool(_value(row, 'genome_qc_pass', 'qc_pass'))
        if genome_qc is None and genome_status.strip().upper() in {'GENOME_QC_PASSED', 'GENOME_QC_FAILED'}:
            genome_qc = genome_status.strip().upper() == 'GENOME_QC_PASSED'
        genome_entries.append({
            'genome_id': genome_id, 'sequence_id': sequence_id,
            'accession': _value(row, 'accession', 'genome_accession') or genome_id,
            'genome_status': genome_status,
            'genome_qc_pass': genome_qc,
            'completeness': _optional_float(_value(row, 'completeness', 'genome_completeness')),
            'contamination': _optional_float(_value(row, 'contamination', 'genome_contamination')),
            'gtdb_taxonomy': taxonomy,
            'ani_cluster': _value(row, 'ani_cluster', 'species_cluster'),
            'genome_path': _value(row, 'genome_path', 'assembly_path'),
            'notes': _value(row, 'notes', 'detail'), 'source_file': str(Path(path).resolve()),
        })
        results.append({'line': line_number, 'sequence_id': sequence_id, 'genome_id': genome_id,
                        'result': 'IMPORTED', 'detail': 'genome available; marker ' + ('attached' if marker else 'not supplied')})

    for dataset, tier in role_entries.items():
        db.upsert_dataset_role(dataset, 'baseline', genomes_available=True, baseline_tier=tier)
    if sequences_by_dataset:
        # Empty sequence values are intentional genome-only records.
        for dataset, subset in sequences_by_dataset.items():
            db.insert_sequences(subset, dataset=dataset, baseline_tier=role_entries[dataset])
    if tax_entries:
        db.insert_taxonomy(tax_entries)
    if metadata_entries:
        db.upsert_sequencing_metadata(metadata_entries)
    if genome_entries:
        db.upsert_genome_records(genome_entries)
    return results


def import_maldi_identifications(
    db, path: str | Path, *, default_dataset: str = 'MALDI_TOF_Partner_Isolates',
) -> list[dict]:
    """Register MALDI taxonomy against canonical project isolate IDs.

    Incoming IDs are resolved in this order: explicit project/canonical ID,
    then a unique partner-owned ID belonging to the supplied partner. Unknown
    IDs require an explicit project ID or a create-new declaration. Ambiguous
    or cross-partner matches are rejected rather than duplicated.
    """
    from branchmanager.taxonomy import parse_taxon_string

    rows = _read_rows(path)
    known = db.get_all_ids()
    roles = db.get_dataset_roles()
    existing_metadata = db.get_sequencing_metadata_for_ids()
    with db.connect() as conn:
        existing_datasets = dict(conn.execute('SELECT id, dataset FROM sequences').fetchall())

    def norm(value):
        return str(value or '').strip().casefold()

    unresolved_partner_values = {'', 'unknown', 'unspecified', 'unassigned', 'n/a', 'na', 'none'}

    def partner_is_unresolved(canonical_id: str, metadata: dict | None) -> bool:
        metadata = metadata or {}
        partner = norm(metadata.get('partner_id'))
        if partner in unresolved_partner_values:
            return True
        # Older genome imports incorrectly used the canonical isolate ID as a
        # fallback partner ID. Recognise that legacy placeholder only when the
        # same metadata explicitly records a genome-backed isolate.
        project_metadata = metadata.get('project_metadata') or {}
        return bool(project_metadata.get('genome_available')) and partner == norm(canonical_id)

    own_id_index: dict[str, list[tuple[str, str]]] = {}
    for canonical_id, metadata in existing_metadata.items():
        project_metadata = metadata.get('project_metadata') or {}
        own_id = str(project_metadata.get('partner_own_id') or project_metadata.get('partner_own_ids') or '').strip()
        partner = str(metadata.get('partner_id') or '').strip()
        if own_id:
            own_id_index.setdefault(norm(own_id), []).append((str(canonical_id), partner))

    accepted = []
    new_sequences: dict[str, list[tuple[str, str]]] = {}
    new_dataset_roles: set[str] = set()
    metadata_rows = []
    status_rows = []
    metadata_ids_added: set[str] = set()
    results = []
    seen_source_rows: set[tuple[str, str, str, str]] = set()
    rank_aliases = {'f': 'f', 'family': 'f', 'g': 'g', 'genus': 'g', 's': 's', 'species': 's'}

    for line_number, row in enumerate(rows, start=2):
        explicit_project_id = _value(row, 'project_id', 'canonical_sequence_id', 'branchmanager_id')
        source_identifier = _value(row, 'sequence_id', 'isolate_id', 'sample_id', 'id') or explicit_project_id
        supplied_id = explicit_project_id or source_identifier
        create_new_value = _value(row, 'create_new_isolate', 'new_isolate', 'register_new_isolate').strip().casefold()
        explicitly_new = create_new_value in TRUE_VALUES
        partner_id = _value(row, 'partner_id', 'partner', 'partner_acronym')
        taxon_id = _value(row, 'taxon_id', 'taxid', 'maldi_taxon_id')
        taxon_name = _value(row, 'taxon_name', 'identified_taxon', 'taxon', 'maldi_taxonomy')
        rank_text = _value(row, 'taxonomic_rank', 'taxon_rank', 'rank').strip().lower()
        rank = rank_aliases.get(rank_text, '') if rank_text else ''
        if rank_text and not rank:
            results.append({'line': line_number, 'sequence_id': supplied_id, 'source_sequence_id': source_identifier,
                            'result': 'REJECTED', 'detail': 'taxonomic_rank must be species, genus, or family for soft same-taxon context'})
            continue
        if taxon_name:
            parsed = parse_taxon_string(taxon_name)
            if rank:
                taxon_name = parsed.get(rank, taxon_name)
            else:
                rank = next((candidate for candidate in ('s', 'g', 'f') if parsed.get(candidate)), '')
            if rank:
                taxon_name = parsed.get(rank, taxon_name)
        if not supplied_id or not partner_id or not (taxon_name or taxon_id):
            results.append({'line': line_number, 'sequence_id': supplied_id, 'source_sequence_id': source_identifier,
                            'result': 'REJECTED', 'detail': 'sequence_id, partner_id, and taxon_name or taxon_id are required'})
            continue
        dataset = _value(row, 'dataset', 'collection') or default_dataset
        if roles.get(dataset, {}).get('role') == 'baseline':
            results.append({'line': line_number, 'sequence_id': supplied_id, 'source_sequence_id': source_identifier,
                            'result': 'REJECTED', 'detail': f'dataset {dataset!r} is registered as a baseline; MALDI partner isolates cannot be added there'})
            continue

        # Explicit project IDs are authoritative. A generic sequence_id is
        # ambiguous: resolve a unique same-partner catalogue ID before treating
        # it as canonical, including when an earlier bad import created a
        # standalone sequence with that partner-owned ID.
        candidates = own_id_index.get(norm(supplied_id), [])
        same_partner = [sid for sid, partner in candidates if norm(partner) == norm(partner_id)]
        other_partner = [partner for _sid, partner in candidates if norm(partner) != norm(partner_id)]
        canonical_id = supplied_id
        resolution = 'CANONICAL_ID' if supplied_id in known else 'NEW_PROJECT_ID'
        if explicit_project_id:
            resolution = 'EXPLICIT_PROJECT_ID' if supplied_id not in known else 'CANONICAL_ID'
        elif len(set(same_partner)) == 1:
            canonical_id = same_partner[0]
            resolution = 'PARTNER_OWN_ID_MATCH'
        elif len(set(same_partner)) > 1:
            results.append({'line': line_number, 'sequence_id': supplied_id, 'source_sequence_id': source_identifier,
                            'result': 'REJECTED', 'detail': 'partner-owned ID matches multiple canonical isolates for this partner; resolve the catalogue ambiguity or supply project_id'})
            continue
        elif other_partner:
            results.append({'line': line_number, 'sequence_id': supplied_id, 'source_sequence_id': source_identifier,
                            'result': 'REJECTED', 'detail': 'partner-owned ID exists for a different partner; refusing to create a duplicate or cross-partner association'})
            continue
        elif supplied_id not in known and not explicitly_new:
            results.append({'line': line_number, 'sequence_id': supplied_id, 'source_sequence_id': source_identifier,
                            'result': 'REJECTED', 'detail': 'identifier is not a known project ID or partner-owned ID; provide an explicit project_id or set create_new_isolate=yes to register a genuinely new isolate'})
            continue

        if canonical_id in known:
            existing_meta_row = existing_metadata.get(canonical_id, {})
            existing_partner = str(existing_meta_row.get('partner_id') or '')
            unresolved_existing_partner = partner_is_unresolved(canonical_id, existing_meta_row)
            if existing_partner and not unresolved_existing_partner and norm(existing_partner) != norm(partner_id):
                results.append({'line': line_number, 'sequence_id': canonical_id, 'source_sequence_id': source_identifier,
                                'result': 'REJECTED', 'detail': f'canonical isolate belongs to partner {existing_partner!r}, not {partner_id!r}'})
                continue
            if roles.get(existing_datasets.get(canonical_id) or '', {}).get('role') == 'baseline':
                results.append({'line': line_number, 'sequence_id': canonical_id, 'source_sequence_id': source_identifier,
                                'result': 'REJECTED', 'detail': 'existing baseline isolate cannot receive a partner MALDI identification'})
                continue

        partner_own_id = _value(row, 'partner_own_id', 'partner_isolate_id')
        if not partner_own_id and explicit_project_id and source_identifier != explicit_project_id:
            partner_own_id = source_identifier
        project_metadata = {'marker_sequence_status': 'NOT_AVAILABLE', 'addition_method': 'maldi_tof'}
        if partner_own_id:
            project_metadata['partner_own_id'] = partner_own_id

        signature = (canonical_id, norm(partner_id), taxon_id, taxon_name)
        if signature in seen_source_rows:
            results.append({'line': line_number, 'sequence_id': canonical_id, 'source_sequence_id': source_identifier,
                            'result': 'REJECTED', 'detail': 'duplicate MALDI identification row for this isolate and taxon'})
            continue
        seen_source_rows.add(signature)

        if canonical_id not in known:
            new_sequences.setdefault(dataset, []).append((canonical_id, ''))
            new_dataset_roles.add(dataset)
            known.add(canonical_id)
            metadata = {
                'id': canonical_id, 'partner_id': partner_id, 'dataset': dataset,
                'selected_for_sequencing': False, 'selected_for_wgs': False,
                'source_id': source_identifier, 'source_file': str(Path(path).resolve()),
                'raw_selected_value': 'no', 'raw_commitment_value': 'no',
                'project_metadata': project_metadata,
            }
            if canonical_id not in metadata_ids_added:
                metadata_rows.append(metadata)
                metadata_ids_added.add(canonical_id)
            status_rows.append(canonical_id)
        elif canonical_id not in metadata_ids_added and (
            canonical_id not in existing_metadata
            or partner_is_unresolved(canonical_id, existing_metadata.get(canonical_id))
        ):
            previous_metadata = existing_metadata.get(canonical_id, {})
            resolved_project_metadata = dict(previous_metadata.get('project_metadata') or {})
            resolved_project_metadata.update(project_metadata)
            resolved_project_metadata['partner_id_resolution'] = 'MALDI_CONFIRMED_PARTNER'
            metadata_rows.append({
                'id': canonical_id, 'partner_id': partner_id,
                'dataset': previous_metadata.get('dataset') or existing_datasets.get(canonical_id) or dataset,
                'selected_for_sequencing': bool(previous_metadata.get('selected_for_sequencing')),
                'selected_for_wgs': bool(previous_metadata.get('selected_for_wgs')),
                'source_id': previous_metadata.get('source_id') or source_identifier,
                'source_file': previous_metadata.get('source_file') or str(Path(path).resolve()),
                'raw_selected_value': previous_metadata.get('raw_selected_value') or 'no',
                'raw_commitment_value': previous_metadata.get('raw_commitment_value') or 'no',
                'project_metadata': resolved_project_metadata,
            })
            metadata_ids_added.add(canonical_id)

        accepted.append({
            'sequence_id': canonical_id, 'taxon_id': taxon_id or None,
            'taxon_name': taxon_name or None, 'taxonomic_rank': rank or None,
            'identification_score': _value(row, 'identification_score', 'score', 'maldi_score') or None,
            'instrument': _value(row, 'instrument', 'instrument_model') or None,
            'library_name': _value(row, 'library_name', 'reference_library') or None,
            'identification_date': _value(row, 'identification_date', 'date') or None,
            'notes': _value(row, 'notes', 'detail') or None,
            'source_file': str(Path(path).resolve()), 'source_row': line_number,
        })
        results.append({
            'line': line_number, 'sequence_id': canonical_id, 'source_sequence_id': source_identifier,
            'partner_id': partner_id, 'resolution': resolution, 'result': 'IMPORTED',
            'taxon_id': taxon_id, 'taxon_name': taxon_name,
            'detail': ('MALDI-TOF identification attached to existing canonical isolate via partner-owned ID; '
                       if resolution == 'PARTNER_OWN_ID_MATCH' else '') +
                      'MALDI-TOF identification stored as soft taxonomic context; not marker or genome evidence',
        })

    for dataset in new_dataset_roles:
        db.upsert_dataset_role(dataset, 'candidate', genomes_available=False)
    for dataset, records in new_sequences.items():
        db.insert_sequences(records, dataset=dataset)
    if metadata_rows:
        db.upsert_sequencing_metadata(metadata_rows)
    if status_rows:
        for sequence_id in status_rows:
            db.update_isolate_status(sequence_id, 'RECEIVED',
                detail='MALDI-TOF identification imported; marker sequence unavailable',
                source_file=str(Path(path).resolve()))
    if accepted:
        db.insert_maldi_identifications(accepted)
    return results


def write_maldi_import_report(path: str | Path, rows: Iterable[dict]) -> str:
    output = Path(path)
    output.parent.mkdir(parents=True, exist_ok=True)
    fields = ['line', 'sequence_id', 'source_sequence_id', 'partner_id', 'resolution', 'result', 'taxon_id', 'taxon_name', 'detail']
    with open(output, 'w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter='\t', extrasaction='ignore')
        writer.writeheader()
        writer.writerows(rows)
    return str(output)


def import_partner_workbook(db, path: str | Path, *, sheet_name='Bulk Upload Template', dataset='PartnerWorkbook') -> list[dict]:
    """Import source-labeled metadata and soft MALDI observations from a partner XLSM."""
    import json
    import re
    from branchmanager.partner_metadata import load_partner_workbook_rows

    source_file = str(Path(path).expanduser().resolve())
    source_rows = load_partner_workbook_rows(source_file, sheet_name=sheet_name)
    if not source_rows:
        return []

    dataset_roles = db.get_dataset_roles()
    if dataset_roles.get(dataset, {}).get('role') == 'baseline':
        raise ValueError(f'dataset {dataset!r} is registered as a baseline; partner workbook records cannot be added there')
    known_maldi = db.get_maldi_identifications()
    maldi_signatures = {
        (
            str(row.get('sequence_id') or ''), str(row.get('taxon_id') or ''),
            str(row.get('taxon_name') or ''), str(row.get('instrument') or ''),
            str(row.get('library_name') or ''), str(row.get('source_file') or ''),
            str(row.get('source_row') or ''),
        )
        for row in known_maldi
    }
    new_sequences = []
    new_metadata = []
    maldi_to_insert = []
    metadata_updates = []
    status_updates = []
    report = []

    for row in source_rows:
        source_id = str(row['source_id'])
        sequence_id = db.resolve_sequence_id(source_id) or source_id
        with db.connect() as conn:
            sequence_row = conn.execute(
                'SELECT sequence FROM sequences WHERE id=?', (sequence_id,),
            ).fetchone()
        is_new_sequence = sequence_row is None
        has_marker = bool(sequence_row and str(sequence_row[0] or '').strip())
        if is_new_sequence:
            new_sequences.append((sequence_id, ''))
            status_updates.append(sequence_id)

        existing_metadata = db.get_sequencing_metadata_for_ids([sequence_id]).get(sequence_id)
        project_metadata = dict((existing_metadata or {}).get('project_metadata') or {})
        project_metadata.update(row.get('project_metadata') or {})
        project_metadata.update({
            'partner_workbook_source': source_file,
            'partner_workbook_source_row': row['source_row'],
            'partner_workbook_dataset': dataset,
            'partner_workbook_partner_raw': row.get('partner_raw') or '',
            'amplicon_method_reported': bool(row.get('amplicon_method_reported')),
            'maldi_method_reported': bool(row.get('maldi_method_reported')),
        })
        has_maldi_record = bool(row.get('maldi_method_reported')) or any(
            str(item.get('sequence_id') or '') == sequence_id for item in known_maldi
        )
        if has_marker and has_maldi_record:
            project_metadata['addition_method'] = 'both'
        elif has_marker:
            project_metadata['addition_method'] = 'marker_sequence'
        elif has_maldi_record:
            project_metadata['addition_method'] = 'maldi_tof'

        if existing_metadata:
            metadata_updates.append((json.dumps(project_metadata, sort_keys=True, ensure_ascii=False), sequence_id))
        else:
            new_metadata.append({
                'id': sequence_id,
                'partner_id': row.get('partner_id') or source_id.split('_', 1)[0],
                'dataset': dataset,
                'selected_for_sequencing': False,
                'selected_for_wgs': False,
                'source_id': source_id,
                'source_file': source_file,
                'raw_selected_value': '',
                'raw_commitment_value': '',
                'project_metadata': project_metadata,
            })

        maldi_result = 'NOT_SELECTED'
        raw_taxon = str(row.get('maldi_result_raw') or '').strip()
        if row.get('maldi_method_reported'):
            if not raw_taxon:
                maldi_result = 'MALDI_SELECTED_NO_RESULT'
            else:
                taxon_id = raw_taxon if raw_taxon.isdigit() else None
                taxon_name = None if taxon_id else raw_taxon
                rank = None
                unresolved = False
                if taxon_name:
                    if re.fullmatch(r'[A-Za-z][A-Za-z0-9.-]*_\d+', taxon_name):
                        # These are partner culture IDs in this source field,
                        # not a taxonomic name or NCBI taxon ID.
                        taxon_name = None
                        unresolved = True
                    else:
                        tokens = taxon_name.split()
                        if len(tokens) == 1 and tokens[0][:1].isupper():
                            rank = 'g'
                        elif len(tokens) == 2 and tokens[0][:1].isupper() and tokens[1][:1].islower():
                            rank = 's'
                        else:
                            unresolved = True
                signature = (
                    sequence_id, str(taxon_id or ''), str(taxon_name or ''),
                    str(row.get('maldi_instrument') or ''), str(row.get('maldi_library') or ''),
                    source_file, str(row['source_row']),
                )
                if signature in maldi_signatures:
                    maldi_result = 'ALREADY_IMPORTED'
                else:
                    maldi_to_insert.append({
                        'sequence_id': sequence_id,
                        'taxon_id': taxon_id,
                        'taxon_name': taxon_name,
                        'taxonomic_rank': rank,
                        'instrument': row.get('maldi_instrument') or None,
                        'library_name': row.get('maldi_library') or None,
                        'notes': f"Unresolved source taxon value: {raw_taxon}" if unresolved else None,
                        'source_file': source_file,
                        'source_row': row['source_row'],
                    })
                    maldi_signatures.add(signature)
                    maldi_result = 'MALDI_RESULT_NEEDS_REVIEW' if unresolved else 'SOFT_TAXON_CONTEXT_IMPORTED'
        elif raw_taxon or row.get('maldi_instrument') or row.get('maldi_library'):
            maldi_result = 'MALDI_FIELDS_WITHOUT_SELECTION'

        report_metadata = dict(row.get('project_metadata') or {})
        report_metadata.update({
            'partner_workbook_source': source_file,
            'partner_workbook_source_row': row['source_row'],
            'partner_workbook_dataset': dataset,
            'partner_workbook_partner_raw': row.get('partner_raw') or '',
            'amplicon_method_reported': bool(row.get('amplicon_method_reported')),
            'maldi_method_reported': bool(row.get('maldi_method_reported')),
        })
        if project_metadata.get('addition_method'):
            report_metadata['addition_method'] = project_metadata['addition_method']
        report.append({
            'source_row': row['source_row'],
            'sequence_id': sequence_id,
            'partner_id': row.get('partner_id') or '',
            'partner_own_id': str(project_metadata.get('partner_own_id') or ''),
            'metadata_result': 'INSERTED_ISOLATE' if is_new_sequence else 'METADATA_UPDATED',
            'maldi_result': maldi_result,
            'source_taxon_value': raw_taxon,
            'metadata_details': json.dumps(
                report_metadata, sort_keys=True, ensure_ascii=False, separators=(',', ':')
            ),
            'detail': (
                'MALDI data is stored separately from marker taxonomy; unresolved values do not contribute '
                'to same-taxon context or selection scores.'
            ),
        })

    if new_sequences:
        db.upsert_dataset_role(dataset, 'candidate', genomes_available=False)
        db.insert_sequences(new_sequences, dataset=dataset)
    if new_metadata:
        db.upsert_sequencing_metadata(new_metadata)
    if metadata_updates:
        with db.connect() as conn:
            conn.executemany(
                'UPDATE sequencing_metadata SET project_metadata_json=? WHERE id=?',
                metadata_updates,
            )
    if status_updates:
        for sequence_id in status_updates:
            db.update_isolate_status(
                sequence_id, 'RECEIVED',
                detail='Partner metadata imported; marker sequence or MALDI result may be pending',
                source_file=source_file,
            )
    if maldi_to_insert:
        db.insert_maldi_identifications(maldi_to_insert)
    return report


def write_partner_workbook_import_report(path: str | Path, rows: Iterable[dict]) -> str:
    output = Path(path)
    output.parent.mkdir(parents=True, exist_ok=True)
    fields = [
        'source_row', 'sequence_id', 'partner_id', 'partner_own_id', 'metadata_result',
        'maldi_result', 'source_taxon_value', 'metadata_details', 'detail',
    ]
    with open(output, 'w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter='\t', extrasaction='ignore')
        writer.writeheader()
        writer.writerows(rows)
    return str(output)


def write_import_report(path: str | Path, rows: Iterable[dict]) -> str:
    output = Path(path)
    output.parent.mkdir(parents=True, exist_ok=True)
    fields = ['line', 'sequence_id', 'genome_id', 'result', 'detail']
    with open(output, 'w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter='\t', extrasaction='ignore')
        writer.writeheader()
        writer.writerows(rows)
    return str(output)


def import_genome_only_partner_workbook(
    db, path: str | Path, *, sheet_name='Bulk Upload Template', dataset='PartnerWorkbook',
) -> list[dict]:
    """Register partner isolates from a workbook or genome-results table without importing marker data.

    This registers candidate isolate identities only. Genome assemblies and QC
    evidence are imported separately through the genome-results workflow.
    """
    import json
    from branchmanager.partner_metadata import (
        load_genome_only_partner_workbook_rows, load_genome_only_registration_table,
    )

    source_file = str(Path(path).expanduser().resolve())
    is_table = Path(source_file).suffix.lower() in {'.csv', '.tsv', '.txt'}
    rows = (load_genome_only_registration_table(source_file) if is_table else
            load_genome_only_partner_workbook_rows(source_file, sheet_name=sheet_name))
    if not rows:
        return []

    roles = db.get_dataset_roles()
    if roles.get(dataset, {}).get('role') == 'baseline':
        raise ValueError(
            f'dataset {dataset!r} is registered as a baseline; genome-only partner isolates '
            'must be registered in a candidate dataset'
        )

    with db.connect() as conn:
        existing_sequences = {
            str(sid): {'dataset': str(ds or ''), 'sequence': seq}
            for sid, ds, seq in conn.execute('SELECT id, dataset, sequence FROM sequences')
        }
    existing_metadata = db.get_sequencing_metadata_for_ids()

    inserts = []
    metadata_inserts = []
    metadata_updates = []
    report = []
    seen_ids = set()
    for row in rows:
        sequence_id = row['source_id']
        if sequence_id in seen_ids:
            report.append({
                'source_row': row['source_row'], 'sequence_id': sequence_id,
                'partner_id': row['partner_id'], 'result': 'REJECTED',
                'detail': 'duplicate isolate identifier within workbook',
            })
            continue
        seen_ids.add(sequence_id)
        existing = existing_sequences.get(sequence_id)
        metadata = existing_metadata.get(sequence_id)
        if existing and existing['dataset'] and existing['dataset'] != dataset:
            report.append({
                'source_row': row['source_row'], 'sequence_id': sequence_id,
                'partner_id': row['partner_id'], 'result': 'CONFLICT',
                'detail': f"identifier already belongs to dataset {existing['dataset']!r}; not reassigned",
            })
            continue
        if metadata:
            old_partner = str(metadata.get('partner_id') or '').strip()
            old_dataset = str(metadata.get('dataset') or '').strip()
            if old_partner and old_partner.casefold() != row['partner_id'].casefold():
                report.append({
                    'source_row': row['source_row'], 'sequence_id': sequence_id,
                    'partner_id': row['partner_id'], 'result': 'CONFLICT',
                    'detail': f'identifier is already assigned to partner {old_partner!r}',
                })
                continue
            if old_dataset and old_dataset != dataset:
                report.append({
                    'source_row': row['source_row'], 'sequence_id': sequence_id,
                    'partner_id': row['partner_id'], 'result': 'CONFLICT',
                    'detail': f'identifier metadata belongs to dataset {old_dataset!r}',
                })
                continue

        project_metadata = dict((metadata or {}).get('project_metadata') or {})
        project_metadata.update(row.get('project_metadata') or {})
        if is_table:
            if not existing:
                project_metadata.update({
                    'registration_type': 'genome_only_partner_isolate',
                    'marker_sequence_status': 'NOT_IMPORTED_16S_IGNORED',
                })
            project_metadata.update({
                'genome_registration_source': source_file,
                'genome_registration_source_row': row['source_row'],
                'genome_registration_dataset': dataset,
            })
        else:
            project_metadata.update({
                'registration_type': 'genome_only_partner_isolate',
                'marker_sequence_status': 'NOT_IMPORTED_16S_IGNORED',
                'partner_culture_id': row.get('partner_culture_id') or '',
                'partner_workbook_source': source_file,
                'partner_workbook_sheet': sheet_name,
                'partner_workbook_source_row': row['source_row'],
                'partner_workbook_dataset': dataset,
                'partner_workbook_partner_raw': row.get('partner_raw') or '',
            })

        if not existing:
            inserts.append((sequence_id, ''))
        if metadata:
            metadata_updates.append((
                json.dumps(project_metadata, sort_keys=True, ensure_ascii=False), sequence_id,
            ))
            result = 'ALREADY_REGISTERED_UPDATED' if existing else 'METADATA_ADDED'
        else:
            metadata_inserts.append({
                'id': sequence_id, 'partner_id': row['partner_id'], 'dataset': dataset,
                'selected_for_sequencing': False,
                # This field means that a genome is already available. The
                # workbook registers the isolate; genome evidence is imported later.
                'selected_for_wgs': False,
                'source_id': sequence_id, 'source_file': source_file,
                'raw_selected_value': '', 'raw_commitment_value': '',
                'project_metadata': project_metadata,
            })
            result = 'INSERTED' if not existing else 'METADATA_ADDED'
        report.append({
            'source_row': row['source_row'], 'sequence_id': sequence_id,
            'partner_id': row['partner_id'], 'result': result,
            'partner_culture_id': row.get('partner_culture_id') or '',
            'detail': 'Genome-only candidate registered; marker/16S sequence fields ignored. '
                      'Genome assembly and QC evidence have not been imported by this step.',
        })

    if inserts or metadata_inserts or metadata_updates:
        db.upsert_dataset_role(dataset, 'candidate', genomes_available=False)
    if inserts:
        db.insert_sequences(inserts, dataset=dataset)
    if metadata_inserts:
        db.upsert_sequencing_metadata(metadata_inserts)
    if metadata_updates:
        with db.connect() as conn:
            conn.executemany(
                'UPDATE sequencing_metadata SET project_metadata_json=? WHERE id=?',
                metadata_updates,
            )
    return report


def write_genome_only_partner_import_report(path: str | Path, rows: Iterable[dict]) -> str:
    output = Path(path)
    output.parent.mkdir(parents=True, exist_ok=True)
    fields = ['source_row', 'sequence_id', 'partner_id', 'result', 'partner_culture_id', 'detail']
    with open(output, 'w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter='\t', extrasaction='ignore')
        writer.writeheader()
        writer.writerows(rows)
    return str(output)