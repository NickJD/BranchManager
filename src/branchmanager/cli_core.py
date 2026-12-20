"""BranchManager CLI — lightweight entrypoint for the branchmanager package.

Implements the BranchManager office workflow and technical reporting utilities.
"""
import argparse
import csv
import hashlib
import json
import logging
import os
import re
import shutil
import sys
from pathlib import Path

# When this file is invoked directly, the package root (src)
# may not be on sys.path. Ensure the parent of this `branchmanager` package is
# available so absolute imports like `branchmanager.db.interface` work.
try:
    here = Path(__file__).resolve().parent
    src_root = str(here.parent)
    if src_root not in sys.path:
        sys.path.insert(0, src_root)
except Exception:
    pass  # could not determine package path; continuing without modification

from branchmanager.db.interface import Database
from branchmanager.pipeline import (
    classify,
    itol,
    neighbourhood,
    novelty,
    paper_trail as _paper_trail_module,
    qc,
    quarterly_review,
    tree,
)
from branchmanager.pipeline import cluster_report as _cluster_report
from branchmanager.pipeline import mwl as _mwl
from branchmanager.pipeline import selection_sets as _selection_sets
from branchmanager.pipeline.classify import _derive_db_name as _classify_derive_db_name
from branchmanager.pipeline.collapse import collapse_fasta_within_taxa
from branchmanager.pipeline.workflow_helpers import (
    _assignment_source_is_fasta,
    build_orig_to_short_map as _build_orig_to_short_map_helper,
    build_placement_warning_rows,
    build_selection_decision,
    build_sequence_assessment_rows,
    classification_ids_matching_kingdom as _classification_ids_matching_kingdom_helper,
    collect_db_taxonomy_rows,
    iter_assignment_rows,
    iter_classification_rows,
    load_classification_results_for_dataset,
    load_taxonomy_entries_from_assignments,
    merge_combined_taxonomy_rows,
    prune_dataset_by_kingdom as _prune_dataset_by_kingdom_helper,
    read_combined_taxonomy_ids,
    write_combined_taxonomy_tsv,
    write_baseline_hits_tsv,
    write_placement_warning_tsv,
    write_selection_summary_tsv,
    write_sequence_assessment_tsv,
)
from branchmanager.taxonomy import (
    canonicalise_sequence_id, normalise_domain_query, taxonomy_matches_kingdom,
    compare_expected_taxon, parse_taxon_string, domain_designation,
)
from branchmanager.partner_metadata import load_partner_sequencing_metadata
from branchmanager.run_manifest import RunManifest, utc_now, sha256_file
from branchmanager.project_config import (
    apply_project_config_defaults, config_path_from_argv, load_project_config,
)


def _marker_qc_operational_status(qc_class: object) -> str:
    """Map analytical marker QC to lifecycle status without using review outcome."""
    value = str(qc_class or '').strip().upper()
    if value == 'PASS_HIGH_CONFIDENCE':
        return 'MARKER_QC_PASSED'
    if value == 'PASS_WITH_WARNINGS':
        return 'MARKER_QC_PASSED_WITH_WARNINGS'
    if value in {'FAIL_QC', 'FAILED_QC'}:
        return 'MARKER_QC_FAILED'
    return 'TRACE_REVIEW'

def _find_tree_file_in_dir(d: str):
    """Return path to a tree file in directory d if present, preferring current_tree.nwk."""
    p = Path(d)
    for cand in (p / 'current_tree.nwk', p / 'tree' / 'current_tree.nwk'):
        if cand.exists():
            return str(cand)
    # otherwise search for any .nwk or .tree file in the root or organised tree dir
    for base in (p, p / 'tree'):
        for ext in ('*.nwk', '*.tree', '*.tre'):
            found = next(base.glob(ext), None)
            if found:
                return str(found)
    return None


def _configure_logging(outdir: str):
    """Configure root logger: console INFO + optional file DEBUG in outdir.

    The root logger level must be set to DEBUG so that INFO/DEBUG records
    actually reach the handlers — handler-level filtering alone is not enough
    because Python's logging framework gates records at the logger level first.
    """
    logger = logging.getLogger()
    # remove existing handlers to avoid duplicate messages on repeated calls
    for h in list(logger.handlers):
        logger.removeHandler(h)
    # Set root logger to DEBUG so all records flow through to handlers;
    # each handler then applies its own level filter.
    logger.setLevel(logging.DEBUG)
    fmt = logging.Formatter("%(asctime)s %(levelname)s: %(message)s")
    ch = logging.StreamHandler()
    ch.setLevel(logging.INFO)
    ch.setFormatter(fmt)
    logger.addHandler(ch)
    try:
        fh = logging.FileHandler(os.path.join(outdir, 'branchmanager.log'))
        fh.setLevel(logging.DEBUG)
        fh.setFormatter(fmt)
        logger.addHandler(fh)
    except Exception:
        logger.warning("Could not write log file to %s", outdir)


def _build_orig_to_short(alias_entries):
    return _build_orig_to_short_map_helper(alias_entries, Database(':memory:'))


def _write_id_map_tsv(path: str | Path, entries, *, short_header: str = 'short_id', original_header: str = 'original_header'):
    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    with open(p, 'w') as handle:
        handle.write(f'{short_header}\t{original_header}\n')
        for short, original in entries:
            handle.write(f'{short}\t{original}\n')
    return str(p)


def _dataset_sequence_ids(db: Database, dataset: str) -> set[str]:
    with db.connect() as conn:
        cur = conn.cursor()
        cur.execute("SELECT id FROM sequences WHERE dataset = ?", (dataset,))
        return {str(iid) for (iid,) in cur.fetchall()}


def _filter_fasta_to_ids(src: str | Path, dst: str | Path, allowed_ids: set[str]) -> int:
    from branchmanager.utils.fasta import read_fasta, write_fasta
    records = [(h, s) for h, s in read_fasta(str(src)) if str(h) in allowed_ids]
    write_fasta(records, str(dst))
    return len(records)


def _load_qc_rejection_reasons(outdir: str | Path, extra_manifest: str | Path | None = None) -> dict:
    """Look up why a sequence ID never made it into the current run's accepted
    ID set, using the paper-trail/merge-meeting QC manifest one stage up from
    `outdir` (typically `<root>/02_paper_trail_merge_meeting/failed_qc_sequences/
    failed_qc_manifest.tsv`). Returns {sequence_id: 'reason(;reason...)'} for
    every sequence that was rejected before assembly/insertion, so downstream
    warnings can report the real upstream cause instead of a generic
    "not found" message.
    """
    reasons: dict[str, str] = {}
    root = Path(outdir).parent
    candidates = [
        root / '02_paper_trail_merge_meeting' / 'failed_qc_sequences' / 'failed_qc_manifest.tsv',
        Path(outdir) / 'failed_qc_sequences' / 'failed_qc_manifest.tsv',
    ]
    manifest_path = next((c for c in candidates if c.exists()), None)
    if manifest_path is not None:
        try:
            with open(manifest_path, newline='') as handle:
                for row in csv.DictReader(handle, delimiter='\t'):
                    seq_id = str(row.get('SequenceID') or '').strip()
                    if not seq_id:
                        continue
                    status = str(row.get('Status') or '').strip()
                    rec = str(row.get('Recommendation') or '').strip()
                    seq_reasons = str(row.get('Reasons') or '').strip()
                    detail = status or 'failed_qc'
                    if rec:
                        detail = f'{detail}_recommend_{rec.lower()}'
                    if seq_reasons:
                        detail = f'{detail}:{seq_reasons}'
                    reasons[seq_id] = detail
        except Exception:
            logging.getLogger(__name__).warning(
                "[PERFORMANCE REVIEW] Could not read QC rejection manifest %s to annotate partner metadata warnings",
                manifest_path,
            )
    direct_qc_path = Path(outdir) / 'qc_rejections.tsv'
    if direct_qc_path.is_file():
        try:
            with open(direct_qc_path, newline='') as handle:
                for row in csv.DictReader(handle, delimiter='\t'):
                    seq_id = str(row.get('ID') or '').strip().split()[0]
                    if not seq_id:
                        continue
                    detail = str(row.get('Reasons') or 'failed_qc').strip()
                    reasons[seq_id] = f'{reasons[seq_id]}; {detail}' if seq_id in reasons else detail
        except Exception:
            logging.getLogger(__name__).warning(
                "[PERFORMANCE REVIEW] Could not read QC rejection table %s to register failed isolates",
                direct_qc_path,
            )
    if extra_manifest and Path(extra_manifest).is_file():
        try:
            with open(extra_manifest, newline='') as handle:
                for row in csv.DictReader(handle, delimiter='\t'):
                    seq_id = str(row.get('ID') or row.get('SequenceID') or '').strip()
                    if not seq_id:
                        continue
                    detail = str(row.get('Reasons') or row.get('Reason') or 'failed_qc').strip()
                    reasons[seq_id] = f'{reasons[seq_id]}; {detail}' if seq_id in reasons else detail
        except Exception:
            logging.getLogger(__name__).warning(
                '[PERFORMANCE REVIEW] Could not read cohort QC failures from %s', extra_manifest,
            )
    return reasons


def _write_partner_metadata_warnings(path: str | Path, warning_rows):
    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    with open(p, 'w') as handle:
        handle.write('SourceID\tReason\n')
        for source_id, reason in warning_rows:
            handle.write(f'{source_id}\t{reason}\n')
    return str(p)


def _write_rejected_before_assembly(path: str | Path, rejected_rows):
    """Write a sidecar of partner-metadata IDs that never produced a marker
    sequence (e.g. every read failed QC before assembly), so downstream
    reports can still list them with an explicit resequence-required status
    instead of silently omitting them.
    """
    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    with open(p, 'w') as handle:
        handle.write('SourceID\tPartnerID\tAlreadySequenced\tSelectedForSequencing\tReason\n')
        for source_id, partner_id, already_sequenced, selected_for_sequencing, reason in rejected_rows:
            handle.write(f'{source_id}\t{partner_id}\t{already_sequenced}\t{selected_for_sequencing}\t{reason}\n')
    return str(p)


_MARKER_REPLACEMENT_REPORT_FIELDS = [
    'sequence_id', 'outcome', 'retained_marker', 'comparison', 'qc_comparison',
    'previous_length', 'incoming_length', 'previous_qc_class', 'incoming_qc_class',
    'previous_qc_reasons', 'incoming_qc_reasons',
    'previous_read_count', 'incoming_read_count', 'primer_read_change',
    'previous_read_ids', 'incoming_read_ids', 'previous_used_read_ids',
    'incoming_used_read_ids', 'previous_read_files',
    'incoming_read_files', 'previous_sequence_sha256', 'incoming_sequence_sha256',
    'details',
]

_MARKER_QC_RANK = {
    'FAIL_QC': 0,
    'QUALITY_UNVERIFIED': 1,
    'PASS_WITH_WARNINGS': 2,
    'PASS_HIGH_CONFIDENCE': 3,
}


def _used_marker_read_count(used_read_ids, read_ids, qc_reasons):
    used = [value.strip() for value in str(used_read_ids or '').split(';') if value.strip()]
    if used:
        return len(used)
    if 'only_one_primer_read_passed_qc' in str(qc_reasons or ''):
        return 1
    return len([value for value in str(read_ids or '').split(';') if value.strip()])


def _merge_identical_marker_provenance(previous, incoming):
    """Record new reads for identical bases without downgrading accepted QC."""
    merged = dict(incoming)
    for key in ('source_read_ids', 'source_used_read_ids', 'source_read_files'):
        values = []
        for item in (previous.get(key), incoming.get(key)):
            values.extend(value.strip() for value in str(item or '').split(';') if value.strip())
        merged[key] = ';'.join(dict.fromkeys(values))

    try:
        checksums = json.loads(previous.get('source_read_checksums_json') or '{}')
        checksums.update(json.loads(incoming.get('source_read_checksums_json') or '{}'))
        merged['source_read_checksums_json'] = json.dumps(checksums, sort_keys=True)
    except (TypeError, ValueError):
        merged['source_read_checksums_json'] = incoming.get('source_read_checksums_json') or (
            previous.get('source_read_checksums_json') or '{}'
        )

    previous_qc = str(previous.get('marker_qc_class') or '').upper()
    incoming_qc = str(incoming.get('marker_qc_class') or '').upper()
    if (
        previous_qc in _MARKER_QC_RANK
        and incoming_qc in _MARKER_QC_RANK
        and _MARKER_QC_RANK[incoming_qc] < _MARKER_QC_RANK[previous_qc]
    ):
        for key in (
            'source_manifest', 'source_sequence_file', 'source_sequence_sha256',
            'marker_qc_class', 'marker_qc_recommendation', 'marker_qc_reasons',
            'manual_review_status', 'chimera_call', 'chimera_score',
        ):
            merged[key] = previous.get(key)
    return merged


def _marker_replacement_report_row(sequence_id, result=None, **overrides):
    result = dict(result or {})
    result.update(overrides)
    previous_qc = str(result.get('previous_qc_class') or '').upper()
    incoming_qc = str(result.get('incoming_qc_class') or '').upper()
    if previous_qc and incoming_qc:
        old_rank = _MARKER_QC_RANK.get(previous_qc, 0)
        new_rank = _MARKER_QC_RANK.get(incoming_qc, 0)
        qc_comparison = 'INCOMING_QC_HIGHER' if new_rank > old_rank else (
            'EXISTING_QC_HIGHER' if old_rank > new_rank else 'SAME_QC_CLASS'
        )
    else:
        qc_comparison = 'QC_COMPARISON_UNAVAILABLE'
    old_reads = int(result.get('previous_read_count') or 0)
    new_reads = int(result.get('incoming_read_count') or 0)
    if old_reads == 1 and new_reads >= 2:
        primer_change = 'ADDITIONAL_PRIMER_READS_ASSEMBLED'
    elif new_reads >= 2:
        primer_change = 'TWO_PRIMER_MARKER'
    elif new_reads == 1:
        primer_change = 'SINGLE_PRIMER_MARKER'
    else:
        primer_change = 'NO_INCOMING_MARKER'
    status = str(result.get('status') or result.get('outcome') or 'NOT_PROCESSED')
    retained = (
        'INCOMING' if status == 'REPLACED'
        else 'EXISTING' if status in {
            'TOO_SHORT', 'FAILED_QC', 'NO_INCOMING_CONSENSUS', 'LOWER_QC_DECLINED',
        } or status == 'NO'
        else 'NONE'
    )
    return {
        'sequence_id': str(sequence_id),
        'outcome': status,
        'retained_marker': result.get('retained_marker') or retained,
        'comparison': result.get('comparison') or '',
        'qc_comparison': result.get('qc_comparison') or qc_comparison,
        'previous_length': result.get('previous_length', ''),
        'incoming_length': result.get('incoming_length', ''),
        'previous_qc_class': previous_qc,
        'incoming_qc_class': incoming_qc,
        'previous_qc_reasons': result.get('previous_qc_reasons') or '',
        'incoming_qc_reasons': result.get('incoming_qc_reasons') or '',
        'previous_read_count': old_reads,
        'incoming_read_count': new_reads,
        'primer_read_change': result.get('primer_read_change') or primer_change,
        'previous_read_ids': result.get('previous_read_ids') or '',
        'incoming_read_ids': result.get('incoming_read_ids') or '',
        'previous_used_read_ids': result.get('previous_used_read_ids') or '',
        'incoming_used_read_ids': result.get('incoming_used_read_ids') or '',
        'previous_read_files': result.get('previous_read_files') or '',
        'incoming_read_files': result.get('incoming_read_files') or '',
        'previous_sequence_sha256': result.get('previous_sequence_sha256') or '',
        'incoming_sequence_sha256': result.get('incoming_sequence_sha256') or '',
        'details': result.get('detail') or result.get('details') or '',
    }


def _write_marker_replacement_report(path: str | Path, rows):
    output = Path(path)
    output.parent.mkdir(parents=True, exist_ok=True)
    with open(output, 'w', newline='') as handle:
        writer = csv.DictWriter(
            handle, fieldnames=_MARKER_REPLACEMENT_REPORT_FIELDS,
            delimiter='\t', extrasaction='ignore',
        )
        writer.writeheader()
        writer.writerows(rows)
    return str(output)


def _load_rejected_before_assembly(path: str | Path) -> list[dict]:
    p = Path(path)
    if not p.exists():
        return []
    rows = []
    try:
        with open(p, newline='') as handle:
            for row in csv.DictReader(handle, delimiter='\t'):
                source_id = str(row.get('SourceID') or '').strip()
                if not source_id:
                    continue
                rows.append({
                    'id': source_id,
                    'partner_id': str(row.get('PartnerID') or source_id).strip() or source_id,
                    'already_sequenced': str(row.get('AlreadySequenced') or '').strip().lower() == 'true',
                    'selected_for_sequencing': str(row.get('SelectedForSequencing') or '').strip().lower() == 'true',
                    'reason': str(row.get('Reason') or '').strip(),
                })
    except Exception:
        logging.getLogger(__name__).warning(
            "[PERFORMANCE REVIEW] Could not read rejected-before-assembly sidecar %s", p
        )
    return rows


def _load_partner_metadata_for_run(args, db: Database, outdir: str, orig_to_short: dict, run_ids):
    metadata_path = getattr(args, 'partner_metadata', None)
    command = getattr(args, 'command', None)
    if not metadata_path:
        if command == 'performance-review':
            raise SystemExit(
                '[PERFORMANCE REVIEW] --partner-metadata / --sequencing-metadata is required: '
                'a cumulative CSV/TSV ledger with sequence IDs, partner acronyms, optional selection commitments, and already-sequenced status.'
            )
        return {}

    log = logging.getLogger(__name__)
    try:
        metadata_rows = load_partner_sequencing_metadata(metadata_path)
    except Exception as e:
        raise SystemExit(f'[PERFORMANCE REVIEW] Failed to read partner metadata {metadata_path}: {e}')

    run_id_set = {str(x) for x in run_ids}
    qc_rejection_reasons = _load_qc_rejection_reasons(
        outdir, getattr(args, 'cohort_qc_failures', None),
    )
    with db.connect() as conn:
        sequence_datasets = {
            str(sequence_id): str(dataset or '')
            for sequence_id, dataset in conn.execute('SELECT id, dataset FROM sequences')
        }
    dataset_roles = db.get_dataset_roles()
    isolate_statuses = db.get_isolate_statuses()
    maldi_sequence_ids = {
        str(item.get('sequence_id') or '')
        for item in db.get_maldi_identifications()
        if item.get('sequence_id')
    }
    resolved_rows = []
    warnings = []
    rejected_before_assembly = []
    markerless_qc_failures = {}
    matched_sources = set()
    for row in metadata_rows:
        source_id = str(row.get('source_id') or '').strip()
        if not source_id:
            continue
        qc_reason = qc_rejection_reasons.get(source_id)
        if qc_reason and source_id not in run_id_set:
            existing = db.resolve_sequence_id(source_id)
            if existing:
                with db.connect() as conn:
                    sequence_row = conn.execute(
                        'SELECT sequence FROM sequences WHERE id=?', (existing,),
                    ).fetchone()
                has_marker = bool(sequence_row and str(sequence_row[0] or '').strip())
                if has_marker:
                    db.record_marker_replacement_attempt(
                        existing, 'FAILED_QC', qc_reason,
                        source_manifest=str(Path(outdir).parent / '02_paper_trail_merge_meeting' / 'run_manifest.json'),
                        source_fasta=str(Path(outdir).parent / '02_paper_trail_merge_meeting' / 'assembled.fasta'),
                        incoming_qc_class='FAIL_QC',
                        incoming_qc_reasons=qc_reason,
                    )
                    warnings.append((source_id, f'incoming_marker_failed_qc_existing_marker_retained:{qc_reason}'))
                else:
                    markerless_qc_failures[existing] = qc_reason
                rejected_before_assembly.append((
                    source_id,
                    row.get('partner_id') or source_id,
                    bool(row.get('selected_for_wgs')),
                    bool(row.get('selected_for_sequencing')),
                    qc_reason,
                ))
                if has_marker:
                    # Keep the accepted marker and its taxonomy; the failed
                    # incoming attempt is recorded separately below.
                    pass
            else:
                run_dataset = getattr(args, 'dataset', 'user')
                db.upsert_dataset_role(run_dataset, 'candidate', genomes_available=False)
                db.insert_sequences([(source_id, '')], dataset=run_dataset)
                sequence_datasets[source_id] = run_dataset
                dataset_roles[run_dataset] = {'role': 'candidate'}
                markerless_qc_failures[source_id] = qc_reason
                rejected_before_assembly.append((
                    source_id,
                    row.get('partner_id') or source_id,
                    bool(row.get('selected_for_wgs')),
                    bool(row.get('selected_for_sequencing')),
                    qc_reason,
                ))
        mapped = orig_to_short.get(source_id)
        if not mapped:
            try:
                cid = canonicalise_sequence_id(source_id)
            except Exception:
                cid = None
            if cid:
                mapped = orig_to_short.get(cid)
        if not mapped and source_id in run_id_set:
            mapped = source_id
        if not mapped:
            existing = db.resolve_sequence_id(source_id)
            if existing:
                mapped = existing
        if not mapped:
            if qc_reason:
                # The failed isolate is still a database entity. Store an
                # empty marker row so a later submission can attach its first
                # passing marker using the same isolate ID.
                run_dataset = getattr(args, 'dataset', 'user')
                db.upsert_dataset_role(run_dataset, 'candidate', genomes_available=False)
                db.insert_sequences([(source_id, '')], dataset=run_dataset)
                sequence_datasets[source_id] = run_dataset
                dataset_roles[run_dataset] = {'role': 'candidate'}
                mapped = source_id
                markerless_qc_failures[mapped] = qc_reason
                rejected_before_assembly.append((
                    source_id, row.get('partner_id') or source_id,
                    bool(row.get('selected_for_wgs')),
                    bool(row.get('selected_for_sequencing')), qc_reason,
                ))
            else:
                warnings.append((source_id, 'metadata_id_not_found_in_project_database_or_current_run'))
                continue

        mapped_dataset = sequence_datasets.get(str(mapped), '')
        if dataset_roles.get(mapped_dataset, {}).get('role') == 'baseline':
            warnings.append((source_id, 'metadata_id_belongs_to_baseline_dataset'))
            continue

        matched_sources.add(str(mapped))
        existing_metadata = db.get_sequencing_metadata_for_ids([mapped]).get(str(mapped), {})
        from branchmanager.partner_metadata import merge_partner_project_metadata
        project_metadata, catalogue_is_gold = merge_partner_project_metadata(
            existing_metadata.get('project_metadata') or {},
            row.get('project_metadata') or {},
        )
        expected_taxon = str(
            (project_metadata.get('partner_taxon_raw') if catalogue_is_gold else '')
            or project_metadata.get('expected_taxon')
            or row.get('expected_taxon') or ''
        ).strip()
        if expected_taxon:
            project_metadata['expected_taxon'] = expected_taxon
        elif not catalogue_is_gold and domain_designation((row.get('project_metadata') or {}).get('partner_taxon_raw')):
            # A newly supplied generic domain label supersedes any stale
            # specific-looking value previously stored for this isolate.
            project_metadata.pop('expected_taxon', None)
        project_metadata['expected_domain'] = str(row.get('expected_domain') or 'Bacteria').strip() or 'Bacteria'
        addition_method = row.get('addition_method')
        if str(mapped) in run_id_set and str(mapped) in maldi_sequence_ids:
            addition_method = 'both'
        if addition_method:
            project_metadata['addition_method'] = addition_method
        lifecycle_status = str(isolate_statuses.get(str(mapped), {}).get('status') or '').upper()
        if lifecycle_status == 'SAB_APPROVED':
            selected_commitment = True
        elif lifecycle_status in {'SAB_DECLINED', 'SAB_DEFERRED'}:
            selected_commitment = False
        else:
            # A catalogue's stale 'no' must not erase a later SAB approval.
            selected_commitment = bool(row.get('selected_for_sequencing')) or bool(existing_metadata.get('selected_for_sequencing'))
        resolved_rows.append({
            'id': mapped,
            'partner_id': row.get('partner_id') or source_id,
            # Preserve the dataset in which an earlier isolate entered the
            # project instead of relabelling it as part of the current batch.
            'dataset': mapped_dataset or getattr(args, 'dataset', ''),
            'selected_for_sequencing': selected_commitment,
            # A registered genome is factual evidence and must not be erased
            # by a stale catalogue row. New genome availability is monotonic.
            'selected_for_wgs': bool(row.get('selected_for_wgs')) or bool(existing_metadata.get('selected_for_wgs')),
            'source_id': source_id,
            'source_file': str(metadata_path),
            'raw_selected_value': row.get('raw_selected_value', ''),
            'raw_commitment_value': (
                existing_metadata.get('raw_commitment_value', '')
                if existing_metadata.get('selected_for_sequencing') and not row.get('selected_for_sequencing')
                else row.get('raw_commitment_value', '')
            ),
            'project_metadata': project_metadata,
        })

    for run_id in sorted(run_id_set - matched_sources):
        warnings.append((run_id, 'run_sequence_missing_from_partner_metadata'))

    inserted = db.upsert_sequencing_metadata(resolved_rows)
    if markerless_qc_failures:
        provenance_rows = []
        for sequence_id, reason in markerless_qc_failures.items():
            provenance_rows.append({
                'sequence_id': sequence_id,
                'source_manifest': str(Path(outdir).parent / '02_paper_trail_merge_meeting' / 'run_manifest.json'),
                'source_sequence_file': '',
                'marker_qc_class': 'FAIL_QC',
                'marker_qc_recommendation': 'RESEQUENCE',
                'marker_qc_reasons': reason,
                'manual_review_status': 'NOT_REVIEWED',
                'chimera_call': 'NOT_RUN',
            })
        db.upsert_sequence_provenance(provenance_rows)
        for sequence_id, reason in markerless_qc_failures.items():
            # A markerless isolate must not carry a classifier assignment from
            # an earlier incomplete/legacy import. MALDI evidence is separate.
            with db.connect() as conn:
                sequence_row = conn.execute(
                    'SELECT sequence FROM sequences WHERE id=?', (sequence_id,),
                ).fetchone()
                if not sequence_row or str(sequence_row[0] or '').strip():
                    continue
                conn.execute('DELETE FROM taxonomy WHERE id=?', (sequence_id,))
                conn.execute('DELETE FROM taxonomy_alt WHERE id=?', (sequence_id,))
                conn.execute('DELETE FROM distances WHERE id=?', (sequence_id,))
                conn.execute('DELETE FROM classification_evidence WHERE sequence_id=?', (sequence_id,))
            db.update_isolate_status(
                sequence_id, 'MARKER_QC_FAILED', detail=reason,
                source_file=str(Path(outdir) / 'qc_rejections.tsv'),
            )
    log.info(
        '[PERFORMANCE REVIEW] Loaded partner sequencing metadata from %s: %d matched rows, %d warning(s)',
        metadata_path,
        inserted,
        len(warnings),
    )
    if warnings:
        warn_path = _write_partner_metadata_warnings(
            Path(outdir) / 'partner_metadata_warnings.tsv',
            warnings,
        )
        log.warning('[PERFORMANCE REVIEW] Partner metadata warnings written to %s', warn_path)
    if rejected_before_assembly:
        rejected_path = _write_rejected_before_assembly(
            Path(outdir) / 'rejected_before_assembly.tsv',
            rejected_before_assembly,
        )
        log.warning(
            '[PERFORMANCE REVIEW] %d partner isolate(s) produced no marker sequence and will be carried into '
            'the final reports as resequence-required placeholders: %s',
            len(rejected_before_assembly), rejected_path,
        )

    return db.get_sequencing_metadata_for_ids(run_ids)


def _load_id_map_from_tsv(path: str | Path, db: Database | None = None):
    mapping = {}
    with open(path) as handle:
        next(handle, None)
        for line in handle:
            parts = line.strip().split('\t')
            if len(parts) < 2:
                continue
            short, orig = parts[0], parts[1]
            if not short or not orig:
                continue
            mapping[orig] = short
            mapping[short] = short
            if db is not None:
                try:
                    cid = db._canonical_from_header(orig)
                    if cid:
                        mapping[cid] = short
                except Exception:
                    pass  # could not resolve canonical ID for alias entry
    return mapping


def _find_preferred_id_map(directory: str | Path):
    p = Path(directory)
    preferred = [
        p / 'filing_cabinet_id_map.tsv',
        p / 'user_id_map.tsv',
        p / 'user_id_map.csv',
        p / 'ids' / 'filing_cabinet_id_map.tsv',
        p / 'ids' / 'user_id_map.tsv',
        p / 'ids' / 'user_id_map.csv',
        p / 'ids' / 'baseline_id_map.tsv',
    ]
    for cand in preferred:
        if cand.exists():
            return cand
    try:
        for base in (p, p / 'ids'):
            for cand in base.glob('*_id_map.tsv'):
                if cand.name != 'id_map.tsv':
                    return cand
    except Exception:
        pass  # could not glob ID map files in directory
    return None


def _combined_taxonomy_candidates(directory: str | Path):
    p = Path(directory)
    return [
        p / 'filing_cabinet_combined_taxonomy.tsv',
        p / 'combined_taxonomy.tsv',
        p / 'taxonomy' / 'tree_taxonomy.tsv',
        p / 'baseline' / 'loaded_baseline_taxonomy.tsv',
    ]


def _read_qc_stats(outdir: Path) -> dict:
    stats = {}
    for cand in (outdir / 'assessment' / 'qc.stats', outdir / 'qc.stats'):
        if not cand.exists():
            continue
        try:
            with open(cand) as handle:
                for line in handle:
                    line = line.rstrip('\n')
                    if not line or '\t' not in line:
                        continue
                    key, value = line.split('\t', 1)
                    stats[key] = value
            stats['_path'] = str(cand)
            return stats
        except Exception:
            return {}
    return {}


def _rel_output_path(root: Path, path: str | Path) -> str:
    try:
        return str(Path(path).relative_to(root))
    except Exception:
        return str(path)


def _write_detailed_output_guide(outdir: Path, rows):
    """Write a detailed Markdown guide for files and core metrics."""
    guide = outdir / 'OUTPUT_GUIDE.md'
    qc_stats = _read_qc_stats(outdir)
    qc_rejections = outdir / 'assessment' / 'qc_rejections.tsv'
    if not qc_rejections.exists():
        qc_rejections = outdir / 'qc_rejections.tsv'

    def stat(name: str, default: str = 'NA') -> str:
        return qc_stats.get(name, default)

    file_rows = []
    for name, path, expl in rows:
        rel = _rel_output_path(outdir, path)
        if rel in ('OUTPUT_GUIDE.md',):
            continue
        safe_expl = str(expl).replace('|', '/').replace('\t', ' ')
        file_rows.append(f"| `{rel}` | {safe_expl} |")

    qc_section = [
        "## QC Filtering",
        "",
        "Generic QC happens before classification, novelty scoring, and tree building. "
        "By default, sequences below min_len or above max_n_percent are excluded. "
        "However, an explicit APPROVE_FAIL_QC decision from the validated cohort marker-review file "
        "can retain a failed marker for downstream assessment. Such a sequence remains technically FAIL_QC; "
        "the reviewer override and original QC reasons are recorded separately.",
        "",
        "Filtering rules:",
        "",
        f"- `too_short`: sequence length is less than `min_len` (`{stat('min_len')}` bp for this run).",
        f"- `too_many_n`: ambiguous `N` bases exceed `max_n_percent` (`{stat('max_n_percent')}`% for this run).",
        "- A sequence can have more than one reason in `qc_rejections.tsv`.",
        "",
    ]
    if qc_stats:
        qc_section.extend([
            "This run:",
            "",
            f"- Input sequences: `{stat('total_input')}`",
            f"- Kept after QC: `{stat('kept')}`",
            f"- Passed the generic length/N filter: `{stat('passed_generic_qc')}`",
            f"- Retained because of manual failed-QC approval: `{stat('retained_by_manual_override')}`",
            f"- Rejected total: `{stat('rejected_total', str(max(0, int(stat('total_input', '0')) - int(stat('kept', '0'))) if stat('total_input', '0').isdigit() and stat('kept', '0').isdigit() else 'NA'))}`",
            f"- Rejected as too short: `{stat('rejected_too_short')}`",
            f"- Rejected for too many `N` bases: `{stat('rejected_too_many_n')}`",
            "",
        ])
        if qc_rejections.exists():
            qc_section.append(
                f"See `{_rel_output_path(outdir, qc_rejections)}` for every sequence failing the generic filter, "
                "including its disposition (`EXCLUDED` or `INCLUDED_BY_MANUAL_REVIEW`), length, N count, and exact reason."
            )
        else:
            qc_section.append("Older runs may only include the summary file `qc.stats`; rerun to generate per-sequence `qc_rejections.tsv`.")
        override_audit = outdir / 'assessment' / 'qc_manual_overrides.tsv'
        if override_audit.is_file():
            qc_section.append(
                f"Explicit cohort approvals are listed separately in `{_rel_output_path(outdir, override_audit)}`."
            )
        qc_section.append("")
    else:
        qc_section.extend([
            "No `qc.stats` file was found in this output directory. If this was Filing Cabinet only or a partially completed Performance Review, QC may not have been executed.",
            "",
        ])

    lines = [
        "# BranchManager Output Guide",
        "",
        "This guide explains the output files and metrics produced by the BranchManager Performance Review.",
        "",
        "## Run Scope",
        "",
        "Assessment, selection, per-database taxonomy, novelty, baseline-hit, and neighbourhood target rows are limited to the dataset supplied to this run. Prior partner datasets and cultured baselines remain available as comparison context. Neighbourhood context leaves, the combined tree taxonomy, MSA, tree, and iTOL membership files are cumulative project-context outputs by design.",
        "",
        "## Recommended Reading Order",
        "",
        "1. `assessment/sequencing_sets.tsv` - proposed primary, backup, and alternate isolates grouped by GTDB taxon rank and local tree clade.",
        "1a. `assessment/pangenome_hierarchy.tsv` - independent species-to-domain pangenome summaries wherever catalogue lineage ranks are available.",
        "2. `assessment/selection_summary.tsv` - decision-facing per-isolate recommendations and evidence.",
        "3. `assessment/neighbourhoods/` - labelled local-clade figures linked from both reports.",
        "4. `assessment/sequence_assessment.tsv` - full per-sequence audit table.",
        "5. `baseline/baseline_hits.tsv`, `taxonomy/`, `tree/`, and `itol/` - supporting assignments and phylogeny.",
        "6. `assessment/novelty_metrics.tsv` - detailed component calculations.",
        "7. `performance_review_dashboard.html` - interactive, offline-capable dashboard for collection-level interpretation and per-isolate evidence exploration.",
        "",
        "## Directory Overview",
        "",
        "- `assessment/`: selection/audit reports, local-clade figures, novelty metrics, cluster reports, and warnings.",
        "- `baseline/`: nearest-hit reports and loaded baseline taxonomy/sequences.",
        "- `taxonomy/`: per-database classification outputs and combined taxonomy used for tree metadata.",
        "- `quality/`: marker provenance and reference-UCHIME results carried into selection evidence.",
        "- `tree/`: MSA, Newick tree, and tree/alignment warning files.",
        "- `itol/`: one iTOL metadata dataset per metadata type, usually colour-strip files.",
        "- `ids/`: short ID to original FASTA header maps.",
        "- `intermediate/`: QC, optional collapse, debug FASTA files, and scratch pools.",
        "- `logs/`: pipeline log.",
        "",
        *qc_section,
        "## Main Assessment Metrics",
        "",
        "`assessment/selection_summary.tsv` is the decision-facing table. It separates scientific value from redundancy and marker-evidence quality:",
        "",
        "- `Recommendation`: primary, backup, secondary, review, target-met, or already-sequenced action; the reason is explicit in `RecommendationReason`.",
        "- `SequencingSetID`, `SelectionGroupType`, `SequencingSetRole`, `SequencingSetRank`: connect each isolate to its nine-member diversity panel. `BMEXT_*` identifies a baseline-pangenome extension; `BMSET_*` identifies a candidate-only group. `PRIMARY` rows fill the target, `BACKUP` rows protect against DNA-extraction failure, and redundancy/boundary rows are retained without a rank.",
        "- `BaselineExtensionStatus`: records whether a species-level candidate also meets the cultured-baseline identity and query-coverage criteria for a baseline extension; this secondary evidence does not override the GTDB-defined pangenome taxon.",
        "- `PartnerTaxon`, `PartnerTaxonRank`, `PangenomeRank`, `PangenomeTaxon`: the partner-catalogue declaration and the GTDB-derived rank/taxon used for pangenome grouping. `PartnerTaxon` controls pathway routing only; `GTDBGenomeTaxonomy` is the pangenome taxonomy source. `ClassifierGTDBDisagreement` flags marker-classifier versus GTDB discordance.",
        "- `PangenomeCommittedGenomeCount`, `PangenomeBaselineGenomeCount`, `PangenomeTarget`, and `PangenomeGap`: coverage at the stated GTDB rank, subject to tree/clade concordance. See `pangenome_hierarchy.tsv` for parallel rank-level summaries.",
        "- `EvidenceQuality`: whether the marker classification and placement warnings are strong enough to support selection.",
        "- `MarkerQC`, `MarkerReview`: Paper Trail/Merge Meeting evidence and any explicit manual decision. Unreviewed warning/unverified markers cannot become PRIMARY/BACKUP.",
        "- `CulturedGap`: distance from the cultured baseline: large below 97 percent, moderate from 97 to below 98.65 percent, small at or above 98.65 percent.",
        "- `ProjectCoverage`: number of other partner candidates at or above 97 percent identity and 95 percent query coverage, including selected-for-sequencing partner isolates, the current rolling collection, and excluding the query itself.",
        "- `ReferenceContext`: divergence from the external reference using 94.5 and 98.65 percent full-length 16S heuristic boundaries.",
        "- `LocalTreeFigure`: relative path to the grouped local-clade PNG for visual inspection.",
        "",
        "These boundaries are decision-support heuristics, not declarations of a new species or genus. Genome analysis remains necessary for formal novelty claims.",
        "",
        "`assessment/sequence_assessment.tsv` is the main table. Important column groups:",
        "",
        "- `GTDBTaxonomy`, `GTDBClassificationHit`, `GTDBClassificationIdentity`, `GTDBQueryCoverage`, `GTDBTargetCoverage`, `GTDBAlignmentLength`: GTDB's sequence-derived classifier assignment and the extent of its supporting alignment. These fields are classifier evidence, not the partner-isolate identity. `GTDBAssignmentEvidenceLevel`, `GTDBAlignmentEvidenceStatus`, `GTDBEvidenceTier`, and `GTDBEvidenceInterpretation` qualify that evidence.",
        "- `Taxonomy_<DB>`, `ClassificationHit_<DB>`, `Identity_<DB>`, and `SourceClassifierConfidence_<DB>`: assignment from additional databases such as GG2, SILVA, or NCBI. Source classifier confidence is retained only when supplied by that classifier; it is never substituted with percentage identity.",
        "- `CulturedProjectNearestHit`, `CulturedProjectNearestHitDataset`, `CulturedProjectNearestHitTaxonomy`, `CulturedProjectNearestIdentity`, `CulturedProjectNearestQueryCoverage`: closest sequence in the combined cultured-project pool; inspect identity together with query coverage.",
        "- `ProjectNearestHit`, `ProjectNearestIdentity`, `ProjectNoveltyScore`: comparison against all partner candidates in the rolling project collection, excluding self.",
        "- `GTDBReferenceNearestHit`, `GTDBReferenceNearestIdentity`, `GTDBReferenceNoveltyScore`: nearest hit and context against the GTDB reference FASTA.",
        "- `PartnerTaxon`, `PartnerTaxonRank`, `PangenomeRank`, `PangenomeTaxon`: partner-catalogue declaration and GTDB-derived pangenome rank/taxon. `PartnerTaxon` controls domain/pathway routing only; `GTDBGenomeTaxonomy` supplies pangenome identity. `ClassifierGTDBDisagreement` and `ClassifierDatabaseConcordanceStatus` retain independent marker-classifier diagnostics. The legacy `*SameAssessmentSpecies` columns remain classifier-derived context; use `PangenomeCommittedGenomeCount`, `PangenomeTarget`, and `PangenomeGap` for GTDB-rank coverage.",
        "- `SequencingSet*`: proposed primary/backup membership based on the GTDB rank-specific pangenome gap, marker evidence quality, and phylogenetic spread. `pangenome_hierarchy.tsv` contains parallel species-to-domain summaries.",
        "- `InTree`, `ClusterRepresentative`, `ClusterSize`, `ClusteredMembers`: whether the sequence itself entered the tree or was represented by another clustered sequence.",
        "- `PlacementFlags`: warnings such as low classification identity, low nearest identity, or novelty/classification disagreement.",
        "",
        "## Novelty Metrics",
        "",
        "`assessment/novelty_metrics.tsv` contains cultured-baseline novelty, rolling project novelty, GTDB-reference context, and genome-collection coverage.",
        "",
        "- Leading `Nearest*`, `NoveltyScore`, `Crowding`, and `SequencingPriority` columns mirror the cultured-project comparison when a baseline pool exists; otherwise they mirror project novelty.",
        "- `Hungate*`, `SecondaryBaseline*`, and `CulturedProject*` columns keep priority, secondary, and combined cultured-project evidence separate.",
        "- `Project*` columns compare against all partner candidate datasets, including partner isolates selected for sequencing and the current rolling collection, while excluding each query's self-hit. Baseline datasets are not mixed into this pool.",
        "- `Reference*` columns compare against the chosen external reference FASTA supplied with `--ref`, usually GTDB. These are separate from the baseline/project novelty scores.",
        "- `GenomeCollection*` columns compare against every baseline genome and every partner isolate with a genome already available. Exact same-GTDB-species counts drive the nine-genome target, while baseline identity and query coverage prevent near-identical cultured isolates from consuming diversity-panel ranks.",
        "- `NearestIdentity`: vsearch global-alignment percent identity to the highest-identity sequence with at least 95% query coverage; if no sequence meets that coverage, the nearest hit is `None` and unsupported partial matches do not drive novelty.",
        "- `NearestQueryCoverage`, `NearestAlignmentLength`: how much marker evidence supports that identity. Nearest hits are selected by highest identity among alignments covering at least 95% of the query, then by coverage and alignment length for ties.",
        "- `Novel`: `True` when no hit reaches 95 percent query coverage or the best qualifying hit is below 97 percent identity.",
        "- `MatchesGE99`, `MatchesGE97`, `MatchesGE95`: number of pool sequences at or above 99, 97, and 95 percent identity with at least 95 percent query coverage. These describe how busy the supported local neighbourhood is.",
        "- `Crowding`: `isolated` when there is at most one hit at both 99 and 97 percent; `sparse` when <=3 hits at 97 percent; `moderate` when <=10 hits at 97 percent; otherwise `crowded`. Only alignments covering at least 95 percent of the query count.",
        "- `NoveltyScore`: 0-100 score where higher means more novel and less crowded. It combines distance from the nearest hit with density bonuses for sparse neighbourhoods.",
        "- `SequencingPriority`: `HIGH` for <97 percent identity among hits with at least 95 percent query coverage and few close neighbours, `MEDIUM` for moderately novel/sparse cases, otherwise `LOW`.",
        "- `DensitySource`: names the pool used, for example `baseline:Hungate`, `project_collection`, `target_fasta`, or `reference_fasta` fallback.",
        "",
        "Interpretation: a sequence distant from one named baseline but close to another cultured-project sequence may be novel relative to the first baseline, but not relative to all project evidence.",
        "",
        "## Taxonomy Metrics",
        "",
        "- `ClassificationIdentity` is the vsearch percent identity to the best reference hit used for taxonomy assignment.",
        "- `SourceClassifierConfidence` is retained only when the source classifier explicitly provides it. It is not inferred from percentage identity and should not be interpreted as a calibrated probability unless the source classifier documents that meaning.",
        "- `QueryCoverage`, `TargetCoverage`, `AlignmentLength`, `QueryLength`, `TargetLength`, `Mismatches`, and `Gaps` expose the alignment behind each best hit. Identity is calculated only across the aligned region; coverage fields show how much of the query and reference that region spans. `AssignmentEvidenceLevel` and `EvidenceInterpretation` summarise the limitations without converting identity into a probability.",
        "- `AssignmentEvidenceLevel` is an evidence category, not a probability: `HIGH` requires high identity (>=98%), >=95% query coverage, >=90% reference coverage, and a confident taxonomic consensus; `MODERATE` indicates intermediate alignment or provisional consensus; `LOW` indicates weak coverage/identity or contested taxonomy; `TENTATIVE` is diagnostic-only evidence; `UNRESOLVED` means alignment evidence is insufficient. These are reporting bands, not species-identification cut-offs.",
        "- `TaxonomySupportPct` must be read with `TaxonomyCandidateCount`: 100% support from one reference is not independent confirmation. `EvidenceInterpretation` states the actual identity, query/reference coverage, search tier, and candidate count.",
        "- `taxonomy/all_databases.tsv` shows assignments across all configured databases in one place.",
        "- `taxonomy/input_warnings.tsv` flags mismatches between reference FASTA IDs and supplied taxonomy tables.",
        "",
        "## MWL Metrics",
        "",
        "When `--mwl` is supplied, MWL columns are added to `sequence_assessment.tsv` and `assessment/mwl_matches.tsv` is written.",
        "",
        "- `MWLMatch`: whether the GTDB-derived taxonomy matched a Most Wanted List taxon.",
        "- `MWLMatchedRank` and `MWLMatchedTaxon`: deepest rank/taxon that matched the MWL entry.",
        "- `MWLTaxonomicScore`, `MWLIdentity`, `MWLScore`: taxonomic and identity contributions to MWL priority.",
        "- `EvaluationScore`: combined candidate score after MWL contribution is considered.",
        "",
        "## Tree And iTOL Files",
        "",
        "- `tree/current_alignment.fasta`: MSA used to build the tree.",
        "- `tree/current_tree.nwk`: tree to upload to iTOL.",
        "- `itol/phylum.itol`, `itol/family.itol`, `itol/genus.itol`: taxonomy colour strips.",
        "- `itol/dataset_membership.itol`: dataset-of-origin colour strip.",
        "- `itol/marker_replacement_status.itol`: red tree-tip markers for isolates whose new marker failed QC and whose previous marker remains in use.",
        "- `itol/novelty.itol`: novelty/nearest-identity colour strip.",
        "- `assessment/neighbourhoods/clade_*.png`: compact labelled subtrees with selection-set role/rank, MSA pident to the P1 isolate, and red triangles for retained old markers after failed resequencing QC. Nearest baseline hits are forced into the displayed context.",
        "- `assessment/neighbourhoods/clade_*_pairwise_pident.tsv`: all displayed leaf-to-leaf MSA percent identities and compared-column counts.",
        "- `assessment/neighbourhoods/neighbourhood_manifest.tsv`: maps each assessed ID to its figure/pident table, P1 identity anchor, forced baseline hits, and displayed context.",
        "- `assessment/marker_replacement_report.tsv`: per-isolate replacement outcome, previous/incoming QC, marker lengths, read support, and which marker was retained. `assessment/replaced_markers.fasta` contains the exact incoming sequences applied. Replacement consensus minimum is the normal 800 bp QC threshold.",
        "- `assessment/marker_replacement_history.tsv`: append-only replacement attempt history with outcome, sequence hashes, QC details, and source paths; successful replacements are also retained in the project database.",
        "",
        "BranchManager keeps iTOL `DATASET_COLORSTRIP` files only. Older branch `TREE_COLORS` and symbol-strip variants duplicated the same metadata and are removed to keep outputs readable.",
        "",
        "## File Catalogue",
        "",
        "| File | Explanation |",
        "|---|---|",
        *file_rows,
        "",
    ]
    try:
        guide.write_text('\n'.join(lines))
    except Exception:
        logging.getLogger(__name__).debug('Could not write OUTPUT_GUIDE.md')


def _write_output_explanations(outdir: str):
    """Write short human-readable explanation files for common outputs under outdir.

    For each file discovered under outdir we create a companion file named
    <filename>.explain.txt containing a brief description of the file and how
    it is produced. This helps downstream users and CI to understand outputs.
    """
    p = Path(outdir)
    if not p.exists():
        return
    # mapping of filename substrings (lowercase) to explanation text
    patterns = [
        ('tree_taxonomy.tsv', 'Combined taxonomy TSV used for tree/iTOL metadata. Columns: ID\tTaxon\tConfidence.'),
        ('combined_taxonomy.tsv', 'Combined taxonomy TSV. Columns: ID\tTaxon\tConfidence. Used to generate iTOL colour/legend files.'),
        ('loaded_baseline_taxonomy.tsv', 'Combined taxonomy TSV for baseline/provided datasets loaded before Performance Review. Columns: ID\tTaxon\tConfidence.'),
        ('filing_cabinet_combined_taxonomy.tsv', 'Combined taxonomy TSV for the Filing Cabinet baseline. Columns: ID\tTaxon\tConfidence.'),
        ('all_databases.tsv', 'Per-sequence taxonomic assignments from every configured reference database.'),
        ('baseline_hits.tsv', 'Nearest-hit report against baseline/provided datasets such as Hungate.'),
        ('nearest_project_hits_raw.tsv', 'Raw nearest-hit table produced for the newest submission; rolling project and baseline comparisons are summarised in novelty_metrics.tsv.'),
        ('qc_rejections.tsv', 'Per-sequence generic QC decision table. Columns include ID, Length, NCount, NPercent, Reasons, MinLength, MaxNPercent, ManualReviewDecision, and Disposition. Manually approved failed-QC markers are retained and marked INCLUDED_BY_MANUAL_REVIEW; excluded records are marked EXCLUDED.'),
        ('qc_manual_overrides.tsv', 'Audit table of explicit APPROVE_FAIL_QC decisions passed through the generic QC filter, including sequence length, N content, automatic QC reasons, and whether a manual override was needed or the sequence already passed the generic filter.'),
        ('partner_metadata_warnings.tsv', 'Warnings from --partner-metadata mapping. Rows indicate metadata IDs not found in the project database/current run, baseline IDs supplied as partner metadata, or current-run sequences missing from the metadata table.'),
        ('expected_taxonomy_validation.tsv', 'Per-sequence comparison of the immutable partner-catalogue taxon with the VSEARCH-derived lineage. Classifier disagreements are reported but do not alter the catalogue taxon or exclude the isolate.'),
        ('marker_qc_provenance.tsv', 'Per-isolate bridge from Paper Trail/Merge Meeting raw reads and marker QC into Performance Review, including source checksums, manual review, and chimera call.'),
        ('manual_qc_override_warnings.tsv', 'High-severity audit of manually approved isolates that still carry failed automated marker QC or chimera evidence. Confirmed chimera overrides are critical and remain excluded from automated selection.'),
        ('marker_replacement_report.tsv', 'Per-isolate replacement summary comparing prior and incoming QC class, length, read sources, final outcome, and which marker was retained.'),
        ('replaced_markers.fasta', 'Exact incoming marker sequences applied as replacements in this Performance Review run.'),
        ('marker_replacement_history.tsv', 'Append-only record of marker replacement attempts and successful replacements, including outcomes, old/new sequence hashes, QC reasons, and source paths. The project database retains this history across runs.'),
        ('marker_replacement_status.itol', 'iTOL colour strip: red marks a tree leaf whose attempted replacement failed QC and whose previous marker is retained.'),
        ('chimera_screen.tsv', 'Reference-UCHIME marker screen. CHIMERA, INDETERMINATE, SKIPPED, or NOT_RUN calls force selection evidence to review.'),
        ('decision_changes.tsv', 'Difference between the two latest stored assessment snapshots, including recommendation, set role, pangenome gap, and tracked evidence changes.'),
        ('run_manifest.json', 'Machine-readable workflow manifest with input/output SHA256 checksums, software/tool versions, stage status, timestamps, warnings, and failure details.'),
        ('performance_review_dashboard.html', 'Interactive, self-contained dashboard for collection-level interpretation, taxonomy evidence, pangenome coverage, and per-isolate exploration.'),
        ('qc.stats', 'QC summary with total input, kept count, generic-QC passes, manually retained failed-QC markers, actual exclusions, min_len, max_n_percent, and pointers to the per-sequence QC audit tables.'),
        ('user_id_map.tsv', 'Mapping of runtime sequence IDs to original headers produced when inserting user sequences into the DB. When shortening is disabled these usually match.'),
        ('filing_cabinet_id_map.tsv', 'Mapping of Filing Cabinet runtime IDs back to original FASTA headers. Use this to trace tree labels back to source records.'),
        ('*_id_map.tsv', 'ID map mapping original headers to runtime DB ids. Useful for iTOL and metadata tracing.'),
        ('collapsed_map.tsv', 'Cluster map for collapsed sequences: rep_id\ttaxonomy\tcount.'),
        ('filing_cabinet_collapsed_map.tsv', 'Cluster map for collapsed Filing Cabinet sequences: rep_id\ttaxonomy\tcount.'),
        ('collapsed_members.tsv', 'Member->representative mapping (member\trep) for collapsed clusters.'),
        ('filing_cabinet_collapsed_members.tsv', 'Member-to-representative mapping for collapsed Filing Cabinet clusters.'),
        ('current_dataset_sequences.fasta', 'QC-passing current-dataset FASTA with the runtime IDs used by the database. Exact marker duplicates retain separate isolate IDs.'),
        ('current_dataset_collapsed.fasta', 'Optional collapsed tree-view FASTA; assessment and database rows still retain every current-dataset isolate ID.'),
        ('filing_cabinet_collapsed.fasta', 'Collapsed Filing Cabinet FASTA; representatives retained for tree building.'),
        ('novelty_matches.tsv', 'vsearch BLAST-like output used to compute nearest-neighbour novelty identities.'),
        ('novelty_supplementary_reference_summary.tsv', 'Nearest-hit checks against supplementary 16S references such as GG2, SILVA, and NCBI. These confirm marker-sequence recognition only; they do not contribute to genome coverage or the primary novelty score.'),
        ('novelty_marker_density_coverage_comparison.tsv', 'GTDB-reference and project density counts compared at 95% and 80% query coverage.'),
        ('novelty_baseline_density_coverage_comparison.tsv', 'Hungate and secondary baseline density counts compared at 95% and 80% query coverage.'),
        ('vsearch_search_audit.tsv', 'Per-invocation VSEARCH parameters, reference checksum, sequence counts, runtime, version, and raw hit count.'),
        ('novelty_metrics.tsv', (
            'Per-sequence novelty metrics. The leading Nearest*/NoveltyScore columns mirror the '
            'cultured-project comparison when available; explicit Hungate*, SecondaryBaseline*, and '
            'CulturedProject* columns separate baseline-tier evidence, and Project* columns compare against all partner candidates '
            'stored in the DB. Reference* columns compare against the external reference FASTA, usually '
            'GTDB. GenomeCollection* and Pangenome* columns add rolling genome-coverage context. PartnerTaxon is the immutable partner-catalogue gold standard; classifier disagreement is reported separately. '
            'DensitySource columns name the comparison pool.'
        )),
        ('sequence_assessment.tsv', (
            'Unified per-sequence assessment. '
            'COLUMN GROUPS: '
            '(1) TAXONOMY/CLASSIFICATION — GTDBTaxonomy, GTDBClassificationHit, '
            'GTDBClassificationIdentity, GTDBQueryCoverage, GTDBTargetCoverage, GTDBAlignmentLength, '
            'GTDBSourceClassifierConfidence, GTDBAssignmentEvidenceLevel, '
            'GTDBAlignmentEvidenceStatus, GTDBEvidenceTier, GTDBEvidenceInterpretation: authoritative GTDB assignment and qualified alignment evidence. '
            'Repeated as Taxonomy_<DB>, ClassificationHit_<DB>, Identity_<DB>, SourceClassifierConfidence_<DB> '
            'for each additional --alt-ref database. '
            '(2) NOVELTY — NearestHit, NearestIdentity, MatchesGE*, NoveltyScore, Crowding, '
            'SequencingPriority: baseline/cultured novelty when a baseline pool exists. '
            'Project* columns repeat the same metrics against the rolling partner collection. '
            'Reference* columns repeat the same metrics against the external taxonomy reference '
            'FASTA, usually GTDB. GenomeCollection* and Pangenome* columns report available '
            'baseline genomes, already-sequenced partner genomes, and remaining same-species coverage. '
            '(3) TREE/CLUSTER — InTree, ClusterRepresentative, ClusterSize, ClusteredMembers: '
            'records whether the sequence entered the phylogenetic tree directly or was '
            'represented by a cluster representative after --collapse. '
            '(4) MWL — when --mwl is supplied, EvaluationScore and MWL* columns describe '
            'GTDB-based Most Wanted List matches and MWL priority contribution.'
        )),
        ('selection_summary.tsv', (
            'Concise scientific-advisory-board selection table. Contains one row per assessed '
            'sequence with a transparent decision, marker evidence quality, cultured gap, project '
            'coverage, external-reference context, taxonomy/MWL evidence, available-genome coverage, '
            'local-tree figure, and a short rationale. '
            'Use sequence_assessment.tsv for the full audit trail.'
        )),
        ('pangenome_hierarchy.tsv', 'Rank-stratified pangenome assessment from species through domain using GTDB taxonomy and rank-matched tree/clade concordance. Marker-classifier disagreements are reported but never replace GTDB assignments.'),
        ('sequencing_sets.tsv', (
            'Rolling GTDB-rank genome-sequencing diversity panel. Every candidate is '
            'placed in a BMEXT baseline-pangenome extension or a BMSET candidate-only group. A baseline '
            'where classifier and catalogue species agree, baseline-extension evidence also considers marker identity and query coverage. '
            'Classifier discordance is reported but does not reassign or remove the catalogue-defined group. PRIMARY rows '
            'fill the pangenome target; BACKUP and DIVERSITY_CANDIDATE rows preserve extraction-failure '
            'resilience and additional within-group spread. BASELINE_REDUNDANT rows remain auditable but '
            'are excluded using the reported identity and query-coverage thresholds; '
            'PANGENOME_BOUNDARY_REVIEW rows require lineage review before grouping.'
        )),
        ('neighbourhood_manifest.tsv', 'Maps each assessed sequence to its grouped local-clade image and pairwise-pident table, including the P1 identity anchor, forced nearest-baseline hits, displayed leaf count, assessed peers, baseline leaves, and already-sequenced leaves.'),
        ('visual_report_manifest.tsv', 'Page index for Paper Trail PNG reports. Records each page file, read/isolate range, dimensions, configured height ceiling, and any split-isolate continuation.'),
        ('read_error_profiles_page_', 'Height-bounded page of per-read Phred quality, trim windows, and internally masked low-quality regions.'),
        ('trace_chromatograms_page_', 'Height-bounded page of AB1 dye-channel traces, retained windows, and mixed-peak markers.'),
        ('assembly_overview_page_', 'Height-bounded page aligning every read to consensus coordinates, with read contribution, assembly status, and QC decision.'),
        ('assembly_read_placements.tsv', 'Auditable per-read consensus coordinates and contribution status used by the assembly overview figures.'),
        ('pairwise_pident.tsv', 'Long-form pairwise MSA percent identity for every displayed leaf pair. Identity is identical A/C/G/T bases divided by jointly unambiguous A/C/G/T MSA columns; ComparableACGTColumns reports the overlap denominator. Terminal gaps and ambiguous bases are excluded.'),
        ('clade_', 'Local phylogenetic-neighbourhood image with full sequence IDs, recommendation role/rank labels, MSA pident to P1, dataset/taxonomy context, forced nearest-baseline markers, already-sequenced markers, and primary/backup recommendation stars.'),
        ('clusters.csv', 'Consolidated cluster-membership table containing every cluster and member isolate, representative status, backup rank, taxonomy, novelty, crowding, phylogenetic isolation, and placement fields.'),
        ('cluster_summary.tsv', 'One row per cluster with consensus taxonomy, novelty/crowding summaries, phylogenetic isolation, investigation score, and backup availability.'),
        ('mwl_matches.tsv', 'Most Wanted List match report. Contains sequences whose GTDB taxonomy matched an MWL taxon, with matched rank, MWL score, evaluation score, and functional role.'),
        ('taxonomy_input_warnings.tsv', 'Warnings about inconsistencies between the classifier reference FASTA and supplied taxonomy table.'),
        ('tree_build_warnings.tsv', 'Warnings about weak phylogenetic signal, missing anchors, or poor alignment quality.'),
        ('tree_orientation_summary.tsv', 'Sequence-level audit of tree-input orientation checks. Reports which sequences were kept forward, reverse-complemented, or lacked orientation evidence before alignment.'),
        ('placement_warnings.tsv', 'Warnings about low-support placements, low identity matches, or potentially artefactual novelty assignments.'),
        ('taxa_assignments_classout.tsv', 'Synthetic classification-like TSV created when --taxa-assignments provided. Columns: id\tbest\tidentity\ttaxon\tconfidence.'),
        ('dataset_membership.itol', 'iTOL DATASET_COLORSTRIP mapping sequence IDs to dataset colours (membership).'),
        ('novelty.itol', 'iTOL colour strip showing novelty (nearest identity) for run sequences.'),
        ('filing_cabinet_dataset.itol', 'iTOL colour strip for the Filing Cabinet dataset.'),
        ('itol_dataset_membership.itol', 'iTOL DATASET_COLORSTRIP mapping sequence IDs to dataset colours (membership).'),
        ('itol_novelty.itol', 'iTOL colour strip showing novelty (nearest identity) for run sequences.'),
        ('.nwk', 'Newick tree file (phylogenetic tree). Commonly named current_tree.nwk.'),
        ('.itol', 'iTOL dataset file (text format) describing colours/strips/legends for visualisation in iTOL.'),
        ('.log', 'Log file produced by the pipeline (branchmanager.log) containing debug/info messages')
    ]

    rows = []
    # iterate files in outdir (non-recursive and recursive) and collect explanations
    for fp in sorted(p.rglob('*')):
        if fp.is_dir():
            continue
        if fp.name.endswith('.explain.txt'):
            try:
                fp.unlink()
            except Exception:
                pass  # could not remove old .explain.txt file
            continue
        name = fp.name
        lname = name.lower()
        expl = None
        for patt, text in patterns:
            # treat wildcard at start/end
            if patt.startswith('*') and patt.endswith('*'):
                key = patt.strip('*').lower()
                if key in lname:
                    expl = text
                    break
            elif patt.startswith('*'):
                key = patt.lstrip('*').lower()
                if lname.endswith(key):
                    expl = text
                    break
            elif patt.endswith('*'):
                key = patt.rstrip('*').lower()
                if lname.startswith(key):
                    expl = text
                    break
            elif patt.startswith('.'):
                if lname.endswith(patt):
                    expl = text
                    break
            else:
                if patt in lname:
                    expl = text
                    break
        if expl is None:
            # generic descriptions based on extension
            if lname.endswith('.fasta') or lname.endswith('.fa'):
                expl = 'FASTA file containing sequences. May be dereplicated, collapsed, or exported from the DB.'
            elif lname.endswith('.tsv') or lname.endswith('.csv'):
                expl = 'Tab/CSV-delimited table used by the pipeline.'
            elif lname.endswith('.uc'):
                expl = 'vsearch UC membership file describing clusters.'
            else:
                expl = 'Pipeline output file.'

        rows.append((fp.name, str(fp), expl))

    try:
        manifest = p / 'OUTPUT_EXPLANATIONS.tsv'
        with open(manifest, 'w') as ef:
            ef.write('File\tPath\tDescription\n')
            for name, path, expl in rows:
                ef.write(f"{name}\t{path}\t{expl}\n")
    except Exception:
        logging.getLogger(__name__).debug('Could not write OUTPUT_EXPLANATIONS.tsv')
    _write_detailed_output_guide(p, rows)


def _replace_path(src: Path, dst: Path):
    if not src.exists():
        return None
    try:
        if src.resolve() == dst.resolve():
            return str(dst)
    except Exception:
        pass  # could not resolve paths for same-file check
    dst.parent.mkdir(parents=True, exist_ok=True)
    if dst.exists():
        if dst.is_dir():
            shutil.rmtree(dst)
        else:
            dst.unlink()
    shutil.move(str(src), str(dst))
    return str(dst)


def _move_if_exists(outdir: Path, name: str, target_dir: str, target_name: str | None = None):
    return _replace_path(outdir / name, outdir / target_dir / (target_name or name))


def _move_glob(outdir: Path, pattern: str, target_dir: str, rename=None):
    moved = []
    for src in sorted(outdir.glob(pattern)):
        if not src.exists() or src.is_dir():
            continue
        target_name = rename(src) if rename else src.name
        dst = outdir / target_dir / target_name
        got = _replace_path(src, dst)
        if got:
            moved.append(got)
    return moved


def _unlink_glob(outdir: Path, pattern: str):
    for src in sorted(outdir.glob(pattern)):
        try:
            if src.is_dir():
                shutil.rmtree(src)
            else:
                src.unlink()
        except Exception:
            pass  # could not remove file during glob cleanup


def _organise_run_outputs(outdir: str, *, primary_db_name: str | None = None):
    """Clean and organise Performance Review outputs into report folders."""
    out = Path(outdir)
    if not out.exists():
        return

    # Remove transient classifier outputs that are represented in final reports.
    for patt in (
        'novelty_matches.tsv',
        'novelty_density_matches.tsv',
        'novelty_*_matches.tsv',
        'ref_uncompressed*.fasta',
    ):
        _unlink_glob(out, patt)

    # Overall assessment and prioritisation reports.
    for name in (
        'sequence_assessment.tsv',
        'marker_replacement_report.tsv',
        'marker_replacement_history.tsv',
        'replaced_markers.fasta',
        'cluster_summary.tsv',
        'clusters.csv',
        'backup_candidates.tsv',
        'placement_warnings.tsv',
        'novelty_metrics.tsv',
        'selection_summary.tsv',
        'sequencing_sets.tsv',
        'pangenome_hierarchy.tsv',
        'rumen_functions_draft.tsv',
        'qc.stats',
        'qc_rejections.tsv',
        'qc_manual_overrides.tsv',
        'manual_qc_override_warnings.tsv',
        'partner_metadata_warnings.tsv',
        'expected_taxonomy_validation.tsv',
        'rejected_before_assembly.tsv',
    ):
        _move_if_exists(out, name, 'assessment')
    for name in (
        'marker_qc_provenance.tsv', 'chimera_screen.tsv', 'chimera_uchime.tsv',
        'chimera_flagged.fasta', 'chimera_passed.fasta',
    ):
        _move_if_exists(out, name, 'quality')
    _replace_path(out / 'neighbourhoods', out / 'assessment' / 'neighbourhoods')
    _move_if_exists(out, 'mwl_matches.tsv', 'assessment')

    # Direct baseline/provided-dataset nearest-hit reports.
    _move_if_exists(out, 'baseline_hits.tsv', 'baseline')
    _move_if_exists(out, 'novelty.tsv', 'assessment', 'nearest_project_hits_raw.tsv')

    # Taxonomy assignment reports.
    primary_name = primary_db_name or 'primary'
    safe_primary = ''.join(c if c.isalnum() or c in ('_', '-') else '_' for c in str(primary_name)).strip('_') or 'primary'
    _move_if_exists(out, 'taxonomy.tsv', 'taxonomy', f'{safe_primary}.tsv')
    _move_if_exists(out, 'taxonomy_all_dbs.tsv', 'taxonomy', 'all_databases.tsv')
    _move_if_exists(out, 'combined_taxonomy.tsv', 'taxonomy', 'tree_taxonomy.tsv')
    _move_if_exists(out, 'taxonomy_input_warnings.tsv', 'taxonomy', 'input_warnings.tsv')
    _move_if_exists(out, 'taxa_assignments_classout.tsv', 'taxonomy', 'input_assignments.tsv')
    # Preserve the raw VSEARCH evidence, labelled by database, alongside the
    # corresponding taxonomy assignment tables instead of deleting it as a temp file.
    _move_if_exists(out, 'matches.tsv', 'taxonomy')
    _move_glob(out, 'matches_*.tsv', 'taxonomy')

    # Keep the database-qualified filenames intact in the final report folder.
    _move_glob(out, 'taxonomy_*.tsv', 'taxonomy')
    _move_glob(out, 'taxonomy_conflicts_*.tsv', 'taxonomy')
    _move_glob(out, 'classification_supporting_hits_*.tsv', 'taxonomy')

    # Tree/MSA deliverables for iTOL upload.
    for name in (
        'current_tree.nwk',
        'current_tree_labelled.nwk',
        'current_alignment.fasta',
        'tree_build_warnings.tsv',
        'tree_orientation_summary.tsv',
    ):
        _move_if_exists(out, name, 'tree')
    _move_glob(out, 'tree_sequences_phylum_*.fasta', 'tree')

    # One iTOL metadata dataset per metadata type.
    itol_renames = {
        'itol_phylum_colours.itol': 'phylum.itol',
        'itol_family_colours.itol': 'family.itol',
        'itol_genus_colours.itol': 'genus.itol',
        'itol_dataset_membership.itol': 'dataset_membership.itol',
        'itol_baseline_tier.itol': 'baseline_tier.itol',
        'itol_marker_replacement_status.itol': 'marker_replacement_status.itol',
        'itol_novelty.itol': 'novelty.itol',
        'itol_user_colours.itol': 'user_colours.itol',
        'filing_cabinet_dataset.itol': 'filing_cabinet_dataset.itol',
    }
    for src_name, dst_name in itol_renames.items():
        _move_if_exists(out, src_name, 'itol', dst_name)

    def _rename_function_itol(src: Path):
        stem = src.stem
        if stem.startswith('itol_func_'):
            stem = 'function_' + stem[len('itol_func_'):]
        return stem + src.suffix

    _move_glob(out, 'itol_func_*.itol', 'itol', rename=_rename_function_itol)

    # Stable ID maps and run-sequence processing artefacts.
    for name in ('user_id_map.tsv', 'filing_cabinet_id_map.tsv'):
        _move_if_exists(out, name, 'ids')

    # Inline Filing Cabinet internals: keep useful reports, drop raw matches/ref cache.
    baseline_filing_cabinet = out / 'filing_cabinet_baseline'
    if baseline_filing_cabinet.exists():
        _replace_path(baseline_filing_cabinet / 'baseline_id_map.tsv', out / 'ids' / 'baseline_id_map.tsv')
        _replace_path(
            baseline_filing_cabinet / 'baseline_combined_taxonomy.tsv',
            out / 'baseline' / 'loaded_baseline_taxonomy.tsv',
        )
        _replace_path(
            baseline_filing_cabinet / 'taxonomy.tsv',
            out / 'baseline' / 'loaded_baseline_classification.tsv',
        )
        for src in sorted(baseline_filing_cabinet.glob('filing_cabinet_*_sequences.fasta')):
            _replace_path(src, out / 'baseline' / src.name)
        try:
            shutil.rmtree(baseline_filing_cabinet)
        except Exception:
            pass  # could not remove old baseline_filing_cabinet directory

    for name in (
        'qc.fasta',
        'current_dataset_sequences.fasta',
        'current_dataset_collapsed.fasta',
        'collapsed_map.tsv',
        'collapsed_members.tsv',
        'submitted_sequences.fasta',
        'project_collection_reference.fasta',
        'density_query_db.fasta',
        'db_sequences.fasta',
        'combined_input.fasta',
        'new_sequences.fasta',
        'combined_aln.fasta',
        'tree_orientation_ref.fasta',
        'id_map.tsv',
    ):
        _move_if_exists(out, name, 'intermediate')
    _move_glob(out, '*_oriented.fasta', 'intermediate')
    _move_glob(out, '*_unique.fasta', 'intermediate')
    _move_glob(out, 'novelty_*_pool.fasta', 'intermediate')
    _move_glob(out, '*.uc', 'intermediate')

    _move_if_exists(out, 'branchmanager.log', 'logs')


def _classification_ids_matching_kingdom(classification_tsv: str, kingdom: str):
    return _classification_ids_matching_kingdom_helper(classification_tsv, kingdom)


def _validate_partner_taxonomy(classification_tsv: str, partner_metadata_path: str,
                               kingdom: str, outdir: str, input_fasta: str | None = None):
    """Retain unclassified partner isolates, but reject explicit taxonomic conflict.

    The partner catalogue's ``taxon`` column is an expected identification, not
    a replacement for sequence-derived taxonomy. A missing VSEARCH assignment
    therefore remains unverified rather than being treated as non-bacterial.
    """
    metadata_rows = load_partner_sequencing_metadata(partner_metadata_path)
    metadata_by_id = {}
    for row in metadata_rows:
        sid = str(row.get('source_id') or '').strip()
        if not sid:
            continue
        metadata_by_id[sid] = row
        canonical = canonicalise_sequence_id(sid)
        if canonical:
            metadata_by_id.setdefault(canonical, row)

    retained = set()
    report_rows = []
    requested_domain = normalise_domain_query(kingdom)
    results_by_id = {}
    for result in iter_classification_rows(classification_tsv):
        result_id = str(result.get('qid') or '')
        if result_id:
            results_by_id[result_id] = result
            canonical_result_id = canonicalise_sequence_id(result_id)
            if canonical_result_id:
                results_by_id.setdefault(canonical_result_id, result)

    # VSEARCH/classifier outputs may omit queries with no accepted hit. Those
    # sequences must still be evaluated: for partner isolate collections, a
    # missing hit is unclassified evidence, not evidence of a non-bacterial
    # sequence. Iterate the input FASTA so no-hit queries are retained under
    # the declared bacterial expectation and explicitly reported.
    if input_fasta:
        from branchmanager.utils.fasta import read_fasta
        query_ids = [str(qid) for qid, _sequence in read_fasta(input_fasta)]
    else:
        query_ids = list(dict.fromkeys(
            str(row.get('qid') or '') for row in results_by_id.values() if row.get('qid')
        ))

    for qid in query_ids:
        result = results_by_id.get(qid) or results_by_id.get(canonicalise_sequence_id(qid) or '')
        result = result or {'qid': qid, 'tax': None}
        qid = str(qid)
        metadata = metadata_by_id.get(qid) or metadata_by_id.get(canonicalise_sequence_id(qid) or '')
        expected_taxon = str((metadata or {}).get('expected_taxon') or '').strip()
        expected_domain = str((metadata or {}).get('expected_domain') or 'Bacteria').strip() or 'Bacteria'
        # Defensive normalisation for metadata already persisted in the project
        # database before generic domain labels were normalised on import.
        taxon_domain = domain_designation(expected_taxon)
        if taxon_domain:
            expected_domain = taxon_domain
            expected_taxon = ''
        observed_taxonomy = str(result.get('tax') or '').strip()
        if observed_taxonomy.lower() in {'', 'na', 'none', 'unresolved'}:
            status = 'UNCLASSIFIED_EXPECTED_BACTERIAL'
            detail = 'No usable VSEARCH taxonomy; retained under the partner-isolate bacterial expectation'
            retain = True
        else:
            observed_ranks = parse_taxon_string(observed_taxonomy)
            explicit_domain = observed_ranks.get('d') or observed_ranks.get('k')
            explicit_domain_matches = (
                taxonomy_matches_kingdom(observed_taxonomy, requested_domain)
                if explicit_domain else None
            )
            if explicit_domain and not explicit_domain_matches:
                status = 'DOMAIN_DISAGREEMENT'
                detail = (
                    f'Classifier lineage conflicts with the requested {requested_domain} domain; '
                    'partner-catalogue identity remains authoritative and the sequence is retained'
                )
                retain = True
            elif expected_taxon:
                comparison = compare_expected_taxon(expected_taxon, observed_taxonomy)
                if comparison == 'DISAGREEMENT':
                    status = 'TAXON_DISAGREEMENT'
                    detail = (
                        'Sequence-derived lineage conflicts with the partner-catalogue taxon; '
                        'the catalogue value is retained as the gold-standard identity'
                    )
                    retain = True
                elif comparison == 'LESS_SPECIFIC':
                    status = 'COMPATIBLE_LESS_SPECIFIC'
                    detail = 'Observed lineage is compatible but less specific than the partner-catalogue taxon'
                    retain = True
                else:
                    status = 'CONFIRMED_COMPATIBLE' if explicit_domain_matches else 'TAXON_COMPATIBLE_DOMAIN_UNRESOLVED'
                    detail = 'Observed lineage is compatible with the partner-catalogue taxon'
                    retain = True
            elif explicit_domain_matches:
                status = 'ASSIGNED_REQUESTED_DOMAIN'
                detail = 'Observed lineage explicitly belongs to the requested domain; no partner taxon was supplied'
                retain = True
            else:
                status = 'UNRESOLVED_DOMAIN_EXPECTED_BACTERIAL'
                detail = 'Taxonomy is present but does not provide an explicit conflicting domain; retained for review'
                retain = True
        if retain:
            retained.add(qid)
        report_rows.append({
            'sequence_id': qid,
            'expected_domain': expected_domain,
            'expected_taxon': expected_taxon or 'NA',
            'observed_taxonomy': observed_taxonomy or 'NA',
            'status': status,
            'retained': 'YES' if retain else 'NO',
            'detail': detail,
        })

    report_path = Path(outdir) / 'expected_taxonomy_validation.tsv'
    with open(report_path, 'w', encoding='utf-8', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=[
            'sequence_id', 'expected_domain', 'expected_taxon',
            'observed_taxonomy', 'status', 'retained', 'detail',
        ], delimiter='\t')
        writer.writeheader()
        writer.writerows(report_rows)
    logging.getLogger(__name__).info(
        '[PERFORMANCE REVIEW] Expected-versus-observed taxonomy: %d retained, %d rejected; report=%s',
        len(retained), len(report_rows) - len(retained), report_path,
    )
    return retained


def _normalise_sequence_domain(value: str | None) -> str | None:
    if value is None:
        return None
    got = normalise_domain_query(str(value))
    if got in ('', 'none', 'all', 'mixed'):
        return None
    return got


def _sequence_domain_filter(args, *, default: str | None = 'bacteria') -> str | None:
    """Return the domain filter implied by CLI flags."""
    profile = getattr(args, 'sequence_domain', None)
    if profile:
        return _normalise_sequence_domain(profile)
    return _normalise_sequence_domain(default)


def _sequence_domain_label(domain_filter: str | None) -> str:
    return domain_filter if domain_filter else 'mixed'


def _prune_dataset_by_kingdom(db: Database, dataset: str, kingdom: str | None, log_prefix: str):
    deleted = _prune_dataset_by_kingdom_helper(db, dataset, kingdom)
    if deleted:
        logging.getLogger(__name__).info(
            "%s Removed %d sequences from dataset %s not matching kingdom %s",
            log_prefix,
            deleted,
            dataset,
            kingdom,
        )
    return deleted


def _load_performance_review_baseline(
    args,
    db: Database,
    outdir: str,
    effective_ref: str | None,
    effective_taxa_tsv: str | None,
    threads: int,
):
    """Load an optional baseline FASTA before evaluating the current run."""
    baseline_fasta = getattr(args, 'baseline_fasta', None)
    if not baseline_fasta:
        return None

    baseline_dataset = getattr(args, 'baseline_dataset', None) or 'Baseline'
    run_dataset = getattr(args, 'dataset', None)
    if run_dataset and str(baseline_dataset) == str(run_dataset):
        raise SystemExit(
            "[BASELINE] --baseline-dataset must differ from --dataset so novelty can exclude the current run correctly."
        )

    log = logging.getLogger(__name__)
    baseline_tier = _normalise_cli_baseline_tier(
        baseline_dataset, getattr(args, 'baseline_tier', None),
    )
    db.upsert_dataset_role(
        baseline_dataset, 'baseline', genomes_available=True,
        baseline_tier=baseline_tier,
    )
    baseline_out = Path(outdir) / 'filing_cabinet_baseline'
    baseline_out.mkdir(parents=True, exist_ok=True)

    log.info(
        "[BASELINE] Loading baseline FASTA %s into dataset=%s before evaluating %s",
        baseline_fasta,
        baseline_dataset,
        run_dataset or '(current run)',
    )
    alias_entries, mapped_fasta = db.register_filing_cabinet(
        baseline_fasta,
        taxa_tsv=None,
        colour_csv=getattr(args, 'baseline_colours', None),
        source='baseline',
        dataset=baseline_dataset,
        outdir=str(baseline_out),
        shorten_ids=bool(getattr(args, 'baseline_shorten_ids', False)),
        baseline_tier=baseline_tier,
    )

    try:
        if alias_entries:
            map_path = _write_id_map_tsv(baseline_out / 'baseline_id_map.tsv', alias_entries)
            log.info("[BASELINE] Wrote baseline id mapping to %s", map_path)
    except Exception as e:
        log.warning("[BASELINE] Could not write baseline id mapping file: %s", e)

    orig_to_short = _build_orig_to_short(alias_entries)
    for short, _orig in alias_entries or []:
        orig_to_short[short] = short

    baseline_ref, baseline_taxa_tsv, baseline_assignment_tsv = _resolve_reference_inputs(
        effective_ref,
        effective_taxa_tsv,
        getattr(args, 'baseline_taxa_assignments', None),
        source_fasta_path=baseline_fasta,
        log_prefix='[BASELINE]',
    )

    if baseline_assignment_tsv:
        log.info("[BASELINE] Using baseline taxonomy assignments from %s", baseline_assignment_tsv)
        try:
            tax_entries = load_taxonomy_entries_from_assignments(
                baseline_assignment_tsv,
                orig_to_short,
                db,
                baseline_dataset,
                source_fasta_path=baseline_fasta,
            )
        except Exception as e:
            raise RuntimeError(f'Failed to read baseline taxonomy assignments {baseline_assignment_tsv}: {e}') from e
        if not tax_entries:
            raise RuntimeError(
                f'No baseline taxonomy rows mapped to {baseline_dataset}; check baseline FASTA/table IDs.'
            )
        if tax_entries:
            db.insert_taxonomy(tax_entries)
            log.info("[BASELINE] Inserted/updated taxonomy for %d baseline ids", len(tax_entries))
    elif not bool(getattr(args, 'baseline_skip_classify', False)):
        if not baseline_ref:
            log.warning("[BASELINE] No reference FASTA available; baseline loaded without taxonomy classification")
        else:
            input_for_classify = str(mapped_fasta) if mapped_fasta else baseline_fasta
            log.info("[BASELINE] Classifying baseline %s against %s", input_for_classify, baseline_ref)
            try:
                class_out = classify.run_classification(
                    input_for_classify,
                    str(baseline_out),
                    ref_fasta=baseline_ref,
                    taxa_tsv=baseline_taxa_tsv,
                    threads=threads,
                    db_name=getattr(args, 'ref_name', None) or _classify_derive_db_name(baseline_ref),
                )
                tax_entries, dist_entries = load_classification_results_for_dataset(
                    class_out,
                    orig_to_short,
                    db,
                    baseline_dataset,
                )
                if tax_entries:
                    db.insert_taxonomy(tax_entries)
                    log.info("[BASELINE] Inserted/updated taxonomy for %d baseline ids", len(tax_entries))
                if dist_entries:
                    db.insert_distances(dist_entries)
                    log.info("[BASELINE] Inserted/updated nearest-reference distances for %d baseline ids", len(dist_entries))
            except Exception as e:
                raise RuntimeError(f'Baseline classification failed: {e}') from e
    else:
        log.info("[BASELINE] --baseline-skip-classify set; baseline loaded without taxonomy classification")

    baseline_domain = _sequence_domain_filter(args)
    if baseline_domain:
        try:
            _prune_dataset_by_kingdom(db, baseline_dataset, baseline_domain, '[BASELINE]')
        except Exception as e:
            raise RuntimeError(f'Baseline domain filtering failed: {e}') from e

    try:
        combined_tax = baseline_out / 'baseline_combined_taxonomy.tsv'
        with db.connect() as conn:
            cur = conn.cursor()
            cur.execute(
                "SELECT s.id, t.taxonomy, t.confidence "
                "FROM sequences s LEFT JOIN taxonomy t ON s.id = t.id "
                "WHERE s.dataset = ?",
                (baseline_dataset,),
            )
            rows = cur.fetchall()
        write_combined_taxonomy_tsv(combined_tax, rows)
        log.info("[BASELINE] Wrote baseline combined taxonomy for %d ids to %s", len(rows), combined_tax)
    except Exception as e:
        log.warning("[BASELINE] Failed to write baseline combined taxonomy: %s", e)

    return str(baseline_out)


def _same_path(path_a: str | None, path_b: str | None) -> bool:
    if not path_a or not path_b:
        return False
    try:
        return os.path.samefile(path_a, path_b)
    except Exception:
        try:
            return Path(path_a).resolve() == Path(path_b).resolve()
        except Exception:
            return str(path_a) == str(path_b)


def _build_alt_databases(args) -> list:
    """Return a list of (ref_fasta, taxa_tsv_or_None, db_name) for alt references."""
    alt_refs = getattr(args, 'alt_ref', None) or []
    alt_taxa = getattr(args, 'alt_taxa', None) or []
    alt_names = getattr(args, 'alt_ref_name', None) or []
    result = []
    for i, ref in enumerate(alt_refs):
        taxa = alt_taxa[i] if i < len(alt_taxa) else None
        raw_name = alt_names[i] if i < len(alt_names) else None
        name = raw_name if raw_name else _classify_derive_db_name(ref)
        result.append((ref, taxa, name))
    return result


def _store_alt_taxonomy_in_db(db: Database, all_results: dict, main_db_name: str):
    """Persist alt-db classification results to taxonomy_alt table.

    Iterates over *all_results* ``{db_name: {qid: (hit, pct, tax, conf)}}``,
    skipping the primary database (its results go into the standard taxonomy table).
    """
    log = logging.getLogger(__name__)
    for db_name, results in all_results.items():
        if db_name == main_db_name:
            continue
        alt_entries = []
        for qid, row in results.items():
            if not isinstance(row, (tuple, list)) or len(row) < 4:
                continue
            hit, pct, tax, conf = row[:4]
            if tax == 'NA' and hit == 'NA':
                continue  # skip unclassified rows to keep table lean
            alt_entries.append((qid, db_name, tax, conf, hit, pct))
        if alt_entries:
            try:
                db.insert_taxonomy_alt(alt_entries)
                log.info("[DB] Stored %d alt-db taxonomy entries for ref_db=%s", len(alt_entries), db_name)
            except Exception as e:
                log.warning("[DB] Failed to store alt-db taxonomy for %s: %s", db_name, e)
        evidence = []
        for qid, row in results.items():
            if not isinstance(row, (tuple, list)) or len(row) < 11:
                continue
            evidence.append({
                'sequence_id': qid, 'ref_db': db_name, 'best_hit': row[0], 'identity': row[1],
                'query_coverage': row[4], 'target_coverage': row[5], 'alignment_length': row[6],
                'query_length': row[7], 'target_length': row[8], 'mismatches': row[9], 'gaps': row[10],
                'source_classifier_confidence': row[3],
                'assignment_status': row[11] if len(row) > 11 else None,
                'taxonomy_support_pct': row[12] if len(row) > 12 else None,
                'taxonomy_candidate_count': row[16] if len(row) > 16 else None,
                'evidence_tier': row[15] if len(row) > 15 else None,
                'alignment_evidence_status': row[17] if len(row) > 17 else None,
                'assignment_evidence_level': row[18] if len(row) > 18 else None,
                'evidence_interpretation': row[19] if len(row) > 19 else None,
            })
        db.upsert_classification_evidence(evidence)


def _resolve_reference_inputs(
    ref_fasta: str | None,
    taxa_tsv: str | None,
    taxa_assignments: str | None,
    *,
    source_fasta_path: str | None,
    log_prefix: str,
):
    """Resolve whether --taxa-assignments is a TSV assignment file or a reference FASTA.

    External FASTA/FASTA.gz files provided via --taxa-assignments are treated as
    the effective classifier reference database. TSV inputs (and the special case
    where the assignments file is the same file as the source FASTA) are treated
    as direct input-sequence taxonomy assignments.
    """
    effective_ref = ref_fasta
    effective_taxa = taxa_tsv
    assignments_tsv = None

    if not taxa_assignments:
        return effective_ref, effective_taxa, assignments_tsv

    use_as_reference = False
    try:
        use_as_reference = (
            not _same_path(taxa_assignments, source_fasta_path)
            and _assignment_source_is_fasta(taxa_assignments, source_fasta_path=source_fasta_path)
        )
    except Exception:
        use_as_reference = False

    if use_as_reference:
        log = logging.getLogger(__name__)
        if effective_ref and not _same_path(effective_ref, taxa_assignments):
            log.info(
                "%s Treating --taxa-assignments=%s as the GTDB/reference FASTA and using it instead of --ref=%s (--ref is the preferred flag for reference databases)",
                log_prefix,
                taxa_assignments,
                effective_ref,
            )
        else:
            log.info(
                "%s Treating --taxa-assignments=%s as the GTDB/reference FASTA for classification (--ref is the preferred flag for reference databases)",
                log_prefix,
                taxa_assignments,
            )
        if not effective_taxa:
            log.info(
                "%s No --taxa TSV/CSV provided; taxonomy will be parsed directly from reference FASTA headers",
                log_prefix,
            )
        effective_ref = taxa_assignments
        return effective_ref, effective_taxa, None

    assignments_tsv = taxa_assignments
    return effective_ref, effective_taxa, assignments_tsv


def _normalise_cli_baseline_tier(dataset: str, explicit: str | None = None) -> str:
    value = str(explicit or '').strip().lower()
    if value in {'primary', 'hungate'}:
        value = 'priority'
    if value in {'priority', 'secondary'}:
        return value
    dataset_name = str(dataset or '').strip().lower()
    return 'priority' if 'hungate' in dataset_name else 'secondary'


def _resolve_novelty_baseline_datasets(db, args) -> list[str]:
    """Return every registered cultured baseline plus explicit current-run additions."""
    roles = db.get_dataset_roles()
    names = [
        name for name, details in roles.items()
        if details.get('role') == 'baseline'
    ]
    default_name = getattr(args, 'baseline_dataset', None)
    if default_name and (
        getattr(args, 'baseline_fasta', None)
        or roles.get(default_name, {}).get('role') == 'baseline'
    ):
        names.append(default_name)
    names.extend(getattr(args, 'novelty_baseline_datasets', None) or [])
    return list(dict.fromkeys(str(name) for name in names if str(name).strip()))


def main(argv=None):
    from branchmanager.cli.parser import build_parser
    parser = build_parser()
    args = parser.parse_args(argv)
    if args.command in {'project', 'release'}:
        from branchmanager.release_manager import ReleaseManager
        manager = ReleaseManager(args.root if args.command == 'project' else args.project_root,
                                 releases_dir=args.releases_dir if getattr(args, 'project_action', None) != 'init' else None)
        if args.command == 'project':
            if args.project_action == 'init':
                manifest = manager.init_project(args.name, config_source=args.config_source, releases_dir=args.releases_dir, overwrite=args.overwrite)
                print(f"Project initialised: {manifest['project_root']}\nConfig: {manifest['config']}\nRelease store: {manifest['releases_root']}")
            elif args.project_action == 'info':
                manifest = manager.load_project()
                print(json.dumps(manifest, indent=2))
            elif args.project_action == 'list-releases':
                rows = manager.list_releases()
                if not rows: print('No releases found.')
                for row in rows: print(f"{row['release_id']}\t{row['status']}\t{row.get('created_at') or '-'}\t{row['path']}")
            elif args.project_action == 'validate':
                manifest = manager.load_project(); issues=[]
                config = Path(manifest.get('config', 'project_config.json'))
                if not config.is_absolute(): config = manager.project_root / config
                if not config.is_file(): issues.append(f"Config file missing: {config}")
                try:
                    from branchmanager.project_config import load_project_config as _load_project_config
                    if config.is_file(): _load_project_config(config)
                except Exception as exc: issues.append(f"Config validation failed: {exc}")
                print(json.dumps({'project_root':str(manager.project_root),'valid':not issues,'issues':issues},indent=2))
                return 1 if issues else 0
        elif args.command == 'release':
            if args.release_action == 'adopt':
                m=manager.adopt_release(args.release_id,config_snapshot=not args.no_config_snapshot)
                print(f"Release adopted: {m['release_id']}\nRelease directory: {m['release_dir']}\nDatabase: {m['database']}\nStatus: {m['status']}\nExisting contents preserved.")
            elif args.release_action == 'create':
                m=manager.create_release(args.release_id,parent_release=args.parent_release,copy_database=args.copy_database,config_snapshot=not args.no_config_snapshot)
                print(f"Release created: {m['release_id']}\nRelease directory: {m['release_dir']}\nDatabase: {m['database']}\nStatus: {m['status']}")
            elif args.release_action == 'info':
                print(json.dumps(manager.get_release_manifest(args.release),indent=2))
            elif args.release_action == 'validate':
                result=manager.validate_release(args.release); print(json.dumps(result,indent=2)); return 0 if result['valid'] else 1
            elif args.release_action == 'status':
                m=manager.update_status(args.release,args.status_value,workflow=args.workflow,event='manual_status_update',details={'note':args.note} if args.note else {})
                print(f"Updated {m['release_id']} status: {m['status']}")
        return 0
    release_workflow_key = {
        'filing-cabinet': 'filing_cabinet', 'performance-review': 'assessment',
        'quarterly-review': 'assessment', 'assistant': 'cohort', 'dashboard': 'dashboard',
        'regenerate-assessment': 'assessment', 'records-update': 'genome_import',
        'import-genome-results': 'genome_import', 'import-genome-evidence': 'genome_import',
        'import-genome-16s': 'genome_import', 'add-external-genomes': 'genome_import',
        'add-maldi-identifications': 'genome_import', 'import-partner-workbook': 'registration',
        'marker-review-apply': 'cohort', 'register-marker-evidence': 'cohort',
        'marker-evidence-migrate': 'cohort', 'continue-project': 'continuation',
    }.get(args.command)
    selected_config = config_path_from_argv(argv)
    args = parser.parse_args(argv)
    release_context = getattr(args, 'release_context', None)
    release_manager = None
    release_dir = None
    release_manifest = None
    if release_context:
        from branchmanager.release_manager import PROJECT_MANIFEST, ReleaseManager
        release_path = Path(release_context).expanduser()
        if release_path.is_absolute() or release_path.exists():
            release_manifest_path = release_path.resolve() / 'release_manifest.json'
            if not release_manifest_path.is_file():
                parser.error(f'--release does not point to a BranchManager release: {release_context}')
            release_manifest = json.loads(release_manifest_path.read_text(encoding='utf-8'))
            project_root = args.project_root
            if not project_root:
                for parent in release_path.resolve().parents:
                    if (parent / PROJECT_MANIFEST).is_file():
                        candidate = ReleaseManager(parent, releases_dir=args.releases_dir)
                        try:
                            candidate.resolve_release(release_path)
                        except (ValueError, FileNotFoundError):
                            continue
                        project_root = parent
                        break
            project_root = project_root or release_manifest.get('project_root')
            if not project_root:
                parser.error(f'Cannot locate project for release: {release_manifest_path}; specify --project-root')
            release_manager = ReleaseManager(project_root, releases_dir=args.releases_dir)
            try: release_dir = release_manager.resolve_release(release_path)
            except Exception as exc: parser.error(str(exc))
        else:
            # Release IDs are resolved against the project root from --config or cwd.
            project_root = args.project_root
            if not project_root and selected_config:
                config_dir = Path(selected_config).expanduser().resolve().parent
                project_root = next((p for p in (config_dir, *config_dir.parents) if (p / PROJECT_MANIFEST).is_file()), None)
                if not project_root:
                    project_root = load_project_config(selected_config).get('project_directory')
            project_root = project_root or os.getcwd()
            release_manager = ReleaseManager(project_root, releases_dir=args.releases_dir)
            try: release_dir = release_manager.resolve_release(release_context)
            except Exception as exc: parser.error(str(exc))
        release_manifest = release_manager.get_release_manifest(release_dir)
        if not selected_config and release_manifest.get('config_snapshot'):
            selected_config = str(release_dir / release_manifest['config_snapshot'])
    if selected_config:
        project_config = (load_project_config(selected_config, project_root=release_manager.project_root)
                          if release_manager else load_project_config(selected_config))
        apply_project_config_defaults(parser, project_config)
    args = parser.parse_args(argv)
    if release_dir:
        args._release_manager = release_manager
        args._release_dir = release_dir
        release_db = Path(release_manifest.get('database', release_dir / 'project.sqlite')).expanduser().resolve()
        if not release_db.is_relative_to(release_dir.resolve()):
            parser.error(f'Release database path escapes release directory: {release_db}')
        if hasattr(args, 'db'):
            raw_argv_db = list(sys.argv[1:] if argv is None else argv)
            explicit_db = any(x == '--db' or x.startswith('--db=') for x in raw_argv_db)
            if explicit_db and args.db and Path(args.db).expanduser().resolve() != release_db:
                parser.error(f'--db conflicts with selected release database ({release_db}); use a different release or omit --db')
            args.db = str(release_db)
        if hasattr(args, 'out'):
            raw_argv = list(sys.argv[1:] if argv is None else argv)
            explicit_out = any(x in {'--out','-o'} or x.startswith('--out=') for x in raw_argv)
            if not explicit_out:
                if args.command == 'filing-cabinet': args.out = str(release_dir / 'filing_cabinet')
                elif args.command == 'performance-review': args.out = str(release_dir / 'assessment')
                elif args.command == 'assistant': args.out = str(release_dir)
                elif args.command == 'quarterly-review': args.out = str(release_dir / 'assessment')
                elif args.command == 'continue-project': args.out = str(release_dir / 'continuation')
                elif args.command == 'regenerate-assessment': pass
                else: args.out = str(release_dir)
            if args.command == 'continue-project' and hasattr(args, 'version_root'):
                if not getattr(args, 'version_root', None):
                    args.version_root = str(release_dir / 'continuation_versions')
                version_root_path = Path(args.version_root).expanduser().resolve()
                if not version_root_path.is_relative_to(release_dir.resolve()):
                    parser.error(f'--version-root must remain inside the selected release: {version_root_path}')
                args.version_root = str(version_root_path)
            if args.out:
                out_path = Path(args.out).expanduser().resolve()
                if not out_path.is_relative_to(release_dir.resolve()):
                    parser.error(f'Output path must remain inside the selected release: {out_path}')
                args.out = str(out_path)
        # Release-level provenance/status updates are conservative: do not mark a
        # workflow COMPLETE here; individual command success is handled below.
        release_manager.update_status(release_dir, 'IN_PROGRESS', workflow=release_workflow_key, event='workflow_invoked',
            details={'command': args.command, 'argv': list(sys.argv[1:] if argv is None else argv)})
        release_manager.record_workflow_event(release_dir, workflow=release_workflow_key or args.command, command=args.command,
            argv=list(sys.argv[1:] if argv is None else argv), status='STARTED', event='workflow_started')
    # Preserve the original required-database contract for non-release runs.
    if hasattr(args, 'db') and not getattr(args, 'db', None) and not release_dir:
        parser.error(f'{args.command} requires --db, or use --release to supply a release database')
    if args.command in {'ground-truth', 'validate'}:
        from branchmanager.validation import run_cli as _run_validation_cli
        result = _run_validation_cli(args)
        if result:
            sys.exit(result)
        return
    if args.command == 'assistant':
        # A cohort manifest is itself the complete input declaration. Ignore any
        # per-batch input path inherited from a reusable config profile.
        if getattr(args, 'cohort_manifest', None) or getattr(args, 'cohort_resume', None):
            args.sample_map = args.fasta = args.pacbio_map = None
        input_count = sum(bool(getattr(args, key, None)) for key in ('sample_map', 'fasta', 'pacbio_map', 'cohort_manifest', 'cohort_resume'))
        if input_count != 1:
            parser.error('assistant requires exactly one of --sample-map, --fasta, --pacbio-map, --cohort-manifest, or --cohort-resume, supplied on the command line or in --config')
        if getattr(args, 'cohort_prepare_only', False) and not args.cohort_manifest:
            parser.error('--cohort-prepare-only requires --cohort-manifest')
        if getattr(args, 'cohort_resume', None) and not args.out:
            args.out = args.cohort_resume
        cohort_prepare_only = (
            bool(getattr(args, 'cohort_prepare_only', False))
            and bool(getattr(args, 'cohort_manifest', None))
        )
        if not args.dataset and not cohort_prepare_only:
            parser.error('assistant requires --dataset or a dataset in --config')
        if not args.ref and not cohort_prepare_only:
            parser.error('assistant requires --ref or a reference in --config')
        if not args.out:
            parser.error('assistant requires --out or an output_directory in --config')
    if args.command == 'quarterly-review' and args.genome_budget is None:
        parser.error('quarterly-review requires --genome-budget or a project selection_budget in --config')
    if selected_config and args.command == 'filing-cabinet':
        args.configured_baselines = project_config.get('baselines', [])
        if not args.configured_baselines and (not args.fasta or not args.dataset):
            parser.error('filing-cabinet requires --fasta and --dataset, or a project config with a baselines list')
    # Execute legacy workflow dispatch unchanged, while recording release-level
    # workflow completion/failure around the dispatch. SystemExit is preserved.
    release_dispatch_succeeded = False
    try:
        if args.command == 'filing-cabinet':
            if getattr(args, 'configured_baselines', None):
                cmd_filing_cabinet_configured_baselines(args)
            else:
                cmd_filing_cabinet(args)
        elif args.command == 'performance-review':
            cmd_performance_review(args)
        elif args.command == 'quarterly-review':
            cmd_quarterly_review(args)
        elif args.command == 'label-maker':
            cmd_label_maker(args)
        elif args.command == 'org-chart':
            cmd_org_chart(args)
        elif args.command == 'background-check':
            cmd_background_check(args)
        elif args.command == 'paper-trail':
            cmd_paper_trail(args)
        elif args.command == 'sanger-studio':
            from branchmanager.sanger_studio import serve
            serve(port=args.port, open_browser=not args.no_browser)
        elif args.command == 'mailroom':
            cmd_mailroom(args)
        elif args.command == 'interview':
            cmd_interview(args)
        elif args.command == 'onboarding':
            cmd_onboarding(args)
        elif args.command == 'pacbio-16s-import':
            cmd_pacbio_16s_import(args)
        elif args.command == 'status-meeting':
            _cmd_project_import(args, genomes=False)
        elif args.command == 'records-update':
            _cmd_project_import(args, genomes=True)
        elif args.command == 'continue-project':
            cmd_continue_project(args)
        elif args.command == 'add-external-genomes':
            cmd_add_external_genomes(args)
        elif args.command == 'add-maldi-identifications':
            cmd_add_maldi_identifications(args)
        elif args.command == 'import-maldi-spectra':
            cmd_import_maldi_spectra(args)
        elif args.command == 'marker-evidence-migrate':
            cmd_marker_evidence_migrate(args)
        elif args.command == 'register-marker-evidence':
            cmd_register_marker_evidence(args)
        elif args.command == 'import-genome-16s':
            cmd_import_genome_16s(args)
        elif args.command == 'import-genome-evidence':
            cmd_import_genome_evidence(args)
        elif args.command == 'import-genome-results':
            cmd_import_genome_results(args)
        elif args.command == 'marker-review-apply':
            cmd_marker_review_apply(args)
        elif args.command == 'import-partner-workbook':
            cmd_import_partner_workbook(args)
        elif args.command == 'exit-interview':
            cmd_exit_interview(args)
        elif args.command == 'annual-report':
            cmd_annual_report(args)
        elif args.command == 'it-desk':
            cmd_it_desk(args)
        elif args.command == 'dashboard':
            cmd_dashboard(args)
        elif args.command == 'regenerate-assessment':
            cmd_regenerate_assessment(args)
        elif args.command == 'assistant':
            cmd_assistant(args)
        elif getattr(args, '_tool', None) is not None:
            tool = args._tool
            if tool.__name__.endswith('id_sanitation'):
                sys.exit(tool.run(args))
            elif tool.__name__.endswith('benchmark_selection'):
                tool.run_cli(args, args._tool_parser)
            else:
                result = tool.run_cli(args)
                if isinstance(result, int) and result:
                    sys.exit(result)
        else:
            parser.print_help()
        release_dispatch_succeeded = True
    except BaseException as exc:
        if release_dir and release_manager:
            try:
                release_manager.record_workflow_event(release_dir, workflow=release_workflow_key or args.command, command=args.command,
                    argv=list(sys.argv[1:] if argv is None else argv), status='FAILED', event='workflow_failed', error=repr(exc))
                release_manager.update_status(release_dir, 'FAILED', workflow=release_workflow_key,
                    event='workflow_failed', details={'command': args.command, 'error': repr(exc)})
            except Exception:
                logging.exception('Failed to update release manifest after workflow failure')
        raise
    else:
        if release_dir and release_manager and release_workflow_key and release_dispatch_succeeded:
            release_manager.record_workflow_event(release_dir, workflow=release_workflow_key or args.command, command=args.command,
                argv=list(sys.argv[1:] if argv is None else argv), status='COMPLETE', event='workflow_completed')
            release_manager.update_status(release_dir, 'IN_PROGRESS',
                event='workflow_completed', details={'command': args.command, 'argv': list(sys.argv[1:] if argv is None else argv)})
            if release_workflow_key:
                release_manager.update_workflow_status(release_dir, release_workflow_key, 'COMPLETE', event='workflow_status_completed', details={'command': args.command})
        if release_dir and release_manager:
            release_manager.update_status(release_dir, 'IN_PROGRESS', event='workflow_returned_success',
                details={'command': args.command})





# Kept in the compatibility module because downstream audit tests and
# external tooling inspect these decision-restoration helpers directly.
def _cohort_read_rows(path: Path) -> list[dict]:
    with open(path, newline='', encoding='utf-8-sig') as handle:
        return [dict(row) for row in csv.DictReader(handle, delimiter='\t')]


def _cohort_read_fallback_option_ids(row: dict) -> set[str]:
    raw = str(row.get('fallback_read_options') or '').strip()
    if not raw:
        return set()
    try:
        options = json.loads(raw)
    except (TypeError, ValueError, json.JSONDecodeError):
        return set()
    if not isinstance(options, list):
        return set()
    return {
        str(option.get('read_id') or '').strip()
        for option in options
        if isinstance(option, dict) and str(option.get('read_id') or '').strip()
    }


def _cohort_manual_read_selections(decisions_path: str | Path | None) -> dict[str, str]:
    """Read manual fallback read choices from a saved Studio review TSV."""
    if not decisions_path:
        return {}
    source = Path(decisions_path).expanduser().resolve()
    if not source.is_file():
        raise FileNotFoundError(f'Previous cohort review decisions file not found: {source}')
    selections: dict[str, str] = {}
    for row in _cohort_read_rows(source):
        sequence_id = str(row.get('sequence_id') or '').strip()
        selected_read_id = str(row.get('selected_read_id') or '').strip()
        source_type = str(row.get('read_selection_source') or '').strip().upper()
        if not sequence_id or not selected_read_id or source_type != 'MANUAL':
            continue
        previous = selections.get(sequence_id)
        if previous and previous != selected_read_id:
            raise ValueError(
                f'Conflicting manual fallback reads for {sequence_id!r} in {source}: '
                f'{previous!r} and {selected_read_id!r}'
            )
        selections[sequence_id] = selected_read_id
    return selections


def _cohort_restore_review_state(
    review_rows: list[dict],
    template_path: Path,
    decisions_path: str | Path | None = None,
) -> int:
    """Carry reviewer decisions and still-valid manual read choices forward.

    New QC evidence always wins. A manual selected_read_id is restored only if
    that read remains among the newly generated fallback candidates for the
    isolate; stale choices are discarded in favour of the current recommendation.
    """
    previous = {
        row.get('sequence_id', ''): row
        for row in _cohort_read_rows(template_path)
        if row.get('sequence_id')
    } if template_path.is_file() else {}

    saved = {}
    if decisions_path:
        source = Path(decisions_path).expanduser().resolve()
        if not source.is_file():
            raise FileNotFoundError(f'Previous cohort review decisions file not found: {source}')
        saved = {
            row.get('sequence_id', ''): row
            for row in _cohort_read_rows(source)
            if row.get('sequence_id')
        }

    restored = 0
    for row in review_rows:
        sequence_id = str(row.get('sequence_id') or '')
        source_row = saved.get(sequence_id) if sequence_id in saved else previous.get(sequence_id)
        if not source_row:
            continue
        has_decision = bool(str(source_row.get('decision') or '').strip())
        for key in ('decision', 'reviewer', 'reviewed_at', 'notes'):
            if key in source_row:
                row[key] = source_row.get(key, '')

        current_options = _cohort_read_fallback_option_ids(row)
        previous_selected = str(source_row.get('selected_read_id') or '').strip()
        previous_source = str(source_row.get('read_selection_source') or '').strip().upper()
        if previous_source == 'MANUAL' and previous_selected in current_options:
            row['selected_read_id'] = previous_selected
            row['read_selection_source'] = 'MANUAL'
        else:
            row['selected_read_id'] = str(row.get('recommended_read_id') or '') if current_options else ''
            row['read_selection_source'] = 'AUTO_LONGEST_USABLE_READ' if current_options else ''
        restored += int(has_decision)
    return restored




# Cohort policy constants and pure validation helpers remain here because
# legacy source-based regression tests consume them independently.
_COHORT_INPUT_TYPES = {'sanger', 'partner_fasta', 'pacbio_hifi', 'genome_16s'}

_COHORT_INPUT_ALIASES = {
    'sanger_ab1': 'sanger', 'ab1': 'sanger', 'fasta': 'partner_fasta', 'marker_fasta': 'partner_fasta',
    'pacbio': 'pacbio_hifi', 'genome': 'genome_16s', 'genomic_16s': 'genome_16s',
    'barrnap': 'genome_16s', 'genome_barrnap': 'genome_16s',
}

_COHORT_MARKER_SOURCE = {'sanger': 'SANGER_AB1', 'partner_fasta': 'PARTNER_FASTA', 'pacbio_hifi': 'PACBIO_HIFI'}

_COHORT_REVIEW_FIELDS = [
    'sequence_id', 'decision', 'reviewer', 'reviewed_at', 'notes', 'review_type',
    'eligible_for_manual_acceptance', 'candidate_fasta', 'candidate_source',
    'candidate_read_id', 'candidate_length', 'candidate_n_percent', 'qc_class', 'qc_reasons',
    'taxonomy_concordance', 'read_taxonomy_assignments', 'output_length', 'n_percent',
    'read_level_evidence', 'quality_status', 'manual_acceptance_basis', 'manual_acceptance_reason',
    'minimum_acceptable_length', 'length_deficit_bp', 'allowed_decisions',
    'fallback_read_options', 'recommended_read_id', 'selected_read_id',
    'read_selection_source', 'fallback_reason', 'processing_mode', 'assembly_status', 'output_type',
    'partner_id', 'dataset', 'marker_source_type',
]

_COHORT_ALLOWED = {
    'WARNING_REVIEW': 'APPROVE|REJECT|RESEQUENCE',
    'FAILED_QC_REVIEW': 'APPROVE_FAIL_QC|REJECT|RESEQUENCE',
    'UNVERIFIED_QC_REVIEW': 'APPROVE_UNVERIFIED|REJECT|RESEQUENCE',
}

_COHORT_STATE_NAME = 'cohort_prepare_state.json'

_COHORT_REVIEW_TEMPLATE_POLICY_VERSION = '10_consistent_read_selection_and_output_provenance'

def _cohort_paper_trail_outputs_complete(trace_dir: Path) -> tuple[bool, str]:
    """Check that cached Paper Trail results include a complete review hand-off.

    An assembly report alone is insufficient: older/incomplete runs could contain
    all isolate rows and candidate FASTAs while marker_review_template.tsv was
    header-only.  PREPARE must rebuild those outputs rather than reuse them.
    """
    trace_dir = Path(trace_dir)
    required = {
        'assembly_report.tsv': trace_dir / 'assembly_report.tsv',
        'marker_review_template.tsv': trace_dir / 'marker_review_template.tsv',
        'failed_review_candidates.fasta': trace_dir / 'failed_qc_sequences' / 'failed_review_candidates.fasta',
        'failed_qc_manifest.tsv': trace_dir / 'failed_qc_sequences' / 'failed_qc_manifest.tsv',
        'failed_read_manifest.tsv': trace_dir / 'failed_qc_sequences' / 'failed_read_manifest.tsv',
    }
    missing_files = [name for name, path in required.items() if not path.is_file()]
    if missing_files:
        return False, 'missing required output(s): ' + ', '.join(missing_files)

    assembly_rows = _cohort_read_rows(required['assembly_report.tsv'])
    if not assembly_rows:
        return False, 'assembly_report.tsv contains no isolate records'
    review_rows = _cohort_read_rows(required['marker_review_template.tsv'])
    expected_review_ids = {
        _cohort_row_get(row, 'SequenceID', 'sequence_id')
        for row in assembly_rows
        if _cohort_row_get(row, 'QCClass', 'qc_class').upper() == 'FAIL_QC'
        or _cohort_row_get(row, 'Recommendation', 'recommendation').upper() == 'MANUAL_REVIEW'
    }
    observed_review_ids = {
        _cohort_row_get(row, 'sequence_id')
        for row in review_rows if _cohort_row_get(row, 'sequence_id')
    }
    missing_review_ids = sorted(expected_review_ids - observed_review_ids)
    if missing_review_ids:
        return False, (
            f'marker_review_template.tsv is incomplete ({len(missing_review_ids)} of '
            f'{len(expected_review_ids)} required review records missing; examples: '
            + ', '.join(missing_review_ids[:8]) + ')'
        )

    from branchmanager.utils.fasta import read_fasta
    candidate_records = {
        str(header).split()[0]: ''.join(str(sequence).split()).upper()
        for header, sequence in read_fasta(str(required['failed_review_candidates.fasta']))
    }
    missing_candidate_ids = []
    for row in review_rows:
        if _cohort_row_get(row, 'qc_class').upper() != 'FAIL_QC':
            continue
        eligible = _cohort_row_get(row, 'eligible_for_manual_acceptance').lower() in {'yes', 'true', '1'}
        if not eligible:
            continue
        sid = _cohort_row_get(row, 'sequence_id')
        candidate_sequence = candidate_records.get(sid, '') if sid else ''
        if not candidate_sequence:
            missing_candidate_ids.append(sid or '(blank sequence_id)')
            continue
        declared_length = _cohort_row_get(row, 'candidate_length')
        if declared_length:
            try:
                if int(float(declared_length)) != len(candidate_sequence):
                    missing_candidate_ids.append(f'{sid} (candidate length does not match FASTA)')
            except (TypeError, ValueError):
                missing_candidate_ids.append(f'{sid} (invalid candidate_length)')
    if missing_candidate_ids:
        return False, (
            'manual-approval eligibility is set but the failed-review candidate FASTA '
            'does not contain sequence(s): ' + ', '.join(missing_candidate_ids[:8])
        )
    return True, ''


def _cohort_row_get(row: dict, *names: str) -> str:
    lowered = {str(k).strip().lower().replace('_', ''): v for k, v in row.items() if k is not None}
    for name in names:
        value = lowered.get(name.lower().replace('_', ''))
        if value not in (None, ''):
            return str(value).strip()
    return ''


def _cohort_failed_qc_candidate(sequence: str) -> tuple[bool, float]:
    """Return whether a failed marker has a non-empty candidate for human review.

    Automated length and N-content thresholds determine the technical QC class,
    but do not prevent a human reviewer from considering a failed marker.
    Approval remains explicit and is validated against this prepared candidate
    sequence at cohort-resume time.
    """
    sequence = ''.join(str(sequence or '').split()).upper()
    if not sequence:
        return False, 100.0
    n_percent = 100.0 * sequence.count('N') / len(sequence)
    return True, n_percent


def _cohort_validate_decisions(prep_root: Path, decisions_path: Path | None):
    """Validate manual-review decisions against the prepared cohort evidence."""
    from branchmanager.marker_evidence import REVIEW_DECISIONS, validate_review_decision
    from branchmanager.utils.fasta import read_fasta

    template = {
        r['sequence_id']: r
        for r in _cohort_read_rows(prep_root / 'cohort_marker_review_template.tsv')
        if r.get('sequence_id')
    }
    if not decisions_path:
        return [], []

    recoverable_path = prep_root / 'cohort_recoverable_failed_markers.fasta'
    recoverable = {
        str(header).split()[0]: ''.join(str(sequence).split()).upper()
        for header, sequence in read_fasta(str(recoverable_path))
    } if recoverable_path.is_file() else {}

    qc_by_id = {
        _cohort_row_get(row, 'SequenceID', 'sequence_id'): row
        for row in _cohort_read_rows(prep_root / 'cohort_marker_qc.tsv')
        if _cohort_row_get(row, 'SequenceID', 'sequence_id')
    }

    # Manual approval is deliberately reviewer-controlled. The parent resume
    # routine has already verified the preparation checksums; this validator
    # verifies that a candidate exists, but does not impose a second automated
    # QC pass gate.

    errors, accepted, seen = [], [], set()
    for line, row in enumerate(_cohort_read_rows(decisions_path), start=2):
        sid = _cohort_row_get(row, 'sequence_id')
        decision = _cohort_row_get(row, 'decision', 'review_decision').upper()
        if not sid or not decision:
            continue
        if sid in seen:
            errors.append(f'line {line}: duplicate decision for {sid}')
            continue
        seen.add(sid)

        if sid not in template:
            errors.append(f'line {line}: {sid} is not in the cohort review template')
            continue
        if decision not in REVIEW_DECISIONS:
            errors.append(f'line {line}: {sid} has unsupported decision {decision!r}')
            continue

        info = template[sid]
        review_type = str(info.get('review_type') or '').upper()
        qc_class = str(info.get('qc_class') or '').upper()
        qc_row = qc_by_id.get(sid, {})
        prepared_qc_class = _cohort_row_get(qc_row, 'QCClass', 'qc_class').upper()
        if prepared_qc_class and qc_class != prepared_qc_class:
            errors.append(
                f'line {line}: {sid} QC class was changed in the review template '
                f'({qc_class!r}; prepared value is {prepared_qc_class!r})'
            )
            continue

        expected_review_type = {
            'APPROVE': {'WARNING_REVIEW'},
            'APPROVE_FAIL_QC': {'FAILED_QC_REVIEW'},
            'APPROVE_UNVERIFIED': {'UNVERIFIED_QC_REVIEW'},
        }
        if decision in expected_review_type and review_type not in expected_review_type[decision]:
            errors.append(
                f'line {line}: {decision} is not valid for review_type {review_type or "(blank)"!r}'
            )
            continue

        expected_type_for_qc = {
            'FAIL_QC': 'FAILED_QC_REVIEW',
            'QUALITY_UNVERIFIED': 'UNVERIFIED_QC_REVIEW',
            'PASS_WITH_WARNINGS': 'WARNING_REVIEW',
        }
        expected_type = expected_type_for_qc.get(qc_class)
        if expected_type and review_type != expected_type:
            errors.append(
                f'line {line}: {sid} review_type {review_type!r} does not match prepared QC class {qc_class!r}'
            )
            continue

        has_candidate = str(info.get('eligible_for_manual_acceptance', '')).lower() == 'yes'
        if review_type == 'FAILED_QC_REVIEW':
            if qc_class != 'FAIL_QC':
                errors.append(f'line {line}: {sid} is FAILED_QC_REVIEW but its QC class is {qc_class!r}')
                continue
            # Failed records can always be rejected or marked for resequencing.
            # Explicit approval is permitted for any non-empty candidate in the
            # checksummed recoverable FASTA, regardless of the failed QC metric(s).
            if decision == 'APPROVE_FAIL_QC':
                sequence = recoverable.get(sid, '')
                if not sequence:
                    errors.append(
                        f'line {line}: {sid} has no non-empty candidate in '
                        'cohort_recoverable_failed_markers.fasta; it cannot be approved'
                    )
                    continue
                has_candidate = True

        error = validate_review_decision(
            decision, qc_class, reviewer=_cohort_row_get(row, 'reviewer'),
            notes=_cohort_row_get(row, 'notes', 'review_notes'),
            has_consensus=has_candidate,
        )
        if error:
            errors.append(f'line {line}: {sid}: {error}')
            continue

        accepted.append({
            'sequence_id': sid,
            'decision': decision,
            'reviewer': _cohort_row_get(row, 'reviewer'),
            'notes': _cohort_row_get(row, 'notes', 'review_notes'),
            'reviewed_at': _cohort_row_get(row, 'reviewed_at'),
            'qc_class': qc_class,
            'review_type': review_type,
            'candidate_fasta': info.get('candidate_fasta', ''),
        })
    return accepted, errors


# Workflow implementations live in focused command modules. Load them only
# after this module's shared helpers and CLI entrypoint have been defined.
from branchmanager.commands import (
    filing_cabinet_workflows as _filing_cabinet_workflows,
    performance_review_workflows as _performance_review_workflows,
    taxonomy_workflows as _taxonomy_workflows,
    project_import_workflows as _project_import_workflows,
    assistant_workflows as _assistant_workflows,
    reporting_workflows as _reporting_workflows,
)

_workflow_modules = (
    _filing_cabinet_workflows, _performance_review_workflows,
    _taxonomy_workflows, _project_import_workflows,
    _assistant_workflows, _reporting_workflows,
)

def _dispatch_extracted_workflow(module, implementation_name, *args, **kwargs):
    """Synchronise shared/monkeypatched CLI symbols before workflow dispatch."""
    module.__dict__.update(globals())
    implementation = getattr(module, f'_impl_{implementation_name}')
    return implementation(*args, **kwargs)

# Keep the original function signatures available through functools.wraps,
# while retaining cli_core as the compatibility surface used by existing tests
# and downstream callers. The actual implementations reside in commands/.
from functools import wraps as _wraps
for _workflow_module in _workflow_modules:
    for _name, _value in list(vars(_workflow_module).items()):
        if callable(_value) and getattr(_value, '__module__', None) == _workflow_module.__name__:
            setattr(_workflow_module, f'_impl_{_name}', _value)
            def _make_dispatcher(_module, _implementation_name, _implementation):
                @_wraps(_implementation)
                def _dispatcher(*args, **kwargs):
                    return _dispatch_extracted_workflow(_module, _implementation_name, *args, **kwargs)
                return _dispatcher
            _dispatcher = _make_dispatcher(_workflow_module, _name, _value)
            globals()[_name] = _dispatcher


if __name__ == '__main__':
    main()