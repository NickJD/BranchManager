"""Production CLI workflow implementations extracted from cli_core.

The shared namespace is populated by cli_core after all workflow modules are
loaded. This preserves the existing workflow contracts while allowing the
CLI entrypoint to remain an orchestration layer.
"""

from __future__ import annotations

def _read_assistant_cohort_manifest(path: str | Path) -> list[dict[str, str]]:
    """Read a typed cohort manifest; relative paths resolve against the manifest directory."""
    manifest_path = Path(path).expanduser().resolve()
    with open(manifest_path, newline='') as handle:
        sample = handle.read(4096)
        handle.seek(0)
        suffix = manifest_path.suffix.lower()
        if suffix in {'.tsv', '.txt'}:
            delimiter = '\t'
        elif suffix == '.csv':
            delimiter = ','
        else:
            try:
                delimiter = csv.Sniffer().sniff(sample, delimiters=',\t').delimiter
            except csv.Error:
                delimiter = '\t'
        raw_rows = list(csv.DictReader(handle, delimiter=delimiter))

    def resolve(value: str) -> str:
        if not value:
            return ''
        candidate = Path(value).expanduser()
        return str((candidate if candidate.is_absolute() else manifest_path.parent / candidate).resolve())

    rows = []
    seen_datasets = set()
    for line_number, raw in enumerate(raw_rows, start=2):
        row = {
            str(key or '').strip().lower().replace('-', '_').replace(' ', '_'):
                str(value or '').strip()
            for key, value in raw.items() if key is not None
        }
        if not any(row.values()):
            continue
        partner = row.get('partner_id') or row.get('partner') or row.get('partner_acronym')
        dataset = row.get('dataset') or row.get('batch_id')
        sample_map = row.get('sample_map') or row.get('ab1_map') or row.get('mailroom_map')
        marker_fasta = row.get('marker_fasta') or row.get('fasta')
        genome_dir = row.get('genome_dir') or row.get('genomic_16s_dir')
        maldi_file = row.get('maldi_file') or row.get('maldi')
        input_type = (row.get('input_type') or '').lower().replace('-', '_')
        input_type = _COHORT_INPUT_ALIASES.get(input_type, input_type)
        if not input_type:
            input_type = (
                'sanger' if sample_map else 'partner_fasta' if marker_fasta
                else 'genome_16s' if genome_dir else ('maldi_only' if maldi_file else '')
            )
        missing = [name for name, value in (('partner_id', partner), ('dataset', dataset)) if not value]
        if input_type and input_type not in _COHORT_INPUT_TYPES | {'maldi_only'}:
            raise ValueError(
                f'Cohort manifest row {line_number} has unsupported input_type {input_type!r}; '
                f'use one of {", ".join(sorted(_COHORT_INPUT_TYPES))}'
            )
        required = {
            'sanger': ('sample_map', sample_map), 'partner_fasta': ('marker_fasta', marker_fasta),
            'pacbio_hifi': ('marker_fasta', marker_fasta), 'genome_16s': ('genome_dir', genome_dir),
            'maldi_only': ('maldi_file', maldi_file),
        }
        if not input_type:
            missing.append('input_type (or a sample_map/marker_fasta/genome_dir/maldi_file)')
        else:
            name, value = required[input_type]
            if not value:
                missing.append(f'{name} (required for input_type {input_type})')
        if missing:
            raise ValueError(
                f'Cohort manifest row {line_number} is missing required field(s): {", ".join(missing)}'
            )
        if dataset.casefold() in seen_datasets:
            raise ValueError(f'Cohort manifest repeats dataset {dataset!r} on row {line_number}')
        seen_datasets.add(dataset.casefold())
        workbook = row.get('partner_workbook') or row.get('metadata_workbook')
        entry = {
            'partner_id': partner, 'dataset': dataset, 'input_type': input_type,
            'sample_map': resolve(sample_map) if input_type == 'sanger' else '',
            'read_dir': resolve(row.get('read_dir')) if input_type == 'sanger' else '',
            'marker_fasta': resolve(marker_fasta) if input_type in {'partner_fasta', 'pacbio_hifi'} else '',
            'marker_qc': resolve(row.get('marker_qc')) if input_type in {'partner_fasta', 'pacbio_hifi'} else '',
            'maldi_file': resolve(maldi_file),
            'genome_metadata': resolve(row.get('genome_metadata')) if input_type == 'genome_16s' else '',
            'genome_id_isolate_id': str(row.get('genome_id_isolate_id') or '').strip().lower() in {'1', 'true', 'yes'},
            'gtdb_summary': resolve(row.get('gtdb_summary')) if input_type == 'genome_16s' else '',
            'genome_dir': resolve(genome_dir) if input_type == 'genome_16s' else '',
            'partner_workbook': resolve(workbook),
            'partner_workbook_sheet': row.get('partner_workbook_sheet') or 'Bulk Upload Template',
        }
        for key in ('marker_fasta', 'marker_qc', 'maldi_file', 'genome_metadata', 'gtdb_summary'):
            if entry[key] and not Path(entry[key]).is_file():
                raise ValueError(f'Cohort manifest row {line_number}: {key} not found: {entry[key]}')
        if entry['genome_dir'] and not Path(entry['genome_dir']).is_dir():
            raise ValueError(f'Cohort manifest row {line_number}: genome_dir not found: {entry["genome_dir"]}')
        rows.append(entry)
    if not rows:
        raise ValueError(f'Cohort manifest contains no partner batches: {manifest_path}')
    return rows


def _merge_tsv_files(paths: list[str | Path], output: str | Path) -> list[dict]:
    rows = []
    fields = []
    for path in paths:
        with open(path, newline='') as handle:
            reader = csv.DictReader(handle, delimiter='\t')
            for field in reader.fieldnames or []:
                if field not in fields:
                    fields.append(field)
            rows.extend(dict(row) for row in reader)
    output = Path(output)
    output.parent.mkdir(parents=True, exist_ok=True)
    with open(output, 'w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter='\t', extrasaction='ignore')
        writer.writeheader()
        writer.writerows(rows)
    return rows


def _cohort_write_rows(path: Path, fields: list[str], rows: list[dict]) -> Path:
    with open(path, 'w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter='\t', extrasaction='ignore')
        writer.writeheader()
        writer.writerows(rows)
    return path


def _cohort_attach_failed_read_evidence(results: list[dict]) -> tuple[list[dict], dict[str, str]]:
    """Attach Paper Trail read failures to isolate QC rows without changing isolate QC.

    A failed physical read is supporting evidence, not an isolate-level QC call.
    Only an isolate's final assembly_report QCClass can make it a failed marker.
    """
    import csv
    from collections import defaultdict
    from pathlib import Path

    rows: list[dict] = []
    by_isolate: dict[str, list[dict]] = defaultdict(list)
    for result in results:
        path = str(result.get('failed_read_manifest') or '').strip()
        if not path or not Path(path).is_file():
            continue
        with open(path, newline='') as handle:
            source_rows = list(csv.DictReader(handle, delimiter='\t'))
        for source_row in source_rows:
            sequence_id = str(source_row.get('SequenceID') or '').strip()
            if not sequence_id:
                continue
            row = dict(source_row)
            row['PartnerID'] = result['batch']['partner_id']
            row['Dataset'] = result['batch']['dataset']
            rows.append(row)
            by_isolate[sequence_id].append(row)

    failed_isolate_reasons: dict[str, str] = {}
    for result in results:
        for qc_row in result.get('qc_rows', []):
            sequence_id = str(qc_row.get('SequenceID') or '').strip()
            read_rows = by_isolate.get(sequence_id, [])
            failed_ids = list(dict.fromkeys(str(row.get('ReadID') or '').strip() for row in read_rows if row.get('ReadID')))
            source_files = list(dict.fromkeys(str(row.get('SourceFile') or '').strip() for row in read_rows if row.get('SourceFile')))
            read_reasons = list(dict.fromkeys(str(row.get('Reasons') or '').strip() for row in read_rows if row.get('Reasons')))
            qc_row['FailedReadCount'] = len(read_rows)
            qc_row['FailedReadIDs'] = ';'.join(failed_ids)
            qc_row['FailedReadSourceFiles'] = ';'.join(source_files)
            qc_row['ReadFailureReasons'] = ' | '.join(read_reasons)
            qc_row['ReadEvidenceStatus'] = 'FAILED_READS_PRESENT' if read_rows else 'NO_FAILED_READS_RECORDED'
            if str(qc_row.get('QCClass') or '').strip().upper() == 'FAIL_QC' and read_rows:
                detail = '; '.join(
                    f"{row.get('ReadID') or 'unknown_read'}: {row.get('Reasons') or row.get('Status') or 'FAIL_QC'}"
                    for row in read_rows
                )
                existing_reason = str(qc_row.get('Reasons') or '').strip()
                if detail and detail not in existing_reason:
                    qc_row['Reasons'] = f'{existing_reason}; failed read evidence: {detail}'.strip('; ')
                failed_isolate_reasons[sequence_id] = detail
    return rows, failed_isolate_reasons



























































































































def _cohort_discover_review_decisions(root: Path) -> Path | None:
    """Find one unambiguous, populated review-decision source for a new PREPARE.

    A single release-level ``inputs/reviews/cohort_marker_review_decisions*.tsv``
    is an explicit project review source and takes precedence over a previous
    version's template. Multiple populated release-level sources are ambiguous
    and must be resolved by the caller with ``--marker-review``. If there is no
    populated release-level source, the newest populated sibling-version template
    is used as the historical carry-forward source.
    """
    root = Path(root).expanduser()

    # Locate the nearest release-level review directory. Only the named decisions
    # files are considered; generic templates and arbitrary TSVs are not imported.
    for ancestor in (root, *root.parents):
        review_dir = ancestor / 'inputs' / 'reviews'
        if not review_dir.is_dir():
            continue
        release_candidates = []
        for source in sorted(review_dir.glob('cohort_marker_review_decisions*.tsv')):
            if not source.is_file():
                continue
            rows = _cohort_read_rows(source)
            if any(str(row.get('decision') or '').strip() for row in rows):
                release_candidates.append(source.resolve())
        if len(release_candidates) > 1:
            names = ', '.join(str(path) for path in release_candidates)
            raise SystemExit(
                '[assistant-cohort] Multiple review-decision TSVs were found in '
                f'{review_dir}: {names}. Supply --marker-review with the intended file.'
            )
        if release_candidates:
            return release_candidates[0]
        break

    # Cohort outputs are commonly stored under versions/<timestamp>/cohort.
    # Search sibling versions but never the current output itself; choose the
    # newest prior populated template. Decisions are restored by canonical ID.
    versions_dir = next((ancestor for ancestor in (root, *root.parents)
                         if ancestor.name == 'versions'), None)
    if versions_dir is None or not versions_dir.is_dir():
        return None
    current_version = root.parent.name if root.parent.name not in {'cohort', 'assistant'} else ''
    candidates = []
    for version_dir in versions_dir.iterdir():
        if not version_dir.is_dir() or version_dir.name == current_version:
            continue
        template = version_dir / 'cohort' / '00_cohort_preparation' / 'cohort_marker_review_template.tsv'
        if not template.is_file():
            continue
        rows = _cohort_read_rows(template)
        if any(str(row.get('decision') or '').strip() for row in rows):
            candidates.append((version_dir.name, template.resolve()))
    if not candidates:
        return None
    candidates.sort(key=lambda item: item[0])
    return candidates[-1][1]


def _cohort_reconcile_review_decisions(source_path: Path | None, template_path: Path, prep_root: Path) -> dict:
    """Audit incremental decision carry-forward using canonical sequence IDs.

    Prior decisions need only overlap the new template; newly added isolates are
    expected and blank decisions are not reconciliation failures. Existing decisions
    must be carried unchanged for overlapping IDs.
    """
    from collections import Counter

    def read_review(path):
        rows = _cohort_read_rows(path)
        ids = [str(row.get('sequence_id') or '').strip() for row in rows]
        decisions = {sid: str(row.get('decision') or '').strip() for sid, row in zip(ids, rows)}
        errors = []
        if any(not sid for sid in ids):
            errors.append('blank_sequence_id')
        duplicate_ids = sorted(sid for sid, count in Counter(ids).items() if sid and count > 1)
        if duplicate_ids:
            errors.append('duplicate_sequence_id')
        return set(ids), decisions, duplicate_ids, errors

    report = {'status': 'NO_SOURCE', 'source': str(source_path) if source_path else '',
              'prepared_template': str(template_path), 'carried_decisions': [],
              'new_template_ids': [], 'source_ids_not_in_template': [],
              'missing_from_template': [], 'unexpected_in_template': [],
              'decision_mismatches': [], 'metadata_mismatches': [],
              'stale_manual_read_selections': [], 'missing_decided_ids': [], 'source_duplicate_ids': [],
              'template_duplicate_ids': [], 'source_errors': [], 'template_errors': []}
    template_ids, template_decisions, template_dupes, template_errors = read_review(template_path)
    if source_path is not None:
        source_ids, source_decisions, source_dupes, source_errors = read_review(source_path)
        overlap = source_ids & template_ids
        source_rows = {str(r.get('sequence_id') or '').strip(): r for r in _cohort_read_rows(source_path)}
        template_rows = {str(r.get('sequence_id') or '').strip(): r for r in _cohort_read_rows(template_path)}
        metadata_mismatches = []
        stale_manual_reads = []
        for sid in sorted(overlap):
            old, new = source_rows[sid], template_rows[sid]
            if str(old.get('decision') or '').strip():
                for field in ('reviewer', 'reviewed_at', 'notes'):
                    if field in old and str(old.get(field) or '') != str(new.get(field) or ''):
                        metadata_mismatches.append({'sequence_id': sid, 'field': field,
                            'source_value': old.get(field, ''), 'template_value': new.get(field, '')})
            old_read = str(old.get('selected_read_id') or '').strip()
            if str(old.get('read_selection_source') or '').upper() == 'MANUAL' and old_read:
                try:
                    options = json.loads(new.get('fallback_read_options') or '[]')
                    valid_ids = {str(item.get('read_id') or '') for item in options if isinstance(item, dict)}
                except (TypeError, ValueError):
                    valid_ids = set()
                if old_read in valid_ids:
                    if str(new.get('selected_read_id') or '').strip() != old_read or str(new.get('read_selection_source') or '').upper() != 'MANUAL':
                        metadata_mismatches.append({'sequence_id': sid, 'field': 'selected_read_id',
                            'source_value': old_read, 'template_value': new.get('selected_read_id', '')})
                else:
                    stale_manual_reads.append({'sequence_id': sid, 'previous_read_id': old_read,
                        'current_read_id': new.get('selected_read_id', '')})
        report.update({
            'carried_decisions': sorted(sid for sid in overlap if source_decisions[sid]),
            'new_template_ids': sorted(template_ids - source_ids),
            'source_ids_not_in_template': sorted(source_ids - template_ids),
            'missing_from_template': sorted(source_ids - template_ids),
            'unexpected_in_template': sorted(template_ids - source_ids),
            'decision_mismatches': sorted([
                {'sequence_id': sid, 'source_decision': source_decisions[sid],
                 'template_decision': template_decisions[sid]}
                for sid in overlap if source_decisions[sid]
                and source_decisions[sid] != template_decisions[sid]
            ], key=lambda item: item['sequence_id']),
            'metadata_mismatches': metadata_mismatches,
            'stale_manual_read_selections': stale_manual_reads,
            'missing_decided_ids': sorted(sid for sid in source_ids - template_ids if source_decisions.get(sid)),
            'source_duplicate_ids': source_dupes, 'template_duplicate_ids': template_dupes,
            'source_errors': source_errors, 'template_errors': template_errors,
        })
        passed = not any(report[key] for key in ('decision_mismatches', 'metadata_mismatches',
                                                 'missing_decided_ids', 'source_duplicate_ids',
                                                 'template_duplicate_ids', 'source_errors', 'template_errors'))
        report['status'] = 'PASS' if passed else 'FAIL'
    rows = []
    for key in ('new_template_ids', 'source_ids_not_in_template', 'source_duplicate_ids',
                'template_duplicate_ids', 'source_errors', 'template_errors'):
        for value in report[key]:
            rows.append({'issue': key, 'sequence_id': value if isinstance(value, str) else '', 'details': ''})
    for mismatch in report['decision_mismatches']:
        rows.append({'issue': 'decision_mismatch', 'sequence_id': mismatch['sequence_id'],
                    'details': f"source={mismatch['source_decision']}\ttemplate={mismatch['template_decision']}"})
    for mismatch in report['metadata_mismatches']:
        rows.append({'issue': 'metadata_mismatch', 'sequence_id': mismatch['sequence_id'],
                    'details': f"{mismatch['field']}: source={mismatch['source_value']}\ttemplate={mismatch['template_value']}"})
    for item in report['stale_manual_read_selections']:
        rows.append({'issue': 'stale_manual_read_selection', 'sequence_id': item['sequence_id'],
                    'details': f"previous={item['previous_read_id']}\tcurrent={item['current_read_id']}"})
    tsv_path = prep_root / 'cohort_review_reconciliation.tsv'
    _cohort_write_rows(tsv_path, ['issue', 'sequence_id', 'details'], rows)
    json_path = prep_root / 'cohort_review_reconciliation.json'
    json_path.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(f'[assistant-cohort] Review decision reconciliation: {report["status"]} ({json_path})')
    if report['status'] == 'FAIL':
        raise SystemExit('[assistant-cohort] Review decisions do not reconcile; inspect cohort_review_reconciliation.tsv/json.')
    return report





































































def _cohort_batch_fingerprint(args, batch: dict, selected_read_ids: dict[str, str] | None = None) -> str:
    import hashlib
    digest = hashlib.sha256()
    digest.update(_COHORT_REVIEW_TEMPLATE_POLICY_VERSION.encode())
    digest.update(sha256_file(batch['sample_map']).encode())
    digest.update(json.dumps(selected_read_ids or {}, sort_keys=True, separators=(',', ':')).encode())
    if batch['read_dir'] and Path(batch['read_dir']).is_dir():
        base = Path(batch['read_dir'])
        for path in sorted(p for p in base.rglob('*') if p.is_file()):
            info = path.stat()
            digest.update(f'{path.relative_to(base)}|{info.st_size}|{info.st_mtime_ns}'.encode())
    skip = {'out', 'db', 'cohort_manifest', 'cohort_resume', 'cohort_prepare_only', 'marker_review', 'config', 'command'}
    digest.update(json.dumps({k: v for k, v in sorted(vars(args).items()) if k not in skip}, default=str, sort_keys=True).encode())
    return digest.hexdigest()


def _cohort_register_and_import(project_db, batches, batch_ids, report_dir: Path) -> dict:
    """Register isolates and replay MALDI/workbook/genome sidecars on a project DB copy."""
    from branchmanager.genome_16s_import import import_genome_16s
    from branchmanager.project_state import (
        import_maldi_identifications, import_partner_workbook,
        write_maldi_import_report, write_partner_workbook_import_report,
    )
    reports: dict[str, list[str]] = {'maldi': [], 'genome': [], 'workbook': []}
    for index, batch in enumerate(batches, start=1):
        if batch['partner_workbook']:
            imported = import_partner_workbook(
                project_db, batch['partner_workbook'], sheet_name=batch['partner_workbook_sheet'],
                dataset=batch['dataset'],
            )
            reports['workbook'].append(str(write_partner_workbook_import_report(
                report_dir / f'{index:02d}_{batch["dataset"]}_workbook_import.tsv', imported)))
    by_dataset: dict[str, list[tuple[str, str]]] = {}
    for sequence_id, dataset in batch_ids.items():
        existing = project_db.resolve_sequence_id(sequence_id)
        if existing:
            with project_db.connect() as conn:
                stored = conn.execute('SELECT sequence, dataset FROM sequences WHERE id=?', (existing,)).fetchone()
            if not stored:
                continue
            if str(stored[1] or '') in project_db.get_dataset_names_by_role('baseline'):
                raise ValueError(f'Partner isolate {sequence_id!r} resolves to a registered baseline')
            if not str(stored[0] or '').strip():
                with project_db.connect() as conn:
                    conn.execute('UPDATE sequences SET dataset=? WHERE id=?', (dataset, existing))
            continue
        by_dataset.setdefault(dataset, []).append((sequence_id, ''))
    for dataset, records in by_dataset.items():
        project_db.upsert_dataset_role(dataset, 'candidate', genomes_available=False)
        project_db.insert_sequences(records, dataset=dataset)
    for index, batch in enumerate(batches, start=1):
        if batch['maldi_file']:
            results = import_maldi_identifications(project_db, batch['maldi_file'], default_dataset=batch['dataset'])
            reports['maldi'].append(str(write_maldi_import_report(
                report_dir / f'{index:02d}_{batch["dataset"]}_maldi_import.tsv', results)))
    for index, batch in enumerate(batches, start=1):
        if batch['input_type'] == 'genome_16s':
            gdir = report_dir / f'{index:02d}_{batch["dataset"]}_genome_16s'
            import_genome_16s(
                project_db, batch['genome_dir'], gdir, genome_metadata=batch['genome_metadata'] or None,
                dataset=batch['dataset'], partner_id=batch['partner_id'],
                genome_id_isolate_id=batch['genome_id_isolate_id'],
            )
            reports['genome'].append(str(gdir / 'genome_16s_import_report.tsv'))
    return reports


def _cohort_copy_db(original_db: Path, target: Path) -> None:
    import sqlite3
    target.unlink(missing_ok=True)
    with sqlite3.connect(str(original_db)) as source, sqlite3.connect(str(target)) as dest:
        source.backup(dest)


def _cohort_maldi_member_ids(batch: dict, project_db=None) -> list[str]:
    """Return isolate IDs explicitly represented by a batch MALDI sidecar.

    MALDI-only submissions are cohort members even though they have no marker
    FASTA. Resolve partner-owned IDs against the project catalogue where
    possible; otherwise retain the supplied identifier for cohort registration.
    """
    path = batch.get('maldi_file')
    if not path:
        return []
    from branchmanager.project_state import _read_rows

    member_ids = []
    metadata = project_db.get_sequencing_metadata_for_ids() if project_db is not None else {}
    own_id_matches: dict[str, list[tuple[str, str]]] = {}
    for canonical_id, item in metadata.items():
        project_metadata = item.get('project_metadata') or {}
        own_id = str(project_metadata.get('partner_own_id') or project_metadata.get('partner_own_ids') or '').strip()
        partner = str(item.get('partner_id') or '').strip().casefold()
        if own_id and partner:
            own_id_matches.setdefault(own_id.casefold(), []).append((str(canonical_id), partner))

    partner_id = str(batch.get('partner_id') or '').strip().casefold()
    for row in _read_rows(path):
        explicit_id = str(
            row.get('project_id') or row.get('canonical_sequence_id')
            or row.get('branchmanager_id') or ''
        ).strip()
        source_id = str(
            explicit_id or row.get('sequence_id') or row.get('isolate_id')
            or row.get('sample_id') or row.get('id') or ''
        ).strip()
        if not source_id:
            continue
        if not explicit_id:
            matches = own_id_matches.get(source_id.casefold(), [])
            same_partner = [canonical for canonical, owner in matches if owner == partner_id]
            other_partner = [owner for _canonical, owner in matches if owner != partner_id]
            if len(set(same_partner)) == 1:
                source_id = same_partner[0]
            elif len(set(same_partner)) > 1 or other_partner:
                # The MALDI importer will report ambiguous/cross-partner IDs.
                # Do not create a second, incorrectly keyed isolate meanwhile.
                continue
        member_ids.append(source_id)
    return list(dict.fromkeys(member_ids))


def _cohort_prepare(args, root: Path, batches: list[dict]) -> Path:
    """Stage 1: onboarding, QC, review template and evidence manifest. No Hiring Panel, no publish."""
    import fcntl
    from branchmanager.onboarding import validate_submission, write_onboarding_outputs
    from branchmanager.utils.fasta import read_fasta, write_fasta

    prep_root = root / '00_cohort_preparation'
    prep_root.mkdir(parents=True, exist_ok=True)
    manual_read_selections = _cohort_manual_read_selections(getattr(args, 'marker_review', None))
    if manual_read_selections:
        print(
            f'[assistant-cohort] Applying {len(manual_read_selections)} reviewer-selected fallback read(s) '
            'where a valid consensus cannot be formed.'
        )
    manifest = RunManifest(prep_root, 'assistant_cohort_prepare')
    manifest.add_input(args.cohort_manifest, role='cohort_manifest')
    manifest.add_input(args.partner_metadata, role='cumulative_partner_catalogue')
    for batch in batches:
        for key in ('sample_map', 'marker_fasta', 'marker_qc', 'maldi_file', 'genome_metadata', 'gtdb_summary', 'partner_workbook'):
            if batch[key]:
                manifest.add_input(batch[key], role=f'{key}:{batch["dataset"]}')
        if batch['read_dir']:
            manifest.add_input(batch['read_dir'], role=f'raw_reads:{batch["dataset"]}')
        if batch['genome_dir']:
            manifest.add_input(batch['genome_dir'], role=f'genomic_16s_output:{batch["dataset"]}')
        if batch['gtdb_summary']:
            manifest.set_reference_identity(**{f'gtdb_summary_sha256:{batch["dataset"]}': sha256_file(batch['gtdb_summary'])})
    try:
        batch_ids: dict[str, str] = {}
        from branchmanager.db.interface import Database
        source_db = Database(str(args.db))
        results = []
        for index, batch in enumerate(batches, start=1):
            res = {'batch': batch, 'qc_rows': [], 'review_rows': [], 'passing_fasta': '', 'failed_fasta': '',
                   'failed_manifest': '', 'failed_read_manifest': ''}
            source = _COHORT_MARKER_SOURCE.get(batch['input_type'], '')
            if batch['input_type'] == 'sanger':
                onboard_dir = prep_root / f'{index:02d}_{batch["dataset"]}_onboarding'
                result = validate_submission(
                    batch['sample_map'], partner_metadata=args.partner_metadata,
                    read_dir=batch['read_dir'] or None, primers=args.primers or (),
                    expected_partner_id=batch['partner_id'], dataset=batch['dataset'],
                )
                outputs = write_onboarding_outputs(onboard_dir, result)
                manifest.add_output(outputs['report'], role=f"onboarding_report:{batch['dataset']}")
                if result['status'] != 'PASS':
                    raise RuntimeError(
                        f"Onboarding failed for {batch['partner_id']} / {batch['dataset']}; inspect {outputs['report']}"
                    )
                for row in result['normalised']:
                    sequence_id = str(row['sequence_id'])
                    if sequence_id in batch_ids:
                        raise ValueError(
                            f"Isolate {sequence_id!r} appears in multiple cohort batches "
                            f"({batch_ids[sequence_id]!r} and {batch['dataset']!r})"
                        )
                    batch_ids[sequence_id] = batch['dataset']
                batch_sequence_ids = {str(row['sequence_id']) for row in result['normalised']}
                batch_manual_read_selections = {
                    sid: read_id for sid, read_id in manual_read_selections.items()
                    if sid in batch_sequence_ids
                }
                trace_dir = prep_root / f'{index:02d}_{batch["dataset"]}_paper_trail'
                fingerprint = _cohort_batch_fingerprint(args, batch, batch_manual_read_selections)
                state_file = trace_dir / '.prepared.json'
                outputs_complete, outputs_problem = _cohort_paper_trail_outputs_complete(trace_dir)
                try:
                    fingerprint_matches = (
                        state_file.is_file()
                        and json.loads(state_file.read_text()).get('fingerprint') == fingerprint
                    )
                except (OSError, ValueError, json.JSONDecodeError):
                    fingerprint_matches = False
                reusable = (
                    fingerprint_matches
                    and (trace_dir / 'assembled.fasta').is_file()
                    and outputs_complete
                )
                if reusable:
                    print(f'[assistant-cohort] Reusing unchanged, complete Paper Trail output for {batch["dataset"]}')
                else:
                    if state_file.is_file() and not outputs_complete:
                        print(
                            f'[assistant-cohort] Rebuilding incomplete Paper Trail output for {batch["dataset"]}: '
                            f'{outputs_problem}'
                        )
                    trace_args = argparse.Namespace(**vars(args))
                    trace_args.command = 'paper-trail'
                    trace_args.input = []
                    trace_args.sample_map = outputs['read_map']
                    trace_args.out = str(trace_dir)
                    trace_args.read_dir = batch['read_dir'] or None
                    trace_args.screen_ref = args.ref
                    trace_args.screen_taxa = args.taxa
                    trace_args.mailroom_summary = None
                    trace_args.mailroom_status = 'PASS'
                    trace_args.assemble = True
                    trace_args.recursive = True
                    trace_args.selected_read_ids = batch_manual_read_selections
                    cmd_paper_trail(trace_args)
                    outputs_complete, outputs_problem = _cohort_paper_trail_outputs_complete(trace_dir)
                    if not outputs_complete:
                        raise RuntimeError(
                            f'Paper Trail did not produce a complete review hand-off for {batch["dataset"]}: '
                            f'{outputs_problem}. The cohort review template has not been generated.'
                        )
                    state_file.write_text(json.dumps({'fingerprint': fingerprint}))
                res['passing_fasta'] = str(trace_dir / 'assembled.fasta')
                res['failed_fasta'] = str(trace_dir / 'failed_qc_sequences' / 'failed_review_candidates.fasta')
                res['qc_rows'] = _cohort_read_rows(trace_dir / 'assembly_report.tsv')
                template = trace_dir / 'marker_review_template.tsv'
                res['review_rows'] = _cohort_read_rows(template) if template.is_file() else []
                failed_manifest = trace_dir / 'failed_qc_sequences' / 'failed_qc_manifest.tsv'
                failed_read_manifest = trace_dir / 'failed_qc_sequences' / 'failed_read_manifest.tsv'
                res['failed_manifest'] = str(failed_manifest) if failed_manifest.is_file() else ''
                res['failed_read_manifest'] = str(failed_read_manifest) if failed_read_manifest.is_file() else ''
            elif source:
                bdir = prep_root / f'{index:02d}_{batch["dataset"]}_marker_input'
                bdir.mkdir(parents=True, exist_ok=True)
                records = [(str(h).split()[0], str(s).upper()) for h, s in read_fasta(batch['marker_fasta'])]
                seen = set()
                for sequence_id, sequence in records:
                    if sequence_id in seen or sequence_id in batch_ids:
                        raise ValueError(f'Duplicate marker ID {sequence_id!r} in cohort batch {batch["dataset"]!r}')
                    if not sequence:
                        raise ValueError(f'Marker {sequence_id!r} in {batch["dataset"]!r} has an empty sequence')
                    seen.add(sequence_id)
                    batch_ids[sequence_id] = batch['dataset']
                qc_by_id = {}
                if batch['marker_qc']:
                    for row in _cohort_read_rows(Path(batch['marker_qc'])):
                        sid = _cohort_row_get(row, 'SequenceID', 'sequence_id', 'id')
                        if sid:
                            qc_by_id[sid] = row
                passing, failed = [], []
                for sequence_id, sequence in records:
                    row = qc_by_id.get(sequence_id)
                    if row is None:
                        qc_class, recommendation, reasons = 'QUALITY_UNVERIFIED', 'MANUAL_REVIEW', 'no_marker_qc_sidecar'
                        row = {}
                    else:
                        qc_class = (_cohort_row_get(row, 'QCClass', 'qc_class') or 'QUALITY_UNVERIFIED').upper()
                        recommendation = _cohort_row_get(row, 'Recommendation') or 'MANUAL_REVIEW'
                        reasons = _cohort_row_get(row, 'Reasons')
                    qc_row = dict(row)
                    qc_row.update({'SequenceID': sequence_id, 'QCClass': qc_class,
                                   'Recommendation': recommendation, 'Reasons': reasons,
                                   'OutputLength': len(sequence)})
                    res['qc_rows'].append(qc_row)
                    (failed if qc_class == 'FAIL_QC' else passing).append((sequence_id, sequence))
                    if qc_class == 'PASS_HIGH_CONFIDENCE' and recommendation != 'MANUAL_REVIEW':
                        continue

                    min_candidate_length = int(getattr(args, 'min_length', 800))
                    failed_candidate, n_percent = _cohort_failed_qc_candidate(sequence)
                    review_type = (
                        'FAILED_QC_REVIEW' if qc_class == 'FAIL_QC'
                        else 'UNVERIFIED_QC_REVIEW' if qc_class == 'QUALITY_UNVERIFIED' else 'WARNING_REVIEW'
                    )
                    # Every non-passing marker is listed for a common manual review.
                    # Failed markers with any non-empty candidate sequence can be
                    # explicitly approved by the reviewer, regardless of the QC
                    # threshold(s) failed. No candidate means no approval option.
                    eligible = failed_candidate if qc_class == 'FAIL_QC' else bool(sequence)
                    manual_acceptance_basis = (
                        'HUMAN_REVIEW_OVERRIDE'
                        if qc_class == 'FAIL_QC' and eligible else ''
                    )
                    manual_acceptance_reason = (
                        f'Candidate sequence is available ({len(sequence)} bp; {n_percent:.3f}% Ns). '
                        f'Automated QC class remains FAIL_QC. Recorded reason(s): {reasons}. '
                        'The reviewer may explicitly approve this marker regardless of which automated QC '
                        'threshold(s) failed. Inspect all read, chromatogram, sequence and taxonomy evidence; '
                        'a named reviewer and explanatory notes are mandatory. This is a human override, '
                        'not an automated pass.'
                        if manual_acceptance_basis else ''
                    )
                    res['review_rows'].append({
                        'sequence_id': sequence_id, 'review_type': review_type,
                        'eligible_for_manual_acceptance': 'yes' if eligible else 'no', 'qc_class': qc_class,
                        'qc_reasons': reasons, 'output_length': len(sequence), 'n_percent': f'{n_percent:.3f}',
                        'quality_status': 'PARTNER_SUPPLIED_QC' if row else 'NO_QC_PROVENANCE',
                        'manual_acceptance_basis': manual_acceptance_basis,
                        'manual_acceptance_reason': manual_acceptance_reason,
                        'minimum_acceptable_length': '',
                        'length_deficit_bp': max(0, min_candidate_length - len(sequence)),
                        'candidate_fasta': str(bdir / ('failed_markers.fasta' if qc_class == 'FAIL_QC' else 'passing_markers.fasta')),
                    })
                write_fasta(passing, str(bdir / 'passing_markers.fasta'))
                write_fasta(failed, str(bdir / 'failed_markers.fasta'))
                res['passing_fasta'] = str(bdir / 'passing_markers.fasta')
                res['failed_fasta'] = str(bdir / 'failed_markers.fasta')
            for qc_row in res['qc_rows']:
                qc_row['marker_source_type'] = source
                qc_row['partner_id'] = batch['partner_id']
                qc_row['cohort_dataset'] = batch['dataset']
            for review_row in res['review_rows']:
                review_row['marker_source_type'] = source
                review_row['partner_id'] = batch['partner_id']
                review_row['dataset'] = batch['dataset']
                allowed = _COHORT_ALLOWED.get(review_row.get('review_type', ''), '')
                if str(review_row.get('eligible_for_manual_acceptance', '')).lower() != 'yes':
                    allowed = 'REJECT|RESEQUENCE'
                review_row['allowed_decisions'] = allowed
            # A MALDI sidecar is also an explicit record of cohort membership.
            # Register these IDs even when the batch has no marker sequence;
            # they are not added to marker FASTA/QC or joint marker assessment.
            for sequence_id in _cohort_maldi_member_ids(batch, source_db):
                if sequence_id in batch_ids and batch_ids[sequence_id] != batch['dataset']:
                    raise ValueError(
                        f"Isolate {sequence_id!r} appears in multiple cohort batches "
                        f"({batch_ids[sequence_id]!r} and {batch['dataset']!r})"
                    )
                batch_ids[sequence_id] = batch['dataset']
            results.append(res)

        combined_records, used_ids, failed_records, source_by_id = [], set(), {}, {}
        for res in results:
            for fasta_key, bucket in (('passing_fasta', None), ('failed_fasta', failed_records)):
                path = res[fasta_key]
                if not path or not Path(path).is_file():
                    continue
                for sequence_id, sequence in read_fasta(path):
                    sequence_id = str(sequence_id).split()[0]
                    if bucket is None:
                        if sequence_id in used_ids:
                            raise ValueError(f'Cohort contains duplicate passing marker ID {sequence_id!r}')
                        used_ids.add(sequence_id)
                        combined_records.append((sequence_id, sequence))
                    else:
                        bucket[sequence_id] = sequence
        combined_fasta = prep_root / 'cohort_passing_markers.fasta'
        write_fasta(combined_records, str(combined_fasta))
        failed_read_rows, failed_read_failure_reasons = _cohort_attach_failed_read_evidence(results)
        failed_read_manifest_path = prep_root / 'cohort_failed_read_manifest.tsv'
        failed_read_fields = list(failed_read_rows[0]) if failed_read_rows else [
            'SequenceID', 'ReadID', 'SourceFile', 'QCClass', 'Recommendation', 'Status',
            'Reasons', 'RecoverySequenceLength', 'MeanQuality', 'ExpectedErrors', 'NPercent',
            'ProcessingMode', 'PartnerID', 'Dataset',
        ]
        _cohort_write_rows(failed_read_manifest_path, failed_read_fields, failed_read_rows)
        qc_rows = [row for res in results for row in res['qc_rows']]
        qc_fields = []
        for row in qc_rows:
            qc_fields.extend(k for k in row if k not in qc_fields and not str(k).startswith('_'))
        combined_qc = _cohort_write_rows(prep_root / 'cohort_marker_qc.tsv', qc_fields or ['SequenceID', 'QCClass'], qc_rows)

        review_rows = [row for res in results for row in res['review_rows']]
        for row in review_rows:
            allowed = _COHORT_ALLOWED.get(row.get('review_type', ''), '')
            if str(row.get('eligible_for_manual_acceptance', '')).lower() != 'yes':
                allowed = 'REJECT|RESEQUENCE'
            row['allowed_decisions'] = allowed
        template_path = prep_root / 'cohort_marker_review_template.tsv'
        review_decisions_source = getattr(args, 'marker_review', None)
        if not review_decisions_source:
            discovered = _cohort_discover_review_decisions(root)
            if discovered is not None:
                review_decisions_source = str(discovered)
                print(f'[assistant-cohort] Automatically discovered review decisions: {discovered}')
        restored_decisions = _cohort_restore_review_state(
            review_rows, template_path, review_decisions_source,
        )
        restored_read_selections = sum(
            str(row.get('read_selection_source') or '').upper() == 'MANUAL'
            and bool(str(row.get('selected_read_id') or '').strip())
            for row in review_rows
        )
        if review_decisions_source:
            manifest.add_input(review_decisions_source, role='previous_cohort_review_decisions')
        _cohort_write_rows(template_path, _COHORT_REVIEW_FIELDS, review_rows)
        reconciliation = _cohort_reconcile_review_decisions(
            Path(review_decisions_source).resolve() if review_decisions_source else None,
            template_path, prep_root,
        )
        manifest.add_output(prep_root / 'cohort_review_reconciliation.tsv', role='cohort_review_reconciliation_tsv')
        manifest.add_output(prep_root / 'cohort_review_reconciliation.json', role='cohort_review_reconciliation_json')
        if restored_decisions:
            print(f'[assistant-cohort] Restored {restored_decisions} existing manual review decision(s) into the regenerated template.')
        if restored_read_selections:
            print(
                f'[assistant-cohort] Preserved {restored_read_selections} manual fallback read selection(s) '
                'in the combined cohort review template.'
            )

        recoverable = [(sid, failed_records[sid]) for sid in sorted(failed_records)
                       if any(r['sequence_id'] == sid
                              and r.get('review_type') == 'FAILED_QC_REVIEW'
                              and str(r.get('eligible_for_manual_acceptance', '')).lower() == 'yes'
                              for r in review_rows)]
        recoverable_fasta = prep_root / 'cohort_recoverable_failed_markers.fasta'
        write_fasta(recoverable, str(recoverable_fasta))
        failed_manifests = [res['failed_manifest'] for res in results if res['failed_manifest']]
        failed_rows = _merge_tsv_files(failed_manifests, prep_root / 'cohort_failed_qc_manifest.tsv') if failed_manifests else []
        if not failed_manifests:
            (prep_root / 'cohort_failed_qc_manifest.tsv').write_text('SequenceID\tQCClass\tRecommendation\tStatus\tReasons\n')
        failure_reasons = {}
        for row in failed_rows:
            sid = str(row.get('SequenceID') or '').strip()
            if sid:
                failure_reasons[sid] = str(row.get('Reasons') or row.get('Status') or 'failed_qc')
        for row in qc_rows:
            if str(row.get('QCClass') or '').upper() == 'FAIL_QC' and row.get('SequenceID'):
                failure_reasons.setdefault(row['SequenceID'], str(row.get('Reasons') or 'failed_qc'))
        for sequence_id, read_detail in failed_read_failure_reasons.items():
            existing_reason = failure_reasons.get(sequence_id, 'failed_qc')
            if read_detail and read_detail not in existing_reason:
                failure_reasons[sequence_id] = f'{existing_reason}; failed read evidence: {read_detail}'

        review_ids = {r['sequence_id'] for r in review_rows}
        recoverable_ids = {sid for sid, _ in recoverable}
        evidence_rows = []
        for res in results:
            for row in res['qc_rows']:
                sid, qc_class = row['SequenceID'], str(row.get('QCClass') or '').upper()
                if qc_class == 'PASS_HIGH_CONFIDENCE':
                    status = 'INCLUDED_PASSING'
                elif qc_class == 'FAIL_QC':
                    if sid in recoverable_ids:
                        status = 'FAILED_RECOVERABLE_PENDING_REVIEW'
                    elif sid in review_ids:
                        status = 'FAILED_PENDING_REVIEW'
                    else:
                        status = 'FAILED_UNRECOVERABLE'
                elif sid in review_ids:
                    status = 'PENDING_REVIEW'
                else:
                    status = 'INCLUDED_UNREVIEWED'
                evidence_rows.append({
                    'sequence_id': sid, 'partner_id': res['batch']['partner_id'], 'dataset': res['batch']['dataset'],
                    'source_type': row['marker_source_type'], 'qc_class': qc_class, 'status': status,
                    'in_vsearch_fasta': 'yes' if sid in used_ids else 'no',
                    'failed_read_count': row.get('FailedReadCount', 0),
                    'failed_read_ids': row.get('FailedReadIDs', ''),
                    'failed_read_source_files': row.get('FailedReadSourceFiles', ''),
                    'read_failure_reasons': row.get('ReadFailureReasons', ''),
                    'read_evidence_status': row.get('ReadEvidenceStatus', 'NO_FAILED_READS_RECORDED'),
                })
        for res in results:
            if res['batch']['input_type'] == 'genome_16s':
                evidence_rows.append({
                    'sequence_id': '*', 'partner_id': res['batch']['partner_id'], 'dataset': res['batch']['dataset'],
                    'source_type': 'GENOME_BARRNAP', 'qc_class': 'GENOME_DERIVED', 'status': 'SUPPLEMENTARY_SECONDARY_POOL',
                    'in_vsearch_fasta': 'no',
                })
        evidence_manifest = _cohort_write_rows(
            prep_root / 'cohort_marker_evidence_manifest.tsv',
            ['sequence_id', 'partner_id', 'dataset', 'source_type', 'qc_class', 'status', 'in_vsearch_fasta',
             'failed_read_count', 'failed_read_ids', 'failed_read_source_files', 'read_failure_reasons',
             'read_evidence_status'], evidence_rows)
        manifest.add_output(failed_read_manifest_path, role='cohort_failed_read_manifest')
        failure_path = prep_root / 'cohort_qc_failures.tsv'
        _cohort_write_rows(failure_path, ['ID', 'Reasons'],
                           [{'ID': k, 'Reasons': v} for k, v in sorted(failure_reasons.items())])

        # Import sidecars on a scratch copy only to produce reports; the live DB is never touched here.
        original_db = Path(args.db).expanduser().resolve()
        sidecar_reports: dict[str, list[str]] = {'maldi': [], 'genome': [], 'workbook': []}
        if original_db.is_file() and any(b['maldi_file'] or b['genome_dir'] or b['partner_workbook'] for b in batches):
            scratch = prep_root / '.prepare_scratch.sqlite'
            with open(original_db.with_name(original_db.name + '.lock'), 'a+') as lock:
                fcntl.flock(lock.fileno(), fcntl.LOCK_SH)
                try:
                    _cohort_copy_db(original_db, scratch)
                finally:
                    fcntl.flock(lock.fileno(), fcntl.LOCK_UN)
            try:
                scratch_db = Database(str(scratch))
                scratch_db.initialise()
                sidecar_reports = _cohort_register_and_import(scratch_db, batches, batch_ids, prep_root)
            finally:
                scratch.unlink(missing_ok=True)
        for kind, name in (('maldi', 'cohort_maldi_import_report.tsv'), ('genome', 'cohort_genome_import_report.tsv')):
            if sidecar_reports[kind]:
                _merge_tsv_files(sidecar_reports[kind], prep_root / name)
            else:
                (prep_root / name).write_text('result\tdetail\nNOT_APPLICABLE\tno input of this kind in the cohort manifest\n')

        outputs = {
            'passing_markers': combined_fasta, 'marker_qc': combined_qc, 'review_template': template_path,
            'recoverable_failed': recoverable_fasta, 'evidence_manifest': evidence_manifest,
            'qc_failures': failure_path, 'maldi_report': prep_root / 'cohort_maldi_import_report.tsv',
            'genome_report': prep_root / 'cohort_genome_import_report.tsv',
        }
        for role, path in outputs.items():
            manifest.add_output(path, role=f'cohort_{role}')
        checksums = {name: sha256_file(path) for name, path in outputs.items() if name != 'review_template'}
        (prep_root / _COHORT_STATE_NAME).write_text(json.dumps({
            'batches': batches,
            'batch_ids': batch_ids,
            'checksums': {k: [str(outputs[k]), v] for k, v in checksums.items()},
            'marker_source_by_id': {r['SequenceID']: r['marker_source_type'] for r in qc_rows},
            'review_template_policy_version': _COHORT_REVIEW_TEMPLATE_POLICY_VERSION,
            'failed_qc_review_policy': {
                'manual_approval': 'REVIEWER_OVERRIDE_FOR_ANY_NONEMPTY_CANDIDATE',
                'minimum_length': int(getattr(args, 'min_length', 800)),
                'maximum_n_percent': float(getattr(args, 'max_n_percent', 5.0)),
                'minimum_mean_quality': float(getattr(args, 'min_mean_quality', 20.0)),
                'maximum_output_expected_errors': float(getattr(args, 'max_output_expected_errors', 5.0)),
                'maximum_conflict_density': float(getattr(args, 'max_conflict_density', 1.0)),
                'note': 'These are automated QC thresholds, not manual-approval eligibility gates. Any non-empty prepared candidate can be approved with reviewer identity and notes.',
            },
        }, indent=2, sort_keys=True))
        status = 'COMPLETE_WITH_WARNINGS' if review_rows or failure_reasons else 'COMPLETE'
        manifest.add_stage('cohort_prepare', status,
                           detail=f'{len(batches)} batch(es); {len(used_ids)} marker(s) for assessment; '
                                  f'{len(review_rows)} awaiting review; {len(failure_reasons)} QC failure(s)')
        manifest.finish(status)
        print(
            f'[assistant-cohort] PREPARE {status}: {len(batches)} batch(es), {len(batch_ids)} isolate(s), '
            f'{len(review_rows)} manual-review row(s).\n'
            f'  Review template: {template_path}\n'
            f'  Next: fill decisions, then run `branchmanager assistant --cohort-resume {root} --marker-review <decisions.tsv> ...`'
        )
    except BaseException as exc:
        manifest.finish('FAILED', error=exc)
        raise
    return prep_root
































































































































def _cohort_review_application_audit_rows(
    template_rows: list[dict],
    decisions: list[dict],
    passing_sequences: dict[str, str],
    failed_sequences: dict[str, str],
    included_ids: set[str],
    decisions_source: str = '',
) -> list[dict]:
    """Build a per-isolate audit of how validated human decisions were applied."""
    decided = {str(row.get('sequence_id') or ''): row for row in decisions}
    output = []
    for info in template_rows:
        sid = str(info.get('sequence_id') or '').strip()
        if not sid:
            continue
        decision = decided.get(sid, {})
        value = str(decision.get('decision') or '').upper()
        sequence = passing_sequences.get(sid) or failed_sequences.get(sid) or ''
        included = sid in included_ids
        if value == 'APPROVE_FAIL_QC' and included:
            status = 'INCLUDED_BY_MANUAL_FAILED_QC_OVERRIDE'
            reason = 'Non-empty failed-QC candidate included following validated reviewer approval; technical QC remains FAIL_QC'
        elif value == 'APPROVE' and included:
            status = 'INCLUDED_AFTER_MANUAL_APPROVAL'
            reason = 'Warning-level marker included following validated reviewer approval'
        elif value == 'APPROVE_UNVERIFIED' and included:
            status = 'INCLUDED_AFTER_MANUAL_UNVERIFIED_APPROVAL'
            reason = 'Marker without an automated QC sidecar included following validated reviewer approval'
        elif value == 'RESEQUENCE':
            status = 'EXCLUDED_RESEQUENCE'
            reason = 'Reviewer requested resequencing; marker excluded from joint assessment'
        elif value == 'REJECT':
            status = 'EXCLUDED_REJECTED'
            reason = 'Reviewer rejected the marker; marker excluded from joint assessment'
        elif included:
            status = 'INCLUDED_WITHOUT_MANUAL_REVIEW'
            reason = 'Marker entered the joint set without an individual manual-review decision'
        else:
            status = 'EXCLUDED_PENDING_REVIEW'
            reason = 'No valid approval decision was supplied for this review-required marker'
        output.append({
            'sequence_id': sid,
            'partner_id': info.get('partner_id', ''),
            'dataset': info.get('dataset', ''),
            'review_type': info.get('review_type', ''),
            'prepared_qc_class': info.get('qc_class', ''),
            'qc_reasons': info.get('qc_reasons', ''),
            'decision': value,
            'reviewer': decision.get('reviewer', ''),
            'reviewed_at': decision.get('reviewed_at', ''),
            'notes': decision.get('notes', ''),
            'candidate_available': 'YES' if sequence else 'NO',
            'candidate_length': len(sequence),
            'candidate_sha256': hashlib.sha256(sequence.encode('ascii', errors='replace')).hexdigest() if sequence else '',
            'included_in_joint_assessment': 'YES' if included else 'NO',
            'application_status': status,
            'application_reason': reason,
            'decision_source_file': decisions_source,
        })
    return output


def _rewrite_promoted_dashboard_links(dashboard: Path, assessment: Path) -> None:
    """Rebase assessment URLs in a dashboard copied to a new directory."""
    assessment_prefix = Path(os.path.relpath(assessment, dashboard.parent)).as_posix().rstrip('/') + '/'
    content = dashboard.read_text(encoding='utf-8')
    content = re.sub(r"(?<=[\"'])assessment/", assessment_prefix, content)
    dashboard.write_text(content, encoding='utf-8')


def _cohort_assess(args, root: Path) -> None:
    """Stage 2: validate decisions, build the joint marker set, assess once, publish after integrity checks."""
    import fcntl
    import hashlib
    import sqlite3
    from branchmanager.marker_evidence import record_review_decisions
    from branchmanager.partner_metadata import load_partner_sequencing_metadata
    from branchmanager.utils.fasta import read_fasta, write_fasta

    prep_root = root / '00_cohort_preparation'
    joint_root = root / '01_joint_assistant'
    state_path = prep_root / _COHORT_STATE_NAME
    if not state_path.is_file():
        raise SystemExit(f'[assistant-cohort] No completed preparation found in {prep_root}; run the prepare stage first.')
    state = json.loads(state_path.read_text())
    for name, (path, expected) in state['checksums'].items():
        if not Path(path).is_file() or sha256_file(path) != expected:
            raise SystemExit(
                f'[assistant-cohort] Preparation output {name} changed since it was prepared ({path}); '
                'rerun the prepare stage rather than resuming.'
            )
    batches, batch_ids = state['batches'], state['batch_ids']
    decisions_path = Path(args.marker_review).expanduser().resolve() if getattr(args, 'marker_review', None) else None
    decisions, errors = _cohort_validate_decisions(prep_root, decisions_path)
    if errors:
        raise SystemExit('[assistant-cohort] Invalid manual-review decision(s); nothing was changed:\n  ' + '\n  '.join(errors))

    manifest = RunManifest(root, 'assistant_cohort')
    manifest.add_input(prep_root / _COHORT_STATE_NAME, role='cohort_prepare_state')
    manifest.add_input(prep_root / 'cohort_marker_review_template.tsv', role='cohort_marker_review_template')
    if decisions_path:
        manifest.add_input(decisions_path, role='marker_review_decisions')
        history = root / 'review_history'
        history.mkdir(parents=True, exist_ok=True)
        digest = hashlib.sha256(decisions_path.read_bytes()).hexdigest()[:12]
        kept = history / f'{digest}_{decisions_path.name}'
        if not kept.exists():
            kept.write_bytes(decisions_path.read_bytes())
    approved_failed = {d['sequence_id'] for d in decisions if d['decision'] == 'APPROVE_FAIL_QC'}
    decided = {d['sequence_id']: d for d in decisions}

    # Warning-level and quality-unverified markers need an explicit approval before they are assessed.
    template_rows = {r['sequence_id']: r for r in _cohort_read_rows(prep_root / 'cohort_marker_review_template.tsv')
                     if r.get('sequence_id')}
    held_back = {}
    for sid, info in template_rows.items():
        if info.get('review_type') == 'FAILED_QC_REVIEW':
            continue
        decision = decided.get(sid, {}).get('decision', '')
        if decision not in {'APPROVE', 'APPROVE_UNVERIFIED'}:
            held_back[sid] = f'manual_review_{decision.lower() or "pending"}'
    records = [(str(h).split()[0], s) for h, s in read_fasta(str(prep_root / 'cohort_passing_markers.fasta'))
               if str(h).split()[0] not in held_back]
    failed_pool = {str(h).split()[0]: s for h, s in read_fasta(str(prep_root / 'cohort_recoverable_failed_markers.fasta'))}
    missing_approved_failed = sorted(approved_failed - set(failed_pool))
    if missing_approved_failed:
        raise SystemExit(
            '[assistant-cohort] Approved failed-QC marker(s) are missing from the prepared recoverable FASTA: '
            + ', '.join(missing_approved_failed)
            + '. No database changes were made; rerun PREPARE and review the regenerated template.'
        )
    present = {sid for sid, _ in records}
    for sid in sorted(approved_failed):
        if sid not in present:
            records.append((sid, failed_pool[sid]))
    joint_inputs = root / '01_joint_inputs'
    joint_inputs.mkdir(parents=True, exist_ok=True)
    joint_fasta = joint_inputs / 'cohort_joint_markers.fasta'
    write_fasta(records, str(joint_fasta))
    included = {sid for sid, _ in records}

    failure_rows = _cohort_read_rows(prep_root / 'cohort_qc_failures.tsv')
    failure_reasons = {r['ID']: r.get('Reasons', '') for r in failure_rows if r.get('ID') and r['ID'] not in included}
    failure_reasons.update({sid: reason for sid, reason in held_back.items() if sid not in included})
    failure_path = joint_inputs / 'cohort_qc_failures.tsv'
    _cohort_write_rows(failure_path, ['ID', 'Reasons'], [{'ID': k, 'Reasons': v} for k, v in sorted(failure_reasons.items())])
    qc_rows = _cohort_read_rows(prep_root / 'cohort_marker_qc.tsv')
    qc_fields = list(qc_rows[0].keys()) if qc_rows else ['SequenceID', 'QCClass']
    joint_qc = _cohort_write_rows(joint_inputs / 'cohort_joint_marker_qc.tsv', qc_fields,
                                  [r for r in qc_rows if r.get('SequenceID') in included])

    passing_pool = {
        str(h).split()[0]: str(sequence).upper()
        for h, sequence in read_fasta(str(prep_root / 'cohort_passing_markers.fasta'))
    }
    review_template_rows = _cohort_read_rows(prep_root / 'cohort_marker_review_template.tsv')
    review_audit_rows = _cohort_review_application_audit_rows(
        review_template_rows, decisions, passing_pool, failed_pool, included,
        str(decisions_path or ''),
    )
    review_audit_path = joint_inputs / 'cohort_review_application_audit.tsv'
    audit_fields = [
        'sequence_id', 'partner_id', 'dataset', 'review_type', 'prepared_qc_class',
        'qc_reasons', 'decision', 'reviewer', 'reviewed_at', 'notes',
        'candidate_available', 'candidate_length', 'candidate_sha256',
        'included_in_joint_assessment', 'application_status', 'application_reason',
        'decision_source_file',
    ]
    _cohort_write_rows(review_audit_path, audit_fields, review_audit_rows)

    original_db = Path(args.db).expanduser().resolve()
    if not original_db.is_file():
        raise SystemExit(f'[assistant-cohort] Project database does not exist: {original_db}')
    working_db = prep_root / '.assistant_cohort_project.sqlite'
    try:
        with open(original_db.with_name(original_db.name + '.lock'), 'a+') as lock:
            fcntl.flock(lock.fileno(), fcntl.LOCK_EX)
            try:
                _cohort_copy_db(original_db, working_db)
                project_db = Database(str(working_db))
                project_db.initialise()
                _cohort_register_and_import(project_db, batches, batch_ids, joint_inputs)
                if records:
                    joint_args = argparse.Namespace(**vars(args))
                    joint_args.cohort_manifest = None
                    joint_args.cohort_resume = None
                    joint_args.cohort_prepare_only = False
                    joint_args.command = 'assistant'
                    joint_args.sample_map = None
                    joint_args.pacbio_map = None
                    joint_args.fasta = str(joint_fasta)
                    joint_args.marker_qc = str(joint_qc)
                    joint_args.marker_source_type = 'SANGER_AB1'
                    joint_args.marker_review = str(decisions_path) if decisions_path else None
                    joint_args.partner_id = None
                    joint_args.cohort_qc_failures = str(failure_path)
                    joint_args.db = str(working_db)
                    joint_args.out = str(joint_root)
                    cmd_assistant(joint_args)
                else:
                    metadata_by_id = {r['source_id']: r for r in load_partner_sequencing_metadata(args.partner_metadata)}
                    for sequence_id, reason in failure_reasons.items():
                        row = metadata_by_id.get(sequence_id, {})
                        project_db.upsert_sequencing_metadata([{
                            'id': sequence_id, 'partner_id': row.get('partner_id') or sequence_id.split('_', 1)[0],
                            'dataset': batch_ids.get(sequence_id, args.dataset),
                            'selected_for_sequencing': row.get('selected_for_sequencing', False),
                            'selected_for_wgs': row.get('selected_for_wgs', False),
                            'source_id': sequence_id, 'source_file': args.partner_metadata,
                            'raw_selected_value': row.get('raw_selected_value', ''),
                            'raw_commitment_value': row.get('raw_commitment_value', ''),
                            'project_metadata': {
                                **(row.get('project_metadata') or {}),
                                **({'expected_taxon': row.get('expected_taxon')} if row.get('expected_taxon') else {}),
                                'expected_domain': row.get('expected_domain') or 'Bacteria',
                            },
                        }])
                        project_db.upsert_sequence_provenance([{
                            'sequence_id': sequence_id, 'marker_qc_class': 'FAIL_QC',
                            'marker_qc_recommendation': 'RESEQUENCE', 'marker_qc_reasons': reason,
                            'manual_review_status': 'NOT_REVIEWED', 'chimera_call': 'NOT_RUN',
                        }])
                        project_db.update_isolate_status(sequence_id, 'MARKER_QC_FAILED', detail=reason, source_file=str(failure_path))
                # Persist decisions for records that never entered the registry (rejected/unrescued failures).
                unrescued = [d for d in decisions if d['sequence_id'] not in included]
                if unrescued:
                    project_db.upsert_sequence_provenance([{
                        'sequence_id': d['sequence_id'], 'marker_qc_class': d['qc_class'] or 'FAIL_QC',
                        'marker_qc_recommendation': 'RESEQUENCE', 'marker_qc_reasons': failure_reasons.get(d['sequence_id'], ''),
                        'manual_review_status': 'REJECTED' if d['decision'] in {'REJECT', 'RESEQUENCE'} else 'NOT_REVIEWED',
                        'review_decision': d['decision'], 'reviewer': d['reviewer'], 'review_notes': d['notes'],
                        'reviewed_at': d['reviewed_at'], 'chimera_call': 'NOT_RUN',
                    } for d in unrescued])
                    record_review_decisions(project_db, unrescued, source_file=str(decisions_path or ''))
                with sqlite3.connect(str(working_db)) as conn:
                    check = conn.execute('PRAGMA integrity_check').fetchone()[0]
                if check != 'ok':
                    raise RuntimeError(f'cohort project database failed SQLite integrity_check: {check}')
                publish = original_db.with_name(original_db.name + '.publishing')
                publish.unlink(missing_ok=True)
                with sqlite3.connect(str(working_db)) as source, sqlite3.connect(str(publish)) as target:
                    source.backup(target)
                os.replace(publish, original_db)
                working_db.unlink(missing_ok=True)
            finally:
                fcntl.flock(lock.fileno(), fcntl.LOCK_UN)
        manifest.add_output(joint_fasta, role='cohort_joint_marker_fasta')
        manifest.add_output(joint_qc, role='cohort_joint_marker_qc')
        manifest.add_output(review_audit_path, role='cohort_review_application_audit')
        if records:
            manifest.add_output(joint_root / 'run_manifest.json', role='joint_assistant_manifest')
            manifest.add_output(joint_root / '03_performance_review_hiring_panel' / 'assessment' / 'selection_summary.tsv', role='joint_selection_summary')
            # Cohort assessment is run inside the joint Assistant subdirectory. In a
            # release context, publish its user-facing assessment artefacts into the
            # release-level folders as well, so downstream release tooling has a
            # stable location independent of the cohort implementation layout.
            nested_review = joint_root / '03_performance_review_hiring_panel'
            release_context = getattr(args, 'release_context', None)
            if release_context:
                release_dir = getattr(args, '_release_dir', None)
                release_manager = getattr(args, '_release_manager', None)
                if release_dir is None:
                    from branchmanager.release_manager import ReleaseManager
                    project_root_hint = None
                    config_hint = getattr(args, 'config', None)
                    if config_hint:
                        try:
                            project_root_hint = load_project_config(config_hint).get('project_directory')
                        except Exception:
                            pass
                    project_root_hint = project_root_hint or os.getcwd()
                    release_manager = ReleaseManager(project_root_hint)
                    release_dir = release_manager.resolve_release(str(release_context))
                nested_assessment = nested_review / 'assessment'
                release_assessment = release_dir / 'assessment'
                if nested_assessment.is_dir():
                    import shutil
                    shutil.copytree(nested_assessment, release_assessment, dirs_exist_ok=True)
                nested_dashboard = nested_review / 'performance_review_dashboard.html'
                if nested_dashboard.is_file():
                    release_dashboard = release_dir / 'dashboard'
                    release_dashboard.mkdir(parents=True, exist_ok=True)
                    promoted_dashboard = release_dashboard / nested_dashboard.name
                    shutil.copy2(nested_dashboard, promoted_dashboard)
                    _rewrite_promoted_dashboard_links(promoted_dashboard, release_assessment)
                # Only mark these stages complete when the promoted artefacts exist.
                if (release_assessment / 'sequence_assessment.tsv').is_file() and (release_assessment / 'selection_summary.tsv').is_file():
                    try:
                        release_manager.update_workflow_status(release_dir, 'assessment', 'COMPLETE', event='cohort_assessment_promoted', details={'source': str(nested_assessment)})
                        if (release_dir / 'dashboard' / nested_dashboard.name).is_file():
                            release_manager.update_workflow_status(release_dir, 'dashboard', 'COMPLETE', event='cohort_dashboard_promoted', details={'source': str(nested_dashboard)})
                    except Exception as promotion_error:
                        raise RuntimeError(f'Could not update release assessment/dashboard status after promotion: {promotion_error}')
        status = 'COMPLETE_WITH_WARNINGS' if failure_reasons else 'COMPLETE'
        manifest.add_stage('assistant_cohort', status,
                           detail=f'{len(batch_ids)} isolate(s), {len(records)} marker(s) assessed, '
                                  f'{len(approved_failed & included)} approved failed marker(s), {len(failure_reasons)} excluded')
        manifest.finish(status)
        print(f'[assistant-cohort] ASSESS {status}: {len(records)} marker(s) assessed jointly; {len(failure_reasons)} excluded.\n'
              f'  Review application audit: {review_audit_path}\n'
              f'  Cohort report: {manifest.json_path}')
    except BaseException as exc:
        manifest.finish('FAILED', error=exc)
        raise


def cmd_assistant_cohort(args):
    """Mixed-partner cohort Assistant: PREPARE, then REVIEW AND ASSESS (resume)."""
    # Emit Python's native traceback if a C extension or native dependency
    # terminates the process with SIGSEGV/SIGABRT. This is diagnostic only.
    import faulthandler
    import sys
    if not faulthandler.is_enabled():
        faulthandler.enable(file=sys.stderr, all_threads=True)
    logging.getLogger(__name__).info('[ASSISTANT][DIAG] faulthandler enabled for native-crash diagnostics')
    if getattr(args, 'cohort_resume', None):
        root = Path(args.cohort_resume).expanduser().resolve()
        return _cohort_assess(args, root)
    root = Path(args.out).expanduser().resolve()
    original_db = Path(args.db).expanduser().resolve()
    if not original_db.is_file():
        raise SystemExit(f'[assistant-cohort] Project database does not exist: {original_db}')
    batches = _read_assistant_cohort_manifest(args.cohort_manifest)
    _cohort_prepare(args, root, batches)
    if getattr(args, 'cohort_prepare_only', False):
        return None
    return _cohort_assess(args, root)


def cmd_assistant(args):
    """Run the Assistant workflow with explicit scientific stage boundaries."""
    if getattr(args, 'cohort_manifest', None) or getattr(args, 'cohort_resume', None):
        return cmd_assistant_cohort(args)
    from branchmanager.it_desk import run_it_desk_checks, write_it_desk_report

    root = Path(args.out).expanduser().resolve()
    root.mkdir(parents=True, exist_ok=True)
    manifest = RunManifest(root, 'assistant')
    for role, source in (
        ('sample_map', args.sample_map), ('marker_fasta', args.fasta), ('pacbio_map', args.pacbio_map),
        ('partner_metadata', args.partner_metadata), ('marker_qc', args.marker_qc),
        ('marker_review', args.marker_review),
        ('primary_reference', args.ref), ('reference_taxonomy', args.taxa),
        ('baseline_fasta', args.baseline_fasta), ('mwl', args.mwl),
        ('baseline_taxonomy', args.baseline_taxa_assignments),
        ('chimera_reference', args.chimera_ref),
    ):
        if source:
            manifest.add_input(source, role=role)
    for source in args.alt_ref or []:
        manifest.add_input(source, role='alternate_reference')
    for source in args.alt_taxa or []:
        if source:
            manifest.add_input(source, role='alternate_reference_taxonomy')
    try:
        it_desk_dir = root / '00_it_desk'
        checks = run_it_desk_checks(
            db_path=args.db,
            references=[args.ref, *(args.alt_ref or [])],
            output_dir=root,
            tree_method=args.tree_method,
        )
        it_desk_report = write_it_desk_report(it_desk_dir, checks)
        manifest.add_output(it_desk_report['tsv'], role='it_desk_report')
        if it_desk_report['status'] != 'PASS':
            raise RuntimeError(f'IT Desk checks failed; inspect {it_desk_report["tsv"]}')

        kinnex_dir = root / '01_pacbio_16s_import'
        kinnex_outputs = None
        if args.pacbio_map:
            from branchmanager.pipeline.kinnex import run_kinnex_import
            kinnex_outputs = run_kinnex_import(
                args.pacbio_map, kinnex_dir,
                min_read_length=args.pacbio_min_read_length, max_read_length=args.pacbio_max_read_length,
                min_mean_quality=args.pacbio_min_mean_quality,
                cluster_identity=args.pacbio_cluster_identity, min_reads=args.pacbio_min_reads,
                min_dominant_fraction=args.pacbio_min_dominant_fraction,
                library_prep=args.pacbio_library_prep,
                threads=args.pacbio_threads,
                strand=args.pacbio_vsearch_strand,
                query_cov=args.pacbio_vsearch_query_cov,
                maxaccepts=args.pacbio_vsearch_maxaccepts,
                maxrejects=args.pacbio_vsearch_maxrejects,
            )
            manifest.add_stage('pacbio_16s_import', 'COMPLETE', detail=f"{kinnex_outputs['accepted']}/{kinnex_outputs['total']} isolates accepted")

        onboarding_dir = root / '01_onboarding'
        onboarding_args = argparse.Namespace(
            sample_map=args.sample_map, fasta=kinnex_outputs['fasta'] if kinnex_outputs else args.fasta, partner_metadata=args.partner_metadata,
            read_dir=args.read_dir, primers=args.primers, partner_id=args.partner_id,
            dataset=args.dataset, out=str(onboarding_dir),
        )
        cmd_onboarding(onboarding_args)
        manifest.add_stage('onboarding', 'COMPLETE')

        paper_trail_dir = root / '02_paper_trail_merge_meeting'
        if args.sample_map:
            trace_args = argparse.Namespace(
                command='paper-trail', input=[], out=str(paper_trail_dir),
                sample_map=str(onboarding_dir / 'normalised_read_map.tsv'), primers=args.primers,
                primer_sequences=args.primer_sequences, trim_primers=args.trim_primers,
                min_quality=args.min_quality, min_length=args.min_length,
                min_read_length=args.min_read_length, min_mean_quality=args.min_mean_quality,
                mask_quality=args.mask_quality,
                max_read_expected_errors=args.max_read_expected_errors,
                max_output_expected_errors=args.max_output_expected_errors,
                warn_n_percent=args.warn_n_percent, max_n_percent=args.max_n_percent,
                warn_internal_low_quality_run=args.warn_internal_low_quality_run,
                max_internal_low_quality_run=args.max_internal_low_quality_run,
                secondary_peak_ratio=args.secondary_peak_ratio,
                max_mixed_peak_percent=args.max_mixed_peak_percent,
                mixed_peak_min_quality=args.mixed_peak_min_quality,
                max_conflict_density=args.max_conflict_density,
                max_ambiguous_overlap_conflicts_without_review=args.max_ambiguous_overlap_conflicts_without_review,
                quality_difference=args.quality_difference,
                allow_missing_quality=args.allow_missing_quality,
                min_overlap=args.min_overlap, min_overlap_identity=args.min_overlap_identity,
                screen_ref=args.ref, screen_taxa=args.taxa,
                threads=args.threads,
                max_report_image_height=args.max_report_image_height,
            )
            cmd_paper_trail(trace_args)
            marker_input = paper_trail_dir / 'assembled.fasta'
            marker_qc = paper_trail_dir / 'assembly_report.tsv'
            manifest.add_stage('paper_trail', 'COMPLETE')
            manifest.add_stage('merge_meeting', 'COMPLETE')
        elif kinnex_outputs:
            marker_input = onboarding_dir / 'normalised_input.fasta'
            marker_qc = Path(kinnex_outputs['marker_qc'])
            manifest.add_stage('paper_trail', 'SKIPPED', detail='Kinnex clustering replaced Sanger trace processing')
            manifest.add_stage('merge_meeting', 'SKIPPED', detail='Kinnex representative selected from dominant read cluster')
        else:
            if not args.marker_qc and not args.accept_unverified_marker_qc:
                raise RuntimeError(
                    'FASTA Assistant submissions require --marker-qc or the explicit '
                    '--accept-unverified-marker-qc audit flag'
                )
            marker_input = onboarding_dir / 'normalised_input.fasta'
            marker_qc = Path(args.marker_qc) if args.marker_qc else None
            manifest.add_stage('paper_trail', 'SKIPPED', detail='partner supplied FASTA')
            manifest.add_stage('merge_meeting', 'SKIPPED', detail='partner supplied FASTA')

        performance_review_dir = root / '03_performance_review_hiring_panel'
        performance_review_args = argparse.Namespace(
            command='performance-review', input=str(marker_input),
            partner_metadata=args.partner_metadata, db=args.db, dataset=args.dataset,
            out=str(performance_review_dir), ref=args.ref, taxa=args.taxa, ref_name=args.ref_name,
            alt_ref=args.alt_ref, alt_taxa=args.alt_taxa, alt_ref_name=args.alt_ref_name,
            main_ref=args.ref_name, baseline_fasta=args.baseline_fasta,
            baseline_dataset=args.baseline_dataset,
            baseline_tier=args.baseline_tier,
            baseline_taxa_assignments=args.baseline_taxa_assignments,
            baseline_skip_classify=False, baseline_colours=None, baseline_shorten_ids=False,
            novelty_baseline_datasets=[], mwl=args.mwl, mwl_sheet='MWL_V1', mwl_min_rank='p',
            taxa_assignments=None, previous_review=None, shorten_ids=False,
            min_len=800, max_n_percent=args.max_n_percent,
            sequence_domain=args.sequence_domain,
            phylum=None, target=None, force_rebuild=False, anchors=args.anchors,
            threads=args.threads, tree_method=args.tree_method,
            neighbourhood_format='png', pangenome_target=args.pangenome_target,
            candidate_set_size=args.candidate_set_size, user_colours=None,
            baseline_redundancy_identity=args.baseline_redundancy_identity,
            baseline_redundancy_min_query_coverage=args.baseline_redundancy_min_query_coverage,
            baseline_extension_min_identity=args.baseline_extension_min_identity,
            baseline_extension_min_query_coverage=args.baseline_extension_min_query_coverage,
            group_phyla=None, functional=None, draft_rumen_functions=False,
            marker_qc=str(marker_qc) if marker_qc else None,
            marker_review=args.marker_review,
            marker_source_type=(
                str(getattr(args, 'marker_source_type', 'auto') or 'auto').upper()
                if str(getattr(args, 'marker_source_type', 'auto') or 'auto').lower() != 'auto'
                else ('SANGER_AB1' if args.sample_map else 'PACBIO_HIFI' if args.pacbio_map else 'PARTNER_FASTA')
            ),
            accept_unverified_marker_qc=bool(args.accept_unverified_marker_qc),
            unverified_override_authorizer=getattr(args, 'unverified_override_authorizer', ''),
            unverified_override_reason=getattr(args, 'unverified_override_reason', ''),
            chimera_ref=args.chimera_ref or args.ref,
            skip_chimera_check=args.skip_chimera_check, collapse=False,
        )
        cmd_performance_review(performance_review_args)
        manifest.add_stage('performance_review', 'COMPLETE')
        manifest.add_stage('hiring_panel', 'COMPLETE')
        for role, path in (
            ('marker_fasta', marker_input),
            ('performance_review_dashboard', performance_review_dir / 'performance_review_dashboard.html'),
            ('selection_summary', performance_review_dir / 'assessment' / 'selection_summary.tsv'),
            ('sequencing_sets', performance_review_dir / 'assessment' / 'sequencing_sets.tsv'),
            ('pangenome_hierarchy', performance_review_dir / 'assessment' / 'pangenome_hierarchy.tsv'),
        ):
            manifest.add_output(path, role=role)
        missing = manifest.verify_required_outputs()
        if missing:
            raise RuntimeError('Assistant workflow outputs missing: ' + ', '.join(missing))
        manifest.finish('COMPLETE')
    except BaseException as exc:
        manifest.finish('FAILED', error=exc)
        raise
    print(
        '[assistant] Onboarding through Hiring Panel complete.\n'
        f'  Decision dashboard: {performance_review_dir / "performance_review_dashboard.html"}\n'
        f'  Sequencing sets  : {performance_review_dir / "assessment" / "sequencing_sets.tsv"}\n'
        f'  Pangenome ranks  : {performance_review_dir / "assessment" / "pangenome_hierarchy.tsv"}'
    )


