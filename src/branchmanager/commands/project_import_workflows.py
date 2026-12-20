"""Production CLI workflow implementations extracted from cli_core.

The shared namespace is populated by cli_core after all workflow modules are
loaded. This preserves the existing workflow contracts while allowing the
CLI entrypoint to remain an orchestration layer.
"""

from __future__ import annotations

def cmd_onboarding(args):
    from branchmanager.onboarding import validate_submission, write_onboarding_outputs
    from branchmanager.pipeline.paper_trail import DEFAULT_PRIMERS

    manifest = RunManifest(args.out, 'onboarding')
    sample_map = getattr(args, 'sample_map', None)
    fasta = getattr(args, 'fasta', None)
    manifest.add_input(sample_map or fasta, role='sample_map' if sample_map else 'marker_fasta')
    if args.partner_metadata:
        manifest.add_input(args.partner_metadata, role='partner_metadata')
    try:
        result = validate_submission(
            sample_map,
            fasta=fasta,
            partner_metadata=args.partner_metadata,
            read_dir=args.read_dir,
            primers=args.primers or DEFAULT_PRIMERS,
            expected_partner_id=getattr(args, 'partner_id', None),
            dataset=getattr(args, 'dataset', None),
        )
        outputs = write_onboarding_outputs(args.out, result)
        for role, path in outputs.items():
            manifest.add_output(path, role=role)
        manifest.add_stage('onboarding', result['status'], detail=f"{result['isolates']} isolates; {result['errors']} errors")
        manifest.finish('COMPLETE' if result['status'] == 'PASS' else 'FAILED')
    except Exception as exc:
        manifest.finish('FAILED', error=exc)
        raise
    print(
        f"[onboarding] {result['status']}: {result['isolates']} isolate(s), "
        f"input={result['input_type']}, {result['read_files']} read file(s), {result['errors']} error(s).\n"
        f"  Normalised map : {outputs['normalised']}\n"
        f"  Validation     : {outputs['report']}"
        + (f"\n  Normalised FASTA: {outputs['fasta']}" if outputs.get('fasta') else '')
    )
    if result['status'] != 'PASS':
        raise SystemExit(2)


def cmd_pacbio_16s_import(args):
    from branchmanager.pipeline.kinnex import run_kinnex_import

    manifest = RunManifest(args.out, 'pacbio-16s-import')
    manifest.add_input(args.pacbio_map, role='pacbio_fastq_map')
    try:
        outputs = run_kinnex_import(
            args.pacbio_map, args.out, min_read_length=args.min_read_length,
            max_read_length=args.max_read_length, min_mean_quality=args.min_mean_quality,
            cluster_identity=args.cluster_identity, min_reads=args.min_reads,
            min_dominant_fraction=args.min_dominant_fraction, library_prep=args.library_prep,
            threads=args.threads, strand=args.vsearch_strand,
            query_cov=args.vsearch_query_cov, maxaccepts=args.vsearch_maxaccepts,
            maxrejects=args.vsearch_maxrejects,
        )
        for role in ('fasta', 'marker_qc', 'report', 'read_qc'):
            manifest.add_output(outputs[role], role=f'pacbio_{role}')
        manifest.add_stage('pacbio_16s_import', 'COMPLETE', detail=f"{outputs['accepted']}/{outputs['total']} isolates accepted")
        manifest.finish('COMPLETE')
    except Exception as exc:
        manifest.finish('FAILED', error=exc)
        raise
    print(f"[pacbio-16s-import] {outputs['accepted']}/{outputs['total']} isolate(s) accepted.\n"
          f"  Representatives : {outputs['fasta']}\n  Marker QC       : {outputs['marker_qc']}\n  QC report       : {outputs['report']}")


def _cmd_project_import(args, *, genomes: bool):
    import fcntl
    import sqlite3
    from branchmanager.project_state import import_genome_results, import_status_updates, write_import_report

    workflow = 'records_update' if genomes else 'status_meeting'
    manifest = RunManifest(args.out, workflow)
    manifest.add_input(args.input, role='genome_results' if genomes else 'status_updates')
    original = Path(args.db).expanduser().resolve()
    if not original.is_file():
        raise SystemExit(f'[records-update] Project database does not exist: {original}')
    manifest.add_input(original, role='project_database_before')
    staged_path = Path(args.out).resolve() / f'.{workflow}_project.sqlite'
    lock_path = original.with_name(original.name + '.lock')
    with open(lock_path, 'a+') as lock_handle:
        fcntl.flock(lock_handle.fileno(), fcntl.LOCK_EX)
        try:
            staged_path.unlink(missing_ok=True)
            with sqlite3.connect(str(original)) as source, sqlite3.connect(str(staged_path)) as target:
                source.backup(target)
            db = Database(str(staged_path))
            db.initialise()
            rows = import_genome_results(
                db, args.input,
                min_completeness=float(getattr(args, 'min_completeness', 90.0)),
                max_contamination=float(getattr(args, 'max_contamination', 5.0)),
            ) if genomes else import_status_updates(db, args.input)
            report_name = 'records_update_report.tsv' if genomes else 'status_meeting_report.tsv'
            report = write_import_report(Path(args.out) / report_name, rows)
            manifest.add_output(report, role='import_report')
            rejected = sum(row.get('result') == 'REJECTED' for row in rows)
            manifest.add_stage(workflow, 'COMPLETE' if rejected == 0 else 'COMPLETE_WITH_WARNINGS', detail=f'{len(rows) - rejected} imported; {rejected} rejected')
            manifest.finish('COMPLETE' if rejected == 0 else 'COMPLETE_WITH_WARNINGS')
            db.record_project_run(
                f'{workflow.replace("_", "-")}:{manifest.data["started_at"]}', workflow, manifest.data['status'],
                manifest_path=str(manifest.json_path), started_at=manifest.data['started_at'],
                completed_at=manifest.data['completed_at'],
            )
            publish_tmp = original.with_name(original.name + '.publishing')
            publish_tmp.unlink(missing_ok=True)
            with sqlite3.connect(str(staged_path)) as source, sqlite3.connect(str(publish_tmp)) as target:
                source.backup(target)
                if target.execute('PRAGMA integrity_check').fetchone()[0] != 'ok':
                    raise RuntimeError('staged Records Update database failed integrity_check')
            os.replace(publish_tmp, original)
            staged_path.unlink(missing_ok=True)
        except BaseException as exc:
            manifest.finish('FAILED', error=exc)
            raise
        finally:
            fcntl.flock(lock_handle.fileno(), fcntl.LOCK_UN)
    command_label = 'records-update' if genomes else 'status-meeting'
    print(f'[{command_label}] {len(rows) - rejected} row(s) imported; {rejected} rejected.\n  Report: {report}')


def cmd_continue_project(args):
    """Create an immutable project version, reconcile new evidence, reassess, and publish."""
    import fcntl
    import shutil
    import sqlite3
    from datetime import datetime, timezone
    from branchmanager.continuation import (
        backup_sqlite, create_version_dir, copy_assessment_snapshot, sha256_file,
        latest_performance_review_manifest, inherit_performance_review_args,
        export_candidate_marker_fasta, write_version_manifest,
    )
    from branchmanager.project_state import (
        import_partner_catalogue, write_partner_catalogue_import_report,
        import_partner_workbook, write_partner_workbook_import_report,
    )
    from branchmanager.genome_evidence_import import import_precomputed_genome_results
    from branchmanager.utils.fasta import read_fasta



    original = Path(args.db).expanduser().resolve()
    if not original.is_file():
        raise SystemExit(f'[continue-project] Project database does not exist: {original}')
    if (getattr(args, 'marker_qc', None) or getattr(args, 'marker_review', None)) and not getattr(args, 'marker_fasta', None):
        raise SystemExit('[continue-project] --marker-qc and --marker-review require --marker-fasta.')
    version_root = Path(args.version_root).expanduser().resolve() if args.version_root else original.parent / f'{original.stem}_versions'
    version_dir = create_version_dir(version_root)
    started_at = datetime.now(timezone.utc).replace(microsecond=0).isoformat()
    old_db_snapshot = backup_sqlite(original, version_dir / 'previous_project.sqlite')
    previous_manifest = latest_performance_review_manifest(original)
    previous_assessment_copy = copy_assessment_snapshot(previous_manifest, version_dir)
    continuation_dir = version_dir / 'continuation'
    continuation_dir.mkdir(parents=True, exist_ok=True)
    assessment_dir = version_dir / 'assessment'
    marker_update_dir = version_dir / 'marker_update_assessment'
    staged_db = version_dir / '.staged_project.sqlite'
    lock_path = original.with_name(original.name + '.lock')
    manifest = RunManifest(continuation_dir, 'continue_project')
    for source, role in (
        (original, 'project_database_before'),
        (args.partner_catalogue, 'cumulative_partner_catalogue'),
        (args.genome_results, 'precomputed_genome_results'),
        (getattr(args, 'partner_workbook', None), 'partner_metadata_workbook_or_csv'),
        (getattr(args, 'marker_fasta', None), 'incoming_marker_fasta'),
        (getattr(args, 'marker_qc', None), 'incoming_marker_qc'),
        (getattr(args, 'marker_review', None), 'incoming_marker_review'),
        (getattr(args, 'taxa_assignments', None), 'incoming_taxonomy_assignments'),
    ):
        if source:
            manifest.add_input(source, role=role)
    manifest.add_output(old_db_snapshot, role='immutable_previous_database_snapshot')
    if previous_assessment_copy:
        manifest.add_output(previous_assessment_copy, role='immutable_previous_assessment_snapshot')

    def _review_namespace(input_fasta, outdir, database_path, dataset, *, incoming=False):
        if previous_manifest:
            recovered, _old_data = inherit_performance_review_args(previous_manifest)
        else:
            from branchmanager.cli.parser import build_parser
            required_ref = getattr(args, 'ref', None)
            if not required_ref:
                raise RuntimeError(
                    'No previous Performance Review manifest was found. Supply --ref to initialise continuation assessment settings.'
                )
            recovered = build_parser().parse_args([
                'performance-review', '--input', str(input_fasta), '--db', str(database_path),
                '--out', str(outdir), '--dataset', str(dataset), '--ref', str(required_ref),
            ])
        recovered.db = str(database_path)
        recovered.input = str(input_fasta)
        recovered.out = str(outdir)
        recovered.dataset = str(dataset)
        recovered.partner_metadata = str(args.partner_catalogue)
        recovered.command = 'performance-review'
        recovered.marker_source_type = getattr(args, 'marker_source_type', 'auto') if incoming else 'PARTNER_FASTA'
        recovered.marker_qc = getattr(args, 'marker_qc', None) if incoming else None
        recovered.marker_review = getattr(args, 'marker_review', None) if incoming else None
        recovered.taxa_assignments = getattr(args, 'taxa_assignments', None) if incoming else None
        recovered.replacement_policy = getattr(args, 'replacement_policy', 'prompt') if incoming else 'decline'
        recovered.previous_review = str(previous_assessment_copy or getattr(recovered, 'previous_review', '') or '')
        # Explicit overrides take precedence over recovered historical settings.
        for attr in ('ref', 'taxa', 'main_ref', 'mwl', 'mwl_sheet', 'threads',
                     'baseline_fasta', 'baseline_taxa_assignments', 'chimera_ref', 'anchors',
                     'sequence_domain'):
            value = getattr(args, attr, None)
            if value is not None:
                setattr(recovered, attr, value)
        if getattr(args, 'ref', None) and not getattr(args, 'taxa', None):
            # A changed primary reference must not silently reuse the old taxonomy table.
            recovered.taxa = None
            recovered.taxa_assignments = None
        if getattr(args, 'alt_ref', None) is not None:
            recovered.alt_ref = args.alt_ref
            recovered.alt_taxa = args.alt_taxa or []
            recovered.alt_ref_name = args.alt_ref_name or []
        elif getattr(args, 'alt_taxa', None) is not None or getattr(args, 'alt_ref_name', None) is not None:
            raise RuntimeError('--alt-taxa and --alt-ref-name overrides must be supplied with --alt-ref so positional reference pairing remains consistent.')
        recovered.accept_unverified_marker_qc = bool(getattr(args, 'accept_unverified_marker_qc', False)) if incoming else False
        recovered.unverified_override_authorizer = getattr(args, 'unverified_override_authorizer', '') if incoming else ''
        recovered.unverified_override_reason = getattr(args, 'unverified_override_reason', '') if incoming else ''
        if incoming and recovered.accept_unverified_marker_qc:
            if not str(recovered.unverified_override_authorizer or '').strip() or not str(recovered.unverified_override_reason or '').strip():
                raise RuntimeError('--accept-unverified-marker-qc requires --unverified-override-authorizer and --unverified-override-reason.')
        if not getattr(recovered, 'ref', None) or not Path(str(recovered.ref)).is_file():
            raise RuntimeError(
                f'Primary reference FASTA is missing or unavailable ({getattr(recovered, "ref", None)!r}). '
                'Supply a valid --ref path.'
            )
        for path_attr in ('taxa', 'mwl', 'baseline_fasta', 'baseline_taxa_assignments', 'chimera_ref', 'anchors'):
            value = getattr(recovered, path_attr, None)
            if value and not Path(str(value)).is_file():
                if path_attr in {'taxa', 'mwl', 'baseline_fasta', 'baseline_taxa_assignments', 'chimera_ref', 'anchors'}:
                    raise RuntimeError(
                        f'Inherited Performance Review input is unavailable: {path_attr}={value!r}. '
                        f'Override it with the corresponding continue-project option or update the source files.'
                    )
        return recovered


    # The previous Performance Review settings are recoverable from the run manifest
    # and its recorded command line; missing historical files are surfaced rather
    # than silently changing the scientific configuration.
    previous_manifest = previous_manifest
    with open(lock_path, 'a+') as lock_handle:
        fcntl.flock(lock_handle.fileno(), fcntl.LOCK_EX)
        try:
            staged_db.unlink(missing_ok=True)
            current_locked_snapshot = version_dir / '.current_locked_check.sqlite'
            backup_sqlite(original, current_locked_snapshot)
            if sha256_file(current_locked_snapshot) != sha256_file(old_db_snapshot):
                raise RuntimeError(
                    'The project database changed after the pre-continuation snapshot was created. '
                    'No changes were published; rerun continue-project to create a consistent version.'
                )
            backup_sqlite(old_db_snapshot, staged_db)
            current_locked_snapshot.unlink(missing_ok=True)
            db = Database(str(staged_db))
            db.initialise()
            manifest.add_stage('data_reconciliation', 'RUNNING', detail='cumulative genome registration/evidence, catalogue and partner metadata')
            # Import genome results first: this file owns genome-only isolate
            # registration and places genuinely new genome records in the
            # continuation genome collection. The cumulative catalogue then
            # enriches those same records without changing their dataset.
            genome_summary = import_precomputed_genome_results(
                db, args.genome_results,
                dataset=getattr(args, 'genome_results_dataset', 'RumenGateway_Genome_Only_Continuation'),
                dry_run=False,
            )
            catalogue_rows = import_partner_catalogue(db, args.partner_catalogue)
            catalogue_report = write_partner_catalogue_import_report(
                continuation_dir / 'partner_catalogue_continue_report.tsv', catalogue_rows,
            )
            manifest.add_output(catalogue_report, role='partner_catalogue_reconciliation_report')
            workbook_rows = []
            if args.partner_workbook:
                workbook_rows = import_partner_workbook(
                    db, args.partner_workbook, sheet_name=args.partner_workbook_sheet,
                    dataset=args.partner_workbook_dataset,
                )
                workbook_report = write_partner_workbook_import_report(
                    continuation_dir / 'partner_workbook_continue_report.tsv', workbook_rows,
                )
                manifest.add_output(workbook_report, role='partner_workbook_import_report')
            manifest.add_stage('data_reconciliation', 'COMPLETE', detail='cumulative genome registration/evidence and catalogue metadata reconciled')

            # If new marker sequences were supplied, process them through the existing
            # Performance Review marker/QC/resequencing pathway first. A subsequent full
            # cumulative review is then run over the active markers in the DB.
            marker_ingest_summary = None
            if args.marker_fasta:
                incoming_records = list(read_fasta(args.marker_fasta))
                if not incoming_records:
                    raise RuntimeError('--marker-fasta was supplied but contains no FASTA records.')
                ingest_args = _review_namespace(
                    args.marker_fasta, marker_update_dir, staged_db, args.marker_dataset, incoming=True,
                )
                ingest_args.replacement_policy = args.replacement_policy
                manifest.add_stage('incoming_marker_review', 'RUNNING', detail=f'{len(incoming_records)} incoming marker record(s)')
                cmd_performance_review(ingest_args)
                marker_ingest_summary = {
                    'records_supplied': len(incoming_records),
                    'assessment_directory': str(marker_update_dir),
                    'replacement_policy': args.replacement_policy,
                }
                manifest.add_stage('incoming_marker_review', 'COMPLETE', detail='incoming markers QC-checked and reconciled')

            cumulative_fasta = export_candidate_marker_fasta(db, version_dir / 'cumulative_candidate_markers.fasta')
            manifest.add_output(cumulative_fasta, role='cumulative_marker_fasta_for_assessment')
            assessment_args = _review_namespace(
                cumulative_fasta, assessment_dir, staged_db,
                f'Continue_{version_dir.name}', incoming=False,
            )
            assessment_args.replacement_policy = 'decline'
            manifest.add_stage('cumulative_assessment', 'RUNNING', detail='full project reassessment using cumulative active candidate markers')
            cmd_performance_review(assessment_args)
            manifest.add_stage('cumulative_assessment', 'COMPLETE', detail='full cumulative Performance Review completed')

            with sqlite3.connect(str(staged_db)) as conn:
                integrity = conn.execute('PRAGMA integrity_check').fetchone()[0]
            if integrity != 'ok':
                raise RuntimeError(f'Continued staged database failed SQLite integrity_check: {integrity}')
            final_db_snapshot = backup_sqlite(staged_db, version_dir / 'project.sqlite')
            manifest.add_output(final_db_snapshot, role='versioned_project_database')
            assessment_required = [
                assessment_dir / 'assessment' / 'sequence_assessment.tsv',
                assessment_dir / 'assessment' / 'selection_summary.tsv',
                assessment_dir / 'assessment' / 'novelty_metrics.tsv',
                assessment_dir / 'assessment' / 'pangenome_hierarchy.tsv',
                assessment_dir / 'performance_review_dashboard.html',
            ]
            missing_assessment_outputs = [str(path) for path in assessment_required if not path.is_file()]
            if missing_assessment_outputs:
                raise RuntimeError('Cumulative assessment did not produce required outputs: ' + '; '.join(missing_assessment_outputs))

            summary = {
                'version': version_dir.name,
                'previous_version_database': str(old_db_snapshot),
                'new_version_database': str(final_db_snapshot),
                'partner_catalogue_rows': len(catalogue_rows),
                'catalogue_inserted': sum(row.get('result') == 'INSERTED' for row in catalogue_rows),
                'catalogue_updated': sum(row.get('result') == 'UPDATED' for row in catalogue_rows),
                'partner_workbook_rows': len(workbook_rows),
                'genome_results': genome_summary,
                'incoming_marker_review': marker_ingest_summary,
                'assessment': 'COMPLETE',
                'dry_run': bool(args.dry_run),
                'database_integrity': integrity,
            }
            summary_path = continuation_dir / 'continue_project_summary.json'
            summary_path.write_text(json.dumps(summary, indent=2, sort_keys=True) + '\n', encoding='utf-8')
            manifest.add_output(summary_path, role='continue_project_summary')
            manifest.add_stage('validation', 'COMPLETE', detail='required assessment outputs and SQLite integrity validated')
            manifest.finish('COMPLETE')
            db.record_project_run(
                f'continue-project:{version_dir.name}', 'continue_project', 'COMPLETE',
                manifest_path=str(manifest.json_path), started_at=manifest.data['started_at'],
                completed_at=manifest.data['completed_at'],
            )

            # Publication is deferred until the version and requested outputs are written.
            requested_out = Path(args.out).expanduser().resolve() / version_dir.name
            requested_out.mkdir(parents=True, exist_ok=True)
            for report_name in ('partner_catalogue_continue_report.tsv', 'partner_workbook_continue_report.tsv', 'continue_project_summary.json'):
                source_report = continuation_dir / report_name
                if source_report.is_file():
                    shutil.copy2(source_report, requested_out / report_name)
            # Provide principal assessment outputs in -o for convenience; the
            # version directory retains the complete, immutable assessment tree.
            for relative in (
                Path('assessment/sequence_assessment.tsv'),
                Path('assessment/selection_summary.tsv'),
                Path('assessment/novelty_metrics.tsv'),
                Path('assessment/pangenome_hierarchy.tsv'),
                Path('assessment/sequencing_sets.tsv'),
                Path('assessment/genome_collection_assessment.tsv'),
                Path('performance_review_dashboard.html'),
            ):
                source_report = assessment_dir / relative
                if source_report.is_file():
                    target_report = requested_out / relative
                    target_report.parent.mkdir(parents=True, exist_ok=True)
                    shutil.copy2(source_report, target_report)
            if marker_update_dir.is_dir():
                shutil.copytree(marker_update_dir, requested_out / 'marker_update_assessment', dirs_exist_ok=True)
            # Record convenience copies in the continuation run manifest as well.
            for output_path in (
                requested_out / 'partner_catalogue_continue_report.tsv',
                requested_out / 'partner_workbook_continue_report.tsv',
                requested_out / 'continue_project_summary.json',
                requested_out / 'assessment' / 'sequence_assessment.tsv',
                requested_out / 'assessment' / 'selection_summary.tsv',
                requested_out / 'assessment' / 'novelty_metrics.tsv',
                requested_out / 'assessment' / 'pangenome_hierarchy.tsv',
                requested_out / 'assessment' / 'sequencing_sets.tsv',
                requested_out / 'assessment' / 'genome_collection_assessment.tsv',
                requested_out / 'performance_review_dashboard.html',
            ):
                if output_path.is_file():
                    manifest.add_output(output_path, role='convenience_output', required=False)
            version_manifest = {
                'schema_version': 1,
                'version': version_dir.name,
                'created_at': started_at,
                'status': 'READY_TO_PUBLISH' if not args.dry_run else 'DRY_RUN_COMPLETE',
                'published': False,
                'database_path': str(original),
                'output_directory': str(requested_out),
                'previous_database_snapshot': str(old_db_snapshot),
                'new_database_snapshot': str(final_db_snapshot),
                'previous_performance_review_manifest': str(previous_manifest or ''),
                'previous_assessment_snapshot': str(previous_assessment_copy or ''),
                'continuation_inputs': {
                    'partner_catalogue': str(Path(args.partner_catalogue).resolve()),
                    'genome_results': str(Path(args.genome_results).resolve()),
                    'partner_workbook': str(Path(args.partner_workbook).resolve()) if args.partner_workbook else '',
                    'marker_fasta': str(Path(args.marker_fasta).resolve()) if args.marker_fasta else '',
                    'marker_qc': str(Path(args.marker_qc).resolve()) if args.marker_qc else '',
                    'marker_review': str(Path(args.marker_review).resolve()) if args.marker_review else '',
                },
                'summary': summary,
            }
            write_version_manifest(version_dir / 'version_manifest.json', version_manifest)
            manifest.add_output(version_dir / 'version_manifest.json', role='version_manifest')
            if (continuation_dir / 'run_manifest.json').is_file():
                try:
                    shutil.copy2(continuation_dir / 'run_manifest.json', requested_out / 'run_manifest.json')
                except OSError as copy_error:
                    logging.getLogger(__name__).warning('[continue-project] Run manifest copy failed: %s', copy_error)
            # All assessments, snapshots, reports, and manifests are ready. Publish
            # the staged database atomically as the final project-state operation.
            if not args.dry_run:
                publish_tmp = original.with_name(original.name + '.publishing')
                publish_tmp.unlink(missing_ok=True)
                backup_sqlite(staged_db, publish_tmp)
                os.replace(publish_tmp, original)
                version_manifest['status'] = 'COMPLETE'
                version_manifest['published'] = True
                try:
                    latest_payload = {'version': version_dir.name, 'database': str(original), 'published_at': started_at}
                    latest_tmp = version_root / '.latest.json.tmp'
                    latest_tmp.write_text(json.dumps(latest_payload, indent=2) + '\n', encoding='utf-8')
                    os.replace(latest_tmp, version_root / 'latest.json')
                    write_version_manifest(version_dir / 'version_manifest.json', version_manifest)
                    manifest.add_output(version_dir / 'version_manifest.json', role='version_manifest')
                    manifest.add_output(original, role='published_project_database')
                    shutil.copy2(continuation_dir / 'run_manifest.json', requested_out / 'run_manifest.json')
                except Exception as update_error:
                    logging.getLogger(__name__).warning(
                        '[continue-project] DB published; latest pointer or version manifest update failed: %s',
                        update_error,
                    )
            print(json.dumps(summary, indent=2))
        except BaseException as exc:
            # Keep the failed version directory for diagnostics; original DB is untouched.
            manifest.finish('FAILED', error=exc)
            failure_payload = {
                'schema_version': 1, 'version': version_dir.name, 'created_at': started_at,
                'status': 'FAILED', 'published': False, 'database_path': str(original),
                'previous_database_snapshot': str(old_db_snapshot),
                'error': f'{type(exc).__name__}: {exc}',
            }
            write_version_manifest(version_dir / 'version_manifest.json', failure_payload)
            raise
        finally:
            staged_db.unlink(missing_ok=True)
            fcntl.flock(lock_handle.fileno(), fcntl.LOCK_UN)


def cmd_add_external_genomes(args):
    """Add genome evidence acquired outside BranchManager's selection cycle."""
    import fcntl
    import sqlite3
    from branchmanager.project_state import import_external_genomes, write_import_report

    root = Path(args.out).expanduser().resolve()
    root.mkdir(parents=True, exist_ok=True)
    manifest = RunManifest(root, 'external_genome_import')
    manifest.add_input(args.input, role='external_genomes')
    if args.marker_fasta:
        manifest.add_input(args.marker_fasta, role='optional_marker_sequences')
    original = Path(args.db).expanduser().resolve()
    if not original.is_file():
        raise SystemExit(f'[external-genomes] Project database does not exist: {original}')
    staged = root / '.external_genomes_project.sqlite'
    with open(original.with_name(original.name + '.lock'), 'a+') as lock:
        fcntl.flock(lock.fileno(), fcntl.LOCK_EX)
        try:
            staged.unlink(missing_ok=True)
            with sqlite3.connect(str(original)) as source, sqlite3.connect(str(staged)) as target:
                source.backup(target)
            db = Database(str(staged))
            db.initialise()
            results = import_external_genomes(
                db, args.input, marker_fasta=args.marker_fasta,
                default_dataset=args.dataset, default_tier=args.baseline_tier,
            )
            report = write_import_report(root / 'external_genome_import_report.tsv', results)
            manifest.add_output(report, role='import_report')
            rejected = sum(row.get('result') == 'REJECTED' for row in results)
            manifest.add_stage('external_genome_import', 'COMPLETE' if rejected == 0 else 'COMPLETE_WITH_WARNINGS',
                               detail=f'{len(results) - rejected} imported; {rejected} rejected')
            manifest.finish('COMPLETE' if rejected == 0 else 'COMPLETE_WITH_WARNINGS')
            db.record_project_run(
                f'external-genome-import:{manifest.data["started_at"]}', 'external_genome_import',
                manifest.data['status'], manifest_path=str(manifest.json_path),
                started_at=manifest.data['started_at'], completed_at=manifest.data['completed_at'],
            )
            publish = original.with_name(original.name + '.publishing')
            publish.unlink(missing_ok=True)
            with sqlite3.connect(str(staged)) as source, sqlite3.connect(str(publish)) as target:
                source.backup(target)
            os.replace(publish, original)
            staged.unlink(missing_ok=True)
            manifest.add_output(original, role='project_database')
        except BaseException as exc:
            manifest.finish('FAILED', error=exc)
            raise
        finally:
            fcntl.flock(lock.fileno(), fcntl.LOCK_UN)
    print(f'[external-genomes] {len(results) - rejected} genome(s) imported; {rejected} rejected.\n  Report: {report}')


def cmd_add_maldi_identifications(args):
    """Register markerless partner isolates with source-labeled MALDI context."""
    import fcntl
    import sqlite3
    from branchmanager.project_state import import_maldi_identifications, write_maldi_import_report

    root = Path(args.out).expanduser().resolve()
    root.mkdir(parents=True, exist_ok=True)
    manifest = RunManifest(root, 'maldi_identification_import')
    manifest.add_input(args.input, role='maldi_identifications')
    original = Path(args.db).expanduser().resolve()
    if not original.is_file():
        raise SystemExit(f'[maldi-identifications] Project database does not exist: {original}')
    staged = root / '.maldi_identifications_project.sqlite'
    with open(original.with_name(original.name + '.lock'), 'a+') as lock:
        fcntl.flock(lock.fileno(), fcntl.LOCK_EX)
        try:
            staged.unlink(missing_ok=True)
            with sqlite3.connect(str(original)) as source, sqlite3.connect(str(staged)) as target:
                source.backup(target)
            db = Database(str(staged))
            db.initialise()
            results = import_maldi_identifications(
                db, args.input, default_dataset=args.dataset,
            )
            report = write_maldi_import_report(root / 'maldi_identification_import_report.tsv', results)
            manifest.add_output(report, role='import_report')
            rejected = sum(row.get('result') == 'REJECTED' for row in results)
            imported = sum(row.get('result') == 'IMPORTED' for row in results)
            manifest.add_stage(
                'maldi_identification_import',
                'COMPLETE' if rejected == 0 else 'COMPLETE_WITH_WARNINGS',
                detail=f'{imported} imported; {rejected} rejected',
            )
            manifest.finish('COMPLETE' if rejected == 0 else 'COMPLETE_WITH_WARNINGS')
            db.record_project_run(
                f'maldi-identification-import:{manifest.data["started_at"]}',
                'maldi_identification_import', manifest.data['status'],
                manifest_path=str(manifest.json_path), started_at=manifest.data['started_at'],
                completed_at=manifest.data['completed_at'],
            )
            publish = original.with_name(original.name + '.publishing')
            publish.unlink(missing_ok=True)
            with sqlite3.connect(str(staged)) as source, sqlite3.connect(str(publish)) as target:
                source.backup(target)
            os.replace(publish, original)
            staged.unlink(missing_ok=True)
            manifest.add_output(original, role='project_database')
        except BaseException as exc:
            manifest.finish('FAILED', error=exc)
            raise
        finally:
            fcntl.flock(lock.fileno(), fcntl.LOCK_UN)
    print(f'[maldi-identifications] {imported} identification(s) imported; {rejected} rejected.\n  Report: {report}')


def cmd_import_maldi_spectra(args):
    """Parse Bruker spectra and produce an exact, auditable isolate mapping."""
    from branchmanager.maldi import (
        parse_bruker_xml, resolve_analyte_mappings,
        write_mapping_report, write_peak_report,
    )
    from branchmanager.partner_metadata import load_partner_workbook_rows

    database_path = Path(args.db).expanduser().resolve()
    if not database_path.is_file():
        raise SystemExit(f'[maldi-spectra] Project database does not exist: {database_path}')
    workbook_rows = []
    for metadata_input in args.metadata_workbook:
        workbook_path = Path(metadata_input).expanduser().resolve()
        if not workbook_path.is_file():
            raise SystemExit(f'[maldi-spectra] Partner metadata file does not exist: {workbook_path}')
        source_rows = load_partner_workbook_rows(workbook_path, sheet_name=args.sheet)
        for workbook_row in source_rows:
            workbook_row.setdefault('project_metadata', {})['partner_workbook_source'] = str(workbook_path)
        workbook_rows.extend(source_rows)

    output_dir = Path(args.out).expanduser().resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    db = Database(str(database_path))
    parsed_runs = [parse_bruker_xml(path) for path in args.xml]
    analytes = [analyte for run in parsed_runs for analyte in run['analytes']]
    mappings = resolve_analyte_mappings(analytes, workbook_rows, db)
    mapping_path = write_mapping_report(output_dir / 'maldi_mapping_report.tsv', mappings)
    peaks_path = write_peak_report(output_dir / 'maldi_peaks.tsv', parsed_runs)

    counts = {}
    for row in mappings:
        counts[row['mapping_status']] = counts.get(row['mapping_status'], 0) + 1
    print(
        f"[maldi-spectra] Parsed {len(parsed_runs)} run(s), {len(analytes)} analyte(s), "
        f"{sum(row['peak_count'] for row in analytes)} peak(s). "
        f"Mapping: {counts}.\n  Mapping report: {mapping_path}\n  Peak report: {peaks_path}"
    )
    print('[maldi-spectra] No project database records were changed.')

def cmd_import_partner_workbook(args):
    """Import isolate metadata and MALDI observations from a partner XLSM."""
    import fcntl
    import sqlite3
    from branchmanager.project_state import (
        import_partner_workbook, write_partner_workbook_import_report,
        import_genome_only_partner_workbook, write_genome_only_partner_import_report,
    )

    root = Path(args.out).expanduser().resolve()
    root.mkdir(parents=True, exist_ok=True)
    manifest = RunManifest(root, 'partner_workbook_import')
    manifest.add_input(args.input, role='partner_metadata_workbook')
    original = Path(args.db).expanduser().resolve()
    if not original.is_file():
        raise SystemExit(f'[partner-workbook] Project database does not exist: {original}')
    staged = root / '.partner_workbook_project.sqlite'
    with open(original.with_name(original.name + '.lock'), 'a+') as lock:
        fcntl.flock(lock.fileno(), fcntl.LOCK_EX)
        try:
            staged.unlink(missing_ok=True)
            with sqlite3.connect(str(original)) as source, sqlite3.connect(str(staged)) as target:
                source.backup(target)
            db = Database(str(staged))
            db.initialise()
            if args.genome_only:
                results = import_genome_only_partner_workbook(
                    db, args.input, sheet_name=args.sheet, dataset=args.dataset,
                )
                report = write_genome_only_partner_import_report(
                    root / 'genome_only_partner_import_report.tsv', results,
                )
                inserted = sum(row.get('result') == 'INSERTED' for row in results)
                conflicts = sum(row.get('result') == 'CONFLICT' for row in results)
                rejected = sum(row.get('result') == 'REJECTED' for row in results)
                mode_label = 'genome-only partner registration'
                detail = (f'{len(results)} isolate row(s); {inserted} new isolate(s); '
                          f'{conflicts} conflict(s); {rejected} rejected')
            else:
                results = import_partner_workbook(
                    db, args.input, sheet_name=args.sheet, dataset=args.dataset,
                )
                report = write_partner_workbook_import_report(
                    root / 'partner_workbook_import_report.tsv', results,
                )
                inserted = sum(row.get('metadata_result') == 'INSERTED_ISOLATE' for row in results)
                maldi_imported = sum(row.get('maldi_result') == 'SOFT_TAXON_CONTEXT_IMPORTED' for row in results)
                needs_review = sum(row.get('maldi_result') in {
                    'MALDI_RESULT_NEEDS_REVIEW', 'MALDI_SELECTED_NO_RESULT',
                    'MALDI_FIELDS_WITHOUT_SELECTION',
                } for row in results)
                conflicts = 0
                rejected = 0
                mode_label = 'partner workbook import'
                detail = (f'{len(results)} isolate rows; {inserted} inserted; '
                          f'{maldi_imported} MALDI context records; {needs_review} MALDI row(s) need review')
            manifest.add_output(report, role='partner_workbook_import_report')
            status = 'COMPLETE_WITH_WARNINGS' if conflicts or rejected or (not args.genome_only and needs_review) else 'COMPLETE'
            manifest.add_stage(mode_label, status, detail=detail)
            manifest.finish(status)
            db.record_project_run(
                f'partner-workbook-import:{manifest.data["started_at"]}',
                'partner_workbook_import', status,
                manifest_path=str(manifest.json_path), started_at=manifest.data['started_at'],
                completed_at=manifest.data['completed_at'],
            )
            publish = original.with_name(original.name + '.publishing')
            publish.unlink(missing_ok=True)
            with sqlite3.connect(str(staged)) as source, sqlite3.connect(str(publish)) as target:
                source.backup(target)
                if target.execute('PRAGMA integrity_check').fetchone()[0] != 'ok':
                    raise RuntimeError('partner-workbook staged database failed integrity_check')
            os.replace(publish, original)
            staged.unlink(missing_ok=True)
            manifest.add_output(original, role='project_database')
        except BaseException as exc:
            manifest.finish('FAILED', error=exc)
            raise
        finally:
            fcntl.flock(lock.fileno(), fcntl.LOCK_UN)
    if args.genome_only:
        print(
            f'[partner-workbook] {len(results)} row(s); {inserted} new genome-only isolate(s); '
            f'{conflicts} conflict(s); {rejected} rejected.\n  Report: {report}'
        )
    else:
        print(
            f'[partner-workbook] {len(results)} isolate row(s); {inserted} inserted; '
            f'{maldi_imported} soft MALDI context record(s); {needs_review} need review.\n'
            f'  Report: {report}'
        )


def cmd_exit_interview(args):
    """Preview or atomically apply an audited sequence withdrawal."""
    import fcntl
    import sqlite3
    from branchmanager.personnel import (
        load_exit_requests, write_departing_fasta, write_exit_interview_report,
    )

    output = Path(args.out).expanduser().resolve()
    output.mkdir(parents=True, exist_ok=True)
    original = Path(args.db).expanduser().resolve()
    if not original.is_file():
        raise SystemExit(f'[exit-interview] Project database does not exist: {original}')
    requests = load_exit_requests(
        args.sequence_id, input_path=args.input, default_reason=args.reason,
    )
    manifest = RunManifest(output, 'exit_interview')
    manifest.add_input(original, role='project_database_before')
    if args.input:
        manifest.add_input(args.input, role='exit_interview_requests')

    if not args.apply:
        db = Database(str(original))
        rows = db.plan_sequence_removals(
            requests,
            allow_baseline=bool(args.allow_baseline),
            allow_genome_records=bool(args.allow_genome_records),
        )
        report = write_exit_interview_report(output / 'exit_interview_plan.tsv', rows)
        manifest.add_output(report, role='exit_interview_plan')
        ready = sum(row.get('status') == 'READY' for row in rows)
        blocked = len(rows) - ready
        status = 'COMPLETE' if blocked == 0 else 'COMPLETE_WITH_WARNINGS'
        manifest.add_stage('exit_interview', status, detail=f'{ready} ready; {blocked} blocked')
        manifest.finish(status)
        print(
            f'[exit-interview] Preview only: {ready} sequence(s) ready; {blocked} blocked.\n'
            f'  Plan: {report}\n'
            '  Review the plan, then repeat the command with --apply.'
        )
        return

    staged_path = output / '.exit_interview_project.sqlite'
    lock_path = original.with_name(original.name + '.lock')
    blocked_rows = []
    report = ''
    removed_count = 0
    with open(lock_path, 'a+') as lock_handle:
        fcntl.flock(lock_handle.fileno(), fcntl.LOCK_EX)
        try:
            staged_path.unlink(missing_ok=True)
            with sqlite3.connect(str(original)) as source, sqlite3.connect(str(staged_path)) as target:
                source.backup(target)
            db = Database(str(staged_path))
            db.initialise()
            rows = db.plan_sequence_removals(
                requests,
                allow_baseline=bool(args.allow_baseline),
                allow_genome_records=bool(args.allow_genome_records),
            )
            blocked_rows = [row for row in rows if row.get('status') != 'READY']
            if blocked_rows:
                report = write_exit_interview_report(output / 'exit_interview_plan.tsv', rows)
                manifest.add_output(report, role='exit_interview_plan')
                manifest.add_stage(
                    'exit_interview', 'COMPLETE_WITH_WARNINGS',
                    detail=f'0 removed; {len(blocked_rows)} blocked',
                )
                manifest.finish('COMPLETE_WITH_WARNINGS')
            else:
                archive = write_departing_fasta(output / 'departing_sequences.fasta', rows)
                manifest.add_output(archive, role='departing_sequences')
                if args.backup:
                    backup = output / 'project_before_exit_interview.sqlite'
                    backup.unlink(missing_ok=True)
                    with sqlite3.connect(str(original)) as source, sqlite3.connect(str(backup)) as target:
                        source.backup(target)
                    manifest.add_output(backup, role='project_database_backup')
                db.apply_sequence_removals(
                    rows, source_request=str(Path(args.input).resolve()) if args.input else 'command_line',
                )
                report = write_exit_interview_report(output / 'exit_interview_report.tsv', rows)
                manifest.add_output(report, role='exit_interview_report')
                with db.connect() as conn:
                    integrity = conn.execute('PRAGMA integrity_check').fetchone()[0]
                    remaining = conn.execute(
                        'SELECT COUNT(*) FROM sequences WHERE id IN ('
                        + ','.join('?' for _ in rows) + ')',
                        tuple(row['sequence_id'] for row in rows),
                    ).fetchone()[0]
                if integrity != 'ok':
                    raise RuntimeError(f'staged Exit Interview database failed integrity_check: {integrity}')
                if remaining:
                    raise RuntimeError(f'{remaining} planned sequence(s) remained after Exit Interview')
                removed_count = len(rows)
                manifest.add_stage('exit_interview', 'COMPLETE', detail=f'{removed_count} removed')
                manifest.finish('COMPLETE')
                db.record_project_run(
                    f'exit-interview:{manifest.data["started_at"]}', 'exit_interview', 'COMPLETE',
                    manifest_path=str(manifest.json_path), started_at=manifest.data['started_at'],
                    completed_at=manifest.data['completed_at'],
                )
                publish_tmp = original.with_name(original.name + '.publishing')
                publish_tmp.unlink(missing_ok=True)
                with sqlite3.connect(str(staged_path)) as source, sqlite3.connect(str(publish_tmp)) as target:
                    source.backup(target)
                    if target.execute('PRAGMA integrity_check').fetchone()[0] != 'ok':
                        raise RuntimeError('published Exit Interview database failed integrity_check')
                os.replace(publish_tmp, original)
                staged_path.unlink(missing_ok=True)
        except BaseException as exc:
            if not blocked_rows:
                manifest.finish('FAILED', error=exc)
            raise
        finally:
            staged_path.unlink(missing_ok=True)
            fcntl.flock(lock_handle.fileno(), fcntl.LOCK_UN)
    if blocked_rows:
        print(
            f'[exit-interview] No changes applied; {len(blocked_rows)} request(s) are blocked.\n'
            f'  Plan: {report}'
        )
        raise SystemExit(2)
    print(
        f'[exit-interview] Removed {removed_count} sequence(s) from active project state.\n'
        f'  Audit report: {report}\n'
        f'  Recovery FASTA: {output / "departing_sequences.fasta"}'
    )


def cmd_marker_evidence_migrate(args):
    """Create the v1 marker-evidence registry, conservatively backfill legacy rows, and report."""
    import json
    import shutil
    from branchmanager.marker_evidence import (
        ensure_marker_evidence_schema, backfill_legacy_marker_evidence,
        sync_registry_with_sequences, marker_evidence_migration_report,
    )
    source = Path(args.db).expanduser().resolve()
    output = Path(args.out).expanduser().resolve()
    output.mkdir(parents=True, exist_ok=True)
    if source.is_file():
        backup = output / (source.name + '.pre_marker_evidence_migration.bak')
        if not backup.exists():
            shutil.copy2(source, backup)
    db = Database(args.db)
    db.initialise()
    ensure_marker_evidence_schema(db)
    counts = backfill_legacy_marker_evidence(db, force=bool(args.force))
    counts['synced_from_sequences'] = sync_registry_with_sequences(db)
    report = output / 'marker_evidence_backfill.tsv'
    with open(report, 'w') as handle:
        handle.write('Category\tCount\n')
        for key, value in counts.items():
            handle.write(f'{key}\t{value}\n')
    summary = marker_evidence_migration_report(db)
    (output / 'marker_evidence_migration_report.json').write_text(json.dumps(summary, indent=2, sort_keys=True, default=str))
    with open(output / 'marker_evidence_migration_report.tsv', 'w') as handle:
        handle.write('Category\tCount\n')
        for key, value in summary.items():
            if isinstance(value, dict):
                for k2, v2 in value.items():
                    handle.write(f'{key}:{k2}\t{v2}\n')
            else:
                handle.write(f'{key}\t{value}\n')
    print(f'[marker-evidence-migrate] Evidence registry ready. Report: {report}')


def _run_on_staged_database(args, label, work):
    """Run ``work(db, root, manifest)`` on a staged DB copy; publish only after integrity_check."""
    import fcntl
    import sqlite3

    root = Path(args.out).expanduser().resolve()
    root.mkdir(parents=True, exist_ok=True)
    original = Path(args.db).expanduser().resolve()
    if not original.is_file():
        raise SystemExit(f'[{label}] Project database does not exist: {original}')
    manifest = RunManifest(root, label.replace('-', '_'))
    staged = root / f'.{label}_project.sqlite'
    with open(original.with_name(original.name + '.lock'), 'a+') as lock:
        fcntl.flock(lock.fileno(), fcntl.LOCK_EX)
        try:
            staged.unlink(missing_ok=True)
            with sqlite3.connect(str(original)) as src, sqlite3.connect(str(staged)) as dst:
                src.backup(dst)
            db = Database(str(staged))
            db.initialise()
            result = work(db, root, manifest)
            with sqlite3.connect(str(staged)) as conn:
                check = conn.execute('PRAGMA integrity_check').fetchone()[0]
            if check != 'ok':
                raise RuntimeError(f'Staged database failed integrity_check: {check}')
            if not getattr(args, 'dry_run', False):
                publish = original.with_name(original.name + '.publishing')
                publish.unlink(missing_ok=True)
                with sqlite3.connect(str(staged)) as src, sqlite3.connect(str(publish)) as dst:
                    src.backup(dst)
                os.replace(publish, original)
            staged.unlink(missing_ok=True)
            manifest.finish('COMPLETE')
            return result
        except BaseException as exc:
            manifest.finish('FAILED', error=exc)
            raise
        finally:
            fcntl.flock(lock.fileno(), fcntl.LOCK_UN)


def cmd_import_genome_results(args):
    from branchmanager.genome_evidence_import import (
        import_precomputed_genome_results, write_genome_evidence_report,
    )

    def work(db, root, manifest):
        manifest.add_input(args.results_tsv, role='precomputed_genome_results_and_registration')
        result = import_precomputed_genome_results(
            db, args.results_tsv, dataset=args.dataset, dry_run=args.dry_run,
        )
        audit_rows = result.pop('registration_report', [])
        report_path = write_genome_evidence_report(
            root / 'genome_results_registration_and_import_report.tsv', audit_rows,
        )
        summary_path = root / 'genome_results_import_summary.json'
        summary_path.write_text(json.dumps(result, indent=2) + '\n', encoding='utf-8')
        manifest.add_output(report_path, role='genome_results_registration_and_import_report')
        manifest.add_output(summary_path, role='genome_results_import_summary')
        manifest.add_stage(
            'genome_only_registration_and_evidence_import', 'COMPLETE',
            detail=(f"{result['records']} genome record(s): {result['newly_registered']} new isolate(s), "
                    f"{result['existing_updated']} existing isolate(s) updated; "
                    f"{result['qc_pass']} QC pass, {result['qc_fail']} QC fail, {result['qc_unknown']} unknown"),
        )
        return result

    result = _run_on_staged_database(args, 'import-genome-results', work)
    print(json.dumps(result, indent=2))


def cmd_import_genome_evidence(args):
    from branchmanager.genome_evidence_import import (
        import_partner_genome_evidence, write_genome_evidence_report,
    )

    def work(db, root, manifest):
        for path, role in (
            (args.workbook, 'partner_workbook'),
            (args.gtdbtk, 'gtdbtk_summary'), (args.checkm2, 'checkm2_quality_report'),
        ):
            manifest.add_input(path, role=role)
        genome_dir = Path(args.genome_dir).expanduser().resolve()
        for fasta in sorted(genome_dir.iterdir()):
            if fasta.is_file() and re.search(r'\.(?:fa|fna|fasta)(?:\.gz)?$', fasta.name, re.I):
                manifest.add_input(fasta, role='genome_fasta')
        rows = import_partner_genome_evidence(
            db, workbook=args.workbook, genome_dir=args.genome_dir,
            gtdbtk=args.gtdbtk, checkm2=args.checkm2, dataset=args.dataset,
            sheet_name=args.sheet, min_completeness=args.min_completeness,
            max_contamination=args.max_contamination,
            gtdbtk_version=args.gtdbtk_version, checkm2_version=args.checkm2_version,
            dry_run=args.dry_run,
        )
        report = write_genome_evidence_report(root / 'genome_evidence_import_report.tsv', rows)
        manifest.add_output(report, role='genome_evidence_import_report')
        imported = sum(r.get('result') in {'IMPORTED', 'DRY_RUN_READY'} for r in rows)
        incomplete = sum(r.get('result') == 'INCOMPLETE' for r in rows)
        manifest.add_stage('partner_genome_evidence_import', 'COMPLETE_WITH_WARNINGS' if incomplete else 'COMPLETE',
                           detail=f'{imported} genome(s) ready/imported; {incomplete} incomplete')
        return rows

    rows = _run_on_staged_database(args, 'import-genome-evidence', work)
    imported = sum(r.get('result') in {'IMPORTED', 'DRY_RUN_READY'} for r in rows)
    incomplete = sum(r.get('result') == 'INCOMPLETE' for r in rows)
    print(f'[import-genome-evidence] {imported} genome(s) ready/imported; {incomplete} incomplete. '
          f"Report: {Path(args.out).expanduser().resolve() / 'genome_evidence_import_report.tsv'}")


def cmd_import_genome_16s(args):
    from branchmanager.genome_16s_import import import_genome_16s

    def work(db, root, manifest):
        gdir = Path(args.genomic_dir).expanduser().resolve()
        for name in ('genome_16s_summary.tsv', 'best_16s_per_genome.fna', 'run_manifest.json'):
            if (gdir / name).is_file():
                manifest.add_input(gdir / name, role=f'genomic_16s:{name}')
        gm = gdir / 'run_manifest.json'
        if gm.is_file():
            try:
                gdata = json.loads(gm.read_text())
                manifest.set_reference_identity(
                    genomic_16s_manifest=str(gm),
                    reference=json.dumps({k: v for k, v in gdata.items() if 'sha256' in k.lower() or 'reference' in k.lower() or 'gtdb' in k.lower()}, default=str)[:2000],
                )
            except (OSError, ValueError):
                pass
        if args.genome_metadata:
            manifest.add_input(args.genome_metadata, role='genome_metadata')
        return import_genome_16s(
            db, gdir, root, genome_metadata=args.genome_metadata,
            dataset=args.dataset, partner_id=args.partner_id,
            genome_id_isolate_id=args.genome_id_isolate_id,
        )

    results = _run_on_staged_database(args, 'import-genome-16s', work)
    warnings = sum(bool(r.get('warning')) for r in results)
    print(f'[import-genome-16s] {len(results)} genome(s) processed; {warnings} GTDB-Tk/16S disagreement warning(s).')


def cmd_marker_review_apply(args):
    from branchmanager.marker_evidence import apply_marker_review_decisions

    def work(db, root, manifest):
        manifest.add_input(args.decisions, role='marker_review_decisions')
        results = apply_marker_review_decisions(db, args.decisions, dry_run=bool(args.dry_run))
        with open(root / 'marker_review_apply_report.tsv', 'w', newline='') as handle:
            fields = sorted({k for r in results for k in r}) or ['sequence_id', 'result']
            writer = csv.DictWriter(handle, fieldnames=fields, delimiter='\t', extrasaction='ignore')
            writer.writeheader()
            writer.writerows(results)
        errors = [r for r in results if r.get('result') == 'ERROR']
        if errors:
            raise SystemExit(
                f'[marker-review-apply] {len(errors)} invalid decision row(s); nothing was applied. '
                f'See {root / "marker_review_apply_report.tsv"}'
            )
        return results

    results = _run_on_staged_database(args, 'marker-review-apply', work)
    applied = sum(r.get('result') == 'APPLIED' for r in results)
    print(f'[marker-review-apply] {applied} decision(s) applied of {len(results)} row(s).')


def cmd_register_marker_evidence(args):
    """Register supplementary marker observations without replacing the active isolate marker."""
    from branchmanager.marker_evidence import (
        ensure_marker_evidence_schema, backfill_legacy_marker_evidence,
        register_supplemental_marker_fasta,
    )
    db = Database(args.db)
    db.initialise()
    ensure_marker_evidence_schema(db)
    backfill_legacy_marker_evidence(db)
    results = register_supplemental_marker_fasta(
        db, args.fasta, args.metadata,
        default_source_type=args.source_type,
        default_evidence_tier=args.evidence_tier,
    )
    output = Path(args.out).expanduser().resolve()
    output.mkdir(parents=True, exist_ok=True)
    report = output / 'marker_evidence_import.tsv'
    fields = sorted({key for row in results for key in row}) or ['sequence_id', 'result']
    with open(report, 'w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter='\t', extrasaction='ignore')
        writer.writeheader()
        writer.writerows(results)
    imported = sum(row.get('result') == 'IMPORTED' for row in results)
    existing = sum(row.get('result') == 'ALREADY_PRESENT' for row in results)
    print(f'[register-marker-evidence] {imported} imported; {existing} already present. Report: {report}')


def cmd_annual_report(args):
    from branchmanager.reporting import write_annual_report

    db = Database(args.db)
    db.initialise()
    manifest = RunManifest(args.out, 'annual_report')
    manifest.add_input(args.db, role='project_database')
    try:
        outputs = write_annual_report(db, args.out)
        for role, path in outputs.items():
            manifest.add_output(path, role=role)
        manifest.add_stage('annual_report', 'COMPLETE')
        manifest.finish('COMPLETE')
    except Exception as exc:
        manifest.finish('FAILED', error=exc)
        raise
    print(f"[annual-report] Cumulative project report: {outputs['html']}")


def cmd_it_desk(args):
    from branchmanager.it_desk import run_it_desk_checks, write_it_desk_report

    rows = run_it_desk_checks(
        db_path=args.db, references=args.references, output_dir=args.out,
        tree_method=args.tree_method,
    )
    outputs = write_it_desk_report(args.out, rows)
    for row in rows:
        print(f"[{row['status']}] {row['check']}: {row['detail']}")
    print(f"[it-desk] {outputs['status']}; report: {outputs['tsv']}")
    if args.strict and outputs['status'] != 'PASS':
        raise SystemExit(2)


























# Bump this when review-template inclusion rules change; it invalidates cached Paper Trail output.



