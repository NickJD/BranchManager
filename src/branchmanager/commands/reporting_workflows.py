"""Production CLI workflow implementations extracted from cli_core.

The shared namespace is populated by cli_core after all workflow modules are
loaded. This preserves the existing workflow contracts while allowing the
CLI entrypoint to remain an orchestration layer.
"""

from __future__ import annotations

def _cmd_quarterly_review_impl(args):
    """Run a project-wide post-coverage genome-selection round."""
    from datetime import datetime, timezone
    import json

    outdir = Path(args.out)
    outdir.mkdir(parents=True, exist_ok=True)
    _configure_logging(str(outdir))
    log = logging.getLogger(__name__)
    db = Database(args.db)
    db.initialise()

    # A final cumulative metadata file may be supplied without re-running the
    # expensive classification/tree workflow. It updates factual genome status
    # only; Quarterly Review recommendations never write back to that status.
    if getattr(args, 'partner_metadata', None):
        with db.connect() as conn:
            sequence_rows = conn.execute('SELECT id, dataset FROM sequences').fetchall()
        roles = db.get_dataset_roles()
        candidate_ids = [
            str(sequence_id) for sequence_id, dataset in sequence_rows
            if roles.get(str(dataset or ''), {}).get('role') != 'baseline'
        ]
        setattr(args, 'dataset', 'QuarterlyReview')
        _load_partner_metadata_for_run(args, db, str(outdir), {}, candidate_ids)

    round_id = getattr(args, 'round_id', None) or datetime.now(timezone.utc).strftime(
        'quarterly_review_%Y%m%dT%H%M%SZ'
    )
    previous_round_id = ''
    previous_selection_rows = {}
    with db.connect() as conn:
        prior = conn.execute(
            "SELECT round_id FROM selection_rounds WHERE mode = 'quarterly_review' AND round_id != ? "
            "ORDER BY created_at DESC, round_id DESC LIMIT 1", (str(round_id),)
        ).fetchone()
        if prior:
            previous_round_id = str(prior[0])
            for sequence_id, payload in conn.execute(
                'SELECT sequence_id, recommendation_json FROM selection_round_members WHERE round_id = ?',
                (previous_round_id,),
            ).fetchall():
                try:
                    previous_selection_rows[str(sequence_id)] = json.loads(payload)
                except (TypeError, ValueError):
                    previous_selection_rows[str(sequence_id)] = {'role': ''}
    assessment_paths = list(getattr(args, 'assessment', None) or [])
    if assessment_paths:
        try:
            imported_rows = quarterly_review.read_assessment_tables(assessment_paths)
        except Exception as exc:
            raise SystemExit(f'[QUARTERLY REVIEW] Failed to import assessment table: {exc}')
        if not imported_rows:
            raise SystemExit('[QUARTERLY REVIEW] The supplied assessment table(s) contained no sequence rows.')
        snapshot_id = f'quarterly-review-import:{round_id}'
        db.save_assessment_snapshot(
            snapshot_id,
            imported_rows,
            dataset='quarterly_review_import',
            source_path=';'.join(str(Path(path).resolve()) for path in assessment_paths),
        )
        log.info('[QUARTERLY REVIEW] Imported %d latest assessment rows into %s', len(imported_rows), snapshot_id)

    latest = db.get_latest_assessment_rows()
    if not latest:
        raise SystemExit(
            '[QUARTERLY REVIEW] No assessment snapshots are stored. Run Performance Review once with the current '
            'BranchManager version or provide --assessment path/to/sequence_assessment.tsv.'
        )

    tree_path = getattr(args, 'tree', None)
    if not tree_path and getattr(args, 'from_dir', None):
        tree_path = _find_tree_file_in_dir(args.from_dir)
    if tree_path and not Path(tree_path).exists():
        raise SystemExit(f'[QUARTERLY REVIEW] Tree file not found: {tree_path}')
    if not tree_path:
        log.warning(
            '[QUARTERLY REVIEW] No cumulative tree supplied; ranking will use marker identities and other '
            'assessment evidence without marginal patristic distance.'
        )

    alignment_path = getattr(args, 'alignment', None)
    if not alignment_path and getattr(args, 'from_dir', None):
        for candidate in (
            Path(args.from_dir) / 'tree' / 'current_alignment.fasta',
            Path(args.from_dir) / 'current_alignment.fasta',
        ):
            if candidate.exists():
                alignment_path = str(candidate)
                break
    if not alignment_path and tree_path:
        candidate = Path(tree_path).parent / 'current_alignment.fasta'
        if candidate.exists():
            alignment_path = str(candidate)
    if alignment_path and not Path(alignment_path).exists():
        raise SystemExit(f'[QUARTERLY REVIEW] Alignment file not found: {alignment_path}')

    parameters = {
        'GenomeBudget': int(args.genome_budget),
        'BackupsPerPrimary': int(args.backups_per_primary),
        'PangenomeTarget': int(args.pangenome_target),
        'BaselineRedundancyIdentity': float(args.baseline_redundancy_identity),
        'BaselineRedundancyMinQueryCoverage': float(args.baseline_redundancy_min_query_coverage),
        'BaselineExtensionMinIdentity': float(args.baseline_extension_min_identity),
        'BaselineExtensionMinQueryCoverage': float(args.baseline_extension_min_query_coverage),
        'IncludeModerateEvidence': bool(args.include_moderate_evidence),
        'Tree': str(Path(tree_path).resolve()) if tree_path else 'None',
        'Alignment': str(Path(alignment_path).resolve()) if alignment_path else 'None',
        'AssessmentRows': len(latest),
        '_previous_round_id': previous_round_id,
        '_previous_selection_rows': previous_selection_rows,
    }
    recommendations = quarterly_review.build_quarterly_review(
        list(latest.values()),
        db=db,
        tree_path=tree_path,
        alignment_path=alignment_path,
        genome_budget=args.genome_budget,
        backups_per_primary=args.backups_per_primary,
        pangenome_target=args.pangenome_target,
        baseline_redundancy_identity=args.baseline_redundancy_identity,
        baseline_redundancy_min_query_coverage=args.baseline_redundancy_min_query_coverage,
        baseline_extension_min_identity=args.baseline_extension_min_identity,
        baseline_extension_min_query_coverage=args.baseline_extension_min_query_coverage,
        include_moderate=args.include_moderate_evidence,
    )

    # Quarterly Review recommendations need round-specific figures. Reusing the most
    # recent Performance Review image would display stale PRIMARY/BACKUP stars.
    if tree_path:
        try:
            recommendation_by_id = {row['sequence_id']: row for row in recommendations}
            visual_rows = [quarterly_review.normalise_assessment_row(row) for row in latest.values()]
            for row in visual_rows:
                recommendation = recommendation_by_id.get(row['id'], {})
                role = str(recommendation.get('role') or '')
                row['sequencing_set_role'] = {
                    'PRIMARY': 'PRIMARY',
                    'BACKUP': 'BACKUP',
                    'ALREADY_SELECTED': 'COMMITTED',
                    'ALREADY_SEQUENCED': 'SEQUENCED',
                }.get(role, '')
                row['sequencing_set_rank'] = (
                    recommendation.get('round_rank', 'NA') if role in {'PRIMARY', 'BACKUP'} else 'NA'
                )
                if role == 'PRIMARY':
                    row['sequencing_set_badge'] = f'P{recommendation.get("round_rank", "")}'
                elif role == 'BACKUP':
                    row['sequencing_set_badge'] = (
                        f'B{recommendation.get("round_rank", "")}.{recommendation.get("backup_rank", "")}'
                    )
                row['selected_for_genome_sequencing'] = str(role == 'ALREADY_SELECTED')
                row['already_sequenced'] = str(role == 'ALREADY_SEQUENCED')
            visual_result = neighbourhood.generate_local_neighbourhood_visuals(
                tree_path=tree_path,
                assessment_rows=visual_rows,
                db=db,
                outdir=outdir / 'neighbourhoods',
                alignment_path=alignment_path,
                image_format=args.neighbourhood_format,
            )
            for row in visual_rows:
                recommendation = recommendation_by_id.get(row['id'])
                if recommendation is not None:
                    recommendation['local_tree_figure'] = row.get('local_neighbourhood_figure', 'NA')
            parameters['NeighbourhoodFigures'] = len(visual_result['figures'])
            parameters['NeighbourhoodFormat'] = args.neighbourhood_format
        except Exception as exc:
            log.warning('[QUARTERLY REVIEW] Could not generate round-specific neighbourhood figures: %s', exc)
    outputs = quarterly_review.write_quarterly_review_reports(outdir, round_id, recommendations, parameters)
    db.save_selection_round(round_id, recommendations, mode='quarterly_review', parameters=parameters)

    primary_count = sum(row.get('role') == 'PRIMARY' for row in recommendations)
    backup_count = sum(row.get('role') == 'BACKUP' for row in recommendations)
    log.info(
        '[QUARTERLY REVIEW] Round %s nominated %d primary and %d backup isolate(s)',
        round_id, primary_count, backup_count,
    )
    print(
        '[quarterly-review] Done.\n'
        f'  Round             : {round_id}\n'
        f'  Primary nominees  : {primary_count}\n'
        f'  Backup nominees   : {backup_count}\n'
        f'  Previous round    : {previous_round_id or "none"}\n'
        f'  Selection changes : {outputs["changes"]}\n'
        f'  Next genome set   : {outputs["selected"]}\n'
        f'  Full audit        : {outputs["summary"]}\n'
        f'  Round manifest    : {outputs["manifest"]}'
    )


def cmd_quarterly_review(args):
    import fcntl
    import sqlite3

    manifest = RunManifest(args.out, 'quarterly_review')
    original = Path(args.db).expanduser().resolve()
    if not original.is_file():
        raise SystemExit(f'[QUARTERLY REVIEW] Project database does not exist: {original}')
    manifest.add_input(original, role='project_database')
    for source in getattr(args, 'assessment', None) or []:
        manifest.add_input(source, role='assessment_import')
    for role, source in (
        ('partner_metadata', getattr(args, 'partner_metadata', None)),
        ('tree', getattr(args, 'tree', None)), ('alignment', getattr(args, 'alignment', None)),
    ):
        if source:
            manifest.add_input(source, role=role)
    staged_path = Path(args.out).resolve() / '.quarterly_review_project.sqlite'
    lock_path = original.with_name(original.name + '.lock')
    with open(lock_path, 'a+') as lock_handle:
        fcntl.flock(lock_handle.fileno(), fcntl.LOCK_EX)
        try:
            staged_path.unlink(missing_ok=True)
            with sqlite3.connect(str(original)) as source, sqlite3.connect(str(staged_path)) as target:
                source.backup(target)
            staged_args = argparse.Namespace(**vars(args))
            staged_args.db = str(staged_path)
            manifest.add_stage('quarterly_review', 'RUNNING')
            _cmd_quarterly_review_impl(staged_args)
            for role, name in (
                ('quarterly_review_summary', 'quarterly_review_summary.tsv'),
                ('next_genome_set', 'next_genome_set.tsv'),
                ('quarterly_review_parameters', 'quarterly_review_manifest.tsv'),
            ):
                manifest.add_output(Path(args.out) / name, role=role)
            missing = manifest.verify_required_outputs()
            if missing:
                raise RuntimeError('required Quarterly Review outputs are missing: ' + ', '.join(missing))
            manifest.add_stage('quarterly_review', 'COMPLETE')
            manifest.finish('COMPLETE')
            db = Database(str(staged_path))
            db.initialise()
            db.record_project_run(
                str(getattr(args, 'round_id', None) or f'quarterly-review:{manifest.data["started_at"]}'),
                'quarterly_review', 'COMPLETE', manifest_path=str(manifest.json_path),
                started_at=manifest.data['started_at'], completed_at=manifest.data['completed_at'],
            )
            publish_tmp = original.with_name(original.name + '.publishing')
            publish_tmp.unlink(missing_ok=True)
            with sqlite3.connect(str(staged_path)) as source, sqlite3.connect(str(publish_tmp)) as target:
                source.backup(target)
                if target.execute('PRAGMA integrity_check').fetchone()[0] != 'ok':
                    raise RuntimeError('staged Quarterly Review database failed integrity_check')
            os.replace(publish_tmp, original)
            staged_path.unlink(missing_ok=True)
        except BaseException as exc:
            manifest.finish('FAILED', error=exc)
            raise
        finally:
            fcntl.flock(lock_handle.fileno(), fcntl.LOCK_UN)


def cmd_dashboard(args):
    """Rebuild the interactive HTML dashboard from an existing run directory.

    This is deliberately a reporting-only operation: it reads existing TSV/JSON
    outputs and does not open or mutate the project database.
    """
    supplied_dir = Path(args.output_dir).expanduser().resolve()
    if not supplied_dir.is_dir():
        raise SystemExit(f"[DASHBOARD] Output directory does not exist: {supplied_dir}")

    # Accept either the run root or its assessment/ directory.
    if (supplied_dir / "selection_summary.tsv").is_file():
        assessment_dir = supplied_dir
        run_dir = supplied_dir.parent if supplied_dir.name.lower() == "assessment" else supplied_dir
    elif (supplied_dir / "assessment" / "selection_summary.tsv").is_file():
        run_dir = supplied_dir
        assessment_dir = supplied_dir / "assessment"
    else:
        raise SystemExit(
            "[DASHBOARD] Could not find selection_summary.tsv. Expected either "
            f"{supplied_dir / 'selection_summary.tsv'} or "
            f"{supplied_dir / 'assessment' / 'selection_summary.tsv'}."
        )

    selection_summary = assessment_dir / "selection_summary.tsv"
    sequence_assessment = assessment_dir / "sequence_assessment.tsv"
    pangenome_hierarchy = assessment_dir / "pangenome_hierarchy.tsv"
    novelty_metrics = assessment_dir / "novelty_metrics.tsv"
    run_manifest = run_dir / "run_manifest.json"
    genome_assessment = assessment_dir / "genome_collection_assessment.tsv"

    # The dashboard generator treats optional report inputs as empty when they
    # are absent. Log the omissions so a partial dashboard is not mistaken for
    # a complete report.
    for label, path in (
        ("sequence assessment", sequence_assessment),
        ("pangenome hierarchy", pangenome_hierarchy),
        ("novelty metrics", novelty_metrics),
        ("run manifest", run_manifest),
        ("genome collection assessment", genome_assessment),
    ):
        if not path.is_file():
            logging.getLogger(__name__).warning(
                "[DASHBOARD] Optional input is missing (%s): %s", label, path
            )

    from branchmanager.reporting import write_performance_review_dashboard

    dashboard = write_performance_review_dashboard(
        selection_summary,
        run_dir,
        sequence_assessment=sequence_assessment if sequence_assessment.is_file() else None,
        pangenome_hierarchy=pangenome_hierarchy if pangenome_hierarchy.is_file() else None,
        novelty_metrics=novelty_metrics if novelty_metrics.is_file() else None,
        run_manifest=run_manifest if run_manifest.is_file() else None,
        genome_assessment=genome_assessment if genome_assessment.is_file() else None,
        database=getattr(args, 'db', None),
    )
    logging.getLogger(__name__).info("[DASHBOARD] Rebuilt dashboard: %s", dashboard)
    print(f"Dashboard regenerated: {dashboard}")
    return dashboard


def cmd_regenerate_assessment(args):
    """Rebuild selection/pangenome reports from an existing assessment without rerunning biology."""
    assessment_dir = Path(args.assessment_dir).expanduser().resolve()
    source = assessment_dir / 'sequence_assessment.tsv'
    if not source.is_file():
        raise FileNotFoundError(f'Existing assessment TSV not found: {source}')
    db_path = Path(args.db).expanduser().resolve()
    if not db_path.is_file():
        raise FileNotFoundError(f'Existing project database not found: {db_path}')
    tree_path = Path(args.tree).expanduser().resolve() if args.tree else None
    if tree_path is None:
        for candidate in (assessment_dir / 'current_tree.nwk', assessment_dir.parent / 'current_tree.nwk',
                          assessment_dir.parent / 'tree' / 'current_tree.nwk'):
            if candidate.is_file():
                tree_path = candidate
                break
    if tree_path is not None and not tree_path.is_file():
        raise FileNotFoundError(f'Tree file not found: {tree_path}')

    def _snake_header(value):
        value = str(value or '').strip()
        # The assessment writer uses presentation headers (ID, PartnerID,
        # LocalNeighbourhoodFigure); selection functions consume snake_case.
        value = re.sub(r'([A-Z]+)([A-Z][a-z])', r'\1_\2', value)
        value = re.sub(r'([a-z0-9])([A-Z])', r'\1_\2', value)
        value = value.replace('-', '_').replace(' ', '_').lower()
        # Preserve the acronym boundary in this established assessment field;
        # otherwise MWLID becomes ``mwlid`` and disappears from downstream summaries.
        return {'mwlid': 'mwl_id'}.get(value, value)

    with source.open('r', encoding='utf-8-sig', newline='') as handle:
        reader = csv.DictReader(handle, delimiter='\t')
        rows = [
            {_snake_header(key): value for key, value in row.items() if key is not None}
            for row in reader
        ]
    if not rows:
        raise ValueError(f'Assessment TSV contains no data rows: {source}')

    # The original workflow creates candidate sets before appending isolates
    # that never produced a marker consensus. Preserve those placeholders in
    # final reports, but do not feed them into marker-candidate selection.
    marker_rows = [row for row in rows if str(row.get('no_marker_sequence', '')).strip().lower() not in {'1', 'true', 'yes'}]
    if not marker_rows:
        raise ValueError('No marker-bearing assessment rows are available for selection regeneration.')

    db = Database(str(db_path))
    # These reporting functions query the database; this command deliberately
    # does not update isolate statuses or write an assessment snapshot.
    sequencing_path = assessment_dir / 'sequencing_sets.tsv'
    hierarchy_path = assessment_dir / 'pangenome_hierarchy.tsv'
    # Rebuilding hierarchy eligibility without the original tree would
    # silently turn previously assessable groups into ineligible groups.
    # Fail before writing any outputs unless the caller supplies that tree.
    if tree_path is None and hierarchy_path.is_file():
        with hierarchy_path.open('r', encoding='utf-8-sig', newline='') as handle:
            existing_hierarchy = csv.DictReader(handle, delimiter='\t')
            if any(str(row.get('PangenomeEligible') or '').strip().casefold() == 'yes'
                   for row in existing_hierarchy):
                raise ValueError(
                    'The existing pangenome hierarchy contains formally assessable groups, but no tree was found. '
                    'Supply the original Newick tree with --tree; refusing to overwrite eligibility with a tree-less assessment.'
                )
    _selection_sets.build_sequencing_sets(
        marker_rows, sequencing_path, tree_path=tree_path, db=db,
        pangenome_target=args.pangenome_target, candidate_set_size=args.candidate_set_size,
        baseline_redundancy_identity=args.baseline_redundancy_identity,
        baseline_redundancy_min_query_coverage=args.baseline_redundancy_min_query_coverage,
        baseline_extension_min_identity=args.baseline_extension_min_identity,
        baseline_extension_min_query_coverage=args.baseline_extension_min_query_coverage,
    )
    _selection_sets.write_pangenome_hierarchy_tsv(
        marker_rows, hierarchy_path, tree_path=tree_path, db=db,
        pangenome_target=args.pangenome_target,
    )

    # Carry the newly calculated selection fields back to the complete report
    # rows while retaining no-marker placeholders unchanged.
    updated = {str(r.get('id') or r.get('sequence_id') or ''): r for r in marker_rows}
    final_rows = [updated.get(str(r.get('id') or r.get('sequence_id') or ''), r) for r in rows]
    write_sequence_assessment_tsv(source, final_rows)
    write_selection_summary_tsv(assessment_dir / 'selection_summary.tsv', final_rows, db=db)
    write_baseline_hits_tsv(assessment_dir / 'baseline_hits.tsv', final_rows)

    logging.getLogger(__name__).info('[REGENERATE] Read %d assessment rows (%d marker-bearing).', len(rows), len(marker_rows))
    logging.getLogger(__name__).info('[REGENERATE] Wrote %s and %s', sequencing_path, hierarchy_path)
    logging.getLogger(__name__).info('[REGENERATE] Database statuses and assessment snapshots were not modified.')

    if not args.no_dashboard:
        from branchmanager.reporting import write_genome_collection_assessment, write_performance_review_dashboard
        run_dir = assessment_dir.parent
        genome_assessment = write_genome_collection_assessment(db, assessment_dir / 'genome_collection_assessment.tsv')
        dashboard = write_performance_review_dashboard(
            assessment_dir / 'selection_summary.tsv', run_dir,
            sequence_assessment=source,
            pangenome_hierarchy=hierarchy_path,
            novelty_metrics=assessment_dir / 'novelty_metrics.tsv',
            run_manifest=run_dir / 'run_manifest.json',
            genome_assessment=genome_assessment,
            database=db_path,
        )
        logging.getLogger(__name__).info('[REGENERATE] Rebuilt dashboard: %s', dashboard)

