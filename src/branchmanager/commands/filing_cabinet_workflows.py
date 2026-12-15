"""Production CLI workflow implementations extracted from cli_core.

The shared namespace is populated by cli_core after all workflow modules are
loaded. This preserves the existing workflow contracts while allowing the
CLI entrypoint to remain an orchestration layer.
"""

from __future__ import annotations

def _cmd_filing_cabinet_impl(args):
    db = Database(args.db)
    db.initialise()
    outdir = args.out or '.'
    threads = int(getattr(args, 'threads', 4) or 4)
    requested_kingdom = _sequence_domain_filter(args)
    os.makedirs(outdir, exist_ok=True)
    _configure_logging(outdir)
    logging.getLogger(__name__).info("[FILING CABINET] Starting baseline registration in %s", args.db)
    logging.getLogger(__name__).info(
        "[FILING CABINET] Sequence-domain profile: %s",
        _sequence_domain_label(requested_kingdom),
    )
    baseline_tier = _normalise_cli_baseline_tier(
        getattr(args, 'dataset', 'Baseline'), getattr(args, 'baseline_tier', None),
    )
    db.upsert_dataset_role(
        getattr(args, 'dataset', 'Baseline'),
        'baseline',
        genomes_available=True,
        baseline_tier=baseline_tier,
    )

    alias_entries, mapped_fasta = db.register_filing_cabinet(
        args.fasta,
        taxa_tsv=getattr(args, 'taxa', None),
        colour_csv=getattr(args, 'colours', None),
        source='filing_cabinet',
        dataset=getattr(args, 'dataset', 'Baseline'),
        outdir=outdir,
        shorten_ids=bool(getattr(args, 'shorten_ids', False)),
        baseline_tier=baseline_tier,
    )
    try:
        from branchmanager.marker_evidence import ensure_marker_evidence_schema, register_baseline_marker_records
        ensure_marker_evidence_schema(db)
        # The mapped FASTA contains the stable IDs actually inserted into the DB.
        if mapped_fasta and Path(mapped_fasta).is_file():
            evidence_count = register_baseline_marker_records(
                db, mapped_fasta, dataset=str(getattr(args, 'dataset', 'Baseline')),
            )
            logging.getLogger(__name__).info(
                '[FILING CABINET] Registered %d curated baseline marker-evidence record(s)', evidence_count,
            )
    except Exception as exc:
        raise RuntimeError(f'Could not register baseline marker evidence: {exc}') from exc
    try:
        if alias_entries:
            id_map_path = _write_id_map_tsv(Path(outdir) / 'filing_cabinet_id_map.tsv', alias_entries)
            logging.getLogger(__name__).info('[FILING CABINET] Wrote baseline ID mapping to %s', id_map_path)
    except Exception as e:
        logging.getLogger(__name__).warning('[FILING CABINET] Could not write baseline ID mapping file: %s', e)
    effective_ref, effective_taxa_tsv, assignment_tsv = _resolve_reference_inputs(
        getattr(args, 'ref', None),
        getattr(args, 'taxa', None),
        getattr(args, 'taxa_assignments', None),
        source_fasta_path=args.fasta,
        log_prefix='[FILING CABINET]',
    )
    classification_requested = bool(getattr(args, 'classify', False) or (getattr(args, 'taxa_assignments', None) and not assignment_tsv))

    # If the user provided a table of predetermined taxa assignments, use it
    # instead of running the classifier. The table should have at least ID and
    # taxonomy columns; TSV, CSV, and .gz variants are supported.
    if assignment_tsv:
        taxa_file = assignment_tsv
        logging.getLogger(__name__).info("[FILING CABINET] Using taxa assignments from %s (skipping classifier)", taxa_file)
        # build mapping orig->short from alias_entries
        orig_to_short = _build_orig_to_short(alias_entries)
        try:
            tax_entries = load_taxonomy_entries_from_assignments(
                taxa_file,
                orig_to_short,
                db,
                getattr(args, 'dataset', 'Baseline'),
                source_fasta_path=args.fasta,
            )
        except Exception as e:
            raise RuntimeError(f'Could not read Filing Cabinet taxonomy assignments {taxa_file}: {e}') from e

        if not tax_entries:
            raise RuntimeError(
                f'Filing Cabinet taxonomy assignments {taxa_file} did not map to any baseline sequence IDs'
            )
        db.insert_taxonomy(tax_entries)
        logging.getLogger(__name__).info("[FILING CABINET] Inserted/updated taxonomy for %d baseline IDs from taxa_assignments", len(tax_entries))

    # If classification requested, run classifier on the mapped fasta (short ids)
    # unless the user supplied a taxa assignments table, in which case use that
    # instead and skip running the external classifier.
    if classification_requested and not assignment_tsv:
        if not effective_ref:
            raise RuntimeError(
                'Filing Cabinet classification was requested but no reference FASTA was provided '
                'via --ref or --taxa-assignments'
            )
        else:
            input_for_classify = str(mapped_fasta) if mapped_fasta else args.fasta
            logging.getLogger(__name__).info("[FILING CABINET] Classifying baseline FASTA %s against %s", input_for_classify, effective_ref)

            alt_databases = _build_alt_databases(args)
            ref_name = getattr(args, 'ref_name', None) or _classify_derive_db_name(effective_ref)
            main_db = getattr(args, 'main_ref', None) or ref_name
            all_results: dict = {}

            if alt_databases:
                logging.getLogger(__name__).info(
                    "[FILING CABINET] Multi-database classification: primary=%s, alt=%s, main=%s",
                    ref_name, [n for _, _, n in alt_databases], main_db,
                )
                class_out, all_results = classify.run_all_classifications(
                    input_for_classify, outdir,
                    primary_ref=effective_ref,
                    primary_taxa=effective_taxa_tsv,
                    primary_name=ref_name,
                    alt_refs=alt_databases,
                    threads=threads,
                    main_db=main_db,
                )
                _store_alt_taxonomy_in_db(db, all_results, main_db)
            else:
                class_out = classify.run_classification(input_for_classify, outdir, ref_fasta=effective_ref, taxa_tsv=effective_taxa_tsv, threads=threads, db_name=ref_name)

            # parse classification output and persist taxonomy/distances only for
            # the registered baseline sequence IDs (short ids present in the DB)
            orig_to_short = _build_orig_to_short(alias_entries)
            try:
                tax_entries, dist_entries = load_classification_results_for_dataset(
                    class_out,
                    orig_to_short,
                    db,
                    getattr(args, 'dataset', 'Baseline'),
                )

                if tax_entries:
                    db.insert_taxonomy(tax_entries)
                    logging.getLogger(__name__).info("[FILING CABINET] Inserted/updated taxonomy for %d baseline IDs", len(tax_entries))
                if dist_entries:
                    db.insert_distances(dist_entries)
                    logging.getLogger(__name__).info("[FILING CABINET] Inserted/updated distances for %d baseline IDs", len(dist_entries))
            except Exception as e:
                raise RuntimeError(f'Could not persist Filing Cabinet classification output: {e}') from e

    # Apply the active sequence-domain profile before tree building so the
    # backbone tree is domain-specific.
    try:
        _prune_dataset_by_kingdom(
            db,
            getattr(args, 'dataset', 'Baseline'),
            requested_kingdom,
            '[FILING CABINET]',
        )
    except Exception as e:
        raise RuntimeError(f'Filing Cabinet domain filtering failed: {e}') from e

    # Optionally build a baseline tree/alignment from the registered baseline sequences
    if getattr(args, 'build_tree', False):
        try:
            # prefer mapped fasta (short ids) if present
            user_fasta = str(mapped_fasta) if mapped_fasta else args.fasta
            if requested_kingdom:
                try:
                    allowed_ids = _dataset_sequence_ids(db, getattr(args, 'dataset', 'Baseline'))
                    domain_fasta = Path(outdir) / f'filing_cabinet_{requested_kingdom}_sequences.fasta'
                    kept = _filter_fasta_to_ids(user_fasta, domain_fasta, allowed_ids)
                    if kept:
                        logging.getLogger(__name__).info(
                            "[FILING CABINET] Filtered baseline tree FASTA to %d %s sequence(s): %s",
                            kept,
                            requested_kingdom,
                            domain_fasta,
                        )
                        user_fasta = str(domain_fasta)
                    else:
                        raise RuntimeError(
                            f'Filing Cabinet domain filter {requested_kingdom} left no sequences for tree building'
                        )
                except Exception as e:
                    raise RuntimeError(f'Could not prepare domain-filtered Filing Cabinet tree FASTA: {e}') from e

            # optionally collapse registered baseline sequences before building tree
            if getattr(args, 'collapse', False):
                # require classification to be run for safe taxon-based collapsing
                if not (classification_requested or assignment_tsv):
                    raise RuntimeError('--collapse requires Filing Cabinet taxonomy assignments or --classify')
                else:
                    try:
                        threshold = float(getattr(args, 'collapse_threshold', 99.9))
                    except Exception:
                        threshold = 99.9

                    # build qid -> tax mapping from DB taxonomy for this dataset
                    qid_to_tax = {}
                    try:
                        with db.connect() as conn:
                            cur = conn.cursor()
                            cur.execute("SELECT s.id, t.taxonomy FROM sequences s LEFT JOIN taxonomy t ON s.id = t.id WHERE s.dataset = ?", (getattr(args, 'dataset', 'Baseline'),))
                            for rid, tax in cur.fetchall():
                                qid_to_tax[rid] = tax
                    except Exception:
                        qid_to_tax = {}

                    # group records by tax and cluster within groups
                    from branchmanager.utils.fasta import read_fasta
                    taxa_groups = {}
                    try:
                        for h, s in read_fasta(user_fasta):
                            tax = qid_to_tax.get(h)
                            taxa_groups.setdefault(tax, []).append((h, s))
                    except Exception:
                        taxa_groups = {None: []}
                    try:
                        artefacts = collapse_fasta_within_taxa(
                            taxa_groups,
                            outdir,
                            'filing_cabinet_collapsed.fasta',
                            'filing_cabinet_collapsed_map.tsv',
                            'filing_cabinet_collapsed_members.tsv',
                            threshold=threshold,
                            threads=threads,
                            log_prefix='[FILING CABINET COLLAPSE]',
                            strict=True,
                        )
                        user_fasta = artefacts.collapsed_path
                        logging.getLogger(__name__).info("[FILING CABINET COLLAPSE] Wrote collapsed baseline FASTA %s (reps=%d)", user_fasta, len(artefacts.collapsed_records))
                    except Exception as e:
                        raise RuntimeError(f'Filing Cabinet collapse failed: {e}') from e

            logging.getLogger(__name__).info("[FILING CABINET] Building baseline tree/alignment in %s from registered baseline sequences", outdir)
            tree.initialise_or_update_tree(
                ref_fasta=effective_ref,
                user_fasta=user_fasta,
                outdir=outdir,
                db=None,
                threads=threads,
                anchor_file=getattr(args, 'anchors', None),
                tree_method=getattr(args, 'tree_method', 'fasttree'),
            )
            logging.getLogger(__name__).info("[FILING CABINET] Baseline tree/alignment written to %s", outdir)
            try:
                warning_rows = tree.collect_tree_build_warnings(user_fasta=str(user_fasta), anchor_file=getattr(args, 'anchors', None), db=None)
                warning_rows.extend(tree.summarise_alignment_quality(str(Path(outdir) / 'current_alignment.fasta')))
                if warning_rows:
                    warn_path = tree.write_tree_warning_tsv(outdir, warning_rows)
                    logging.getLogger(__name__).warning("[FILING CABINET] Tree/alignment warnings written to %s", warn_path)
            except Exception as e:
                logging.getLogger(__name__).warning("[FILING CABINET] Failed to summarise tree/alignment quality: %s", e)
        except Exception as e:
            raise RuntimeError(f'Filing Cabinet tree construction failed: {e}') from e

    # If a sequence-domain filter is requested for the Filing Cabinet, remove any registered baseline sequences
    # whose assigned taxonomy indicates they are not the requested kingdom.
    try:
        _prune_dataset_by_kingdom(
            db,
            getattr(args, 'dataset', 'Baseline'),
            requested_kingdom,
            '[FILING CABINET]',
        )
    except Exception as e:
        raise RuntimeError(f'Final Filing Cabinet domain validation failed: {e}') from e

    # Build combined taxonomy and generate iTOL colour files for the Filing Cabinet dataset.
    try:
        out_p = Path(outdir)
        combined_tax = out_p / 'filing_cabinet_combined_taxonomy.tsv'
        if not combined_tax.exists():
            try:
                with db.connect() as conn:
                    cur = conn.cursor()
                    cur.execute("SELECT s.id, t.taxonomy, t.confidence FROM sequences s LEFT JOIN taxonomy t ON s.id = t.id WHERE s.dataset = ?", (getattr(args, 'dataset', 'Baseline'),))
                    rows = cur.fetchall()
                write_combined_taxonomy_tsv(combined_tax, rows)
                logging.getLogger(__name__).info("[FILING CABINET] Wrote combined taxonomy for %d ids to %s", len(rows), combined_tax)
            except Exception as e:
                logging.getLogger(__name__).warning("[FILING CABINET] Failed to build combined taxonomy: %s", e)

        # Build id_map from alias_entries so the generator can emit short ids
        id_map = {}
        try:
            if alias_entries:
                for short, orig in alias_entries:
                    id_map[orig] = short
                    id_map[short] = short
                    try:
                        cid = db._canonical_from_header(orig)
                        if cid:
                            id_map[cid] = short
                    except Exception:
                        pass  # could not resolve canonical ID for alias entry
        except Exception:
            id_map = {}

        # Call generator (fallback if id_map not accepted)
        try:
            tree_path = Path(outdir) / 'current_tree.nwk'
            tfile = str(tree_path) if tree_path.exists() else _find_tree_file_in_dir(outdir)
            itol.generate_itol_colours(str(combined_tax), outdir, user_colour_csv=getattr(args, 'colours', None), id_map=id_map, tree_file=tfile, phylum_groups=getattr(args, 'group_phyla', None))
            logging.getLogger(__name__).info("[FILING CABINET] Generated iTOL colour files in %s", outdir)
        except TypeError:
            try:
                itol.generate_itol_colours(str(combined_tax), outdir, user_colour_csv=getattr(args, 'colours', None), phylum_groups=getattr(args, 'group_phyla', None))
                logging.getLogger(__name__).info("[FILING CABINET] Generated iTOL colour files in %s (no id_map)", outdir)
            except Exception as e:
                logging.getLogger(__name__).warning("[FILING CABINET] Failed to generate iTOL colours: %s", e)
        except Exception as e:
            logging.getLogger(__name__).warning("[FILING CABINET] Failed to generate iTOL colours: %s", e)

        try:
            func_tsv = getattr(args, 'functional', None)
            if func_tsv:
                try:
                    written = itol.write_functional_annotations(str(func_tsv), outdir, id_map=id_map)
                    logging.getLogger(__name__).info("[FILING CABINET] Wrote functional annotation iTOL files: %s", ','.join(written) if written else '(none)')
                except Exception as e:
                    logging.getLogger(__name__).warning("[FILING CABINET] Functional annotations generation failed: %s", e)
        except Exception:
            pass  # functional annotation argument parsing failed

        if getattr(args, 'draft_rumen_functions', False):
            try:
                combined_tax_path = str(out_p / 'combined_taxonomy.tsv')
                tsv_out, itol_out = itol.generate_rumen_function_draft(
                    combined_tax_path, outdir, id_map=id_map
                )
                if tsv_out:
                    logging.getLogger(__name__).info(
                        "[FILING CABINET] Draft rumen functional annotation: %s", tsv_out
                    )
                if itol_out:
                    logging.getLogger(__name__).info(
                        "[FILING CABINET] Rumen functional iTOL file: %s", itol_out
                    )
            except Exception as e:
                logging.getLogger(__name__).warning(
                    "[FILING CABINET] Draft rumen functions generation failed: %s", e
                )

        try:
            ds_colour = itol._name_to_dataset_colour(getattr(args, 'dataset', 'Baseline'))
            itol_path = out_p / 'filing_cabinet_dataset.itol'
            dataset_label = getattr(args, 'dataset', 'Baseline')
            with db.connect() as conn:
                cur = conn.cursor()
                cur.execute("SELECT id FROM sequences WHERE dataset = ?", (getattr(args, 'dataset', 'Baseline'),))
                id_to_colour = {iid: ds_colour for (iid,) in cur.fetchall()}
            itol.write_dataset_colourstrip(str(itol_path), dataset_label, id_to_colour, legend_title=f"{dataset_label} legend")
            logging.getLogger(__name__).info("[FILING CABINET] Wrote dataset iTOL colour strip to %s", itol_path)
            tier_path = out_p / 'baseline_tier.itol'
            itol.write_baseline_tier_strip(str(tier_path), list(id_to_colour), {iid: baseline_tier for iid in id_to_colour})
            logging.getLogger(__name__).info("[FILING CABINET] Wrote baseline-tier iTOL colour strip to %s", tier_path)
        except Exception as e:
            logging.getLogger(__name__).warning("[FILING CABINET] Failed to write dataset iTOL colour strip: %s", e)
    except Exception:
        pass  # Filing Cabinet iTOL generation failed

    # write brief explanations for files produced by the Filing Cabinet
    try:
        _write_output_explanations(outdir)
    except Exception:
        pass  # could not write output explanations


def cmd_filing_cabinet(args):
    """Register the baseline Filing Cabinet without publishing a partial database."""
    import fcntl
    import sqlite3

    outdir = Path(args.out or '.').expanduser().resolve()
    outdir.mkdir(parents=True, exist_ok=True)
    original = Path(args.db).expanduser().resolve()
    original.parent.mkdir(parents=True, exist_ok=True)
    if getattr(args, 'build_tree', False):
        tree.preflight_tree_tools(getattr(args, 'tree_method', 'fasttree'))
    manifest = RunManifest(outdir, 'filing_cabinet')
    manifest.add_input(args.fasta, role='baseline_fasta')
    for role, source in (
        ('taxonomy', getattr(args, 'taxa', None)),
        ('taxonomy_assignments', getattr(args, 'taxa_assignments', None)),
        ('reference', getattr(args, 'ref', None)),
        ('colours', getattr(args, 'colours', None)),
        ('anchors', getattr(args, 'anchors', None)),
        ('functional_annotations', getattr(args, 'functional', None)),
    ):
        if source:
            manifest.add_input(source, role=role)
    for source in getattr(args, 'alt_ref', None) or []:
        manifest.add_input(source, role='alternate_reference')
    for source in getattr(args, 'alt_taxa', None) or []:
        if source:
            manifest.add_input(source, role='alternate_reference_taxonomy')

    staged_path = outdir / '.filing_cabinet_project.sqlite'
    lock_path = original.with_name(original.name + '.lock')
    with open(lock_path, 'a+') as lock_handle:
        fcntl.flock(lock_handle.fileno(), fcntl.LOCK_EX)
        try:
            staged_path.unlink(missing_ok=True)
            if original.is_file():
                manifest.add_input(original, role='project_database_before')
                with sqlite3.connect(str(original)) as source, sqlite3.connect(str(staged_path)) as target:
                    source.backup(target)
            else:
                Database(str(staged_path)).initialise()

            staged_args = argparse.Namespace(**vars(args))
            staged_args.db = str(staged_path)
            manifest.add_stage('filing_cabinet', 'RUNNING')
            _cmd_filing_cabinet_impl(staged_args)

            staged_db = Database(str(staged_path))
            staged_db.initialise()
            with staged_db.connect() as conn:
                integrity = conn.execute('PRAGMA integrity_check').fetchone()[0]
                baseline_count = conn.execute(
                    'SELECT COUNT(*) FROM sequences WHERE dataset = ?',
                    (getattr(args, 'dataset', 'Baseline'),),
                ).fetchone()[0]
            if integrity != 'ok':
                raise RuntimeError(f'staged Filing Cabinet database failed integrity_check: {integrity}')
            if baseline_count < 1:
                raise RuntimeError('Filing Cabinet registration produced no baseline sequences')

            for role, path, required in (
                ('id_map', outdir / 'filing_cabinet_id_map.tsv', False),
                ('combined_taxonomy', outdir / 'filing_cabinet_combined_taxonomy.tsv', True),
                ('alignment', outdir / 'current_alignment.fasta', bool(getattr(args, 'build_tree', False))),
                ('tree', outdir / 'current_tree.nwk', bool(getattr(args, 'build_tree', False))),
            ):
                manifest.add_output(path, role=role, required=required)
            missing = manifest.verify_required_outputs()
            if missing:
                raise RuntimeError('required Filing Cabinet outputs are missing: ' + ', '.join(missing))

            manifest.add_stage('filing_cabinet', 'COMPLETE', detail=f'{baseline_count} baseline sequences')
            manifest.finish('COMPLETE')
            staged_db.record_project_run(
                f'filing-cabinet:{manifest.data["started_at"]}', 'filing_cabinet', 'COMPLETE',
                dataset=getattr(args, 'dataset', 'Baseline'), manifest_path=str(manifest.json_path),
                started_at=manifest.data['started_at'], completed_at=manifest.data['completed_at'],
            )

            publish_tmp = original.with_name(original.name + '.publishing')
            publish_tmp.unlink(missing_ok=True)
            with sqlite3.connect(str(staged_path)) as source, sqlite3.connect(str(publish_tmp)) as target:
                source.backup(target)
                if target.execute('PRAGMA integrity_check').fetchone()[0] != 'ok':
                    raise RuntimeError('published Filing Cabinet database failed integrity_check')
            os.replace(publish_tmp, original)
            staged_path.unlink(missing_ok=True)
            manifest.add_output(original, role='project_database')
        except BaseException as exc:
            manifest.finish('FAILED', error=exc)
            raise
        finally:
            fcntl.flock(lock_handle.fileno(), fcntl.LOCK_UN)
    print(
        f'[filing-cabinet] Registered {baseline_count} baseline sequence(s).\n'
        f'  Project database: {original}\n'
        f'  Backbone output : {outdir}'
    )


def cmd_filing_cabinet_configured_baselines(args):
    """Register every baseline in a profile, then make one combined backbone."""
    import fcntl
    import sqlite3
    import re
    from branchmanager.utils.fasta import write_fasta

    baselines = list(getattr(args, 'configured_baselines', []) or [])
    if not baselines:
        return cmd_filing_cabinet(args)
    outdir = Path(args.out or '.').expanduser().resolve()
    outdir.mkdir(parents=True, exist_ok=True)
    original = Path(args.db).expanduser().resolve()
    original.parent.mkdir(parents=True, exist_ok=True)
    if getattr(args, 'build_tree', False):
        tree.preflight_tree_tools(getattr(args, 'tree_method', 'fasttree'))
    manifest = RunManifest(outdir, 'filing_cabinet')
    for baseline in baselines:
        manifest.add_input(baseline['fasta'], role=f"baseline:{baseline.get('dataset', 'unnamed')}")
        for field, role in (('taxonomy_assignments', 'taxonomy_assignments'), ('taxa', 'taxonomy')):
            if baseline.get(field):
                manifest.add_input(baseline[field], role=f"{role}:{baseline.get('dataset', 'unnamed')}")
    if args.ref:
        manifest.add_input(args.ref, role='taxonomy_reference')
    if args.anchors:
        manifest.add_input(args.anchors, role='tree_anchors')
    staged = outdir / '.configured_baselines.sqlite'
    lock_path = original.with_name(original.name + '.lock')
    with open(lock_path, 'a+') as lock:
        fcntl.flock(lock.fileno(), fcntl.LOCK_EX)
        try:
            staged.unlink(missing_ok=True)
            if original.exists():
                with sqlite3.connect(str(original)) as source, sqlite3.connect(str(staged)) as target:
                    source.backup(target)
            else:
                Database(str(staged)).initialise()

            datasets = []
            for index, baseline in enumerate(baselines, start=1):
                required = {'dataset', 'fasta', 'tier'}
                missing = required - set(baseline)
                if missing:
                    raise ValueError(f"Baseline profile entry {index} is missing: {', '.join(sorted(missing))}")
                dataset = str(baseline['dataset'])
                datasets.append(dataset)
                slug = re.sub(r'[^A-Za-z0-9_.-]+', '_', dataset).strip('._') or f'baseline_{index}'
                child = argparse.Namespace(**vars(args))
                child.db = str(staged)
                child.fasta = baseline['fasta']
                child.dataset = dataset
                child.baseline_tier = baseline['tier']
                child.taxa = baseline.get('taxa')
                child.taxa_assignments = baseline.get('taxonomy_assignments')
                child.classify = bool(baseline.get('classify', False))
                child.build_tree = False
                child.out = str(outdir / 'baselines' / f'{index:02d}_{slug}')
                cmd_filing_cabinet(child)

            project_db = Database(str(staged))
            if getattr(args, 'build_tree', False):
                placeholders = ','.join('?' for _ in datasets)
                with project_db.connect() as conn:
                    rows = conn.execute(
                        f"SELECT id, sequence FROM sequences WHERE dataset IN ({placeholders}) "
                        "AND sequence IS NOT NULL AND sequence != '' ORDER BY dataset, id",
                        tuple(datasets),
                    ).fetchall()
                    taxonomy_rows = conn.execute(
                        f"SELECT s.id, t.taxonomy, t.confidence FROM sequences s "
                        f"LEFT JOIN taxonomy t ON s.id=t.id WHERE s.dataset IN ({placeholders}) "
                        "ORDER BY s.dataset, s.id",
                        tuple(datasets),
                    ).fetchall()
                if not rows:
                    raise RuntimeError('No marker sequences were available across configured baselines to build a tree')
                combined_fasta = outdir / 'configured_baselines.fasta'
                write_fasta(rows, str(combined_fasta))
                write_combined_taxonomy_tsv(outdir / 'filing_cabinet_combined_taxonomy.tsv', taxonomy_rows)
                tree.initialise_or_update_tree(
                    ref_fasta=getattr(args, 'ref', None), user_fasta=str(combined_fasta),
                    outdir=str(outdir), db=None, threads=int(getattr(args, 'threads', 4) or 4),
                    anchor_file=getattr(args, 'anchors', None),
                    tree_method=getattr(args, 'tree_method', 'fasttree'),
                )
                manifest.add_output(combined_fasta, role='combined_baseline_markers')
                manifest.add_output(outdir / 'current_alignment.fasta', role='alignment')
                manifest.add_output(outdir / 'current_tree.nwk', role='tree')

            with sqlite3.connect(str(staged)) as conn:
                integrity = conn.execute('PRAGMA integrity_check').fetchone()[0]
                total = conn.execute(
                    f"SELECT COUNT(*) FROM sequences WHERE dataset IN ({','.join('?' for _ in datasets)})",
                    tuple(datasets),
                ).fetchone()[0]
            if integrity != 'ok':
                raise RuntimeError(f'configured baseline database failed integrity_check: {integrity}')
            publish = original.with_name(original.name + '.publishing')
            publish.unlink(missing_ok=True)
            with sqlite3.connect(str(staged)) as source, sqlite3.connect(str(publish)) as target:
                source.backup(target)
            os.replace(publish, original)
            staged.unlink(missing_ok=True)
            manifest.add_stage('filing_cabinet', 'COMPLETE', detail=f'{total} records across {len(datasets)} baselines')
            manifest.finish('COMPLETE')
            manifest.add_output(original, role='project_database')
            print(f'[filing-cabinet] Registered {total} sequence record(s) across {len(datasets)} configured baselines.\n  Project database: {original}\n  Backbone output : {outdir}')
        except BaseException as exc:
            manifest.finish('FAILED', error=exc)
            raise
        finally:
            fcntl.flock(lock.fileno(), fcntl.LOCK_UN)


