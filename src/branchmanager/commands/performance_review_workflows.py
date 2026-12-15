"""Production CLI workflow implementations extracted from cli_core.

The shared namespace is populated by cli_core after all workflow modules are
loaded. This preserves the existing workflow contracts while allowing the
CLI entrypoint to remain an orchestration layer.
"""

from __future__ import annotations

def _cmd_performance_review_impl(args):
    db = Database(args.db)
    db.initialise()
    # Marker evidence registry is additive to the legacy sequence/provenance tables.
    # Backfill once before the first v1 assessment so existing curated baselines and
    # accepted partner markers are classified under the explicit evidence policy.
    try:
        from branchmanager.marker_evidence import ensure_marker_evidence_schema, backfill_legacy_marker_evidence
        ensure_marker_evidence_schema(db)
        backfill_legacy_marker_evidence(db)
    except Exception as exc:
        raise RuntimeError(f'Could not initialise marker evidence registry: {exc}') from exc
    outdir = args.out
    threads = int(getattr(args, 'threads', 4) or 4)
    os.makedirs(outdir, exist_ok=True)
    _configure_logging(outdir)
    logging.getLogger(__name__).info("[PERFORMANCE REVIEW] Starting run pipeline (input=%s)", args.input)
    domain_filter = _sequence_domain_filter(args)
    logging.getLogger(__name__).info(
        "[PERFORMANCE REVIEW] Sequence-domain profile: %s",
        _sequence_domain_label(domain_filter),
    )
    effective_ref, effective_taxa_tsv, assignment_tsv = _resolve_reference_inputs(
        getattr(args, 'ref', None),
        getattr(args, 'taxa', None),
        getattr(args, 'taxa_assignments', None),
        source_fasta_path=args.input,
        log_prefix='[PERFORMANCE REVIEW]',
    )
    if not effective_ref:
        raise SystemExit("[PERFORMANCE REVIEW] A reference FASTA is required via --ref, or `--taxa-assignments` must point to a GTDB/reference FASTA rather than a taxonomy assignment table.")
    if getattr(args, 'command', None) == 'performance-review' and not getattr(args, 'partner_metadata', None):
        raise SystemExit(
            '[PERFORMANCE REVIEW] --partner-metadata / --sequencing-metadata is required: '
            'a cumulative CSV/TSV ledger with sequence IDs, partner acronyms, optional selection commitments, and already-sequenced status.'
        )

    _load_performance_review_baseline(args, db, outdir, effective_ref, effective_taxa_tsv, threads)
    if (
        hasattr(args, 'skip_chimera_check')
        and getattr(args, 'command', None) == 'performance-review'
    ):
        baseline_datasets = db.get_dataset_names_by_role('baseline')
        if not baseline_datasets:
            raise SystemExit(
                '[PERFORMANCE REVIEW] No cultured baseline is registered. Supply --baseline-fasta for this run '
                'or establish it first with `branchmanager filing-cabinet`.'
            )

    # QC. An explicit APPROVE_FAIL_QC decision must survive this generic
    # length/N prefilter; otherwise a reviewer-approved short/high-N sequence
    # would be silently removed before the marker-provenance workflow can use it.
    manual_approved_ids = set()
    review_path = getattr(args, 'marker_review', None)
    if review_path:
        from branchmanager.marker_provenance import _review_decisions
        reviewed = _review_decisions(review_path)
        manual_approved_ids = {
            sequence_id for sequence_id, review in reviewed.items()
            if str(review.get('decision') or '').upper() == 'APPROVE_FAIL_QC'
        }
    qc_out = qc.run_qc(
        args.input,
        outdir,
        min_len=getattr(args, 'min_len', 800),
        max_n_percent=getattr(args, 'max_n_percent', 5.0),
        manual_approved_ids=manual_approved_ids,
    )

    # Preserve every isolate ID, including exact marker-sequence duplicates.
    # Distinct isolates can still contain different genomes or provide useful
    # DNA-extraction backups; optional tree collapsing handles visual density.
    candidate_input = qc_out

    # Map user-provided IDs to runtime IDs and insert them into the DB.
    from branchmanager.utils.fasta import read_fasta, write_fasta
    current_dataset_fasta = Path(outdir) / 'current_dataset_sequences.fasta'
    used_ids = set(db.get_all_ids())
    orig_to_short = {}
    mapped_records = []
    initial_marker_records = []
    pending_initial_markers = {}
    replaced_marker_records = []
    skipped_existing = 0
    resequencing_decisions = []
    replacement_report_rows = []
    provenance_for_replacements = {}
    declined_resequencing_ids = set()
    failed_resequencing_ids = set()

    def _incoming_ab1_files(sequence_id):
        """Find raw-read paths recorded alongside the incoming marker FASTA."""
        from branchmanager.marker_provenance import _read_table
        files = set()
        input_parent = Path(args.input).expanduser().resolve().parent
        for read_qc in (input_parent / 'read_qc.tsv', Path(outdir) / 'read_qc.tsv'):
            if not read_qc.is_file():
                continue
            for row in _read_table(read_qc):
                row_id = row.get('sequenceid') or row.get('sequence_id') or ''
                source = row.get('sourcefile') or row.get('source_file') or ''
                if row_id == sequence_id and source and Path(source).suffix.lower() in {'.ab1', '.abi'}:
                    files.add(str(Path(source).expanduser()))
        return sorted(files)

    def _write_resequencing_decisions():
        if not resequencing_decisions:
            return
        decision_path = Path(outdir) / 'resequencing_conflicts.tsv'
        with open(decision_path, 'w', newline='') as handle:
            writer = csv.DictWriter(
                handle, fieldnames=[
                    'sequence_id', 'incoming_ab1_files', 'decision', 'qc_class', 'qc_reasons',
                    'qc_review_decision', 'detail',
                ], delimiter='\t',
            )
            writer.writeheader(); writer.writerows(resequencing_decisions)

    # If the user requested a kingdom filter, classify the QC-passing input
    # before insertion so only sequences assigned to that domain are retained.
    early_class_out = None
    allowed_qids = None
    kingdom = domain_filter
    if kingdom:
        kingdom_text = str(kingdom)
        if not effective_ref:
            logging.getLogger(__name__).warning("[PERFORMANCE REVIEW] --sequence-domain specified but no reference FASTA was available; cannot classify to filter; proceeding without domain filtering")
            allowed_qids = None
        else:
            try:
                logging.getLogger(__name__).info("[PERFORMANCE REVIEW] Running pre-insert classification to filter by domain=%s", kingdom)
                early_class_out = classify.run_classification(
                    str(candidate_input), outdir, ref_fasta=effective_ref,
                    taxa_tsv=effective_taxa_tsv, threads=threads,
                    db_name=getattr(args, 'ref_name', None) or _classify_derive_db_name(effective_ref),
                )
                if getattr(args, 'partner_metadata', None):
                    allowed_qids = _validate_partner_taxonomy(
                        early_class_out, args.partner_metadata, kingdom_text, outdir,
                        input_fasta=str(candidate_input),
                    )
                else:
                    allowed_qids = _classification_ids_matching_kingdom(early_class_out, kingdom_text)
                logging.getLogger(__name__).info("[PERFORMANCE REVIEW] Domain/taxon validation: %d QC-passing sequences retained for %s", len(allowed_qids), kingdom)
            except Exception as e:
                raise SystemExit(f'[PERFORMANCE REVIEW] Domain classification/filtering failed: {e}')

    for h, s in read_fasta(candidate_input):
        # if kingdom filtering is active, skip sequences that did not match
        if allowed_qids is not None:
            # try a few candidate header forms for matching
            candidates = [h, h.split('|')[-1], h.split()[-1] if h.split() else h]
            hit = False
            for c in candidates:
                if c in allowed_qids:
                    hit = True
                    break
            if not hit:
                continue

        # If DB already contains this sequence ID (or another alias), we still
        # want to include it in the tree for visualisation, but we use the
        # existing DB ID so downstream taxonomy/metadata resolve consistently.
        # The "INSERT OR IGNORE" during insert_sequences will prevent DB duplicates.
        existing_id = db.resolve_sequence_id(h)
        if existing_id and existing_id in used_ids:
            with db.connect() as conn:
                stored_row = conn.execute(
                    'SELECT sequence FROM sequences WHERE id=?', (existing_id,),
                ).fetchone()
            if stored_row and not str(stored_row[0] or '').strip():
                previous_pending = pending_initial_markers.get(existing_id)
                if previous_pending is not None and previous_pending != s:
                    raise SystemExit(
                        f'[PERFORMANCE REVIEW] Multiple different marker sequences were submitted for '
                        f'markerless isolate {existing_id!r} in one run.'
                    )
                if previous_pending is None:
                    pending_initial_markers[existing_id] = s
                    initial_marker_records.append((existing_id, s))
                    mapped_records.append((existing_id, s))
                orig_to_short[h] = existing_id
                try:
                    canonical_id = canonicalise_sequence_id(h)
                    if canonical_id:
                        orig_to_short[canonical_id] = existing_id
                except Exception:
                    pass  # could not canonicalise sequence ID for orig_to_short
                continue
            try:
                db.assert_sequence_compatible(existing_id, s)
            except ValueError as e:
                incoming_files = _incoming_ab1_files(existing_id)
                print(f'[DB] {e}')
                if incoming_files:
                    print(f'[DB] Incoming AB1 files for {existing_id}:')
                    for incoming_file in incoming_files:
                        print(f'  {incoming_file}')
                else:
                    print(f'[DB] No AB1 paths were found in read_qc.tsv for {existing_id}.')
                replacement_policy = str(getattr(args, 'replacement_policy', 'prompt') or 'prompt').lower()
                if replacement_policy == 'approve_qc_pass':
                    approved = True
                    response = 'yes (policy: approve_qc_pass)'
                elif replacement_policy == 'approve_all':
                    approved = True
                    response = 'yes (policy: approve_all)'
                elif replacement_policy == 'decline':
                    approved = False
                    response = 'no (policy: decline)'
                else:
                    try:
                        response = input(f'Treat this as a resequenced marker and re-examine isolate {existing_id}? [y/N] ').strip().lower()
                    except EOFError:
                        response = ''
                    approved = response in {'y', 'yes'}
                decision_row = {
                    'sequence_id': existing_id,
                    'incoming_ab1_files': ';'.join(incoming_files),
                    'decision': 'YES' if approved else 'NO',
                    'qc_class': '', 'qc_reasons': '', 'qc_review_decision': '',
                    'detail': str(e),
                }
                resequencing_decisions.append(decision_row)
                _write_resequencing_decisions()
                provenance_row = {}
                if approved:
                    from branchmanager.marker_provenance import load_marker_provenance
                    if existing_id not in provenance_for_replacements:
                        replacement_provenance, _qc_source = load_marker_provenance(
                            args.input,
                            qc_path=getattr(args, 'marker_qc', None),
                            review_path=getattr(args, 'marker_review', None),
                            id_map={h: existing_id},
                            accept_unverified=bool(getattr(args, 'accept_unverified_marker_qc', False)),
                            unverified_override_authorizer=getattr(args, 'unverified_override_authorizer', ''),
                            unverified_override_reason=getattr(args, 'unverified_override_reason', ''),
                        )
                        provenance_for_replacements[existing_id] = next(
                            (row for row in replacement_provenance if row.get('sequence_id') == existing_id),
                            {'sequence_id': existing_id},
                        )
                    provenance_row = provenance_for_replacements[existing_id]
                    qc_class = str(provenance_row.get('marker_qc_class') or 'QUALITY_UNVERIFIED').upper()
                    qc_reasons = str(provenance_row.get('marker_qc_reasons') or 'no_marker_qc_sidecar')
                    decision_row['qc_class'] = qc_class
                    decision_row['qc_reasons'] = qc_reasons
                    previous_provenance = db.get_sequence_provenance([existing_id]).get(existing_id, {})
                    previous_qc_class = str(
                        previous_provenance.get('marker_qc_class') or '',
                    ).upper()
                    if (
                        len(s) >= 800
                        and previous_qc_class in _MARKER_QC_RANK
                        and qc_class in _MARKER_QC_RANK
                        and _MARKER_QC_RANK[qc_class] < _MARKER_QC_RANK[previous_qc_class]
                    ):
                        print(
                            f'[DB] Incoming marker for {existing_id} has lower QC '
                            f'({qc_class}) than the stored marker ({previous_qc_class}).'
                        )
                        replacement_policy = str(getattr(args, 'replacement_policy', 'prompt') or 'prompt').lower()
                        if replacement_policy == 'approve_all':
                            approved = True
                            qc_response = 'yes (policy: approve_all)'
                        else:
                            try:
                                qc_response = input(
                                    f'Use the lower-QC incoming marker for {existing_id}? [y/N] ',
                                ).strip().lower()
                            except EOFError:
                                qc_response = ''
                            approved = qc_response in {'y', 'yes'}
                        decision_row['qc_review_decision'] = (
                            'USER_APPROVED_LOWER_QC_REPLACEMENT'
                            if approved else 'USER_DECLINED_LOWER_QC_REPLACEMENT'
                        )
                        if not approved:
                            decision_row['detail'] = (
                                f'{decision_row["detail"]}; lower-QC replacement declined '
                                f'({qc_class} versus {previous_qc_class})'
                            )
                            db.record_marker_replacement_attempt(
                                existing_id, 'LOWER_QC_DECLINED',
                                f'user retained existing {previous_qc_class} marker over incoming {qc_class} marker',
                                source_manifest=str(Path(outdir) / 'run_manifest.json'),
                                source_fasta=str(args.input),
                                incoming_qc_class=qc_class,
                                incoming_qc_reasons=qc_reasons,
                                incoming_sequence=s,
                            )
                    else:
                        decision_row['qc_review_decision'] = 'USER_APPROVED_RESEQUENCING'
                    _write_resequencing_decisions()
                if approved:
                    replacement = {**provenance_row, 'sequence_id': existing_id, 'sequence': s}
                    result = db.replace_selected_markers(
                        [replacement], source_manifest=str(Path(outdir) / 'run_manifest.json'),
                        source_fasta=str(args.input), allow_unselected=True,
                    )[0]
                    replacement_report_rows.append(
                        _marker_replacement_report_row(existing_id, result)
                    )
                    if result.get('status') != 'REPLACED':
                        detail = result.get('detail') or result.get('status')
                        decision_row['detail'] = f'{decision_row["detail"]}; replacement not applied: {detail}'
                        _write_resequencing_decisions()
                        if result.get('status') != 'TOO_SHORT':
                            raise SystemExit(
                                f'[PERFORMANCE REVIEW] Approved resequencing for {existing_id!r} could not be applied '
                                f'({result.get("status")}: {detail}); inspect resequencing_conflicts.tsv and resolve '
                                'the replacement eligibility issue before rerunning the review.'
                            )
                        with db.connect() as conn:
                            existing_row = conn.execute(
                                'SELECT sequence FROM sequences WHERE id=?', (existing_id,),
                            ).fetchone()
                        if not existing_row or not existing_row[0]:
                            raise SystemExit(
                                f'[PERFORMANCE REVIEW] Replacement for {existing_id!r} failed QC and no stored marker '
                                'is available to retain.'
                            )
                        mapped_records.append((existing_id, existing_row[0]))
                        if result.get('status') == 'TOO_SHORT':
                            failed_resequencing_ids.add(existing_id)
                            print(
                                f'[DB] Replacement for {existing_id} did not meet the 800 bp minimum ({detail}); '
                                'retaining and flagging the old marker.'
                            )
                    else:
                        provenance_for_replacements[existing_id] = replacement
                        db.upsert_sequence_provenance([replacement])
                        db.update_isolate_status(
                            existing_id, 'MARKER_REPLACED', detail=result.get('detail', ''),
                            source_file=str(args.input),
                        )
                        mapped_records.append((existing_id, s))
                        replaced_marker_records.append((existing_id, s))
                        short = existing_id
                    _write_resequencing_decisions()
                    short = existing_id
                else:
                    short = existing_id
                    declined_resequencing_ids.add(existing_id)
                    with db.connect() as conn:
                        existing_row = conn.execute(
                            'SELECT sequence FROM sequences WHERE id=?', (existing_id,),
                        ).fetchone()
                    previous_provenance = db.get_sequence_provenance([existing_id]).get(existing_id, {})
                    existing = existing_row[0] if existing_row else None
                    if existing:
                        mapped_records.append((short, existing))
                    else:
                        raise SystemExit(f'[DB] Existing sequence {existing_id!r} could not be loaded after declining resequencing.')
                    lower_qc_declined = (
                        decision_row.get('qc_review_decision') == 'USER_DECLINED_LOWER_QC_REPLACEMENT'
                    )
                    replacement_report_rows.append(_marker_replacement_report_row(
                        existing_id,
                        {
                            'status': 'LOWER_QC_DECLINED' if lower_qc_declined else 'USER_DECLINED',
                            'detail': (
                                f'user retained existing {previous_provenance.get("marker_qc_class") or "QC"} '
                                f'marker over incoming {provenance_row.get("marker_qc_class") or "lower-QC"} marker'
                                if lower_qc_declined
                                else 'user declined replacement; existing marker retained'
                            ),
                            'retained_marker': 'EXISTING',
                            'previous_length': len(existing),
                            'previous_qc_class': previous_provenance.get('marker_qc_class') or '',
                            'previous_qc_reasons': previous_provenance.get('marker_qc_reasons') or '',
                            'previous_read_ids': previous_provenance.get('source_read_ids') or '',
                            'previous_read_files': previous_provenance.get('source_read_files') or '',
                            'incoming_length': len(s) if lower_qc_declined else '',
                            'incoming_qc_class': provenance_row.get('marker_qc_class') or '',
                            'incoming_qc_reasons': provenance_row.get('marker_qc_reasons') or '',
                            'incoming_read_ids': provenance_row.get('source_read_ids') or '',
                            'incoming_read_files': ';'.join(incoming_files),
                        },
                    ))
                orig_to_short[h] = short
                try:
                    cid = canonicalise_sequence_id(h)
                    if cid:
                        orig_to_short[cid] = short
                except Exception:
                    pass  # could not canonicalise sequence ID for orig_to_short
                skipped_existing += 1
                continue
            incoming_files = _incoming_ab1_files(existing_id)
            if incoming_files:
                from branchmanager.marker_provenance import load_marker_provenance
                incoming_rows, _ = load_marker_provenance(
                    args.input,
                    qc_path=getattr(args, 'marker_qc', None),
                    review_path=getattr(args, 'marker_review', None),
                    id_map={h: existing_id},
                    accept_unverified=bool(getattr(args, 'accept_unverified_marker_qc', False)),
                    unverified_override_authorizer=getattr(args, 'unverified_override_authorizer', ''),
                    unverified_override_reason=getattr(args, 'unverified_override_reason', ''),
                )
                incoming = next(
                    (row for row in incoming_rows if row.get('sequence_id') == existing_id),
                    {'sequence_id': existing_id},
                )
                previous = db.get_sequence_provenance([existing_id]).get(existing_id, {})
                merged_provenance = _merge_identical_marker_provenance(previous, incoming)
                db.upsert_sequence_provenance([merged_provenance])
                db.record_marker_replacement_attempt(
                    existing_id, 'SEQUENCE_UNCHANGED',
                    'incoming sequence is identical to the stored marker; existing sequence retained',
                    source_manifest=str(incoming.get('source_manifest') or ''),
                    source_fasta=str(incoming.get('source_sequence_file') or args.input),
                    incoming_qc_class=incoming.get('marker_qc_class') or '',
                    incoming_qc_reasons=incoming.get('marker_qc_reasons') or '',
                    incoming_sequence=s,
                )
                replacement_report_rows.append(_marker_replacement_report_row(
                    existing_id,
                    {
                        'status': 'SEQUENCE_UNCHANGED',
                        'detail': 'incoming sequence is identical to the stored marker; incoming read provenance recorded',
                        'retained_marker': 'EXISTING',
                        'comparison': 'SEQUENCE_IDENTICAL',
                        'previous_length': len(s),
                        'incoming_length': len(s),
                        'previous_qc_class': previous.get('marker_qc_class') or '',
                        'incoming_qc_class': incoming.get('marker_qc_class') or '',
                        'previous_qc_reasons': previous.get('marker_qc_reasons') or '',
                        'incoming_qc_reasons': incoming.get('marker_qc_reasons') or '',
                        'previous_read_ids': previous.get('source_read_ids') or '',
                        'incoming_read_ids': incoming.get('source_read_ids') or '',
                        'previous_used_read_ids': previous.get('source_used_read_ids') or '',
                        'incoming_used_read_ids': incoming.get('source_used_read_ids') or '',
                        'previous_read_count': _used_marker_read_count(
                            previous.get('source_used_read_ids'),
                            previous.get('source_read_ids'),
                            previous.get('marker_qc_reasons'),
                        ),
                        'incoming_read_count': _used_marker_read_count(
                            incoming.get('source_used_read_ids'),
                            incoming.get('source_read_ids'),
                            incoming.get('marker_qc_reasons'),
                        ),
                        'previous_read_files': previous.get('source_read_files') or '',
                        'incoming_read_files': ';'.join(incoming_files),
                        'previous_sequence_sha256': previous.get('source_sequence_sha256') or '',
                        'incoming_sequence_sha256': incoming.get('source_sequence_sha256') or '',
                    },
                ))
            skipped_existing += 1
            short = existing_id
            orig_to_short[h] = short
            try:
                cid = canonicalise_sequence_id(h)
                if cid:
                    orig_to_short[cid] = short
            except Exception:
                pass  # could not canonicalise sequence ID for orig_to_short
            # Still add to mapped_records so it appears in the tree
            mapped_records.append((short, s))
        else:
            try:
                short = db.choose_effective_sequence_id(
                    h,
                    used_ids,
                    shorten_ids=bool(getattr(args, 'shorten_ids', False)),
                )
            except ValueError as e:
                raise SystemExit(f"[PERFORMANCE REVIEW] {e}")
            mapped_records.append((short, s))
            orig_to_short[h] = short
            try:
                cid = canonicalise_sequence_id(h)
                if cid:
                    orig_to_short[cid] = short
            except Exception:
                pass  # could not canonicalise sequence ID for orig_to_short
    if skipped_existing:
        logging.getLogger(__name__).info("[DB] Found %d sequences already in DB; keeping them for tree inclusion", skipped_existing)
    _write_marker_replacement_report(
        Path(outdir) / 'marker_replacement_report.tsv',
        replacement_report_rows,
    )
    write_fasta(
        replaced_marker_records,
        str(Path(outdir) / 'replaced_markers.fasta'),
    )
    write_fasta(mapped_records, str(current_dataset_fasta))
    if resequencing_decisions:
        decision_path = Path(outdir) / 'resequencing_conflicts.tsv'
        _write_resequencing_decisions()
        logging.getLogger(__name__).info('[DB] Resequencing decisions written to %s', decision_path)
    logging.getLogger(__name__).info("[DB] Mapped %d user sequence IDs to runtime IDs and wrote %s", len(mapped_records), current_dataset_fasta)
    if not mapped_records:
        logging.getLogger(__name__).warning(
            '[PERFORMANCE REVIEW] No marker sequences passed QC/domain filtering; failed isolates will be '
            'registered as markerless QC-failed records with no classifier taxonomy.'
        )
    # insert mapped records into DB (dataset provided by user)
    run_dataset = getattr(args, 'dataset', 'user')
    db.upsert_dataset_role(run_dataset, 'candidate', genomes_available=False)
    db.insert_sequences(mapped_records, dataset=run_dataset)
    for sequence_id, sequence in initial_marker_records:
        db.attach_initial_marker_sequence(sequence_id, sequence)
        replacement_report_rows.append(_marker_replacement_report_row(
            sequence_id,
            {
                'status': 'INITIAL_MARKER_ADDED',
                'retained_marker': 'INCOMING',
                'previous_length': 0,
                'incoming_length': len(sequence),
                'detail': 'first passing marker sequence attached to the existing markerless isolate ID',
            },
        ))
    # write mapping file
    try:
        map_path = Path(outdir) / 'user_id_map.tsv'
        _write_id_map_tsv(map_path, ((short, orig) for orig, short in orig_to_short.items()))
        logging.getLogger(__name__).info("[DB] Wrote user id mapping to %s", map_path)
    except Exception as e:
        logging.getLogger(__name__).warning("[DB] Could not write user id mapping file: %s", e)

    for short, _seq in mapped_records:
        orig_to_short[short] = short

    run_metadata = _load_partner_metadata_for_run(
        args,
        db,
        outdir,
        orig_to_short,
        [short for short, _seq in mapped_records],
    )

    # Carry Paper Trail/Merge Meeting quality and raw-read provenance into the persistent
    # project record. Direct FASTA inputs are intentionally QUALITY_UNVERIFIED
    # unless the user supplies an explicit acceptance or review decision.
    try:
        from branchmanager.marker_provenance import load_marker_provenance, write_marker_qc_bridge
        marker_provenance, marker_qc_source = load_marker_provenance(
            args.input,
            qc_path=getattr(args, 'marker_qc', None),
            review_path=getattr(args, 'marker_review', None),
            id_map=orig_to_short,
            accept_unverified=bool(getattr(args, 'accept_unverified_marker_qc', False)),
            unverified_override_authorizer=getattr(args, 'unverified_override_authorizer', ''),
            unverified_override_reason=getattr(args, 'unverified_override_reason', ''),
        )
        mapped_id_set = {short for short, _sequence in mapped_records}
        marker_provenance = [
            row for row in marker_provenance if row.get('sequence_id') in mapped_id_set
        ]
        if declined_resequencing_ids:
            prior_provenance = db.get_sequence_provenance(declined_resequencing_ids)
            marker_provenance = [
                prior_provenance[row['sequence_id']]
                if row['sequence_id'] in declined_resequencing_ids and row['sequence_id'] in prior_provenance
                else row
                for row in marker_provenance
                if row['sequence_id'] not in declined_resequencing_ids or row['sequence_id'] in prior_provenance
            ]
        if provenance_for_replacements:
            marker_provenance = [
                provenance_for_replacements.get(row['sequence_id'], row)
                for row in marker_provenance
            ]
        if failed_resequencing_ids:
            prior_provenance = db.get_sequence_provenance(failed_resequencing_ids)
            marker_provenance = [
                prior_provenance[row['sequence_id']]
                if row['sequence_id'] in prior_provenance
                else row
                for row in marker_provenance
                if row['sequence_id'] not in failed_resequencing_ids or row['sequence_id'] in prior_provenance
            ]
        db.upsert_sequence_provenance(marker_provenance)
        marker_bridge_path = write_marker_qc_bridge(
            Path(outdir) / 'marker_qc_provenance.tsv', marker_provenance,
        )
        existing_statuses = db.get_isolate_statuses(mapped_id_set)
        terminal_states = {
            'SAB_APPROVED', 'DNA_EXTRACTION_PENDING', 'DNA_EXTRACTION_FAILED',
            'LIBRARY_PENDING', 'SEQUENCED', 'GENOME_QC_FAILED', 'GENOME_QC_PASSED', 'WITHDRAWN',
        }
        for row in marker_provenance:
            sequence_id = row['sequence_id']
            if existing_statuses.get(sequence_id, {}).get('status') in terminal_states:
                continue
            qc_class = str(row.get('marker_qc_class') or '').upper()
            # Manual review remains separate from the analytical QC result.
            status = _marker_qc_operational_status(qc_class)
            db.update_isolate_status(
                sequence_id, status,
                detail=str(row.get('marker_qc_reasons') or ''),
                source_file=marker_qc_source or str(Path(args.input).resolve()),
            )
        logging.getLogger(__name__).info(
            '[PERFORMANCE REVIEW] Marker provenance for %d sequence(s) written to %s',
            len(marker_provenance), marker_bridge_path,
        )
    except Exception as exc:
        raise SystemExit(f'[PERFORMANCE REVIEW] Marker-QC provenance could not be established: {exc}')

    try:
        if (
            not mapped_records
            or not hasattr(args, 'skip_chimera_check')
            or getattr(args, 'skip_chimera_check', False)
        ):
            chimera_results = {
                sequence_id: {'call': 'SKIPPED', 'score': None}
                for sequence_id, _sequence in mapped_records
            }
            logging.getLogger(__name__).warning(
                '[PERFORMANCE REVIEW] Chimera screening explicitly skipped; affected marker evidence will require review.'
            )
        else:
            from branchmanager.pipeline import chimera as _chimera
            chimera_report, chimera_results = _chimera.run_reference_screen(
                str(current_dataset_fasta),
                getattr(args, 'chimera_ref', None) or effective_ref,
                outdir,
                threads=threads,
            )
            logging.getLogger(__name__).info('[PERFORMANCE REVIEW] Chimera report written to %s', chimera_report)
        for row in marker_provenance:
            result = chimera_results.get(row['sequence_id'], {'call': 'INDETERMINATE', 'score': None})
            row['chimera_call'] = result.get('call', 'INDETERMINATE')
            row['chimera_score'] = result.get('score')
        db.upsert_sequence_provenance(marker_provenance)
        write_marker_qc_bridge(Path(outdir) / 'marker_qc_provenance.tsv', marker_provenance)
        # Register the exact sequence currently stored in the project DB, not a
        # declined incoming replacement. This is what future novelty runs compare.
        from branchmanager.marker_evidence import upsert_active_marker_evidence
        source_type = str(getattr(args, 'marker_source_type', 'auto') or 'auto').upper()
        if source_type == 'AUTO':
            source_type = 'PARTNER_FASTA'
        preserve_ids = set(declined_resequencing_ids) | set(failed_resequencing_ids)
        evidence_records = []
        for sequence_id, _incoming_sequence in mapped_records:
            if sequence_id in preserve_ids:
                continue
            with db.connect() as conn:
                stored = conn.execute('SELECT sequence FROM sequences WHERE id=?', (sequence_id,)).fetchone()
            if stored and str(stored[0] or '').strip():
                evidence_records.append((sequence_id, str(stored[0])))
        # A cohort FASTA may mix source types; a per-row source in the QC sidecar wins.
        row_source = {
            row['sequence_id']: str(row.get('marker_source_type') or '').upper()
            for row in marker_provenance
        }
        evidence_groups: dict[str, list] = {}
        for record in evidence_records:
            evidence_groups.setdefault(row_source.get(record[0]) or source_type, []).append(record)
        inserted_evidence = []
        for group_source, group_records in evidence_groups.items():
            inserted_evidence.extend(upsert_active_marker_evidence(
                db, group_records, marker_provenance,
                source_type=group_source, dataset=run_dataset, source_file=str(Path(args.input).resolve()),
            ) or [])
        logging.getLogger(__name__).info(
            '[PERFORMANCE REVIEW] Registered %d marker evidence record(s) in the v1 evidence registry',
            len(inserted_evidence),
        )
    except Exception as exc:
        raise SystemExit(f'[PERFORMANCE REVIEW] Reference-based chimera screening failed: {exc}')

    # Resolve alternate references once for every control-flow path. Novelty
    # metrics consume this list even when classification is skipped because
    # no sequences survived QC/domain filtering or assignments were supplied.
    alt_databases = _build_alt_databases(args)

    # classify (or use external taxa assignments if provided)
    class_out = None
    all_class_results: dict = {}
    run_main_db_name: str = (
        getattr(args, 'main_ref', None)
        or getattr(args, 'ref_name', None)
        or _classify_derive_db_name(effective_ref)
        or 'main'
    )
    if not mapped_records:
        class_out = str(Path(outdir) / 'taxonomy.tsv')
        with open(class_out, 'w') as handle:
            handle.write('\t'.join(classify._classification_header(run_main_db_name)) + '\n')
        empty_databases = {run_main_db_name: {}}
        for _ref, _taxa, name in alt_databases:
            empty_databases.setdefault(name, {})
        primary_name = getattr(args, 'ref_name', None) or _classify_derive_db_name(effective_ref)
        empty_databases.setdefault(primary_name, {})
        if len(empty_databases) > 1:
            classify._write_merged_taxonomy(
                outdir, empty_databases, run_main_db_name, [],
            )
    elif assignment_tsv:
        taxa_file = assignment_tsv
        logging.getLogger(__name__).info("[PERFORMANCE REVIEW] Using taxa assignments from %s (skipping classifier)", taxa_file)
        # parse provided taxonomy assignment table and insert taxonomy for mapped runtime ids
        try:
            tax_entries_local = load_taxonomy_entries_from_assignments(
                taxa_file,
                orig_to_short,
                db,
                run_dataset,
                source_fasta_path=args.input,
            )
        except Exception as e:
            raise RuntimeError(f'Failed to read taxonomy assignments {taxa_file}: {e}') from e
        if not tax_entries_local:
            raise RuntimeError('No taxonomy assignment rows mapped to the current Performance Review IDs.')

        # persist taxonomy for mapped ids
        if tax_entries_local:
            try:
                db.insert_taxonomy(tax_entries_local)
                logging.getLogger(__name__).info("[DB] Inserted/updated taxonomy for %d ids from taxa_assignments", len(tax_entries_local))
            except Exception as e:
                raise RuntimeError(f'Failed to store provided taxonomy assignments: {e}') from e

        # create a synthetic classification-like file so downstream code that
        # expects `class_out` can run unchanged. Format: qid\tbest\tidentity\ttaxon\tconfidence
        try:
            class_out_path = Path(outdir) / 'taxa_assignments_classout.tsv'
            with open(class_out_path, 'w') as cf:
                cf.write('id\tbest\tidentity\ttaxon\tconfidence\n')
                try:
                    for row in iter_assignment_rows(taxa_file, source_fasta_path=args.input):
                        qid = row.get('qid', 'NA')
                        tax = row.get('tax') if row.get('tax') is not None else 'NA'
                        conf = row.get('confidence') if row.get('confidence') is not None else 'NA'
                        cf.write(f"{qid}\t\tNA\t{tax}\t{conf}\n")
                except Exception as exc:
                    raise RuntimeError(f'Failed to normalise provided taxonomy assignments: {exc}') from exc
            class_out = str(class_out_path)
        except Exception as exc:
            raise RuntimeError(f'Failed to create normalised taxonomy evidence: {exc}') from exc
    else:
        # Only run classification here if we did not already run an early
        # pre-insert classification for kingdom filtering and the user did
        # not supply taxa_assignments.
        ref_name = getattr(args, 'ref_name', None) or _classify_derive_db_name(effective_ref)
        run_main_db_name = getattr(args, 'main_ref', None) or ref_name

        if alt_databases:
            if early_class_out:
                logging.getLogger(__name__).info(
                    "[PERFORMANCE REVIEW] Domain-filter preclassification will not be reused for final output; "
                    "running multi-database classification so alternate taxonomy is persisted."
                )
            logging.getLogger(__name__).info(
                "[PERFORMANCE REVIEW] Multi-database classification: primary=%s, alt=%s, main=%s",
                ref_name, [n for _, _, n in alt_databases], run_main_db_name,
            )
            logging.getLogger(__name__).info(
                '[PERFORMANCE REVIEW][DIAG] CLASSIFICATION_ORCHESTRATOR_START input=%s primary=%s authoritative=%s alternatives=%s threads=%s',
                current_dataset_fasta, ref_name, run_main_db_name,
                [name for _ref, _taxa, name in alt_databases], threads,
            )
            class_out, all_class_results = classify.run_all_classifications(
                str(current_dataset_fasta), outdir,
                primary_ref=effective_ref,
                primary_taxa=effective_taxa_tsv,
                primary_name=ref_name,
                alt_refs=alt_databases,
                threads=threads,
                main_db=run_main_db_name,
            )
            logging.getLogger(__name__).info(
                '[PERFORMANCE REVIEW][DIAG] CLASSIFICATION_ORCHESTRATOR_COMPLETE primary_output=%s databases=%s result_sizes=%s',
                class_out, list(all_class_results), {name: len(rows) for name, rows in all_class_results.items()},
            )
            logging.getLogger(__name__).info('[PERFORMANCE REVIEW][DIAG] ALT_TAXONOMY_DB_STORE_START')
            _store_alt_taxonomy_in_db(db, all_class_results, run_main_db_name)
            logging.getLogger(__name__).info('[PERFORMANCE REVIEW][DIAG] ALT_TAXONOMY_DB_STORE_COMPLETE')
        elif early_class_out:
            class_out = early_class_out
        else:
            class_out = classify.run_classification(
                str(current_dataset_fasta), outdir, ref_fasta=effective_ref,
                taxa_tsv=effective_taxa_tsv, threads=threads, db_name=ref_name,
            )

    if (
        getattr(args, 'command', None) == 'performance-review'
        and domain_filter in ('bacteria', 'archaea')
        and 'gtdb' not in str(run_main_db_name).lower()
    ):
        raise SystemExit(
            '[PERFORMANCE REVIEW] bacterial/archaeal marker classification requires GTDB as the primary sequence-reference database. '
            'Name the GTDB reference with --ref-name GTDB or select it with --main-ref GTDB. '
            'Other databases remain available through --alt-ref for comparative reporting; partner-catalogue taxon controls pathway routing only, while GTDB/reference taxonomy controls pangenome grouping.'
        )

    # Persist primary classifier evidence before rolling novelty/genome coverage.
    # Partner-catalogue taxonomy is separately retained as the isolate identity standard.
    try:
        logging.getLogger(__name__).info(
            '[PERFORMANCE REVIEW][DIAG] AUTHORITATIVE_CLASSIFICATION_IMPORT_START path=%s database=%s',
            class_out, run_main_db_name,
        )
        tax_entries, dist_entries = load_classification_results_for_dataset(
            class_out or '',
            orig_to_short,
            db,
            run_dataset,
        )
    except Exception as e:
        raise SystemExit(f'[PERFORMANCE REVIEW] Authoritative classification output could not be parsed: {e}')
    logging.getLogger(__name__).info(
        '[PERFORMANCE REVIEW][DIAG] AUTHORITATIVE_CLASSIFICATION_IMPORT_COMPLETE taxonomy_rows=%d distance_rows=%d',
        len(tax_entries), len(dist_entries),
    )
    if tax_entries:
        db.insert_taxonomy(tax_entries)
        logging.getLogger(__name__).info("[DB] Inserted/updated taxonomy for %d ids", len(tax_entries))
    if dist_entries:
        db.insert_distances(dist_entries)
        logging.getLogger(__name__).info("[DB] Inserted/updated distances for %d ids", len(dist_entries))
    classification_evidence = []
    for row in iter_classification_rows(class_out or ''):
        query_id = str(row.get('qid') or '')
        mapped = orig_to_short.get(query_id) or (query_id if query_id in {item[0] for item in mapped_records} else None)
        if not mapped:
            continue
        classification_evidence.append({
            'sequence_id': mapped, 'ref_db': run_main_db_name,
            'best_hit': row.get('best'), 'identity': row.get('identity'),
            'query_coverage': row.get('query_coverage'), 'target_coverage': row.get('target_coverage'),
            'alignment_length': row.get('alignment_length'), 'query_length': row.get('query_length'),
            'target_length': row.get('target_length'), 'mismatches': row.get('mismatches'),
            'gaps': row.get('gaps'), 'source_classifier_confidence': row.get('confidence'),
            'assignment_status': row.get('assignment_status'),
            'taxonomy_support_pct': row.get('taxonomy_support_pct'),
            'taxonomy_candidate_count': row.get('taxonomy_candidate_count'),
            'evidence_tier': row.get('evidence_tier'),
            'alignment_evidence_status': row.get('alignment_evidence_status'),
            'assignment_evidence_level': row.get('assignment_evidence_level'),
            'evidence_interpretation': row.get('evidence_interpretation'),
        })
    db.upsert_classification_evidence(classification_evidence)

    # Register explicit cultured baselines, then migrate unlabelled historical
    # run datasets into the rolling candidate collection.
    novelty_baseline_datasets = _resolve_novelty_baseline_datasets(db, args)
    for baseline_name in novelty_baseline_datasets:
        db.upsert_dataset_role(
            baseline_name, 'baseline', genomes_available=True,
            baseline_tier=_normalise_cli_baseline_tier(baseline_name),
        )
    try:
        registered_roles = db.get_dataset_roles()
        with db.connect() as conn:
            datasets_in_db = [row[0] for row in conn.execute(
                "SELECT DISTINCT dataset FROM sequences WHERE dataset IS NOT NULL AND dataset != ''"
            ).fetchall()]
        for dataset_name in datasets_in_db:
            if dataset_name not in registered_roles:
                db.upsert_dataset_role(dataset_name, 'candidate', genomes_available=False)
    except Exception as e:
        raise RuntimeError(f'Could not establish rolling dataset roles: {e}') from e

    # Assess only this submission. Novelty searches still use every registered
    # candidate and baseline in the database as rolling comparison context.
    metrics_query_fasta = str(current_dataset_fasta)

    # Novelty metrics establish the authoritative project nearest-hit evidence.
    # Legacy novelty.tsv/novelty_matches.tsv are derived from that evidence below,
    # avoiding a second, differently configured search against another project pool.
    target_fasta = getattr(args, 'target', None)
    try:
        novelty_metrics_out = novelty.build_reference_novelty_metrics(
            metrics_query_fasta,
            effective_ref,
            outdir,
            threads=threads,
            db=db,
            run_dataset=run_dataset,
            target_fasta=target_fasta,
            baseline_datasets=novelty_baseline_datasets,
            supplementary_references=alt_databases,
            pangenome_target=getattr(
                args, 'pangenome_target', _selection_sets.DEFAULT_PANGENOME_TARGET,
            ),
        )
        logging.getLogger(__name__).info("[NOVELTY] Wrote novelty metrics to %s", novelty_metrics_out)
        novelty_out = novelty.run_novelty(
            str(current_dataset_fasta), effective_ref, outdir,
            db=db, run_dataset=run_dataset, threads=threads,
            target_fasta=target_fasta,
        )
    except Exception as e:
        raise SystemExit(f'[PERFORMANCE REVIEW] Required novelty metrics failed: {e}')

    # Safety-net: remove any run sequences with explicit non-matching kingdom assignments.
    try:
        _prune_dataset_by_kingdom(db, run_dataset, str(kingdom) if kingdom else None, '[PERFORMANCE REVIEW]')
    except Exception as e:
        raise RuntimeError(f'Final Performance Review domain filtering failed: {e}') from e

    # Initialise cluster-tracking variables used by both the tree section and
    # the assessment section below.  They will be populated if --collapse is
    # active; otherwise they stay empty and the assessment omits cluster columns.
    tree_fasta = current_dataset_fasta
    run_member_to_rep: dict = {}
    run_rep_to_members: dict = {}

    # update tree/alignment
    try:
        # report DB sequence count for diagnostics so users can verify that
        # registered baseline sequences exist and will be used to seed the backbone
        try:
            db_ids = db.get_all_ids()
            logging.getLogger(__name__).info("[TREE] DB contains %d sequences; these will be considered for backbone construction", len(db_ids))
        except Exception:
            logging.getLogger(__name__).info("[TREE] Could not determine DB sequence count before tree build")

        # Optionally collapse highly similar run sequences (for tree readability)
        if getattr(args, 'collapse', False):
            try:
                threshold = float(getattr(args, 'collapse_threshold', 99.9))
            except Exception:
                threshold = 99.9
            # build qid -> tax mapping from classification output so we only
            # cluster sequences that share the same taxonomic assignment
            qid_to_tax = {}
            try:
                if class_out:
                    with open(class_out) as cf:
                        next(cf, None)
                        for line in cf:
                            parts = line.strip().split('\t')
                            if not parts:
                                continue
                            q = parts[0]
                            tax = parts[3] if len(parts) > 3 else None
                            qid_to_tax[q] = tax
            except Exception:
                qid_to_tax = {}

            # group short ids by tax
            taxa_groups = {}
            try:
                for h, s in read_fasta(str(current_dataset_fasta)):
                    tax = qid_to_tax.get(h)
                    taxa_groups.setdefault(tax, []).append((h, s))
            except Exception:
                taxa_groups = {None: []}
            try:
                artefacts = collapse_fasta_within_taxa(
                    taxa_groups,
                    outdir,
                    'current_dataset_collapsed.fasta',
                    'collapsed_map.tsv',
                    'collapsed_members.tsv',
                    threshold=threshold,
                    threads=threads,
                    log_prefix='[COLLAPSE]',
                    strict=True,
                )
                tree_fasta = artefacts.collapsed_path
                run_member_to_rep = artefacts.member_to_rep or {}
                # Build rep -> members mapping
                for mem, rep in run_member_to_rep.items():
                    run_rep_to_members.setdefault(rep, []).append(mem)
                logging.getLogger(__name__).info("[COLLAPSE] Wrote collapsed fasta %s (reps=%d)", tree_fasta, len(artefacts.collapsed_records))
            except Exception as e:
                raise RuntimeError(f'Requested Performance Review collapse failed: {e}') from e

        # Optionally filter by phylum before tree building
        phylum_filter = getattr(args, 'phylum', None)
        if phylum_filter:
            try:
                # Parse classification to extract phylum-level assignments
                phylum_ids = set()
                if class_out:
                    with open(class_out) as cf:
                        next(cf, None)  # skip header
                        for line in cf:
                            parts = line.strip().split('\t')
                            if len(parts) >= 4:
                                qid = parts[0]
                                tax = parts[3]  # Full taxonomy string
                                # Extract phylum from taxonomy (first level after kingdom)
                                # Format is usually: k__Kingdom; p__Phylum; c__Class; ...
                                try:
                                    tax_parts = [t.strip() for t in tax.split(';')]
                                    for part in tax_parts:
                                        if part.startswith('p__'):
                                            phylum_name = part[3:].strip()
                                            # Normalise for comparison (case-insensitive, strip underscores)
                                            if phylum_name.lower().replace('_', '') == phylum_filter.lower().replace('_', ''):
                                                phylum_ids.add(qid)
                                            break
                                except Exception:
                                    pass  # could not parse taxonomy for phylum filter

                # Filter tree_fasta to only include sequences in phylum_ids
                if phylum_ids:
                    filtered_fasta = Path(outdir) / f'tree_sequences_phylum_{phylum_filter}.fasta'
                    filtered_records = []
                    total_checked = 0
                    try:
                        for h, s in read_fasta(str(tree_fasta)):
                            total_checked += 1
                            if h in phylum_ids:
                                filtered_records.append((h, s))
                    except Exception:
                        pass  # could not read tree FASTA for phylum filtering

                    if filtered_records:
                        write_fasta(filtered_records, str(filtered_fasta))
                        logging.getLogger(__name__).info(
                            "[PHYLUM] Filtered tree sequences from %d to %d for phylum: %s",
                            total_checked, len(filtered_records), phylum_filter,
                        )
                        tree_fasta = filtered_fasta
                    else:
                        raise RuntimeError(
                            f"No tree sequences remained for requested phylum '{phylum_filter}'"
                        )
                else:
                    raise RuntimeError(
                        f"Could not find requested phylum '{phylum_filter}' in classification output"
                    )
            except Exception as e:
                raise RuntimeError(f'Phylum filtering failed: {e}') from e

        # pass the Database object so the tree builder can export existing
        # registered baseline sequences from the DB to form the backbone alignment
        _force_rebuild = bool(getattr(args, 'force_rebuild', False))
        try:
            tree_seq_count = sum(1 for line in open(str(tree_fasta)) if line.startswith(">"))
            logging.getLogger(__name__).info("[TREE] About to build/update tree with %d sequences from: %s", tree_seq_count, tree_fasta)
        except Exception as e:
            logging.getLogger(__name__).warning("[TREE] Could not count sequences in tree_fasta: %s", e)
        if _force_rebuild:
            logging.getLogger(__name__).info("[TREE] Force rebuild requested (--force-rebuild/--rebuild-tree); tree will be rebuilt from scratch including all datasets")
        tree.initialise_or_update_tree(
            ref_fasta=effective_ref,
            user_fasta=str(tree_fasta),
            outdir=outdir,
            db=db,
            db_dataset=None,
            threads=threads,
            previous_review=None if _force_rebuild else getattr(args, 'previous_review', None),
            force_rebuild=_force_rebuild,
            anchor_file=getattr(args, 'anchors', None),
            tree_method=getattr(args, 'tree_method', 'fasttree'),
        )
        try:
            warning_rows = tree.collect_tree_build_warnings(user_fasta=str(tree_fasta), anchor_file=getattr(args, 'anchors', None), db=db, db_dataset=None)
            warning_rows.extend(tree.summarise_alignment_quality(str(Path(outdir) / 'current_alignment.fasta')))
            if warning_rows:
                warn_path = tree.write_tree_warning_tsv(outdir, warning_rows)
                logging.getLogger(__name__).warning("[TREE] Tree/alignment warnings written to %s", warn_path)
        except Exception as e:
            logging.getLogger(__name__).warning("[TREE] Failed to summarise tree/alignment quality: %s", e)
    except Exception as e:
        raise SystemExit(f'[PERFORMANCE REVIEW] Required MSA/tree update failed: {e}')

    # Build combined taxonomy for iTOL from DB sequences and current run results.
    combined_path = Path(outdir) / 'combined_taxonomy.tsv'
    merged = {}
    order = []

    try:
        previous_review = getattr(args, 'previous_review', None)
        previous_review_ids = None
        if previous_review:
            try:
                cand = next(
                    (path for path in _combined_taxonomy_candidates(previous_review) if path.exists()),
                    None,
                )
                if cand is not None:
                    previous_review_ids = read_combined_taxonomy_ids(cand)
            except Exception:
                pass  # could not read previous review combined taxonomy

        base_rows = collect_db_taxonomy_rows(db, previous_review_ids if previous_review_ids else None)
        merged_rows = merge_combined_taxonomy_rows(base_rows, class_out or '', orig_to_short, db)
        for rid, tax, conf in merged_rows:
            merged[rid] = (tax if tax is not None else 'NA', conf if conf is not None else 'NA')
            order.append(rid)
    except Exception:
        # fallback: leave merged empty and continue
        pass  # could not build combined taxonomy from DB and classification

    # write merged combined taxonomy preserving order (DB-order first, then new)
    try:
        write_combined_taxonomy_tsv(
            combined_path,
            [(iid, merged.get(iid, ('NA', 'NA'))[0], merged.get(iid, ('NA', 'NA'))[1]) for iid in order],
        )
        logging.getLogger(__name__).info("[ITOL] Wrote combined taxonomy to %s", combined_path)
    except Exception as e:
        logging.getLogger(__name__).warning("[ITOL] Failed to write combined taxonomy: %s", e)

    # Load previous-review ID map for iTOL when --previous-review is provided.
    id_map_for_itol = None
    previous_review = getattr(args, 'previous_review', None)
    if previous_review:
        try:
            id_map = {}
            cand_map = _find_preferred_id_map(str(previous_review))
            if cand_map:
                id_map = _load_id_map_from_tsv(cand_map, db=db)
            if id_map:
                id_map_for_itol = id_map
        except Exception:
            id_map_for_itol = None

        try:
            tree_path = Path(outdir) / 'current_tree.nwk'
            tfile = str(tree_path) if tree_path.exists() else _find_tree_file_in_dir(outdir)
            itol.generate_itol_colours(str(combined_path), outdir, user_colour_csv=getattr(args, 'user_colours', None), id_map=id_map_for_itol, tree_file=tfile, phylum_groups=getattr(args, 'group_phyla', None))
            logging.getLogger(__name__).info("[ITOL] Generated iTOL colour files in %s", outdir)
        except Exception as e:
            logging.getLogger(__name__).warning("[ITOL] Failed to generate iTOL files: %s", e)
    # Generate iTOL colour files for the Performance Review output directory.
    try:
        tree_path = Path(outdir) / 'current_tree.nwk'
        tfile = str(tree_path) if tree_path.exists() else _find_tree_file_in_dir(outdir)
        itol.generate_itol_colours(str(combined_path), outdir, user_colour_csv=getattr(args, 'user_colours', None), id_map=id_map_for_itol, tree_file=tfile, phylum_groups=getattr(args, 'group_phyla', None))
        logging.getLogger(__name__).info("[ITOL] Generated iTOL colour files in %s", outdir)
    except Exception as e:
        logging.getLogger(__name__).warning("[ITOL] Failed to generate iTOL files: %s", e)
    # Optional: write functional annotation iTOL datasets when provided
    try:
        func_tsv = getattr(args, 'functional', None)
        if func_tsv:
            try:
                written = itol.write_functional_annotations(str(func_tsv), outdir, id_map=id_map_for_itol)
                logging.getLogger(__name__).info("[ITOL] Wrote functional annotation iTOL files: %s", ','.join(written) if written else '(none)')
            except Exception as e:
                logging.getLogger(__name__).warning("[ITOL] Functional annotations generation failed: %s", e)
    except Exception:
        pass  # functional annotation argument parsing failed
    # Draft rumen functional groups (auto-generated from output taxonomy)
    if getattr(args, 'draft_rumen_functions', False):
        try:
            tsv_out, itol_out = itol.generate_rumen_function_draft(
                str(combined_path), outdir, id_map=id_map_for_itol
            )
            if tsv_out:
                logging.getLogger(__name__).info("[ITOL] Draft rumen functional annotation: %s", tsv_out)
            if itol_out:
                logging.getLogger(__name__).info("[ITOL] Rumen functional iTOL file: %s", itol_out)
        except Exception as e:
            logging.getLogger(__name__).warning("[ITOL] Draft rumen functions generation failed: %s", e)
    # produce dataset membership band (Filing Cabinet versus review batch)
    try:
        combined_tax = combined_path
        ids_in_order = []
        if combined_tax.exists():
            with open(combined_tax) as ct:
                next(ct, None)
                for line in ct:
                    iid = line.strip().split('\t')[0]
                    if iid:
                        ids_in_order.append(iid)
        # Query DB for exact dataset membership per id to support arbitrary dataset names
        ds_map = {}
        try:
            with db.connect() as conn:
                cur = conn.cursor()
                placeholders = ','.join('?' for _ in ids_in_order) if ids_in_order else ''
                if placeholders:
                    cur.execute(f"SELECT id, dataset FROM sequences WHERE id IN ({placeholders})", tuple(ids_in_order))
                    for iid_row, ds in cur.fetchall():
                        ds_map[iid_row] = ds or ''
        except Exception:
            ds_map = {}

        membership_path = Path(outdir) / 'itol_dataset_membership.itol'
        itol.write_dataset_membership_strip(str(membership_path), ids_in_order, ds_map)
        logging.getLogger(__name__).info("[ITOL] Wrote dataset membership ITOL to %s", membership_path)
        try:
            tree_ids = {
                header for header, _sequence in read_fasta(
                    str(Path(outdir) / 'current_alignment.fasta')
                )
            }
            unresolved_replacements = db.get_unresolved_marker_replacement_failures()
            flagged_tree_ids = set(unresolved_replacements) & tree_ids
            if flagged_tree_ids:
                marker_status_path = Path(outdir) / 'itol_marker_replacement_status.itol'
                itol.write_marker_replacement_strip(
                    str(marker_status_path), ids_in_order, flagged_tree_ids,
                )
                logging.getLogger(__name__).warning(
                    "[ITOL] %d tree leaf/leaves retain an old marker after resequencing QC failed; "
                    "status strip written to %s",
                    len(flagged_tree_ids), marker_status_path,
                )
        except Exception as exc:
            raise RuntimeError(f'Could not annotate retained markers after failed resequencing: {exc}') from exc
        tier_map = {}
        try:
            with db.connect() as conn:
                cur = conn.cursor()
                placeholders = ','.join('?' for _ in ids_in_order) if ids_in_order else ''
                if placeholders:
                    cur.execute(
                        "SELECT s.id, COALESCE(NULLIF(s.baseline_tier, ''), r.baseline_tier), COALESCE(r.role, '') "
                        "FROM sequences s LEFT JOIN dataset_roles r ON r.dataset = s.dataset "
                        f"WHERE s.id IN ({placeholders})",
                        tuple(ids_in_order),
                    )
                    for iid_row, tier, role in cur.fetchall():
                        if role == 'baseline' and str(tier or '').strip().lower() in {'priority', 'secondary'}:
                            tier_map[iid_row] = str(tier).strip().lower()
        except Exception:
            tier_map = {}
        if tier_map:
            tier_path = Path(outdir) / 'itol_baseline_tier.itol'
            itol.write_baseline_tier_strip(str(tier_path), ids_in_order, tier_map)
            logging.getLogger(__name__).info("[ITOL] Wrote baseline-tier ITOL to %s", tier_path)
    except Exception as e:
        logging.getLogger(__name__).warning("[ITOL] Failed to write dataset membership ITOL: %s", e)

    # Add a novelty-gradient colour strip for new sequences.
    try:
        try:
            run_ids = [r[0] for r in mapped_records]
        except Exception:
            run_ids = []
        if not run_ids:
            try:
                with db.connect() as conn:
                    cur = conn.cursor()
                    cur.execute("SELECT id FROM sequences WHERE dataset = ?", (run_dataset,))
                    run_ids = [r[0] for r in cur.fetchall()]
            except Exception:
                run_ids = []

        if run_ids:
            novelty.build_run_novelty_itol(
                outdir,
                run_ids,
                str(current_dataset_fasta),
                db,
                run_dataset,
                orig_to_short,
                threads=getattr(args, 'threads', None),
            )
    except Exception as e:
        logging.getLogger(__name__).warning("[ITOL] Failed to write novelty ITOL: %s", e)

    # placement warning summary combining classification + novelty support
    try:
        if class_out:
            warning_rows = build_placement_warning_rows(class_out, novelty_out, orig_to_short, db)
            if warning_rows:
                warn_path = write_placement_warning_tsv(Path(outdir) / 'placement_warnings.tsv', warning_rows)
                logging.getLogger(__name__).warning("[PERFORMANCE REVIEW] Placement warnings written to %s", warn_path)
            try:
                run_ids_for_assessment = [record[0] for record in mapped_records]
                # Determine which sequences are actually in the tree
                try:
                    _tree_ids = set()
                    for _h, _s in read_fasta(str(tree_fasta)):
                        _tree_ids.add(_h)
                except Exception:
                    _tree_ids = None

                # Collect alt-db taxonomy from DB for the run sequences
                alt_ref_dbs: list = []
                alt_taxonomies: dict = {}
                alt_classification_evidence: dict = {}
                try:
                    alt_ref_dbs = db.get_alt_ref_dbs()
                    if alt_ref_dbs:
                        alt_taxonomies = db.get_taxonomy_alt_for_ids(run_ids_for_assessment)
                        all_classification_evidence = db.get_classification_evidence(run_ids_for_assessment)
                        for (sequence_id, ref_db), evidence_row in all_classification_evidence.items():
                            alt_classification_evidence.setdefault(sequence_id, {})[ref_db] = evidence_row
                        logging.getLogger(__name__).info(
                            "[PERFORMANCE REVIEW] Found alt-db taxonomy for ref_dbs: %s", alt_ref_dbs
                        )
                except Exception as e:
                    logging.getLogger(__name__).warning("[PERFORMANCE REVIEW] Could not load alt-db taxonomy: %s", e)

                assessment_rows = build_sequence_assessment_rows(
                    run_ids_for_assessment,
                    class_out,
                    str(Path(outdir) / 'novelty_metrics.tsv'),
                    warning_rows,
                    orig_to_short,
                    db,
                    member_to_rep=run_member_to_rep if run_member_to_rep else None,
                    rep_to_members=run_rep_to_members if run_rep_to_members else None,
                    tree_ids=_tree_ids,
                    alt_taxonomies=alt_taxonomies,
                    alt_ref_dbs=alt_ref_dbs,
                    alt_classification_evidence=alt_classification_evidence,
                )
                from branchmanager.marker_provenance import marker_qc_flag
                project_provenance = db.get_sequence_provenance(run_ids_for_assessment)
                from branchmanager.marker_evidence import get_active_marker_evidence
                project_marker_evidence = get_active_marker_evidence(db, run_ids_for_assessment)
                unresolved_replacements = db.get_unresolved_marker_replacement_failures(run_ids_for_assessment)
                for assessment_row in assessment_rows:
                    sequence_id = str(assessment_row.get('id'))
                    provenance = project_provenance.get(sequence_id) or {}
                    evidence = project_marker_evidence.get(sequence_id) or {}
                    qc_flag = marker_qc_flag(provenance)
                    assessment_row.update({
                        'marker_source_type': evidence.get('marker_source_type', 'LEGACY_UNKNOWN'),
                        'marker_evidence_tier': evidence.get('marker_evidence_tier', 'LOW'),
                        'marker_review_decision': evidence.get('marker_review_decision', ''),
                        'marker_review_reviewer': evidence.get('marker_review_reviewer', ''),
                        'marker_review_notes': evidence.get('marker_review_notes', ''),
                        'marker_qc_class': provenance.get('marker_qc_class', 'QUALITY_UNVERIFIED'),
                        'marker_qc_recommendation': provenance.get('marker_qc_recommendation', 'MANUAL_REVIEW'),
                        'marker_qc_reasons': provenance.get('marker_qc_reasons', 'no_marker_qc_provenance'),
                        'marker_manual_review_status': provenance.get('manual_review_status', 'NOT_REVIEWED'),
                        'marker_qc_flag': qc_flag or 'MARKER_QC_PASSED',
                        'marker_source_manifest': provenance.get('source_manifest', ''),
                        'chimera_call': provenance.get('chimera_call', 'NOT_RUN'),
                        'chimera_score': provenance.get('chimera_score', 'NA'),
                    })
                    replacement_failure = unresolved_replacements.get(sequence_id)
                    if replacement_failure:
                        assessment_row['marker_qc_flag'] = 'MARKER_REPLACEMENT_QC_FAILED'
                        prior_reasons = str(assessment_row.get('marker_qc_reasons') or '').strip()
                        replacement_reason = (
                            'replacement QC failed; old stored marker retained'
                            + (f': {replacement_failure["detail"]}' if replacement_failure.get('detail') else '')
                        )
                        assessment_row['marker_qc_reasons'] = ';'.join(
                            value for value in (prior_reasons, replacement_reason) if value
                        )
                        qc_flag = 'MARKER_REPLACEMENT_QC_FAILED'
                    if qc_flag:
                        flags = [flag for flag in str(assessment_row.get('placement_flags') or '').split(';') if flag]
                        if qc_flag not in flags:
                            flags.append(qc_flag)
                        assessment_row['placement_flags'] = ';'.join(flags)
                    chimera_call = str(provenance.get('chimera_call') or 'NOT_RUN').upper()
                    if chimera_call != 'PASS':
                        chimera_flag = {
                            'CHIMERA': 'CHIMERA_DETECTED',
                            'INDETERMINATE': 'CHIMERA_INDETERMINATE',
                            'SKIPPED': 'CHIMERA_CHECK_SKIPPED',
                        }.get(chimera_call, 'CHIMERA_NOT_RUN')
                        flags = [flag for flag in str(assessment_row.get('placement_flags') or '').split(';') if flag]
                        if chimera_flag not in flags:
                            flags.append(chimera_flag)
                        assessment_row['placement_flags'] = ';'.join(flags)

                    # Explicitly surface manual approvals that coexist with
                    # severe automated failures. Approval is an auditable
                    # human decision, not evidence that a chimera/QC failure
                    # has been biologically resolved.
                    review_status = str(assessment_row.get('marker_manual_review_status') or '').upper()
                    qc_class = str(assessment_row.get('marker_qc_class') or '').upper()
                    qc_recommendation = str(assessment_row.get('marker_qc_recommendation') or '').upper()
                    chimera_call = str(assessment_row.get('chimera_call') or 'NOT_RUN').upper()
                    severe_reasons = []
                    if chimera_call in {'CHIMERA', 'CHIMERA_CONFIRMED'}:
                        severe_reasons.append('CHIMERA_DETECTED')
                    elif chimera_call == 'INDETERMINATE':
                        severe_reasons.append('CHIMERA_CHECK_INDETERMINATE')
                    if qc_class == 'FAIL_QC' or qc_recommendation in {'RESEQUENCE', 'FAIL_QC'}:
                        severe_reasons.append('MARKER_QC_FAIL_OR_RESEQUENCE')
                    if review_status == 'APPROVED' and severe_reasons:
                        assessment_row['manual_approval_warning'] = ';'.join(severe_reasons)
                        flags = [
                            flag for flag in str(assessment_row.get('placement_flags') or '').split(';')
                            if flag
                        ]
                        if 'MANUAL_APPROVAL_SEVERE_QC_OVERRIDE' not in flags:
                            flags.append('MANUAL_APPROVAL_SEVERE_QC_OVERRIDE')
                        assessment_row['placement_flags'] = ';'.join(flags)

                manual_override_warnings = [
                    {
                        'SequenceID': row.get('id', ''),
                        'PartnerID': row.get('partner_id', ''),
                        'ManualReviewStatus': row.get('marker_manual_review_status', ''),
                        'ManualReviewDecision': row.get('marker_review_decision', ''),
                        'MarkerQCClass': row.get('marker_qc_class', ''),
                        'MarkerQCRecommendation': row.get('marker_qc_recommendation', ''),
                        'ChimeraCall': row.get('chimera_call', ''),
                        'ChimeraScore': row.get('chimera_score', ''),
                        'WarningSeverity': (
                            'CRITICAL' if 'CHIMERA_DETECTED' in str(row.get('manual_approval_warning') or '')
                            else 'HIGH'
                        ),
                        'Warning': row.get('manual_approval_warning', ''),
                        'Reviewer': row.get('marker_review_reviewer', ''),
                        'ReviewNotes': row.get('marker_review_notes', ''),
                    }
                    for row in assessment_rows if row.get('manual_approval_warning')
                ]
                if manual_override_warnings:
                    import csv as _csv
                    warning_path = Path(outdir) / 'manual_qc_override_warnings.tsv'
                    with warning_path.open('w', newline='', encoding='utf-8') as warning_handle:
                        writer = _csv.DictWriter(
                            warning_handle,
                            fieldnames=list(manual_override_warnings[0]),
                            delimiter='\t', lineterminator='\n',
                        )
                        writer.writeheader()
                        writer.writerows(manual_override_warnings)
                    logging.getLogger(__name__).warning(
                        '[MARKER QC] %d manually approved isolate(s) retain severe automated QC/chimera failures; see %s',
                        len(manual_override_warnings), warning_path,
                    )

                mwl_path = getattr(args, 'mwl', None)
                mwl_entries = []
                if mwl_path:
                    try:
                        logging.getLogger(__name__).info(
                            "[MWL] Matching the primary Taxonomy column against MWL. For multi-db runs, set --main-ref to your GTDB reference name."
                        )
                        mwl_entries = _mwl.load_mwl_entries(
                            str(mwl_path),
                            sheet_name=getattr(args, 'mwl_sheet', 'MWL_V1') or 'MWL_V1',
                        )
                        _mwl.annotate_assessment_rows(
                            assessment_rows,
                            mwl_entries,
                            min_rank=getattr(args, 'mwl_min_rank', 'p') or 'p',
                        )
                        mwl_report = _mwl.write_mwl_matches_tsv(
                            Path(outdir) / 'mwl_matches.tsv',
                            assessment_rows,
                        )
                        logging.getLogger(__name__).info(
                            "[MWL] Annotated %d assessment rows with %d MWL entries → %s",
                            len(assessment_rows), len(mwl_entries), mwl_report,
                        )
                    except Exception as e:
                        raise RuntimeError(f'MWL annotation failed: {e}') from e
                _tree_nwk = str(Path(outdir) / 'current_tree.nwk')
                try:
                    _cluster_summary, _clusters_csv, _backup_tsv = _cluster_report.generate_cluster_reports(
                        outdir=outdir,
                        assessment_rows=assessment_rows,
                        tree_path=_tree_nwk if Path(_tree_nwk).exists() else None,
                    )
                    if mwl_entries:
                        try:
                            _mwl.add_evaluation_scores(assessment_rows)
                            _mwl.write_mwl_matches_tsv(Path(outdir) / 'mwl_matches.tsv', assessment_rows)
                        except Exception as _mwe:
                            logging.getLogger(__name__).warning("[MWL] Failed to refresh MWL evaluation scores: %s", _mwe)
                    if _cluster_summary:
                        logging.getLogger(__name__).info(
                            "[CLUSTER] Wrote cluster summary → %s",
                            _cluster_summary,
                        )
                    if _clusters_csv:
                        logging.getLogger(__name__).info(
                            "[CLUSTER] Wrote consolidated cluster membership → %s", _clusters_csv,
                        )
                    if _backup_tsv:
                        logging.getLogger(__name__).info(
                            "[CLUSTER] Wrote backup candidates table → %s", _backup_tsv,
                        )
                except Exception as _ce:
                    raise RuntimeError(f'Cluster report generation failed: {_ce}') from _ce

                # Group nearby assessed leaves into compact, labelled local-clade figures.
                try:
                    if Path(_tree_nwk).exists():
                        _neighbourhood_result = neighbourhood.generate_local_neighbourhood_visuals(
                            tree_path=_tree_nwk,
                            assessment_rows=assessment_rows,
                            db=db,
                            outdir=Path(outdir) / 'neighbourhoods',
                            alignment_path=Path(outdir) / 'current_alignment.fasta',
                            image_format=getattr(args, 'neighbourhood_format', 'png'),
                        )
                        logging.getLogger(__name__).info(
                            "[NEIGHBOURHOOD] %d figure(s), %d/%d assessed sequences resolved",
                            len(_neighbourhood_result['figures']),
                            _neighbourhood_result['resolved'],
                            len(assessment_rows),
                        )
                        if _neighbourhood_result['resolved'] != len(assessment_rows):
                            logging.getLogger(__name__).warning(
                                "[NEIGHBOURHOOD] Local tree context resolved %d/%d assessed "
                                "sequences; unresolved rows remain in neighbourhood_manifest.tsv "
                                "with LocalNeighbourhoodFigure=NA",
                                _neighbourhood_result['resolved'],
                                len(assessment_rows),
                            )
                    else:
                        logging.getLogger(__name__).warning(
                            "[NEIGHBOURHOOD] No current_tree.nwk was produced; local-clade figures were skipped"
                        )
                except Exception as _ne:
                    raise RuntimeError(f'Local-clade figure generation failed: {_ne}') from _ne

                # Propose rolling primary + backup isolates within the most-specific
                # GTDB rank available, partitioned by local tree clade.
                try:
                    sequencing_sets_path = _selection_sets.build_sequencing_sets(
                        assessment_rows,
                        Path(outdir) / 'sequencing_sets.tsv',
                        tree_path=_tree_nwk if Path(_tree_nwk).exists() else None,
                        db=db,
                        pangenome_target=getattr(
                            args, 'pangenome_target', _selection_sets.DEFAULT_PANGENOME_TARGET,
                        ),
                        candidate_set_size=getattr(
                            args, 'candidate_set_size', _selection_sets.DEFAULT_CANDIDATE_SET_SIZE,
                        ),
                        baseline_redundancy_identity=getattr(
                            args, 'baseline_redundancy_identity',
                            _selection_sets.DEFAULT_BASELINE_REDUNDANCY_IDENTITY,
                        ),
                        baseline_redundancy_min_query_coverage=getattr(
                            args, 'baseline_redundancy_min_query_coverage',
                            _selection_sets.DEFAULT_BASELINE_REDUNDANCY_QUERY_COVERAGE,
                        ),
                        baseline_extension_min_identity=getattr(
                            args, 'baseline_extension_min_identity',
                            _selection_sets.DEFAULT_BASELINE_EXTENSION_MIN_IDENTITY,
                        ),
                        baseline_extension_min_query_coverage=getattr(
                            args, 'baseline_extension_min_query_coverage',
                            _selection_sets.DEFAULT_BASELINE_EXTENSION_MIN_QUERY_COVERAGE,
                        ),
                    )
                    hierarchy_path = _selection_sets.write_pangenome_hierarchy_tsv(
                        assessment_rows,
                        Path(outdir) / 'pangenome_hierarchy.tsv',
                        tree_path=_tree_nwk if Path(_tree_nwk).exists() else None,
                        db=db,
                        pangenome_target=getattr(
                            args, 'pangenome_target', _selection_sets.DEFAULT_PANGENOME_TARGET,
                        ),
                    )
                    logging.getLogger(__name__).info(
                        "[PANGENOME] Wrote rank-stratified catalogue-based analysis to %s",
                        hierarchy_path,
                    )
                    logging.getLogger(__name__).info(
                        "[SELECTION SETS] Wrote rolling clade candidate sets to %s",
                        sequencing_sets_path,
                    )
                    current_statuses = db.get_isolate_statuses(
                        [row.get('id') for row in assessment_rows if row.get('id')]
                    )
                    protected_states = {
                        'SAB_APPROVED', 'DNA_EXTRACTION_PENDING', 'DNA_EXTRACTION_FAILED',
                        'LIBRARY_PENDING', 'SEQUENCED', 'GENOME_QC_FAILED',
                        'GENOME_QC_PASSED', 'WITHDRAWN',
                    }
                    for row in assessment_rows:
                        if str(row.get('sequencing_set_role') or '').upper() not in {'PRIMARY', 'BACKUP'}:
                            continue
                        sequence_id = str(row.get('id') or '')
                        if current_statuses.get(sequence_id, {}).get('status') in protected_states:
                            continue
                        db.update_isolate_status(
                            sequence_id, 'PROPOSED',
                            detail=str(row.get('sequencing_set_reason') or ''),
                            source_file=str(sequencing_sets_path),
                        )
                except Exception as _se:
                    raise RuntimeError(f'Candidate-set generation failed: {_se}') from _se

                # Candidate-set roles/ranks are assigned after local contexts
                # are known. Re-render the same deterministic figure groups so
                # PRIMARY/BACKUP/ALTERNATE labels appear in the final images.
                try:
                    if Path(_tree_nwk).exists():
                        neighbourhood.generate_local_neighbourhood_visuals(
                            tree_path=_tree_nwk,
                            assessment_rows=assessment_rows,
                            db=db,
                            outdir=Path(outdir) / 'neighbourhoods',
                            alignment_path=Path(outdir) / 'current_alignment.fasta',
                            image_format=getattr(args, 'neighbourhood_format', 'png'),
                        )
                except Exception as _ne:
                    raise RuntimeError(f'Ranked local-clade figure refresh failed: {_ne}') from _ne

                # Carry through every partner-submitted isolate ID, even those
                # that never produced a marker sequence (e.g. all reads failed
                # QC before assembly). Without this, such isolates silently
                # disappear from the final reports instead of surfacing as an
                # explicit resequence-required item for the hiring panel.
                try:
                    rejected_rows = _load_rejected_before_assembly(
                        Path(outdir) / 'rejected_before_assembly.tsv'
                    )
                    known_ids = {str(row.get('id')) for row in assessment_rows}
                    added = 0
                    for rejected in rejected_rows:
                        rid = str(rejected['id'])
                        if rid in known_ids:
                            continue
                        assessment_rows.append({
                            'id': rid,
                            'partner_id': rejected.get('partner_id') or rid,
                            'dataset': run_dataset,
                            'selected_for_genome_sequencing': bool(rejected.get('selected_for_sequencing')),
                            'already_sequenced': bool(rejected.get('already_sequenced')),
                            'marker_qc_class': 'FAIL_QC',
                            'marker_qc_recommendation': 'RESEQUENCE',
                            'marker_qc_reasons': rejected.get('reason') or 'no_output_sequence',
                            'marker_manual_review_status': 'NOT_REVIEWED',
                            'marker_qc_flag': 'MARKER_QC_FAILED',
                            'placement_flags': 'NO_MARKER_SEQUENCE',
                            'no_marker_sequence': True,
                            'chimera_call': 'NOT_RUN',
                            'chimera_score': 'NA',
                        })
                        known_ids.add(rid)
                        added += 1
                    if added:
                        logging.getLogger(__name__).info(
                            "[PERFORMANCE REVIEW] Added %d resequence-required placeholder row(s) "
                            "for isolates with no assembled marker sequence", added,
                        )
                    report_ids = {row['sequence_id'] for row in replacement_report_rows}
                    for rejected in rejected_rows:
                        source_id = str(rejected.get('id') or '')
                        resolved_id = db.resolve_sequence_id(source_id) if source_id else None
                        if not resolved_id or resolved_id in report_ids:
                            continue
                        with db.connect() as conn:
                            existing_row = conn.execute(
                                'SELECT length(sequence) FROM sequences WHERE id=?',
                                (resolved_id,),
                            ).fetchone()
                        previous_provenance = db.get_sequence_provenance([resolved_id]).get(resolved_id, {})
                        replacement_report_rows.append(_marker_replacement_report_row(
                            resolved_id,
                            {
                                'status': 'NO_INCOMING_CONSENSUS',
                                'detail': rejected.get('reason') or 'incoming reads did not produce a QC-passing marker consensus',
                                'retained_marker': 'EXISTING' if existing_row else 'NONE',
                                'previous_length': existing_row[0] if existing_row else '',
                                'previous_qc_class': previous_provenance.get('marker_qc_class') or '',
                                'previous_qc_reasons': previous_provenance.get('marker_qc_reasons') or '',
                                'previous_read_ids': previous_provenance.get('source_read_ids') or '',
                                'previous_read_files': previous_provenance.get('source_read_files') or '',
                                'incoming_qc_class': 'FAIL_QC',
                                'incoming_read_files': ';'.join(_incoming_ab1_files(resolved_id)),
                            },
                        ))
                        report_ids.add(resolved_id)
                except Exception as e:
                    logging.getLogger(__name__).warning(
                        "[PERFORMANCE REVIEW] Could not merge rejected-before-assembly isolates into final reports: %s", e
                    )

                try:
                    replacement_report_path = Path(outdir) / 'marker_replacement_report.tsv'
                    _write_marker_replacement_report(
                        replacement_report_path,
                        replacement_report_rows,
                    )
                    history = db.get_marker_replacement_history()
                    history_path = Path(outdir) / 'marker_replacement_history.tsv'
                    fields = [
                        'attempt_id', 'sequence_id', 'status', 'detail', 'old_sequence_sha256',
                        'incoming_sequence_sha256', 'incoming_length', 'incoming_qc_class',
                        'incoming_qc_reasons', 'source_manifest', 'source_fasta', 'attempted_at',
                    ]
                    with open(history_path, 'w', newline='') as handle:
                        writer = csv.DictWriter(handle, fieldnames=fields, delimiter='\t')
                        writer.writeheader()
                        writer.writerows(history)
                    logging.getLogger(__name__).info(
                        "[PERFORMANCE REVIEW] Wrote %d marker replacement attempt(s) to %s",
                        len(history), history_path,
                    )
                    logging.getLogger(__name__).info(
                        "[PERFORMANCE REVIEW] Wrote %d per-isolate replacement outcome(s) to %s",
                        len(replacement_report_rows), replacement_report_path,
                    )
                except Exception as e:
                    raise RuntimeError(f'Marker replacement history could not be written: {e}') from e

                # Final report write after tree-derived fields have been attached.
                assess_path = write_sequence_assessment_tsv(
                    Path(outdir) / 'sequence_assessment.tsv', assessment_rows,
                    assessment_db_name=run_main_db_name,
                )
                selection_summary_path = write_selection_summary_tsv(
                    Path(outdir) / 'selection_summary.tsv', assessment_rows,
                    assessment_db_name=run_main_db_name, db=db,
                )
                baseline_hits_path = write_baseline_hits_tsv(Path(outdir) / 'baseline_hits.tsv', assessment_rows)
                try:
                    snapshot_id = f'{run_dataset}:{Path(outdir).resolve()}'
                    snapshot_source = Path(outdir).resolve() / 'assessment' / 'sequence_assessment.tsv'
                    saved = db.save_assessment_snapshot(
                        snapshot_id,
                        assessment_rows,
                        dataset=run_dataset,
                        source_path=str(snapshot_source),
                    )
                    logging.getLogger(__name__).info(
                        '[ASSESSMENT] Saved %d rows to project snapshot %s', saved, snapshot_id,
                    )
                except Exception as e:
                    raise RuntimeError(f'Could not persist project assessment snapshot: {e}') from e
                logging.getLogger(__name__).info("[PERFORMANCE REVIEW] Wrote sequence assessment to %s", assess_path)
                logging.getLogger(__name__).info("[PERFORMANCE REVIEW] Wrote SAB selection summary to %s", selection_summary_path)
                logging.getLogger(__name__).info("[PERFORMANCE REVIEW] Wrote nearest baseline hit report to %s", baseline_hits_path)

                # Emit a concise summary using the same decisions as selection_summary.tsv.
                try:
                    decisions = [build_selection_decision(row)['decision'] for row in assessment_rows]
                    logging.getLogger(__name__).info(
                        "[ASSESSMENT SUMMARY] %d assessed: %d PRIMARY, %d BACKUP, "
                        "%d DIVERSITY/SECONDARY, %d BASELINE REDUNDANT, %d REVIEW, "
                        "%d TARGET MET, %d ALREADY SEQUENCED. "
                        "See assessment/selection_summary.tsv for the decision table.",
                        len(assessment_rows),
                        sum(d == 'PRIORITISE - SET PRIMARY' for d in decisions),
                        sum(d == 'RESERVE - SET BACKUP' for d in decisions),
                        sum(d in ('STRONG CANDIDATE', 'SECONDARY CANDIDATE', 'SECONDARY - STRAIN DIVERSITY') for d in decisions),
                        sum(d == 'EXCLUDE - BASELINE REDUNDANT' for d in decisions),
                        sum(d.startswith('REVIEW') for d in decisions),
                        sum(d == 'LOWER PRIORITY - TARGET MET' for d in decisions),
                        sum(d == 'ALREADY SEQUENCED' for d in decisions),
                    )
                except Exception:
                    pass  # could not compute assessment summary counts
            except Exception as e:
                raise RuntimeError(f'Required sequence assessment failed: {e}') from e
    except Exception as e:
        raise SystemExit(f'[PERFORMANCE REVIEW] Required assessment/placement reporting failed: {e}')

    # At end of run, keep the externally useful deliverables and organise them
    # into high-level folders.
    try:
        _organise_run_outputs(outdir, primary_db_name=run_main_db_name)
    except Exception as e:
        raise SystemExit(f'[PERFORMANCE REVIEW] Failed to organise required outputs: {e}')

    # Write a manifest after files have been organised.
    try:
        _write_output_explanations(outdir)
    except Exception:
        pass  # could not write output explanations


def cmd_performance_review(args):
    """Run Performance Review transactionally and publish only after validation."""
    import fcntl
    import sqlite3
    import uuid

    # Internal callers predating the CLI command namespace are retained for
    # focused unit tests; every user-facing CLI invocation takes the atomic path.
    if not hasattr(args, 'command') or not hasattr(args, 'skip_chimera_check'):
        return _cmd_performance_review_impl(args)
    original_db = Path(args.db).expanduser().resolve()
    if str(args.db) == ':memory:':
        raise SystemExit('[PERFORMANCE REVIEW] A persistent --db path is required for the rolling workflow.')
    tree.preflight_tree_tools(getattr(args, 'tree_method', 'fasttree'))
    outdir = Path(args.out).expanduser().resolve()
    outdir.mkdir(parents=True, exist_ok=True)
    original_db.parent.mkdir(parents=True, exist_ok=True)
    staged_db = outdir / '.performance_review_project.sqlite'
    lock_path = original_db.with_name(original_db.name + '.lock')
    manifest = RunManifest(outdir, 'performance_review')
    for role, source in (
        ('marker_fasta', args.input), ('partner_metadata', getattr(args, 'partner_metadata', None)),
        ('primary_reference', getattr(args, 'ref', None)), ('reference_taxonomy', getattr(args, 'taxa', None)),
        ('baseline_fasta', getattr(args, 'baseline_fasta', None)), ('mwl', getattr(args, 'mwl', None)),
        ('marker_qc', getattr(args, 'marker_qc', None)), ('marker_review', getattr(args, 'marker_review', None)),
        ('baseline_taxonomy', getattr(args, 'baseline_taxa_assignments', None)),
        ('chimera_reference', getattr(args, 'chimera_ref', None)),
        ('target_collection', getattr(args, 'target', None)),
        ('anchors', getattr(args, 'anchors', None)),
    ):
        if source:
            manifest.add_input(source, role=role, required=True)
    for source in getattr(args, 'alt_ref', None) or []:
        manifest.add_input(source, role='alternate_reference')
    for source in getattr(args, 'alt_taxa', None) or []:
        if source:
            manifest.add_input(source, role='alternate_reference_taxonomy')
    run_id = f"performance-review:{getattr(args, 'dataset', 'dataset')}:{utc_now()}:{uuid.uuid4().hex[:8]}"

    with open(lock_path, 'a+') as lock_handle:
        fcntl.flock(lock_handle.fileno(), fcntl.LOCK_EX)
        try:
            if staged_db.exists():
                staged_db.unlink()
            if original_db.is_file():
                with sqlite3.connect(str(original_db)) as source, sqlite3.connect(str(staged_db)) as target:
                    source.backup(target)
                manifest.add_input(original_db, role='project_database_before')
            staged_args = argparse.Namespace(**vars(args))
            staged_args.db = str(staged_db)
            manifest.add_stage('performance_review', 'RUNNING', detail='taxonomy, novelty, MSA/tree, and assessment')
            _cmd_performance_review_impl(staged_args)

            safe_main = ''.join(
                char if char.isalnum() or char in ('_', '-') else '_'
                for char in str(getattr(args, 'main_ref', None) or getattr(args, 'ref_name', None) or 'GTDB')
            ).strip('_') or 'GTDB'
            required = {
                'full_assessment': outdir / 'assessment' / 'sequence_assessment.tsv',
                'board_summary': outdir / 'assessment' / 'selection_summary.tsv',
                'sequencing_sets': outdir / 'assessment' / 'sequencing_sets.tsv',
                'pangenome_hierarchy': outdir / 'assessment' / 'pangenome_hierarchy.tsv',
                'novelty_metrics': outdir / 'assessment' / 'novelty_metrics.tsv',
                'tree': outdir / 'tree' / 'current_tree.nwk',
                'alignment': outdir / 'tree' / 'current_alignment.fasta',
                'taxonomy': outdir / 'taxonomy' / f'{safe_main}.tsv',
            }
            if not required['taxonomy'].is_file():
                taxonomy_candidates = sorted((outdir / 'taxonomy').glob('*.tsv'))
                if taxonomy_candidates:
                    required['taxonomy'] = taxonomy_candidates[0]
            for role, path in required.items():
                manifest.add_output(path, role=role)
            # Optional per-sequence QC audit outputs are useful even when no
            # manual override was necessary; include whichever were produced.
            for role, name in (
                ('qc_summary', 'qc.stats'),
                ('qc_rejections', 'qc_rejections.tsv'),
                ('qc_manual_overrides', 'qc_manual_overrides.tsv'),
                ('expected_taxonomy_validation', 'expected_taxonomy_validation.tsv'),
            ):
                path = outdir / 'assessment' / name
                if path.is_file():
                    manifest.add_output(path, role=role)
            missing = manifest.verify_required_outputs()
            if missing:
                raise RuntimeError('required Performance Review outputs are missing: ' + ', '.join(missing))

            from branchmanager.reporting import (
                write_decision_changes, write_genome_collection_assessment,
                write_performance_review_dashboard,
            )
            staged = Database(str(staged_db))
            changes = write_decision_changes(staged, outdir / 'assessment' / 'decision_changes.tsv')
            manifest.add_output(changes, role='decision_changes')
            genome_assessment = write_genome_collection_assessment(
                staged, outdir / 'assessment' / 'genome_collection_assessment.tsv',
            )
            manifest.add_output(genome_assessment, role='genome_collection_assessment')
            manifest.add_stage('performance_review', 'COMPLETE')
            manifest.add_stage('hiring_panel', 'COMPLETE', detail='candidate sets and board summary')
            manifest.finish('COMPLETE')
            staged.record_project_run(
                run_id, 'performance_review', 'COMPLETE', dataset=getattr(args, 'dataset', ''),
                manifest_path=str(manifest.json_path),
                started_at=manifest.data['started_at'], completed_at=manifest.data['completed_at'],
            )

            publish_tmp = original_db.with_name(original_db.name + '.publishing')
            if publish_tmp.exists():
                publish_tmp.unlink()
            with sqlite3.connect(str(staged_db)) as source, sqlite3.connect(str(publish_tmp)) as target:
                source.backup(target)
                if target.execute('PRAGMA integrity_check').fetchone()[0] != 'ok':
                    raise RuntimeError('staged project database failed SQLite integrity_check')
            os.replace(publish_tmp, original_db)
            staged_db.unlink(missing_ok=True)
            # Capture the published database (post-assessment) rather than
            # leaving the dashboard labelled with only the pre-run DB hash.
            manifest.add_output(original_db, role='project_database_after')
            dashboard = write_performance_review_dashboard(
                outdir / 'assessment' / 'selection_summary.tsv', outdir,
                sequence_assessment=outdir / 'assessment' / 'sequence_assessment.tsv',
                pangenome_hierarchy=outdir / 'assessment' / 'pangenome_hierarchy.tsv',
                novelty_metrics=outdir / 'assessment' / 'novelty_metrics.tsv',
                run_manifest=outdir / 'run_manifest.json',
                genome_assessment=genome_assessment,
                database=original_db,
            )
            manifest.add_output(dashboard, role='performance_review_dashboard')
        except BaseException as exc:
            manifest.finish('FAILED', error=exc)
            raise
        finally:
            fcntl.flock(lock_handle.fileno(), fcntl.LOCK_UN)


