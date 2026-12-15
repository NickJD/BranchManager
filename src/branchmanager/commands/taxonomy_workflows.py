"""Production CLI workflow implementations extracted from cli_core.

The shared namespace is populated by cli_core after all workflow modules are
loaded. This preserves the existing workflow contracts while allowing the
CLI entrypoint to remain an orchestration layer.
"""

from __future__ import annotations

def _detect_taxon_rank(taxon_query: str, rank_arg: str) -> str:
    """Return the single-letter rank key to filter on.

    Priority:
      1. Explicit ``--rank`` argument (if not 'auto')
      2. GTDB-style prefix embedded in the query (``p__``, ``f__``, ``g__`` …)
      3. Known domain keywords: ``archaea`` / ``bacteria`` → 'd'
      4. Fallback: 'p' (phylum)
    """
    from branchmanager.taxonomy import RANK_ALIASES
    if rank_arg and rank_arg.lower() != 'auto':
        return RANK_ALIASES.get(rank_arg.lower(), rank_arg.lower()[:1])
    if '__' in taxon_query:
        prefix = taxon_query.split('__')[0].lower().strip()
        return RANK_ALIASES.get(prefix, prefix[:1] if prefix else 'p')
    # Bare domain-level keywords — map to 'd' so we filter at domain rank
    if taxon_query.strip().lower() in ('archaea', 'bacteria', 'eukarya', 'eukaryota'):
        return 'd'
    return 'p'


def _strip_rank_prefix(taxon: str) -> str:
    """Strip a GTDB-style rank prefix: 'p__Bacillota' → 'Bacillota'."""
    if '__' in taxon:
        return taxon.split('__', 1)[1].strip()
    return taxon.strip()


def _taxon_name_matches(val: str, query: str) -> bool:
    """Case-insensitive, underscore/space-flexible exact match."""
    import re as _re
    def _n(s): return _re.sub(r'[\s_]+', '_', str(s).strip().lower())
    return bool(val) and _n(val) == _n(query)


def cmd_org_chart(args):
    """Build a focused phylogenetic tree for a specific taxon from an existing DB.

    Fast path: if a ``current_alignment.fasta`` already exists in
    ``--from-dir`` (or the output directory), the matching sequences are
    extracted from that *pre-built* alignment and FastTree is run on the
    subset — no re-alignment needed.

    Slow path (fallback): if no existing alignment is found, the matching
    sequences are exported from the DB and a full MAFFT + FastTree build
    is performed (same as a normal run).
    """
    from branchmanager.pipeline import itol as itol_mod
    from branchmanager.pipeline import tree as tree_mod  # noqa: F401 (used in _build_org_chart)
    from branchmanager.pipeline.workflow_helpers import write_combined_taxonomy_tsv
    from branchmanager.taxonomy import parse_taxon_string
    from branchmanager.utils.fasta import read_fasta, write_fasta  # noqa: F401

    outdir = args.out
    os.makedirs(outdir, exist_ok=True)
    _configure_logging(outdir)
    log = logging.getLogger(__name__)

    taxon_query = args.taxon
    rank_key = _detect_taxon_rank(taxon_query, getattr(args, 'rank', 'auto'))
    taxon_clean = _strip_rank_prefix(taxon_query)
    threads = getattr(args, 'threads', 4)
    min_seqs = getattr(args, 'min_seqs', 3)
    ref_fasta = getattr(args, 'ref', None)
    anchor_file = getattr(args, 'anchors', None)
    from_dir = getattr(args, 'from_dir', None) or outdir
    no_tree = getattr(args, 'no_tree', False)

    log.info(
        "[ORG-CHART] Taxon query: '%s'  rank: '%s'  clean name: '%s'  from-dir: %s",
        taxon_query, rank_key, taxon_clean, from_dir,
    )

    db = Database(args.db)
    db.initialise()

    with db.connect() as conn:
        cur = conn.cursor()
        cur.execute(
            "SELECT s.id, s.sequence, t.taxonomy, t.confidence, s.dataset "
            "FROM sequences s LEFT JOIN taxonomy t ON s.id = t.id"
        )
        all_rows = cur.fetchall()

    matched = []
    for sid, seq, tax, conf, dataset in all_rows:
        if not tax:
            continue
        parsed = parse_taxon_string(tax)
        val = parsed.get(rank_key, '')
        if _taxon_name_matches(val, taxon_clean):
            matched.append((sid, seq or '', tax, conf or 'NA', dataset or ''))

    log.info("[ORG-CHART] DB has %d sequences total; %d match taxon '%s' at rank '%s'",
             len(all_rows), len(matched), taxon_clean, rank_key)

    if len(matched) < min_seqs:
        log.warning(
            "[ORG-CHART] Only %d sequences matched (minimum required: %d). "
            "Check taxon spelling and rank. Available phyla in DB: %s",
            len(matched), min_seqs,
            sorted({parse_taxon_string(r[2]).get('p', 'unknown')
                    for r in all_rows if r[2]}),
        )
        return

    # Collect matched IDs as a set for fast lookup
    matched_ids = {sid for sid, *_ in matched}

    combined_tax_path = Path(outdir) / 'org_chart_combined_taxonomy.tsv'
    write_combined_taxonomy_tsv(
        combined_tax_path,
        [(sid, tax, conf) for sid, _, tax, conf, _ in matched],
    )
    log.info("[ORG-CHART] Wrote taxonomy for %d sequences → %s", len(matched), combined_tax_path)

    summary_path = Path(outdir) / 'org_chart_sequence_list.tsv'
    with open(summary_path, 'w') as sf:
        sf.write('ID\tTaxonomy\tConfidence\tDataset\n')
        for sid, _, tax, conf, dataset in matched:
            sf.write(f"{sid}\t{tax}\t{conf}\t{dataset}\n")
    log.info("[ORG-CHART] Wrote sequence list → %s", summary_path)

    tree_path = Path(outdir) / 'org_chart_tree.nwk'

    if not no_tree:
        _build_org_chart(
            matched=matched,
            matched_ids=matched_ids,
            from_dir=from_dir,
            outdir=outdir,
            tree_path=tree_path,
            ref_fasta=ref_fasta,
            anchor_file=anchor_file,
            threads=threads,
            taxon_clean=taxon_clean,
            log=log,
        )
    else:
        log.info("[ORG-CHART] Tree build skipped (--no-tree).")

    try:
        tfile = str(tree_path) if tree_path.exists() else None
        itol_mod.generate_itol_colours(
            str(combined_tax_path),
            outdir,
            tree_file=tfile,
            phylum_groups=getattr(args, 'group_phyla', None),
        )
        log.info("[ORG-CHART] Generated iTOL colour files in %s", outdir)
    except Exception as e:
        log.warning("[ORG-CHART] iTOL colour generation failed: %s", e)

    # Optional: write functional annotation datasets when provided
    try:
        func_tsv = getattr(args, 'functional', None)
        if func_tsv:
            try:
                written = itol_mod.write_functional_annotations(str(func_tsv), outdir, id_map=None)
                log.info("[ORG-CHART] Wrote functional annotation iTOL files: %s", ','.join(written) if written else '(none)')
            except Exception as e:
                log.warning("[ORG-CHART] Functional annotations generation failed: %s", e)
    except Exception:
        pass  # functional annotation argument parsing failed
    # Draft rumen functional groups
    if getattr(args, 'draft_rumen_functions', False):
        try:
            tsv_out, itol_out = itol_mod.generate_rumen_function_draft(
                str(combined_tax_path), outdir, id_map=None
            )
            if tsv_out:
                log.info("[ORG-CHART] Draft rumen functional annotation: %s", tsv_out)
            if itol_out:
                log.info("[ORG-CHART] Rumen functional iTOL file: %s", itol_out)
        except Exception as e:
            log.warning("[ORG-CHART] Draft rumen functions generation failed: %s", e)

    # One colour per dataset label so users can see which sequences came from
    # which dataset (Filing Cabinet, review batch, etc.) in the same tree view.
    try:
        ids_in_order = [sid for sid, *_ in matched]
        ds_map = {sid: (dataset or 'unknown') for sid, _, _tax, _conf, dataset in matched}
        membership_path = Path(outdir) / 'itol_dataset_membership.itol'
        itol_mod.write_dataset_membership_strip(
            str(membership_path), ids_in_order, ds_map,
            dataset_label='Dataset membership',
        )
        log.info("[ORG-CHART] Wrote dataset membership strip → %s", membership_path)
    except Exception as e:
        log.warning("[ORG-CHART] Dataset membership strip failed: %s", e)

    log.info(
        "[ORG-CHART] Complete. %d sequences, taxon='%s', output=%s",
        len(matched), taxon_query, outdir,
    )
    print(
        f"[org-chart] Done: {len(matched)} sequences for '{taxon_query}' "
        f"→ {outdir}"
    )


def _build_org_chart(
    matched, matched_ids, from_dir, outdir, tree_path,
    ref_fasta, anchor_file, threads, taxon_clean, log,
):
    """Build a FastTree for the given matched sequences.

    Fast path: filter an existing ``current_alignment.fasta`` from
    ``from_dir`` to the matched IDs + any reference anchors already
    embedded in that alignment, then run FastTree directly — no
    re-alignment required.

    Slow path: write the raw sequences as a FASTA and run the full
    ``initialise_or_update_tree`` pipeline (MAFFT → FastTree).
    """
    from branchmanager.pipeline.tree import (
        _run_fasttree, _make_unique_fasta,
        is_ref_anchor,
    )
    from branchmanager.utils.fasta import read_fasta, write_fasta
    from branchmanager.pipeline import tree as tree_mod
    import re

    out = Path(outdir)
    tree.preflight_tree_tools('fasttree', require_mafft=False)
    # Reuse an existing alignment when available.
    aln_candidates = [
        Path(from_dir) / 'current_alignment.fasta',
        Path(from_dir) / 'tree' / 'current_alignment.fasta',
        Path(outdir) / 'current_alignment.fasta',
        Path(outdir) / 'tree' / 'current_alignment.fasta',
    ]
    existing_aln = next((p for p in aln_candidates if p.exists()), None)

    if existing_aln:
        log.info("[ORG-CHART] Fast path: filtering existing alignment %s", existing_aln)
        # Build a normalised ID lookup for the matched IDs
        def _norm_id(x):
            x = str(x).split()[0]
            if '|' in x:
                x = x.split('|')[-1]
            x = re.sub(r'_[0-9]+$', '', x)
            return x.lower()

        matched_norm = {_norm_id(sid) for sid in matched_ids}

        kept = []
        anchors_included = 0
        for header, seq in read_fasta(str(existing_aln)):
            hid = header.split()[0]
            if is_ref_anchor(hid):
                kept.append((header, seq))
                anchors_included += 1
            elif hid in matched_ids or _norm_id(hid) in matched_norm:
                kept.append((header, seq))

        n_data = len(kept) - anchors_included
        log.info(
            "[ORG-CHART] Fast path: %d data sequences + %d anchors extracted from alignment",
            n_data, anchors_included,
        )

        if n_data < 3:
            log.warning(
                "[ORG-CHART] Only %d data sequences found in existing alignment "
                "(IDs may not match). Falling back to slow path.", n_data,
            )
            existing_aln = None   # trigger slow path below
        else:
            org_chart_alignment = out / 'org_chart_alignment.fasta'
            write_fasta(kept, str(org_chart_alignment))
            fasta_for_tree, id_map = _make_unique_fasta(str(org_chart_alignment), out)
            if _run_fasttree(Path(fasta_for_tree), tree_path):
                _finalise_org_chart_tree(out, id_map, tree_path, log)
            else:
                log.warning("[ORG-CHART] FastTree failed on fast path")
            return

    log.info("[ORG-CHART] Slow path: full MAFFT + FastTree build")
    tree.preflight_tree_tools('fasttree', require_mafft=True)
    seqs_fasta = out / 'org_chart_input_sequences.fasta'
    write_fasta([(sid, seq) for sid, seq, *_ in matched], str(seqs_fasta))

    # Empty FASTA as user_fasta; all sequences go in via the FASTA directly
    # by passing them as user_fasta and disabling DB pull (db=None)
    try:
        tree_mod.initialise_or_update_tree(
            ref_fasta=ref_fasta or '',
            user_fasta=str(seqs_fasta),
            outdir=outdir,
            db=None,
            threads=threads,
            anchor_file=anchor_file,
            force_rebuild=True,
        )
        # The standard pipeline writes to current_tree.nwk; copy/rename
        default_tree = out / 'current_tree.nwk'
        if default_tree.exists():
            import shutil
            shutil.copy2(str(default_tree), str(tree_path))
            log.info("[ORG-CHART] Slow path tree written → %s", tree_path)
    except Exception as e:
        log.warning("[ORG-CHART] Slow path tree build failed: %s", e)


def _finalise_org_chart_tree(out: Path, id_map: dict, tree_path: Path, log) -> None:
    """Remap IDs, prune anchors, and label internal nodes for Org Chart output."""
    from branchmanager.pipeline.tree import (
        _repair_internal_node_label_delimiters, _label_internal_nodes,
        _prune_anchor_leaves, REF_ANCHOR_PREFIX,
    )
    if not tree_path.exists():
        return
    newick = tree_path.read_text()
    if id_map:
        for new_id, orig_id in id_map.items():
            newick = newick.replace(new_id, orig_id)
    before = newick.count(REF_ANCHOR_PREFIX)
    newick = _prune_anchor_leaves(newick)
    after = newick.count(REF_ANCHOR_PREFIX)
    if before:
        log.info("[ORG-CHART] Pruned %d anchor leaves from focused-tree newick", before - after)
    newick = _repair_internal_node_label_delimiters(newick)
    newick = _label_internal_nodes(newick)
    tree_path.write_text(newick)
    log.info("[ORG-CHART] Focused tree finalised → %s", tree_path)


def cmd_label_maker(args):
    db = Database(args.db)
    db.initialise()
    outdir = args.out
    os.makedirs(outdir, exist_ok=True)
    _configure_logging(outdir)
    log = logging.getLogger(__name__)

    try:
        with db.connect() as conn:
            cur = conn.cursor()
            # If the outdir contains a Filing Cabinet combined taxonomy file, prefer
            # to use only those IDs so the regenerated iTOL matches the previous review
            # statistics. This mirrors the behaviour used during `run` when a
            # --previous-review is supplied.
            try:
                p = Path(outdir)
                # Prefer an existing combined taxonomy file in the outdir, but
                # only if it contains data (header + >=1 data row). Fall back
                # to the DB-wide query otherwise to avoid regenerating empty
                # iTOL outputs when a stub file exists.
                previous_review_file = None
                for cand in _combined_taxonomy_candidates(p):
                    if not cand.exists():
                        continue
                    try:
                        # count lines cheaply
                        with open(cand) as pf:
                            cnt = sum(1 for _ in pf)
                        if cnt > 1:
                            previous_review_file = cand
                            break
                        else:
                            # file exists but only header or empty -> ignore
                            continue
                    except Exception:
                        continue  # could not count lines in candidate taxonomy file
                previous_review_ids = None
                if previous_review_file is not None:
                    previous_review_ids = read_combined_taxonomy_ids(previous_review_file)
                else:
                    previous_review_ids = None
            except Exception:
                pass  # could not discover previous review taxonomy file

            previous_review_id_list = previous_review_ids if isinstance(previous_review_ids, list) else []

            # fetch id, taxonomy, confidence and dataset for all sequences (or filter)
            if getattr(args, 'include_datasets', None):
                ds_list = [d.strip() for d in args.include_datasets.split(',') if d.strip()]
                placeholders = ','.join('?' for _ in ds_list)
                cur.execute(f"SELECT s.id, t.taxonomy, t.confidence, s.dataset FROM sequences s LEFT JOIN taxonomy t ON s.id = t.id WHERE s.dataset IN ({placeholders})", tuple(ds_list))
            elif previous_review_id_list:
                placeholders = ','.join('?' for _ in previous_review_id_list)
                cur.execute(f"SELECT s.id, t.taxonomy, t.confidence, s.dataset FROM sequences s LEFT JOIN taxonomy t ON s.id = t.id WHERE s.id IN ({placeholders})", tuple(previous_review_id_list))
            else:
                cur.execute("SELECT s.id, t.taxonomy, t.confidence, s.dataset FROM sequences s LEFT JOIN taxonomy t ON s.id = t.id")
            rows = cur.fetchall()
    except Exception as e:
        log.warning("[LABEL-MAKER] Failed to query DB: %s", e)
        return

    try:
        kingdom = _sequence_domain_filter(args, default=None)
        if kingdom:
            kingdom_text = str(kingdom)
            rows = [row for row in rows if row[1] and taxonomy_matches_kingdom(str(row[1]), kingdom_text)]
            log.info("[LABEL-MAKER] Retained %d rows after kingdom filter=%s", len(rows), kingdom)
    except Exception as e:
        log.warning("[LABEL-MAKER] Kingdom filter failed: %s", e)

    combined_path = Path(outdir) / 'combined_taxonomy.tsv'
    try:
        write_combined_taxonomy_tsv(combined_path, [(rid, tax, conf) for rid, tax, conf, ds in rows])
        log.info("[LABEL-MAKER] Wrote combined taxonomy for %d ids to %s", len(rows), combined_path)
    except Exception as e:
        log.warning("[LABEL-MAKER] Failed to write combined taxonomy: %s", e)
        return

    # call itol generator
    try:
        tree_path = Path(outdir) / 'current_tree.nwk'
        tfile = str(tree_path) if tree_path.exists() else _find_tree_file_in_dir(outdir)
        itol.generate_itol_colours(str(combined_path), outdir, tree_file=tfile, phylum_groups=getattr(args, 'group_phyla', None))
        log.info("[LABEL-MAKER] Generated iTOL colour files in %s", outdir)
    except Exception as e:
        log.warning("[LABEL-MAKER] Colour generation failed: %s", e)

    # Optional: write functional annotation datasets when provided
    try:
        func_tsv = getattr(args, 'functional', None)
        if func_tsv:
            try:
                written = itol.write_functional_annotations(str(func_tsv), outdir, id_map=None)
                log.info("[LABEL-MAKER] Wrote functional annotation iTOL files: %s", ','.join(written) if written else '(none)')
            except Exception as e:
                log.warning("[LABEL-MAKER] Functional annotations generation failed: %s", e)
    except Exception:
        pass  # functional annotation argument parsing failed
    # Draft rumen functional groups
    if getattr(args, 'draft_rumen_functions', False):
        try:
            tsv_out, itol_out = itol.generate_rumen_function_draft(str(combined_path), outdir, id_map=None)
            if tsv_out:
                log.info("[LABEL-MAKER] Draft rumen functional annotation: %s", tsv_out)
            if itol_out:
                log.info("[LABEL-MAKER] Rumen functional iTOL file: %s", itol_out)
        except Exception as e:
            log.warning("[LABEL-MAKER] Draft rumen functions generation failed: %s", e)

    # build dataset membership strip
    try:
        ids_in_order = [r[0] for r in rows]
        ds_map = {r[0]: (r[3] or '') for r in rows}
        membership_path = Path(outdir) / 'itol_dataset_membership.itol'
        itol.write_dataset_membership_strip(str(membership_path), ids_in_order, ds_map)
        log.info("[LABEL-MAKER] Wrote dataset membership iTOL file to %s", membership_path)
    except Exception as e:
        log.warning("[LABEL-MAKER] Failed to build/write dataset membership iTOL file: %s", e)

    # write explanations for regenerated outputs
    try:
        _write_output_explanations(outdir)
    except Exception:
        pass  # could not write output explanations


# build_parser() moved to branchmanager.cli.parser (1,217 lines extracted)
# Imported at top of file.

def cmd_background_check(args):
    """Run the reusable Background Check classification workflow."""
    from branchmanager.pipeline import background_check as _background_check_module

    outdir = args.out
    os.makedirs(outdir, exist_ok=True)
    _configure_logging(outdir)
    log = logging.getLogger(__name__)

    # Parse datasets — supports two input styles:
    #   Style A (flat pairs):  --dataset Name1 /path1 Name2 /path2 ...
    #   Style B (NAME=FASTA):  --dataset Name1=/path1 --dataset Name2=/path2
    #   Style C (mixed):       --dataset Name1=/path1 Name2 /path2 ...
    raw = args.datasets or []
    # Flatten in case we ever switch back to action='append'
    flat: list = []
    for item in raw:
        if isinstance(item, list):
            flat.extend(item)
        else:
            flat.append(item)

    datasets = []
    i = 0
    while i < len(flat):
        token = flat[i]
        if '=' in token:
            # NAME=FASTA form
            name, _, fasta = token.partition('=')
            datasets.append((name.strip(), fasta.strip()))
            i += 1
        elif i + 1 < len(flat) and not flat[i + 1].startswith('-'):
            # NAME FASTA pair (next token is not a flag)
            datasets.append((token.strip(), flat[i + 1].strip()))
            i += 2
        else:
            raise SystemExit(
                f"[BACKGROUND CHECK] Cannot parse dataset spec at position {i}: '{token}'. "
                "Expected 'NAME FASTA' pairs or 'NAME=FASTA' pairs."
            )

    if not datasets:
        raise SystemExit("[BACKGROUND CHECK] At least one dataset is required. "
                         "Use: --dataset NAME /path/to/file.fasta")

    # Validate FASTA paths exist
    for name, fasta in datasets:
        if not os.path.exists(fasta):
            raise SystemExit(
                f"[BACKGROUND CHECK] FASTA file not found for dataset '{name}': {fasta}"
            )

    log.info("[BACKGROUND CHECK] Starting pre-classification for %d dataset(s)", len(datasets))

    pipeline_tsv = _background_check_module.run_background_check(
        datasets=datasets,
        ref_fasta=args.ref,
        outdir=outdir,
        taxa_tsv=getattr(args, 'taxa', None),
        threads=int(getattr(args, 'threads', 4) or 4),
        min_identity=float(getattr(args, 'min_identity', 0.80) or 0.80),
        low_confidence_threshold=float(
            getattr(args, 'low_confidence_threshold', 0.97) or 0.97
        ),
        max_hits=int(getattr(args, 'max_hits', 10) or 10),
        max_rejects=int(getattr(args, 'max_rejects', 256) or 256),
    )

    log.info("[BACKGROUND CHECK] Done. Pipeline-ready taxonomy → %s", pipeline_tsv)
    print(
        f"[background-check] Done.\n"
        f"  Pipeline taxonomy : {pipeline_tsv}\n"
        f"  Summary           : {os.path.join(outdir, 'background_check_summary.txt')}\n\n"
        f"Use in the Filing Cabinet:\n"
        f"  branchmanager filing-cabinet --fasta <fasta> --taxa-assignments {pipeline_tsv} "
        f"--db project.db --dataset <name> -o filing_cabinet_out/"
    )


def _resolve_mailroom_interview_input(
    source: str | os.PathLike,
    *,
    allow_review: bool = False,
) -> tuple[str, str, str]:
    """Resolve and validate the immutable Mailroom hand-off used by Interview."""
    supplied = Path(source).expanduser().resolve()
    if supplied.is_dir():
        map_path = supplied / 'ab1_map.tsv'
        summary_path = supplied / 'mailroom_summary.json'
    elif supplied.is_file():
        map_path = supplied
        summary_path = supplied.parent / 'mailroom_summary.json'
    else:
        raise SystemExit(f'[interview] Mailroom input does not exist: {supplied}')

    if map_path.name != 'ab1_map.tsv' or not map_path.is_file():
        raise SystemExit(
            f'[interview] Expected a Mailroom ab1_map.tsv, but it was not found at {map_path}'
        )
    if not summary_path.is_file():
        raise SystemExit(
            f'[interview] Expected the accompanying Mailroom summary at {summary_path}'
        )

    try:
        summary = json.loads(summary_path.read_text())
    except (OSError, json.JSONDecodeError) as exc:
        raise SystemExit(f'[interview] Could not read {summary_path}: {exc}') from exc
    status = str(summary.get('status', '')).strip().upper()
    if status not in {'PASS', 'REVIEW_REQUIRED', 'FAIL'}:
        raise SystemExit(
            f'[interview] Mailroom summary has an invalid or missing status: {status or "<blank>"}'
        )
    if status == 'FAIL':
        raise SystemExit(
            '[interview] Mailroom status is FAIL. Correct the Mailroom report before AB1 QC.'
        )
    if status == 'REVIEW_REQUIRED' and not allow_review:
        raise SystemExit(
            '[interview] Mailroom status is REVIEW_REQUIRED. Resolve its findings or repeat with '
            '--allow-mailroom-review after documenting the review.'
        )

    with open(map_path, newline='') as handle:
        reader = csv.DictReader(handle, delimiter='\t')
        fields = {str(field).strip() for field in (reader.fieldnames or [])}
        required = {
            'sequence_id', 'dataset', 'read_file', 'primer', 'direction',
            'processing_mode', 'primer_assignment',
        }
        missing = sorted(required - fields)
        if missing:
            raise SystemExit(
                '[interview] Mailroom ab1_map.tsv is missing required column(s): '
                + ', '.join(missing)
            )
        if next(reader, None) is None:
            raise SystemExit('[interview] Mailroom ab1_map.tsv contains no reads.')

    return str(map_path), str(summary_path), status



def _infer_qc_dataset_from_path(value) -> str:
    raw = str(value or '').strip()
    if not raw:
        return ''
    try:
        parts = [part for part in Path(raw).parts if part not in {'', '/'}]
    except TypeError:
        return ''
    for index, part in enumerate(parts):
        if part == 'mailroom' and index > 0:
            return parts[index - 1]
    for part in reversed(parts):
        if part.startswith('01_interview_') and len(part) > len('01_interview_'):
            return part[len('01_interview_'):]
    for index, part in enumerate(parts):
        if part in {'01_onboarding', '02_paper_trail_merge_meeting'} and index > 0:
            return parts[index - 1]
    return ''

def cmd_interview(args):
    """Run standalone AB1 QC from a validated Mailroom batch."""
    sample_map, summary, status = _resolve_mailroom_interview_input(
        args.mailroom,
        allow_review=bool(getattr(args, 'allow_mailroom_review', False)),
    )
    args.sample_map = sample_map
    args.mailroom_summary = summary
    args.mailroom_status = status
    args.input = []
    cmd_paper_trail(args)


def cmd_paper_trail(args):
    """Handler for standalone or Assistant Paper Trail chromatogram QC."""
    is_interview = getattr(args, 'command', None) == 'interview'
    command_name = 'interview' if is_interview else 'paper-trail'
    workflow_name = 'interview' if is_interview else 'paper_trail'
    outdir = args.out
    os.makedirs(outdir, exist_ok=True)
    _configure_logging(outdir)
    primers = getattr(args, 'primers', None) or _paper_trail_module.DEFAULT_PRIMERS
    inputs = getattr(args, 'input', None) or []
    sample_map = getattr(args, 'sample_map', None)
    if not inputs and not sample_map:
        raise SystemExit(f'[{command_name}] Provide --input and/or --sample-map.')
    primer_sequences = dict(_paper_trail_module.DEFAULT_PRIMER_SEQUENCES)
    for specification in getattr(args, 'primer_sequences', None) or []:
        if '=' not in str(specification):
            raise SystemExit(f'[{command_name}] --primer-sequence must use NAME=SEQUENCE.')
        name, sequence = str(specification).split('=', 1)
        sequence = ''.join(sequence.split()).upper()
        if not name.strip() or len(sequence) < 12:
            raise SystemExit(
                f'[{command_name}] --primer-sequence requires a name and at least 12 bases.'
            )
        primer_sequences[name.strip().upper()] = sequence
    manifest = RunManifest(outdir, workflow_name)
    dataset_hint = (
        _infer_qc_dataset_from_path(sample_map)
        or _infer_qc_dataset_from_path(getattr(args, 'mailroom_summary', None))
        or _infer_qc_dataset_from_path(outdir)
    )
    if dataset_hint:
        manifest.data['dataset'] = dataset_hint
        manifest.write()
    for source, role in (
        (sample_map, 'sample_map'),
        (getattr(args, 'mailroom_summary', None), 'mailroom_summary'),
        (getattr(args, 'screen_ref', None), 'screen_reference'),
        (getattr(args, 'screen_taxa', None), 'screen_taxonomy'),
    ):
        if source:
            manifest.add_input(source, role=role)
    if getattr(args, 'mailroom_status', 'PASS') != 'PASS':
        manifest.warn(
            'Interview proceeded after explicit acceptance of a REVIEW_REQUIRED Mailroom batch.'
        )
    for source in inputs:
        manifest.add_input(
            source,
            role='raw_read' if Path(source).is_file() else 'raw_read_directory',
        )
    manifest.add_stage('paper_trail', 'RUNNING', detail='base calls, chromatogram evidence, and trimming')
    policy = _paper_trail_module.DEFAULT_QC_POLICY

    def setting(name, default):
        value = getattr(args, name, None)
        return default if value is None else value

    try:
        outputs = _paper_trail_module.run_paper_trail(
            inputs,
            outdir,
            sample_map=sample_map,
            primers=primers,
            primer_sequences=primer_sequences,
            trim_primers=bool(getattr(args, 'trim_primers', True)),
            secondary_peak_ratio=float(setting('secondary_peak_ratio', policy.secondary_peak_ratio)),
            max_mixed_peak_percent=float(setting('max_mixed_peak_percent', policy.max_mixed_peak_percent)),
            mixed_peak_min_quality=int(setting('mixed_peak_min_quality', policy.mixed_peak_min_quality)),
            screen_ref=getattr(args, 'screen_ref', None),
            screen_taxa=getattr(args, 'screen_taxa', None),
            selected_read_ids=getattr(args, 'selected_read_ids', None),
            threads=int(setting('threads', 4)),
            min_quality=int(setting('min_quality', policy.min_quality)),
            min_length=int(setting('min_length', policy.min_final_length)),
            min_read_length=int(setting('min_read_length', policy.min_read_length)),
            min_mean_quality=float(setting('min_mean_quality', policy.min_mean_quality)),
            mask_quality=int(setting('mask_quality', policy.mask_quality)),
            max_read_expected_errors=float(setting('max_read_expected_errors', policy.max_read_expected_errors)),
            max_output_expected_errors=float(setting('max_output_expected_errors', policy.max_output_expected_errors)),
            warn_n_percent=float(setting('warn_n_percent', policy.warn_n_percent)),
            max_n_percent=float(setting('max_n_percent', policy.max_n_percent)),
            warn_internal_low_quality_run=int(setting('warn_internal_low_quality_run', policy.warn_internal_low_quality_run)),
            max_internal_low_quality_run=int(setting('max_internal_low_quality_run', policy.max_internal_low_quality_run)),
            max_conflict_density=float(setting('max_conflict_density', policy.max_conflict_density)),
            max_ambiguous_overlap_conflicts_without_review=int(setting('max_ambiguous_overlap_conflicts_without_review', policy.max_ambiguous_overlap_conflicts_without_review)),
            quality_difference=int(setting('quality_difference', policy.quality_difference)),
            allow_missing_quality=bool(getattr(args, 'allow_missing_quality', False)),
            min_overlap=int(setting('min_overlap', policy.min_overlap)),
            min_overlap_identity=float(setting('min_overlap_identity', policy.min_overlap_identity)),
            assemble=bool(getattr(args, 'assemble', True)),
            recursive=bool(getattr(args, 'recursive', True)),
            max_report_image_height=int(getattr(args, 'max_report_image_height', 2400) or 2400),
        )
        manifest.add_stage('paper_trail', 'COMPLETE')
        manifest.add_stage('merge_meeting', 'COMPLETE', detail='per-isolate assembly or best-read selection')
        for key in (
            'raw_fasta', 'trimmed_fasta', 'assembled_fasta', 'read_qc_tsv',
            'per_base_error_tsv', 'assembly_tsv', 'assembly_placements_tsv',
            'recommendations_tsv', 'marker_review_template_tsv', 'qc_policy_tsv',
            'failed_final_fasta',
            'failed_read_fasta', 'failed_manifest_tsv', 'failed_read_manifest_tsv',
            'failed_qc_guide', 'visual_manifest_tsv', 'summary',
        ):
            manifest.add_output(outputs[key], role=key)
        for key in ('read_error_pngs', 'chromatogram_pngs', 'assembly_pngs'):
            for path in outputs[key]:
                manifest.add_output(path, role=key)
        manifest.finish('COMPLETE')
    except Exception as exc:
        manifest.finish('FAILED', error=exc)
        raise
    logging.getLogger(__name__).info(
        "[%s] Final assembled FASTA: %s", command_name.upper(), outputs['assembled_fasta'],
    )
    completion = (
        'Standalone AB1 QC complete.' if is_interview
        else 'Paper Trail + Merge Meeting complete.'
    )
    next_step = (
        'No project database was read or changed. After resolving manual-review decisions, '
        'provide assembled.fasta and assembly_report.tsv to Assistant as a reviewed FASTA submission.'
        if is_interview else
        'Use in Performance Review:\n'
        f"  branchmanager performance-review --input {outputs['assembled_fasta']} --partner-metadata <metadata.tsv> ..."
    )
    print(
        f"[{command_name}] {completion}\n"
        f"  Assembled FASTA : {outputs['assembled_fasta']}\n"
        f"  Trimmed reads   : {outputs['trimmed_fasta']}\n"
        f"  Read QC         : {outputs['read_qc_tsv']}\n"
        f"  Per-base errors : {outputs['per_base_error_tsv']}\n"
        f"  Assembly report : {outputs['assembly_tsv']}\n"
        f"  Read placements : {outputs['assembly_placements_tsv']}\n\n"
        f"  Resequence list : {outputs['recommendations_tsv']}\n"
        f"  Review template : {outputs['marker_review_template_tsv']}\n"
        f"  QC policy       : {outputs['qc_policy_tsv']}\n"
        f"  Failed QC seqs  : {outputs['failed_qc_dir']}\n\n"
        f"  Failed isolates : {outputs['failed_manifest_tsv']}\n"
        f"  Failed reads    : {outputs['failed_read_manifest_tsv']}\n\n"
        f"  Failure guide   : {outputs['failed_qc_guide']}\n\n"
        f"  Read visuals    : {len(outputs['read_error_pngs'])} page(s)\n"
        f"  Chromatograms   : {len(outputs['chromatogram_pngs'])} page(s)\n"
        f"  Assembly visuals: {len(outputs['assembly_pngs'])} page(s)\n"
        f"  Visual manifest : {outputs['visual_manifest_tsv']}\n\n"
        f"{next_step}"
    )


def cmd_mailroom(args):
    from branchmanager.mailroom import prepare_ab1_map, prepare_pacbio_map

    manifest = RunManifest(args.out, 'mailroom')
    manifest.add_input(args.read_dir, role=f'{args.technology}_directory')
    manifest.add_input(args.manifest, role='supplier_metadata')
    try:
        if args.technology == 'sanger':
            result = prepare_ab1_map(
                args.read_dir, args.manifest, args.out, dataset=args.dataset,
                forward_primer=args.forward_primer, reverse_primer=args.reverse_primer,
                processing_mode=args.processing_mode, recursive=args.recursive,
            )
            for role in ('ab1_map', 'inventory', 'report', 'summary'):
                manifest.add_output(result[role], role=role)
        else:
            result = prepare_pacbio_map(
                args.read_dir, args.manifest, args.out, dataset=args.dataset,
                recursive=args.recursive, library_prep=args.pacbio_library_prep,
            )
            for role in ('pacbio_map', 'inventory', 'report', 'summary'):
                manifest.add_output(result[role], role=role)
            if result['status'] == 'PASS':
                from branchmanager.pipeline.kinnex import run_kinnex_import
                pacbio_outputs = run_kinnex_import(
                    result['pacbio_map'], Path(args.out) / 'pacbio_16s_import',
                    library_prep=args.pacbio_library_prep,
                    threads=args.pacbio_threads,
                    strand=args.pacbio_vsearch_strand,
                    query_cov=args.pacbio_vsearch_query_cov,
                    maxaccepts=args.pacbio_vsearch_maxaccepts,
                    maxrejects=args.pacbio_vsearch_maxrejects,
                )
                for role in ('fasta', 'marker_qc', 'read_qc', 'report'):
                    manifest.add_output(pacbio_outputs[role], role=f'pacbio_{role}')
                result['pacbio_outputs'] = pacbio_outputs
                if pacbio_outputs['accepted'] != pacbio_outputs['total']:
                    result['status'] = 'REVIEW_REQUIRED'
        manifest.add_stage(
            'mailroom', result['status'],
            detail=f"{result['mapped_reads']} mapped reads; {result['errors']} errors",
        )
        manifest.finish('COMPLETE' if result['status'] in {'PASS', 'REVIEW_REQUIRED'} else 'FAILED')
    except Exception as exc:
        manifest.finish('FAILED', error=exc)
        raise
    print(
        f"[mailroom] {result['status']}: {result.get('physical_ab1_files', result.get('physical_fastq_files', 0))} {args.technology} file(s), "
        f"{result['mapped_reads']} mapped read(s), {result['isolates']} metadata isolate(s), "
        f"{result['mapped_isolates']} with mapped reads, "
        f"{result['errors']} error(s), {result.get('unresolved_primers', 0)} unresolved primer(s).\n"
        f"  Batch map : {result.get('ab1_map', result.get('pacbio_map'))}\n"
        f"  Inventory : {result['inventory']}\n"
        f"  Report    : {result['report']}\n"
        f"  Summary   : {result['summary']}"
        + (f"\n  Representatives : {result['pacbio_outputs']['fasta']}\n  Marker QC       : {result['pacbio_outputs']['marker_qc']}" if result.get('pacbio_outputs') else '')
    )
    if result['status'] != 'PASS':
        raise SystemExit(2)


def cmd_replace_selected_markers(args):
    """QC new Sanger reads and atomically replace eligible selected markers."""
    from branchmanager.marker_provenance import load_marker_provenance, write_marker_qc_bridge
    from branchmanager.utils.fasta import read_fasta, write_fasta

    root = Path(args.out).expanduser().resolve()
    sanger_out = root / 'sanger_qc'
    manifest = RunManifest(root, 'replace-selected-markers')
    manifest.add_input(args.sample_map, role='replacement_sample_map')
    manifest.add_input(args.db, role='project_database')
    policy = _paper_trail_module.DEFAULT_QC_POLICY
    primer_sequences = dict(_paper_trail_module.DEFAULT_PRIMER_SEQUENCES)
    for specification in args.primer_sequences or []:
        if '=' not in str(specification):
            raise SystemExit('[replace-selected-markers] --primer-sequence must use NAME=SEQUENCE.')
        name, sequence = str(specification).split('=', 1)
        sequence = ''.join(sequence.split()).upper()
        if not name.strip() or len(sequence) < 12:
            raise SystemExit('[replace-selected-markers] --primer-sequence requires a name and at least 12 bases.')
        primer_sequences[name.strip().upper()] = sequence
    try:
        primers = args.primers or _paper_trail_module.DEFAULT_PRIMERS
        db = Database(args.db)
        db.initialise()
        read_meta, listed_files = _paper_trail_module._load_sample_map(args.sample_map, primers)
        previous = db.get_sequence_provenance()
        candidate_files = {}
        for path in listed_files:
            path = Path(path).expanduser().resolve()
            if path.suffix.lower() not in {'.ab1', '.abi'}:
                continue
            entry = next((read_meta.get(key) for key in _paper_trail_module._metadata_key_variants(path)
                          if read_meta.get(key)), {})
            sequence_id = str(entry.get('sequence_id') or '').strip()
            if sequence_id:
                candidate_files.setdefault(sequence_id, []).append((path, entry))

        changed = {}
        for sequence_id, files in candidate_files.items():
            old = previous.get(sequence_id, {})
            old_paths = set()
            for value in str(old.get('source_read_files') or '').split(';'):
                if value.strip():
                    try:
                        old_paths.add(str(Path(value.strip()).expanduser().resolve()))
                    except OSError:
                        old_paths.add(value.strip())
            try:
                old_hashes = json.loads(old.get('source_read_checksums_json') or '{}')
            except (TypeError, json.JSONDecodeError):
                old_hashes = {}
            for path, _entry in files:
                path_text = str(path)
                current_hash = sha256_file(path) if path.is_file() else ''
                old_hash = old_hashes.get(path_text) or old_hashes.get(path.name) or ''
                if not old_hash:
                    old_hash = next((value for old_path, value in old_hashes.items()
                                     if str(Path(old_path).expanduser().resolve()) == path_text), '')
                if path_text not in old_paths or (old_hash and current_hash and old_hash != current_hash) or (path_text in old_paths and not old_hash):
                    changed.setdefault(sequence_id, []).append((path, current_hash, 'new path' if path_text not in old_paths else ('content changed' if old_hash else 'legacy provenance; content not fingerprinted')))

        review_path = root / 'resequencing_file_review.tsv'
        reviewed_map = root / 'reviewed_replacement_sample_map.csv'
        accepted = set()
        review_rows = []
        print('[replace-selected-markers] Incoming AB1 files requiring review:')
        for sequence_id in sorted(changed):
            print(f'  {sequence_id}')
            for path, _fingerprint, reason in changed[sequence_id]:
                print(f'    {path} ({reason})')
            try:
                response = input(f'Re-examine isolate {sequence_id}? [y/N] ').strip().lower()
            except EOFError:
                response = ''
            answer = response in {'y', 'yes'}
            for path, fingerprint, reason in changed[sequence_id]:
                review_rows.append({'sequence_id': sequence_id, 'file': str(path), 'sha256': fingerprint,
                                    'change': reason, 'decision': 'YES' if answer else 'NO'})
            if answer:
                accepted.add(sequence_id)

        root.mkdir(parents=True, exist_ok=True)
        with open(review_path, 'w', newline='') as handle:
            writer = csv.DictWriter(handle, fieldnames=['sequence_id', 'file', 'sha256', 'change', 'decision'], delimiter='\t')
            writer.writeheader(); writer.writerows(review_rows)
        with open(reviewed_map, 'w', newline='') as handle:
            writer = csv.DictWriter(handle, fieldnames=['sequence_id', 'primer', 'direction', 'ab1_file'])
            writer.writeheader()
            for sequence_id in sorted(accepted):
                for path, entry in candidate_files[sequence_id]:
                    writer.writerow({'sequence_id': sequence_id, 'primer': entry.get('primer', ''),
                                     'direction': entry.get('direction', ''), 'ab1_file': str(path)})
        manifest.add_output(review_path, role='resequencing_file_review')
        manifest.add_output(reviewed_map, role='reviewed_replacement_sample_map')
        if not accepted:
            manifest.add_stage('resequencing_review', 'COMPLETE', detail='No isolates approved for re-examination')
            manifest.finish('COMPLETE')
            print(f'[replace-selected-markers] No isolates selected for re-examination. Review: {review_path}')
            return
        qc_outputs = _paper_trail_module.run_paper_trail(
            [], sanger_out, sample_map=str(reviewed_map),
            primers=primers,
            primer_sequences=primer_sequences, min_length=800,
            min_read_length=policy.min_read_length, min_quality=policy.min_quality,
            min_mean_quality=policy.min_mean_quality, mask_quality=policy.mask_quality,
            max_read_expected_errors=policy.max_read_expected_errors,
            max_output_expected_errors=policy.max_output_expected_errors,
            warn_n_percent=policy.warn_n_percent, max_n_percent=policy.max_n_percent,
            warn_internal_low_quality_run=policy.warn_internal_low_quality_run,
            max_internal_low_quality_run=policy.max_internal_low_quality_run,
            secondary_peak_ratio=policy.secondary_peak_ratio,
            max_mixed_peak_percent=policy.max_mixed_peak_percent,
            mixed_peak_min_quality=policy.mixed_peak_min_quality,
            max_conflict_density=policy.max_conflict_density,
            max_ambiguous_overlap_conflicts_without_review=policy.max_ambiguous_overlap_conflicts_without_review,
            quality_difference=policy.quality_difference, allow_missing_quality=args.allow_missing_quality,
            min_overlap=args.min_overlap, min_overlap_identity=args.min_overlap_identity,
            threads=args.threads,
        )
        assembled = Path(qc_outputs['assembled_fasta'])
        provenance, _qc_source = load_marker_provenance(
            assembled, qc_path=qc_outputs['assembly_tsv'], accept_unverified=False,
        )
        sequence_by_id = {sequence_id: sequence for sequence_id, sequence in read_fasta(assembled)}
        eligible, report_rows = [], []
        for row in provenance:
            sequence_id = str(row['sequence_id'])
            qc_class = str(row.get('marker_qc_class') or '').upper()
            if sequence_id not in sequence_by_id:
                db.record_marker_replacement_attempt(
                    sequence_id, 'FAILED_QC',
                    row.get('marker_qc_reasons') or qc_class or 'replacement sequence was not assembled',
                    source_manifest=str(root / 'run_manifest.json'),
                    source_fasta=str(assembled),
                    incoming_qc_class=qc_class,
                    incoming_qc_reasons=row.get('marker_qc_reasons') or '',
                    incoming_sequence=sequence_by_id.get(sequence_id, ''),
                )
                with db.connect() as conn:
                    old = conn.execute(
                        'SELECT length(sequence) FROM sequences WHERE id=?', (sequence_id,),
                    ).fetchone()
                old_provenance = db.get_sequence_provenance([sequence_id]).get(sequence_id, {})
                report_rows.append(_marker_replacement_report_row(
                    sequence_id,
                    {
                        'status': 'FAILED_QC',
                        'detail': row.get('marker_qc_reasons') or qc_class or 'replacement sequence was not assembled',
                        'retained_marker': 'EXISTING' if old else 'NONE',
                        'previous_length': old[0] if old else '',
                        'previous_qc_class': old_provenance.get('marker_qc_class') or '',
                        'previous_qc_reasons': old_provenance.get('marker_qc_reasons') or '',
                        'previous_read_ids': old_provenance.get('source_read_ids') or '',
                        'incoming_qc_class': qc_class,
                        'incoming_qc_reasons': row.get('marker_qc_reasons') or '',
                        'incoming_length': len(sequence_by_id.get(sequence_id, '')),
                        'incoming_read_ids': row.get('source_read_ids') or '',
                        'incoming_read_files': row.get('source_read_files') or '',
                    },
                ))
                continue
            eligible.append({**row, 'sequence': sequence_by_id[sequence_id]})
        applied = db.replace_selected_markers(
            eligible, source_manifest=str(root / 'run_manifest.json'), source_fasta=str(assembled),
        )
        applied_by_id = {row['sequence_id']: row for row in applied if row.get('sequence_id')}
        replaced_ids = {row['sequence_id'] for row in applied if row['status'] == 'REPLACED'}
        if replaced_ids:
            db.upsert_sequence_provenance([row for row in eligible if row['sequence_id'] in replaced_ids])
            for row in applied:
                if row['status'] == 'REPLACED':
                    db.update_isolate_status(
                        row['sequence_id'], 'MARKER_REPLACED', detail=row['detail'],
                        source_file=str(assembled),
                    )
        for row in eligible:
            result = applied_by_id.get(row['sequence_id'], {
                'sequence_id': row['sequence_id'], 'status': 'NOT_PROCESSED', 'detail': '',
            })
            report_rows.append(_marker_replacement_report_row(row['sequence_id'], result))
        report_path = root / 'marker_replacement_report.tsv'
        root.mkdir(parents=True, exist_ok=True)
        _write_marker_replacement_report(report_path, report_rows)
        replacement_fasta = root / 'replaced_markers.fasta'
        write_fasta(
            [(sequence_id, sequence_by_id[sequence_id]) for sequence_id in sorted(replaced_ids)],
            replacement_fasta,
        )
        provenance_path = write_marker_qc_bridge(root / 'marker_qc_provenance.tsv', provenance)
        for path, role in (
            (qc_outputs['assembled_fasta'], 'sanger_assembled_fasta'),
            (qc_outputs['assembly_tsv'], 'sanger_assembly_report'),
            (report_path, 'marker_replacement_report'), (replacement_fasta, 'replaced_markers'),
            (provenance_path, 'marker_qc_provenance'),
            (review_path, 'resequencing_file_review'), (reviewed_map, 'reviewed_replacement_sample_map'),
        ):
            manifest.add_output(path, role=role)
        manifest.add_stage('paper_trail', 'COMPLETE', detail='800 bp minimum Sanger replacement QC')
        manifest.add_stage('marker_replacement', 'COMPLETE', detail=f'{len(replaced_ids)} markers replaced')
        manifest.finish('COMPLETE')
    except Exception as exc:
        manifest.finish('FAILED', error=exc)
        raise
    print(
        f"[replace-selected-markers] {len(replaced_ids)} marker(s) replaced.\n"
        f"  Replacement report : {report_path}\n"
        f"  Replacement FASTA  : {replacement_fasta}\n"
        '  Re-run Performance Review before using taxonomy, novelty, or tree results for these isolates.'
    )


