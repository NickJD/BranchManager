# 2026-11-29 — Inventory, genome evidence and pangenome reporting corrections

## Scope

This update corrects reporting and selection-state interpretation. It does not rerun marker classification, genome assembly, GTDB-Tk, CheckM2, novelty searches or phylogenetic tree construction.

## Behavioural changes

1. The complete partner inventory is retained independently from the marker-assessed cohort.
2. Marker QC, evidence-quality and marker-reference taxonomy summaries use only IDs present in `sequence_assessment.tsv`. When that file is absent in a legacy/minimal dashboard build, `selection_summary.tsv` remains the fallback assessment source.
3. Genome-only partner isolates are counted from imported genome records without being treated as marker-assessed isolates. Markerless records without a genome remain a separate inventory category.
4. Baseline datasets are excluded from partner inventory/lifecycle totals but remain available as baseline context in pangenome group membership.
5. Imported genome records are the source of validated genome counts. A `GenomeAlreadySequenced`/`selected_for_wgs` declaration without an imported genome record is reported as declared but unvalidated, not as sequenced.
6. Pangenome targets count QC-passing imported genomes plus explicitly selected pending genomes. Declared-but-unvalidated genomes are displayed separately and do not reduce the formal remaining gap.
7. Genome-only records can contribute to GTDB-rank genome representation when they have a passing genome QC flag and stored GTDB taxonomy. Passing genome QC no longer manufactures a `CONFIDENT` taxonomic assignment status.
8. Baseline 16S taxonomy is added to tree-conflict inspection only when the exact baseline sequence is present as a leaf in the supplied tree. It does not count as a genome.
9. Baseline lineage matching now checks contradictory shared ancestors (for example, family above a genus), rather than descendants below the requested rank.
10. Genome import rejects contradictory explicit `genome_status` and `genome_qc_pass` values.
11. `regenerate-assessment` refuses to overwrite a hierarchy containing formally eligible groups when the original tree is unavailable. Supply the original Newick tree with `--tree`.
12. New run manifests record whether the Git worktree was dirty, alongside the commit hash.

## Regenerate only the dashboard

Use this when the existing assessment TSVs and pangenome hierarchy are to be retained, but the dashboard should be rebuilt with corrected inventory denominators and database-backed genome-state reconciliation:

```bash
branchmanager dashboard \
  /path/to/release \
  --db /path/to/project.sqlite
```

The command is reporting-only. It reads the existing `selection_summary.tsv`, `sequence_assessment.tsv`, `pangenome_hierarchy.tsv`, `novelty_metrics.tsv`, `genome_collection_assessment.tsv` and SQLite database. It does not mutate the database or rerun biological analyses.

## Regenerate selection sets and pangenome hierarchy as well

Use this only when the original tree used for the release is available. Back up the release directory and database first. Then run:

```bash
branchmanager regenerate-assessment \
  --assessment-dir /path/to/release/assessment \
  --db /path/to/project.sqlite \
  --tree /path/to/original/current_tree.nwk \
  --pangenome-target 9
```

If the original run used a non-default candidate-set size or non-default baseline thresholds, pass those original values explicitly. Do not substitute a newly generated tree without reviewing its leaf set and provenance.

This command regenerates `sequencing_sets.tsv`, `pangenome_hierarchy.tsv`, `sequence_assessment.tsv`, `selection_summary.tsv`, `baseline_hits.tsv`, `genome_collection_assessment.tsv` and the dashboard. It does not update sequencing decisions or mutate database status records. It does rewrite assessment TSV outputs, so preserve a copy before running.

If no tree is found and the existing hierarchy contains `PangenomeEligible=Yes` rows, the command now stops before writing outputs. This is intentional: rebuilding without the tree would silently invalidate previously assessable groups.

## Expected interpretation for the 2026-11-29 supplied release

The supplied release should report the following independent populations:

| Population | Count |
|---|---:|
| Partner-isolate inventory | 1,893 |
| Marker-assessed isolates | 773 |
| Markerless partner inventory | 1,120 |
| Imported genome-only partner isolates | 932 |
| Markerless partner isolates without an imported genome record | 188 |

Marker QC should sum to 773 (622 high-confidence pass, 103 pass with warnings, 48 fail QC). Each marker-reference taxonomy database should use the 773 marker-assessed isolates as its denominator. The 932 genome-only records are reported in the genome evidence stream, not as missing marker classifications.

For the two screenshot groups, using the supplied database and existing hierarchy membership:

- `Lactiplantibacillus`: 6 marker candidates, 2 selected pending genome commitments, 1 baseline 16S marker, target 9, remaining 7.
- `Bilifractor sp002394235`: 3 marker candidates, 0 validated genomes, 0 selected pending commitments, 2 declared-but-unvalidated genomes, 1 baseline 16S marker, target 9, remaining 9.

The second group previously counted two declarations as sequenced commitments. They are now shown separately and do not reduce the formal gap until imported and QC-resolved.

## Validation performed

- Python compilation: passed.
- Targeted regression suite covering reporting, pangenome membership, baseline marker lineage matching, genome import, continuation versioning and CLI parsing: 257 passed, 3 skipped, 39 subtests passed.
- Dashboard JavaScript syntax check with Node.js: passed.
- Full suite was not completed within the execution window; one known vsearch fallback test is long-running. The targeted tests above completed successfully.
