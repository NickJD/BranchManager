# 28 November 2026 — partner identity and baseline marker accounting follow-up

## Changes

- Genome collection TSV export and dashboard database loading now use
  `sequencing_metadata.partner_id` as the partner identity, falling back to
  the sequence registration dataset only when partner metadata is unavailable.
- Baseline marker taxonomy is retained at the ranks actually supported by its
  assignment. Matching to candidate GTDB lineages is rank-aware: a marker can
  contribute at family and broader ranks when it has only a family assignment,
  but it cannot be promoted to genus/species or matched across contradictory
  known parent taxa.
- Baseline-only taxa are emitted in `pangenome_hierarchy.tsv` even when there
  is no candidate group. Such rows are explicitly marked `BASELINE_MARKER`,
  have zero candidates and zero committed genomes, and are not eligible for a
  formal genome pangenome target/gap.
- Sequencing-set rows now use the same rank-aware baseline marker matching and
  do not suppress marker evidence merely because tree-based genome pangenome
  eligibility is unavailable.

## Scientific accounting

Baseline 16S records contribute marker/taxonomic representation only. They do
not increase `CommittedGenomeCount`, `BaselineGenomes`, or genome target
capture. Genome representation still requires an associated genome record with
passing genome QC and usable GTDB-Tk taxonomy.

## Validation

- `tests/test_taxonomy_and_db.py`: 140 passed, 3 skipped, 2 subtests passed.
- `tests/test_demo_dashboard_build.py`: 2 passed.
- Python compilation and `git diff --check`: passed.
