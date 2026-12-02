# 28 November 2026 — dashboard and baseline pangenome corrections

## Dashboard paths and partner identity

- Resolve per-isolate neighbourhood figure paths relative to the dashboard HTML location. The dashboard and `assessment/` are sibling directories, so generated links use `../assessment/...`.
- Build dashboard partner labels from `sequencing_metadata.partner_id`, falling back to the registered sequence dataset only when no partner identifier exists.
- Generate source-file links from files that actually exist in the release. This removes stale links to absent catalogue/taxonomy/manifest files and corrects assessment links.

## Baseline 16S representation in pangenome outputs

- Index baseline marker records from `sequences`, `dataset_roles`, and the highest-confidence stored marker taxonomy.
- Report matching baseline marker IDs/counts separately by GTDB rank/lineage and baseline tier in `pangenome_hierarchy.tsv` and `sequencing_sets.tsv`.
- Keep marker counts separate from genome counts. Baseline 16S records inform taxonomic/phylogenetic context but do not inflate `CommittedGenomeCount` or formal pangenome capture.
- Add regression tests for partner labels, dashboard-relative tree links, and baseline marker reporting.

## Validation

- `tests/test_taxonomy_and_db.py`: 137 passed, 3 skipped, 2 subtests passed.
- Python compilation passed for the modified modules.
