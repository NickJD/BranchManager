# BranchManager update — genome-resolved baselines and pangenome accounting

## Changes

- Genome-results imports preserve an existing dataset role and baseline tier. Importing genome evidence for Hungate or another baseline no longer changes that dataset to `candidate`.
- The pangenome selection-set output now calculates priority (Hungate) and secondary baseline genome counts from QC-passing, GTDB-resolved `genome_records`, matched at the relevant GTDB rank and lineage.
- The aggregate pangenome committed-genome index continues to include QC-passing, GTDB-resolved genomes from both baseline and partner datasets. Marker-only records are not counted as genomes.
- Compact selection rationales now prioritise a close cultured-baseline match over a dense prior-project-neighbourhood warning, preventing the former from being truncated when only two caution reasons are displayed.
- The continuation workflow documentation now describes how to add genome QC and genome-resolved GTDB-Tk taxonomy to existing baseline 16S records.

## Validation

- `python -m compileall -q src/branchmanager`: passed.
- `git diff --check`: passed.
- `PYTHONPATH=. pytest -q tests/test_taxonomy_and_db.py --disable-warnings --maxfail=1`: 134 passed, 3 skipped, 2 subtests passed.
- A full repository test run was attempted but exceeded the execution time limit during the slower integration tests. No test failure had been reported before timeout; the taxonomy/database test module completed successfully in full.

## Required data before a clean two-stage rerun

Prepare a genome-results TSV for baseline records, including at minimum `sequence_id`, `genome_id`, `genome_qc_pass`, and `gtdb_taxonomy`. The `sequence_id` values must exactly match the registered Hungate and Rumen_Isolates sequence IDs. Add completeness and contamination where available. Import this after baseline registration and before the full project assessment.

The existing partner genome-results input should also be checked to ensure that every already-sequenced partner isolate has a passing genome-QC flag and genome-resolved GTDB-Tk lineage. Unknown or failed QC and missing/unusable GTDB taxonomy are deliberately not counted as eligible pangenome genomes.
