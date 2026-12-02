# Complete SAB inventory and genome-results import safeguards

## Changes

- Replaced the filtered SAB shortlist with a complete partner-isolate inventory. All assessed isolates and all registered partner records are retained, including marker QC failures, markerless registrations, genome-only registrations, sequenced declarations and sequencing commitments.
- Added explicit partner isolate ID, dataset, operational status, partner-supplied taxon, marker sequence status, genome status, genome IDs, genome QC, genome GTDB taxonomy, sequencing-set role and SAB eligibility fields.
- Distinguished partner-declared genomes from imported genome records. A catalogue declaration is not treated as genome QC/GTDB validation; the summary labels it `GENOME_DECLARED_NOT_VALIDATED` until genome evidence is imported.
- Updated dashboard detail/export fields to expose SAB eligibility and genome status for the complete inventory.
- Added strict partner-ID reconciliation to precomputed genome-results import. A results row cannot be attached to an isolate registered under a different partner.
- Preserved existing dataset roles when importing genome results, including baseline roles and tiers.
- Corrected the Rumen Gateway runbook: first-pass genome results are imported after dry-run review; continuation registration is derived from only new IDs in the cumulative catalogue; the cumulative continuation genome-results file is imported after registration.

## Validation

- `python -m compileall -q src/branchmanager`: passed.
- `git diff --check`: passed.
- Focused test set covering taxonomy/database helpers, genome-results import, dashboard reporting and continuation versioning: 195 passed, 3 skipped, 2 subtests passed.
- Full repository test run was attempted. It passed collection and progressed through more than half the suite without reporting a test failure, but exceeded the 120-second execution limit.

## Current-output reconciliation

Using the supplied current assessment and database as a dry-run fixture, the revised SAB writer produces 1,849 partner-isolate rows:

- 733 marker-assessed partner isolates;
- 184 markerless partner registrations not represented in the marker assessment;
- 912 first-pass genome-only registrations;
- 20 continuation genome-only registrations.

The current database has zero rows in `genome_records`. The partner catalogue nevertheless declares 1,018 isolates as having a genome available/selected. The summary now labels these declarations as not validated rather than presenting them as imported QC-passing genome records.

The supplied first-pass genome-results TSV contains 912 rows; the continuation TSV contains 932 cumulative rows. The corrected runbook explicitly performs the actual import after each dry-run and checks the expected genome-record counts.
