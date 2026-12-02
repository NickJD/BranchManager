# Genome-results single-pass import correction

## Problem

The CLI had already been changed to pass `dataset` into
`import_precomputed_genome_results()`, but the importer still had its previous
signature and rejected unregistered `sequence_id` values. The CLI and importer
were therefore incompatible, and the workflow could not register genome-only
isolates directly from the genome-results TSV.

## Correction

`import_precomputed_genome_results()` now accepts the required candidate
`dataset` and performs both operations in one staged import:

1. Validate `sequence_id`, `partner_id`, `genome_id`, duplicate identifiers,
   partner consistency and existing genome ownership.
2. Register previously unknown isolates as markerless sequence records in the
   supplied candidate dataset.
3. Create/update partner sequencing metadata without resetting existing
   sequencing commitments or reassigning existing isolates.
4. Import genome QC, completeness, contamination, GTDB taxonomy, ANI cluster,
   assembly path and notes.
5. Retain QC-failed and QC-unknown genome records.
6. Preserve existing baseline collections and their baseline tiers.
7. Produce a row-level registration/evidence report and summary.
8. Make dry-run validation side-effect-free.

Continuation imports can therefore read the cumulative genome-results TSV:
existing isolates are updated in place and newly encountered isolates are
registered in the continuation genome-only dataset.

Partner catalogue reconciliation was also corrected so it cannot reset a
dataset's `genomes_available` flag after genome evidence has been imported.

## Verification

The first-pass 912-row genome-results file was tested against a fresh temporary
database. The cumulative 932-row file was then imported into the same database.
The resulting database contained 932 distinct isolates and 932 genome records:
912 in `RumenGateway_Genome_Only` and 20 in
`RumenGateway_Genome_Only_Continuation`.

Focused regression tests: 205 passed, 3 skipped, 2 subtests passed.
