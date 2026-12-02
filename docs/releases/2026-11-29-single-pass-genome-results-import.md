# Single-pass genome-only registration and genome evidence import

## Summary

`import-genome-results` now performs both operations previously split between `import-partner-workbook --genome-only` and `import-genome-results`:

1. Registers previously unknown partner isolate IDs as markerless sequence records.
2. Assigns partner metadata and the requested candidate dataset.
3. Imports genome identifiers, genome QC status/metrics, GTDB taxonomy, ANI cluster, assembly path and notes.

The genome-results TSV is therefore the authoritative input for genome-only partner registration. A separate registration workbook or generated registration TSV is no longer required.

## Command

```bash
branchmanager import-genome-results \
  --release "$RELEASE_ID" \
  --results-tsv "$RUN/inputs/genome_results/Genome_Results.tsv" \
  --dataset "RumenGateway_Genome_Only" \
  --dry-run \
  --out "$RUN/genome_import/dry_run"

# Review the summary and row-level report, then repeat without --dry-run.
```

## Existing and new records

- New partner isolates are registered with an empty marker sequence and placed in `--dataset`.
- Existing isolates are updated in place. Their existing dataset, partner identity and sequencing commitments are retained.
- A partner-ID conflict or duplicate sequence/genome identifier aborts the import rather than silently reassigning a record.
- QC-failed and QC-unknown genomes remain registered and are represented in the imported evidence.
- `selected_for_wgs` records that genome evidence is available; it is not a genome QC-pass flag.
- Existing baseline records can receive genome evidence without being converted into candidate collections. A baseline TSV may omit `partner_id` when its sequence IDs already exist in a baseline dataset.

## Continuation behaviour

`continue-project` imports the cumulative genome-results TSV before reconciling the cumulative partner catalogue. The `--genome-results-dataset` option (default `RumenGateway_Genome_Only_Continuation`) is used only for newly registered genome-only isolates. Existing first-pass isolates retain their original dataset while their genome evidence is refreshed. The subsequent catalogue reconciliation enriches metadata without clearing `genomes_available`.

## Reports

Each import writes:

- `genome_results_import_summary.json` — record totals, new/existing counts, partner counts and QC totals.
- `genome_results_registration_and_import_report.tsv` — row-level registration/import result, dataset, QC values and GTDB taxonomy.

## Validation

The implementation was exercised against the supplied first-pass and cumulative genome-results files:

- First pass: 912 records; 912 new registrations; 34 AAFC and 878 IAS_CAAS; 912 QC pass.
- Cumulative continuation: 932 records; 912 existing records refreshed and 20 UoM isolates newly registered.
- Final dataset split: 912 first-pass genome-only isolates and 20 continuation genome-only isolates; 932 genome records total.
