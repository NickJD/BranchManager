# Versioned project continuation

`continue-project` now performs a cumulative **Continue → Reconcile → Reassess → Publish** cycle. It is intended to extend an existing project without replacing the historical database or assessment snapshots.


## What it does

1. Creates a timestamped version directory and snapshots the pre-continuation SQLite database.
2. Copies the previous Performance Review output tree when the database has a recorded, accessible Performance Review manifest.
3. Reconciles the cumulative partner catalogue (new registrations and metadata/status updates).
4. Imports optional partner metadata from Excel or CSV/TSV.
5. Imports completed genome results into the staged database. Genome records and their availability contribute to the reassessment and selection/pangenome metrics. Where the input includes `partner_id`, it must agree with the registered isolate metadata; a mismatch stops the import rather than attaching genome evidence to the wrong partner.
6. Optionally processes new/replacement marker sequences through the existing marker QC, provenance and replacement workflow.
7. Exports the cumulative active candidate marker collection and runs a full project Performance Review using the latest recorded assessment configuration.
8. Validates required assessment outputs and SQLite integrity.
9. Publishes the database only after the staged continuation has completed and validated. Failed runs retain their version directory for diagnostics but do not replace the current database.

Each continuation preserves a pre-run database snapshot and produces a new database and assessment snapshot. The timestamped version directories are retained; the `latest.json` pointer is updated only after publication.


## Inputs

Required:

- `--db`: current project database.
- `--partner-catalogue`: cumulative catalogue CSV/TSV.
- `--genome-results`: genome results CSV/TSV.

Optional:

- `--partner-workbook`: partner metadata workbook or CSV/TSV. CSV/TSV has no worksheet; the sheet option is ignored.
- `--marker-fasta`: new marker sequences, including sequences for previously markerless or failed isolates. Existing non-identical sequences enter the marker replacement decision workflow.
- `--marker-qc`, `--marker-review`: provenance/QC and manual review sidecars for the supplied marker FASTA.
- `--replacement-policy`: `prompt` (default), `approve_qc_pass`, `approve_all`, or `decline`. `approve_all` can accept lower-QC replacements and should be used deliberately. `approve_qc_pass` automatically accepts replacement markers but leaves lower-QC replacement decisions conservative.
- `--ref`, `--taxa`, `--main-ref`, `--mwl`, `--mwl-sheet`, `--threads`: overrides for inherited Performance Review configuration.
- `--baseline-fasta`, `--baseline-taxa-assignments`, `--chimera-ref`, `--anchors`, `--alt-ref`, `--alt-taxa`, `--alt-ref-name`, `--sequence-domain`: optional configuration overrides when a prior review's input paths are no longer available or configuration needs changing.
- `--version-root`: custom version storage location. Default is `<database-parent>/<database-stem>_versions`.

The continuation imports the cumulative genome-results file before the partner catalogue. This lets the genome-results file register genuinely new genome-only isolates in `--genome-results-dataset`, while existing isolates retain their original dataset; the catalogue then enriches partner metadata without clearing genome availability. A separate genome-only registration workbook is not required. The continuation inherits assessment settings from the latest successful Performance Review manifest and its recorded command. If no prior Performance Review is found, `--ref` is required to establish the assessment configuration. Missing inherited input files are reported rather than silently ignored.


## Example

```bash
branchmanager continue-project \
  --db project.sqlite \
  --partner-catalogue Partner_Isolate_Catalogue.csv \
  --genome-results Genome_Results.tsv \
  --genome-results-dataset RumenGateway_Genome_Only_Continuation \
  --partner-workbook AarhusUniversity_DATA.csv \
  --marker-fasta new_or_resequenced_markers.fasta \
  --marker-qc marker_qc.tsv \
  --replacement-policy approve_qc_pass \
  --dry-run \
  -o continue_project_dry_run
```

Use `--dry-run` to stage imports and reassessment and generate the version/output files without publishing the current database. Remove it to publish the validated version. A dry-run does not write genome records to the project database; the non-dry-run invocation is required.


## Version layout

A version folder includes the previous database snapshot, cumulative marker FASTA used for assessment, the new project database snapshot, the full assessment output, optional incoming-marker review output, continuation reports and `version_manifest.json`. The user-specified `-o` directory receives summary/import reports and principal assessment tables/dashboard for convenience.


## Marker replacements and genome status

New markers are checked against existing IDs. Identical sequences are retained with incoming provenance recorded. Non-identical sequences enter the established resequencing/replacement logic and failed or declined attempts remain auditable. The replacement policy controls automatic decisions; prompt mode is interactive.

Selection for sequencing and actually sequenced are distinct lifecycle states. Catalogue selection flags are reconciled, completed genome results are imported, and genomes are included in the reassessment's genome coverage, candidate-selection and pangenome calculations. Markerless genome records remain genome evidence only; the workflow does not fabricate marker sequences.


## Partner-owned IDs

The catalogue `partner_own_ids` field is retained as `partner_own_id`. Outputs and dashboard displays preserve both BranchManager/project IDs and partner IDs. Older records without partner-owned IDs remain valid.


## Genome-resolved baseline evidence

Baseline 16S records and baseline genome records are separate evidence types. A 16S assignment alone does not count as a genome in pangenome capture. To make a baseline genome eligible for pangenome counts, register its genome evidence against the existing BranchManager sequence ID using a genome-results TSV with at least:

- `sequence_id` — the registered baseline sequence ID (for example, a Hungate ID);
- `genome_id` — a stable unique genome identifier/accession;
- `genome_qc_pass` — `true` only where the applied genome-QC policy passes;
- `gtdb_taxonomy` — genome-resolved GTDB-Tk classification (ranked GTDB lineage).

Recommended additional fields are `genome_status`, `completeness`, `contamination`, `ani_cluster`, `genome_path`, and `notes`. Import the file with:

```bash
branchmanager import-genome-results \
  --db project.sqlite \
  --results-tsv baseline_genome_results.tsv \
  --dataset Baseline_Genome_Evidence_Import \
  --dry-run \
  --out baseline_genome_import_dry_run

# After reviewing the import report, repeat without --dry-run.
branchmanager import-genome-results \
  --db project.sqlite \
  --results-tsv baseline_genome_results.tsv \
  --dataset Baseline_Genome_Evidence_Import \
  --out baseline_genome_import
```

For baseline-only files, every `sequence_id` must already exist in its baseline collection. The required `--dataset` argument identifies the candidate destination for any new genome-only partner isolates; existing records retain their current dataset. Existing baseline roles and tiers are preserved while their genome availability is updated. Do not use this import mode to create new baseline collections. Genome records contribute to rank-matched pangenome counts only when genome QC passes and a usable GTDB-Tk lineage is present. Marker-only baseline records remain available to marker novelty/redundancy comparisons but are not counted as genomes.

Already-sequenced partner isolates are counted from their QC-passing, GTDB-resolved genome records in the same rank/lineage index. Selected-but-not-yet-sequenced isolates remain separate commitments and should not be interpreted as physically available genomes.


## Baseline marker and genome representation in pangenome outputs

Baseline 16S records remain part of the pangenome context even before genome QC and GTDB-Tk results are imported. The pangenome hierarchy and sequencing-set exports report these separately as `BaselineMarkerCount`, `BaselineMarkerIDs`, `HungateBaselineMarkers`, and `SecondaryBaselineMarkers` (with source-specific ID columns). These are marker-level taxonomic/phylogenetic anchors only; they do not increase `CommittedGenomeCount`, `BaselineGenomes`, or the formal pangenome target capture count.

QC-passing, GTDB-resolved genome records remain the basis for genome-level baseline counts. Already-sequenced partner genomes contribute to committed genome counts when their genome-resolved taxonomic assignment is available in the assessment. A workbook declaration that an isolate is genome-only/selected for WGS is not, by itself, a substitute for genome QC and GTDB-Tk evidence.


## Complete SAB isolate inventory

The Performance Review `selection_summary.tsv` is a complete partner-isolate inventory, not a filtered shortlist. It includes every assessed partner isolate plus every registered partner isolate not represented in the marker assessment, including markerless and genome-only records. Baseline reference collections are not included as partner submissions.

The summary exposes `MarkerQC`, `MarkerSequenceStatus`, `GenomeStatus`, `GenomeID`, `GenomeQC`, `GenomeGTDBTaxonomy`, `SequencingSetRole`, and `SABEligibility`. Failed-QC, markerless, already-committed, genome-declared-but-not-validated and genome-QC-passing records remain visible and can be filtered by the SAB. A partner catalogue declaration that a genome exists is explicitly distinguished from an imported genome record with QC and GTDB evidence.
