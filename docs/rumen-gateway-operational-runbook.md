# BranchManager — Rumen Gateway Operational Runbook
## Sequential, release-aware workflow: first-pass parent → continuation child → final review

**Project root:** `Database_Live`
**Release store:** `Database_Live/Releases/BranchManager_Project/versions/`
**Shared references:** `Database_Live/Taxa_Databases/`
**Workflow:** Fresh first-pass release → baseline → first-pass registrations/results and marker cohort → checkpoint/validate → continuation child release → November 20 additions → final validation/dashboard/publication.

> **Execution rule:** Follow Sections 1–15 in order. The reference appendix is context only; it is not an execution sequence. Do not run legacy commands unless an operational section explicitly points to them and their syntax has been verified against your installed CLI.

> **Important status note:** This is an operational runbook, not evidence that any command has been executed. Commands marked **RUN THIS** are only appropriate when their stated prerequisites are satisfied. Commands whose installed CLI syntax has not been checked are marked **TEMPLATE — VERIFY HELP FIRST**.

---


> **SAB inventory rule:** `selection_summary.tsv` is a complete partner-isolate decision table, not a shortlist. It includes marker-assessed, markerless, failed-QC, genome-only, sequenced and committed isolates. Use `MarkerQC`, `MarkerSequenceStatus`, `GenomeStatus`, `GenomeQC` and `SABEligibility` to filter the records; do not remove rows during generation.

## Command labels

- **RUN THIS** — safe to execute at this point, provided prerequisites are met.
- **READ-ONLY** — inspection or validation; should not change project/database state.
- **TEMPLATE — VERIFY HELP FIRST** — illustrative command. Confirm installed CLI syntax before executing.
- **INFORMATION ONLY** — explanation, expected results, or review criteria.

Do not paste reference-only or unverified command blocks into the terminal.

---

## 1. Activate the environment and define project variables

### RUN THIS
```bash
conda activate branchmanager
cd "/mnt/Internal/Nextcloud/Current_Work/RGW/Live_BranchManager/Database_Live"

PROJECT_ROOT="$PWD"
RELEASE_STORE="$PROJECT_ROOT/Releases/BranchManager_Project"
PROFILE="$RELEASE_STORE/Rumen_Gateway_Project_Profile.json"
THREADS=10
```

### RUN THIS — environment preflight
```bash
which python
which branchmanager
python -c "import importlib.metadata as m; print('BranchManager', m.version('BranchManager'))"
branchmanager --help
```

Confirm that Python and BranchManager resolve inside the intended Conda environment and that the installed CLI exposes the project/release commands expected below. Stop if the environment or CLI is unexpected.

---

## 2. Initialise project metadata (only if not already initialised)

If `project_manifest.json` already exists, **do not initialise again**. Inspect and validate the existing project instead. Do not overwrite project configuration merely because a new release is being created.

### RUN THIS — first-time initialisation only
```bash
if [[ ! -f "$PROJECT_ROOT/project_manifest.json" ]]; then
  test -f "$PROFILE" || { echo "Profile not found: $PROFILE"; exit 1; }
  branchmanager project init \
    --root "$PROJECT_ROOT" \
    --name "Rumen Gateway" \
    --config-source "$PROFILE"
fi
```

### READ-ONLY — verify project
```bash
branchmanager project info --root "$PROJECT_ROOT"
branchmanager project validate --root "$PROJECT_ROOT"
```

Stop if project validation fails. Resolve the problem before creating a release.

---

## 3. Create the initial (first-pass) release

This is a fresh release, **not** a continuation release. The first-pass database is populated by Sections 5–10. Do not create a child release here.

### RUN THIS
```bash
RELEASE_ID="$(date -u +%Y%m%d_%H%M%S)"
RUN="$RELEASE_STORE/versions/$RELEASE_ID"

if [[ -e "$RUN" ]]; then
  echo "Release directory already exists: $RUN — choose a new RELEASE_ID."
  exit 1
fi

branchmanager release create \
  --project "$PROJECT_ROOT" \
  --release-id "$RELEASE_ID"

printf 'First-pass release: %s\n' "$RELEASE_ID"
printf 'Release directory: %s\n' "$RUN"
```

### READ-ONLY — inspect the release
```bash
branchmanager release info --project "$PROJECT_ROOT" --release "$RELEASE_ID"
find "$RUN" -maxdepth 2 -type d -print | sort
```

Do not validate the release as a populated scientific release yet; it has not been processed.

---

## 4. Stage first-pass input files (original November 11 cohort)

### RUN THIS — create input/log directories
```bash
mkdir -p "$RUN/inputs/partner" "$RUN/inputs/genome_results" "$RUN/inputs/reviews" "$RUN/logs"
```

### INFORMATION ONLY — stage the appropriate first-pass files
Copy the original first-pass inputs into the release-local directories:

- `Partner_Isolate_Catalogue_November.csv` → `inputs/partner/`
- `Partner_Marker_Cohort_Manifest.csv` → `inputs/partner/`
- `AAFC_IAS_CAAS_Genome_Results.tsv` → `inputs/genome_results/` (912 first-pass genome-result rows)
- `cohort_marker_review_decisions_clean_20261105.tsv` → `inputs/reviews/` (the cleaned review file staged for this run)

The historical `AAFC_IAS_CAAS_Genome_Only_Registration.xlsx` is not required; genome-only isolate registration now comes directly from the genome-results TSV. Do not mix November 20 continuation-only files into the first-pass release.

### READ-ONLY — verify staged inputs
```bash
find "$RUN/inputs" -maxdepth 4 -type f -print | sort
ls -lh "$RUN/inputs/partner" "$RUN/inputs/genome_results" "$RUN/inputs/reviews"
```

Stop if a required input is missing, ambiguous, or belongs to the continuation cohort. Keep the first-pass input set distinct from the continuation input set.

---

## 5. Filing Cabinet — baseline references, alignment and tree

This is the first database-writing stage of a fresh build. It loads the configured Hungate and Rumen_Isolates references and builds the baseline tree. Do not skip this stage for a fresh first-pass release. **Do not rerun Filing Cabinet for a continuation child release.**

### RUN THIS — inspect command help first
```bash
branchmanager filing-cabinet --help
```

Confirm the installed help supports the release context, tree-build, thread and output options shown in the template below. If the help differs, stop and adapt the command before running it.

### TEMPLATE — VERIFY HELP FIRST
```bash
branchmanager filing-cabinet \
  --config "$RUN/project_config.json" \
  --release "$RELEASE_ID" \
  --build-tree \
  --threads "$THREADS" \
  -o "$RUN/filing_cabinet" \
  2>&1 | tee "$RUN/logs/filing_cabinet.log"
```

### READ-ONLY — post-run checks
```bash
tail -n 50 "$RUN/logs/filing_cabinet.log"
ls -lah "$RUN/filing_cabinet"
find "$RUN/filing_cabinet" -maxdepth 3 -type f -print | sort
test -s "$RUN/project.sqlite" && echo "Database exists"
```

Proceed only when baseline loading, alignment/tree generation and database writing have completed without unexplained errors. Use this run's reports for actual counts; historical counts in the appendix are not guarantees.

---

## 6. Register genome-only isolates and import genome QC/GTDB results in one pass

The genome-results TSV is the authoritative registration and evidence source for genome-only partner isolates. Do not create or import a separate genome-only registration workbook. The importer reads `sequence_id`, `partner_id` and `genome_id`, creates markerless isolate records where necessary, and imports QC and GTDB evidence in the same staged import operation. The release database is only published after the staged operation completes successfully.

### RUN THIS — preflight
```bash
GENOME_RESULTS="$RUN/inputs/genome_results/AAFC_IAS_CAAS_Genome_Results.tsv"
test -s "$GENOME_RESULTS" || { echo "Missing first-pass genome results: $GENOME_RESULTS"; exit 1; }
branchmanager import-genome-results --help
mkdir -p "$RUN/genome_import/dry_run" "$RUN/genome_import/import" "$RUN/logs"
```

### RUN THIS — dry-run
```bash
branchmanager import-genome-results \
  --release "$RELEASE_ID" \
  --results-tsv "$GENOME_RESULTS" \
  --dataset "RumenGateway_Genome_Only" \
  --dry-run \
  --out "$RUN/genome_import/dry_run" \
  2>&1 | tee "$RUN/logs/genome_results_dry_run.log"
```

Review `genome_results_import_summary.json` and `genome_results_registration_and_import_report.tsv`. Confirm the total row count, partner breakdown, new isolate count, QC pass/fail counts, unique genome IDs and GTDB assignments. A dry-run does not modify the release database.

### RUN THIS — actual import (required; do not stop after dry-run)
```bash
branchmanager import-genome-results \
  --release "$RELEASE_ID" \
  --results-tsv "$GENOME_RESULTS" \
  --dataset "RumenGateway_Genome_Only" \
  --out "$RUN/genome_import/import" \
  2>&1 | tee "$RUN/logs/genome_results_import.log"
```

The operation registers new isolates with empty marker sequences, writes partner metadata, and imports genome QC/GTDB evidence. Existing isolate records are updated without duplication or dataset reassignment; a conflicting partner assignment stops the import. New isolates enter the dataset named on the command. QC-failed genomes are retained and explicitly labelled.

## 8. Prepare first-pass marker cohort (QUB, UoG, BSI)

Use the release-local manifest and the raw Sanger/AB1/read inputs it references. Do not substitute stale assembled marker FASTA/QC files unless the manifest/workflow explicitly requires them.

### RUN THIS — inspect the manifest and CLI help
```bash
cat "$RUN/inputs/partner/Partner_Marker_Cohort_Manifest.csv"
branchmanager assistant --help
```

Confirm the partner batches, sample maps/workbooks, raw-read locations and the `--cohort-prepare-only` and release options. Confirm the manifest’s expected format before relying on it.

### TEMPLATE — VERIFY HELP FIRST
```bash
mkdir -p "$RUN/cohort" "$RUN/logs"

branchmanager assistant \
  --config "$RUN/project_config.json" \
  --release "$RELEASE_ID" \
  --partner-metadata "$RUN/inputs/partner/Partner_Isolate_Catalogue_November.csv" \
  --ref "$PROJECT_ROOT/Taxa_Databases/GTDB/gtdb_r232_bac_arch_ssu_reps.fna.gz" \
  --ref-name GTDB_r232 \
  --mwl "$PROJECT_ROOT/Taxa_Databases/MWL.csv" \
  --sequence-domain bacteria \
  --threads "$THREADS" \
  --tree-method fasttree \
  --pangenome-target 9 \
  --candidate-set-size 9 \
  --baseline-redundancy-identity 99.8 \
  --baseline-redundancy-min-query-coverage 95 \
  --baseline-extension-min-identity 98.65 \
  --baseline-extension-min-query-coverage 95 \
  --dataset RumenGateway_Marker_Cohort \
  --cohort-manifest "$RUN/inputs/partner/Partner_Marker_Cohort_Manifest.csv" \
  --marker-review "$RUN/inputs/reviews/cohort_marker_review_decisions_clean_20261105.tsv" \
  --cohort-prepare-only \
  --out "$RUN/cohort" \
  2>&1 | tee "$RUN/logs/cohort_prepare.log"
```

After preparation, inspect the newly generated files and compare sequence IDs with the review decisions. If IDs differ, do not apply decisions until reconciliation is complete.

---

## 9. Reconcile marker-review decisions against the prepared cohort

BranchManager does not currently provide a dedicated marker-review reconciliation command. This is therefore an explicit manual/scripted gate before resuming the cohort.

The original review TSV is immutable. Compare it with the newly generated `cohort_marker_review_template.tsv` and verify:

- IDs are nonblank and unique in both files.
- Source review IDs and prepared cohort IDs match exactly.
- No review decisions are orphaned.
- No prepared cohort IDs unexpectedly lack a review decision.
- Each decision value is preserved for the corresponding `sequence_id`, not merely present in the overall counts.
- `APPROVE_FAIL_QC` is retained and is not silently converted to another decision.

### RUN THIS — ID and decision reconciliation

```bash
PREP="$RUN/cohort/00_cohort_preparation"
SOURCE_REVIEW="$RUN/inputs/reviews/cohort_marker_review_decisions_clean_20261105.tsv"
REVIEW="$PREP/cohort_marker_review_template.tsv"

python - "$SOURCE_REVIEW" "$REVIEW" <<'PY'
import csv
import sys
from collections import Counter

source_path, template_path = sys.argv[1:3]

def read_review(path):
    with open(path, newline="", encoding="utf-8-sig") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    for i, row in enumerate(rows, start=2):
        if not row.get("sequence_id", "").strip():
            raise SystemExit(f"FAIL: blank sequence_id in {path}, row {i}")
        if not row.get("decision", "").strip():
            raise SystemExit(f"FAIL: blank decision in {path}, row {i}")
    ids = [r["sequence_id"].strip() for r in rows]
    decisions = {r["sequence_id"].strip(): r["decision"].strip() for r in rows}
    duplicates = {k:v for k,v in Counter(ids).items() if v > 1}
    return rows, ids, decisions, duplicates

source, source_ids, source_decisions, source_duplicates = read_review(source_path)
template, template_ids, template_decisions, template_duplicates = read_review(template_path)

source_set = set(source_ids)
template_set = set(template_ids)

print("Source rows:", len(source_ids))
print("Prepared template rows:", len(template_ids))
print("Source duplicates:", source_duplicates or "None")
print("Template duplicates:", template_duplicates or "None")
print("Source IDs missing from template:", sorted(source_set-template_set))
print("Template IDs missing from source:", sorted(template_set-source_set))
print("Source decision counts:", dict(Counter(source_decisions.values())))
print("Template decision counts:", dict(Counter(template_decisions.values())))

decision_mismatches = {
    sid: (source_decisions[sid], template_decisions.get(sid))
    for sid in source_set & template_set
    if source_decisions[sid] != template_decisions.get(sid)
}
print("Decision mismatches (source, template):", decision_mismatches or "None")

if source_duplicates or template_duplicates:
    raise SystemExit("FAIL: duplicate sequence IDs")
if source_set != template_set:
    raise SystemExit("FAIL: source/template sequence ID mismatch")
if decision_mismatches:
    raise SystemExit("FAIL: decision values differ by sequence_id")

print("\nPASS: unique IDs and per-ID decisions match.")
PY
```

### STOP AND REVIEW

Do not proceed if the script reports `FAIL`. Investigate the discrepancy and correct the review/template workflow before resuming.

After the script passes, manually review the decision counts and confirm that `APPROVE_FAIL_QC` decisions remain present and that the generated template is the file intended for the resume stage.

**Limitation:** this check verifies ID consistency and per-ID decision preservation. It does not establish that the scientific judgement behind a decision is correct or that the resume implementation applies each decision correctly; the post-resume audit in Section 10 is still required.

---

## 10. Resume the first-pass cohort and apply validated decisions

Resume the prepared cohort only after Section 9 passes. Use the freshly generated, reconciled review template—not the original unfiltered review TSV—as the resume input.

### RUN THIS — preflight
```bash
branchmanager assistant --help
```

Confirm `--cohort-resume`, `--marker-review`, release context and output options are supported and that the paths refer to this first-pass release.

### TEMPLATE — VERIFY HELP FIRST
```bash
branchmanager assistant \
  --config "$RUN/project_config.json" \
  --release "$RELEASE_ID" \
  --partner-metadata "$RUN/inputs/partner/Partner_Isolate_Catalogue_November.csv" \
  --ref "$PROJECT_ROOT/Taxa_Databases/GTDB/gtdb_r232_bac_arch_ssu_reps.fna.gz" \
  --ref-name GTDB_r232 \
  --mwl "$PROJECT_ROOT/Taxa_Databases/MWL.csv" \
  --sequence-domain bacteria \
  --threads "$THREADS" \
  --tree-method fasttree \
  --pangenome-target 9 \
  --candidate-set-size 9 \
  --baseline-redundancy-identity 99.8 \
  --baseline-redundancy-min-query-coverage 95 \
  --baseline-extension-min-identity 98.65 \
  --baseline-extension-min-query-coverage 95 \
  --dataset RumenGateway_Marker_Cohort \
  --cohort-resume "$RUN/cohort" \
  --marker-review "$RUN/cohort/00_cohort_preparation/cohort_marker_review_template.tsv" \
  --out "$RUN/cohort" \
  2>&1 | tee "$RUN/logs/cohort_resume.log"
```

### Post-resume audit

Review the reports/logs and confirm:

- `APPROVE` decisions were applied as expected.
- `APPROVE_FAIL_QC` decisions are explicitly identified as manual overrides and remain auditable.
- `RESEQUENCE` decisions are handled as intended and are not silently treated as approvals.
- Applied decision counts agree with the reconciled review file.
- The resulting joint marker FASTA is non-empty.
- Cohort resume completed without unexpected errors or exclusions.

Do not proceed to the first-pass checkpoint until this audit is satisfactory.

---

## 11. First-pass checkpoint and validation — before continuation creation

This checkpoint preserves a populated and reviewed first-pass parent. The continuation child must not be created until this checkpoint passes.

### READ-ONLY — SQLite integrity check
```bash
python - "$RUN/project.sqlite" <<'PY'
import sqlite3, sys
with sqlite3.connect(sys.argv[1]) as con:
    result = con.execute("PRAGMA integrity_check").fetchone()[0]
print("SQLite integrity:", result)
if result != "ok":
    raise SystemExit(1)
PY
```

Review all first-pass stage reports, logs, input inventory, registration/import counts, marker QC and decision audit, and outputs.

### TEMPLATE — VERIFY HELP FIRST — release validation
```bash
branchmanager release validate --project "$PROJECT_ROOT" --release "$RELEASE_ID"
```

Read the validation report and resolve every issue. Structural validation does not replace scientific review.

### Checkpoint policy

- The validated first-pass release is the preserved parent checkpoint.
- Do not copy `project.sqlite` manually inside the release.
- Create the continuation using the release-aware `release create --parent-release ... --copy-database` operation in Section 12.
- Do not create the child until the parent is populated, reviewed, and validation passes.
- Do not set the parent `READY` if the overall project is still awaiting continuation and sign-off; follow the project lifecycle/approval policy.

---

## 12. Create the continuation child release — only after Section 11 passes

The child should inherit the first-pass database. This is the only section where continuation release creation belongs. Never create a child from an unpopulated or unvalidated parent, and do not use manual `cp` to create the child.

### RUN THIS — create child (after verifying CLI help)
```bash
PARENT_RELEASE="$RELEASE_ID"
CONT_VERSION="$(date -u +%Y%m%d_%H%M%S)"
CONT="$RELEASE_STORE/versions/$CONT_VERSION"

if [[ -e "$CONT" ]]; then
  echo "Continuation release already exists: $CONT — choose a new CONT_VERSION."
  exit 1
fi

branchmanager release create \
  --project "$PROJECT_ROOT" \
  --release-id "$CONT_VERSION" \
  --parent-release "$PARENT_RELEASE" \
  --copy-database

printf 'Parent release: %s\nChild release: %s\n' "$PARENT_RELEASE" "$CONT_VERSION"
branchmanager release info --project "$PROJECT_ROOT" --release "$CONT_VERSION"
```

If creation fails, do not retry immediately. Inspect the release list, parent database and possible partial child directory first.

### READ-ONLY — verify parent/child database files and integrity
```bash
python - "$RELEASE_STORE/versions/$PARENT_RELEASE/project.sqlite" "$CONT/project.sqlite" <<'PY'
import os
import sqlite3
import sys

parent, child = sys.argv[1:3]

for label, path in (("PARENT", parent), ("CHILD", child)):
    if not os.path.isfile(path):
        raise SystemExit(f"{label} database missing: {path}")
    with sqlite3.connect(path) as con:
        result = con.execute("PRAGMA integrity_check").fetchone()[0]
    print(f"{label} integrity: {result}")
    if result != "ok":
        raise SystemExit(f"{label} integrity check failed")

if os.path.samefile(parent, child):
    raise SystemExit("FAIL: parent and child resolve to the same database file")

print("PASS: parent and child are separate database files.")
PY
```

This confirms that both files exist, both pass SQLite integrity, and they are not the same underlying file. **It does not prove that the child inherited the correct data.** Inheritance must be verified by a data-level comparison during Section 15.

---

## 13. Stage November 20 continuation inputs

The continuation inputs must be staged into the child release only. Keep the original parent inputs unchanged.

### RUN THIS — create child input/log directories
```bash
mkdir -p "$CONT/inputs/partner" "$CONT/inputs/genome_results" "$CONT/inputs/reviews" "$CONT/logs"
```

Copy the November 20 continuation inputs into these directories. Do not overwrite the parent release's files. Identify which inputs are:

- Updated or cumulative partner catalogue (if required by the continuation workflow).
- Cumulative partner catalogue containing the new continuation IDs (the current November catalogue contains 20 new UoM records).
- Cumulative genome QC/GTDB results (`Genome_Results.tsv`, 932 rows: 912 existing first-pass records plus 20 continuation records).
- Do not re-import the 912-row AAFC/IAS_CAAS registration workbook from the November 19 first-pass release. The November 20 `Genome_Only_Registration.xlsx` is also a 912-row AAFC/IAS_CAAS workbook, not the 20 new UoM registrations.
- November 20 marker cohort manifest.
- Raw marker reads/AB1 files, sample maps and partner workbooks referenced by that manifest.
- Continuation review-decision TSV(s).

Do not assume filenames, counts, or whether a catalogue is cumulative. Establish this from the actual files and workflow requirements.

### RUN THIS — inventory the staged files
```bash
find "$CONT/inputs" -maxdepth 6 -type f -print | sort
```

Confirm that the expected inputs are present and that nothing from the parent has been overwritten.

### RUN THIS — verify the continuation manifest and raw-read paths before processing

Inspect the continuation manifest before any continuation processing. Confirm:

- Partner and batch identifiers are correct.
- Sample/isolate mapping is correct.
- Raw sequence/read paths exist and are accessible.
- Paths resolve to the intended November 20 inputs.
- No accidental references to stale first-pass inputs remain, unless reuse is explicitly intended and documented.

**Do not proceed if inputs are missing, ambiguous, duplicated, inaccessible, or unexpectedly point to the original first-pass cohort.**

#### READ-ONLY — manifest inspection

First inspect the actual manifest schema and contents. Do not assume its column names or path layout:
```bash
MANIFEST="$CONT/inputs/partner/Partner_Marker_Cohort_Manifest.csv"

if [[ ! -f "$MANIFEST" ]]; then
    echo "ERROR: Manifest not found: $MANIFEST"
else
    python - "$MANIFEST" <<'PY'
import csv
import sys

path = sys.argv[1]

with open(path, newline="", encoding="utf-8-sig") as fh:
    reader = csv.DictReader(fh)
    rows = list(reader)

print("Columns:", reader.fieldnames)
print("Manifest rows:", len(rows))

for i, row in enumerate(rows, start=2):
    print(f"\nRow {i}:")
    for key, value in row.items():
        print(f"  {key}: {value}")
PY
fi
```

This is an inspection-only printout. It does not validate paths automatically and does not modify the manifest.


## 14. Process November 20 continuation data into the child release

The child release already contains the inherited database. **Do not rerun Filing Cabinet or re-import the original registrations.** Only process the new November 20 continuation data.

### 14.1 Register new genome-only isolates and refresh cumulative genome evidence

The November 20 `Genome_Results.tsv` is cumulative: it contains the 912 first-pass records plus the 20 new continuation records (932 total in the current input set). Use this file directly. The importer recognises the 912 existing isolates, updates their genome evidence, and registers the 20 new isolates in the continuation dataset. No catalogue-derived registration TSV or separate `import-partner-workbook` step is required.

### RUN THIS — dry-run
```bash
CONT_GENOME_RESULTS="$CONT/inputs/genome_results/Genome_Results.tsv"
test -s "$CONT_GENOME_RESULTS" || { echo "Missing continuation genome results: $CONT_GENOME_RESULTS"; exit 1; }
mkdir -p "$CONT/genome_import/dry_run" "$CONT/genome_import/import" "$CONT/logs"

branchmanager import-genome-results \
  --release "$CONT_VERSION" \
  --results-tsv "$CONT_GENOME_RESULTS" \
  --dataset "RumenGateway_Genome_Only_Continuation" \
  --dry-run \
  --out "$CONT/genome_import/dry_run" \
  2>&1 | tee "$CONT/logs/genome_results_dry_run.log"
```

Review the summary and row-level report. Confirm the cumulative row count, partner matching, unique genome IDs, QC counts and GTDB taxonomy. The expected current pattern is 912 existing records updated and 20 new continuation isolates registered; verify against the actual input rather than assuming those counts.

### RUN THIS — actual import (required; do not stop after dry-run)
```bash
branchmanager import-genome-results \
  --release "$CONT_VERSION" \
  --results-tsv "$CONT_GENOME_RESULTS" \
  --dataset "RumenGateway_Genome_Only_Continuation" \
  --out "$CONT/genome_import/import" \
  2>&1 | tee "$CONT/logs/genome_results_import.log"
```

### READ-ONLY — verify cumulative genome inventory
```bash
python - "$CONT/project.sqlite" <<'PY'
import sqlite3, sys
with sqlite3.connect(sys.argv[1]) as con:
    total = con.execute('SELECT COUNT(*) FROM genome_records').fetchone()[0]
    isolates = con.execute('SELECT COUNT(DISTINCT sequence_id) FROM genome_records').fetchone()[0]
    by_dataset = con.execute(
        'SELECT s.dataset, COUNT(DISTINCT g.sequence_id) '
        'FROM genome_records g JOIN sequences s ON s.id=g.sequence_id '
        'GROUP BY s.dataset ORDER BY s.dataset'
    ).fetchall()
print('Genome records:', total)
print('Distinct isolates with genome records:', isolates)
print('By dataset:', by_dataset)
if total != 932 or isolates != 932:
    raise SystemExit('Expected 932 cumulative genome records; investigate before assessment/publication.')
PY
```

The expected dataset split is 912 first-pass genome records and 20 continuation genome records. Confirm the split against the database rather than relying only on the import command's exit code.

### 14.3 Prepare the new marker cohort(s) (AU/Aarhus, UNA)

Use the November 20 manifest and continuation raw reads. Do not reuse the first-pass manifest or review file by accident.

#### RUN THIS — preflight
```bash
branchmanager assistant --help
```

Confirm support for the manifest, prepare-only, release, review and output flags. Confirm that the continuation manifest and raw reads passed Section 13.

#### TEMPLATE — VERIFY HELP FIRST
```bash
# Replace filenames only after confirming the staged continuation files.
CONT_PARTNER_METADATA="$CONT/inputs/partner/Partner_Isolate_Catalogue_November20.csv"
CONT_MANIFEST="$CONT/inputs/partner/Partner_Marker_Cohort_Manifest_November20.csv"
CONT_REVIEW="$CONT/inputs/reviews/cohort_marker_review_decisions_november20.tsv"

mkdir -p "$CONT/cohort" "$CONT/logs"

branchmanager assistant \
  --config "$CONT/project_config.json" \
  --release "$CONT_VERSION" \
  --partner-metadata "$CONT_PARTNER_METADATA" \
  --ref "$PROJECT_ROOT/Taxa_Databases/GTDB/gtdb_r232_bac_arch_ssu_reps.fna.gz" \
  --ref-name GTDB_r232 \
  --mwl "$PROJECT_ROOT/Taxa_Databases/MWL.csv" \
  --sequence-domain bacteria \
  --threads "$THREADS" \
  --tree-method fasttree \
  --pangenome-target 9 \
  --candidate-set-size 9 \
  --baseline-redundancy-identity 99.8 \
  --baseline-redundancy-min-query-coverage 95 \
  --baseline-extension-min-identity 98.65 \
  --baseline-extension-min-query-coverage 95 \
  --dataset RumenGateway_Marker_Cohort \
  --cohort-manifest "$CONT_MANIFEST" \
  --marker-review "$CONT_REVIEW" \
  --cohort-prepare-only \
  --out "$CONT/cohort" \
  2>&1 | tee "$CONT/logs/cohort_prepare.log"
```

**This is a template, not a verified continuation command.** Confirm actual staged filenames, whether partner metadata must be cumulative, and whether the installed assistant accepts this command for a continuation release before execution. Do not run if any paths or CLI options are uncertain.

### 14.4.1 Reconcile continuation review decisions

Repeat Section 9's ID-by-ID reconciliation against the continuation preparation template, but set both file paths to the continuation review TSV and the child cohort's generated `cohort_marker_review_template.tsv`. Do not reuse the first-pass review TSV. Confirm that the decision mapping is correct for every sequence ID and resolve all discrepancies before resuming.

### 14.5 Resume continuation cohort and audit

After the continuation reconciliation passes, repeat Section 10's resume operation with:

- `--release "$CONT_VERSION"`
- `--cohort-resume "$CONT/cohort"`
- `--marker-review "$CONT/cohort/00_cohort_preparation/cohort_marker_review_template.tsv"`
- `--partner-metadata "$CONT_PARTNER_METADATA"`
- `--out "$CONT/cohort"`
- Log under `$CONT/logs/cohort_resume.log`

**TEMPLATE — VERIFY HELP FIRST:** Do not copy Section 10 blindly. Confirm exact resume options with installed help and that the cohort resume folder/template are from the continuation run. After resume, perform the same decision-count, manual-override, `RESEQUENCE`, nonempty joint FASTA and error/exclusion audit as Section 10.

### 14.6 Continuation post-processing audit

Before final validation, confirm:

- The parent release has not been unintentionally modified.
- The child contains the inherited parent records and the expected new continuation registrations.
- New genome results map to the intended continuation isolates.
- The new cohort was prepared from the November 20 manifest and reads.
- Review decisions reconcile by sequence ID and were applied as intended.
- No first-pass registrations, results or cohorts were accidentally reimported.
- All continuation logs, reports, outputs and inputs are inside the child release.
- No unresolved processing errors, unexpected exclusions, duplicate IDs or ambiguous mappings remain.

If any of these fail, stop and investigate. Do not proceed to dashboard/publication.

---

## 15. Final validation, dashboard, parent–child comparison and publication

This is the final review gate. Do not generate the final dashboard or mark the release ready until continuation processing and the audits above are complete.

### READ-ONLY — child database integrity check
```bash
python - "$CONT/project.sqlite" <<'PY'
import sqlite3, sys
with sqlite3.connect(sys.argv[1]) as con:
    result = con.execute("PRAGMA integrity_check").fetchone()[0]
print("SQLite integrity:", result)
if result != "ok":
    raise SystemExit(1)
PY
```

### READ-ONLY — inventory child release
```bash
find "$CONT" -maxdepth 6 -type f -print | sort
```

### TEMPLATE — VERIFY HELP FIRST — validate child release
```bash
branchmanager release validate --project "$PROJECT_ROOT" --release "$CONT_VERSION"
```

Read the validation report and resolve every issue. Validation is structural; it does not replace scientific review.

### Parent–child comparison (required review)

Confirm using release information, validation reports and relevant database/report queries:

1. Parent release ID and child release ID are correct; child is linked to the intended parent.
2. Parent database remains intact and unchanged from its Section 11 checkpoint.
3. Child inherited the intended first-pass data.
4. Continuation registrations and results are present in the child and associated with the correct partners/isolates.
5. Continuation marker cohort records, sequence QC, taxonomy and decisions are present and correct.
6. No unintended duplicate registrations, results or cohort entries were created.
7. No unintended first-pass inputs were reprocessed.
8. Child reports and dashboard inputs are consistent with the child database.

**Do not treat the separate-file check in Section 12 as proof of inheritance.** It only confirms file separation and SQLite integrity; inheritance must be checked at the data level.

### Dashboard generation

Generate the dashboard only after continuation processing and the parent–child comparison pass. Use the child release database and an output directory inside the child, for example `$CONT/dashboard`.

**TEMPLATE — VERIFY HELP FIRST:** Inspect the installed dashboard command/help and confirm the database/release and output options. Do not run dashboard generation against the live root database or the parent when the intended final release is the child.

### READY status — only after sign-off

Do not set `READY` until validation, scientific review, dashboard review and parent–child comparison are signed off.

#### TEMPLATE — VERIFY HELP FIRST
```bash
branchmanager release status \
  --project "$PROJECT_ROOT" \
  --release "$CONT_VERSION" \
  --set READY \
  --workflow validation \
  --note "Continuation release validated, parent/child review completed, and project review signed off"
```

Confirm this syntax against installed help before executing. If the project is not approved, leave it in its current status.

### Publication to the live database

Publication to `Database_Live/project.sqlite` is a separate, approval-gated operation. Do not use a legacy manual publication snippet unless the process has been reviewed for:

- A verified backup.
- No active writers.
- Database integrity before and after publication.
- Correct release/database selection.
- Atomic replacement or a documented rollback strategy.
- Explicit approval to publish.

---

# Appendix A — Scientific parameters used in the marker cohort workflow

These values are included for reproducibility. Do not change them during a rerun without recording the reason and reviewing the effect.

| Parameter | Value |
|---|---:|
| Sequence domain | bacteria |
| Tree method | fasttree |
| Pangenome target | 9 |
| Candidate set size | 9 |
| Baseline redundancy identity | 99.8% |
| Baseline redundancy minimum query coverage | 95% |
| Baseline extension minimum identity | 98.65% |
| Baseline extension minimum query coverage | 95% |
| GTDB reference name | GTDB_r232 |
| Reference file | `gtdb_r232_bac_arch_ssu_reps.fna.gz` |
| MWL reference | `MWL.csv` |

---

# Appendix B — Historical expected values (reference only)

These are historical observations and not guaranteed outputs for a new run.

- First-pass AAFC + IAS_CAAS genome-results TSV: 912 records (34 AAFC + 878 IAS_CAAS). The similarly named registration workbook is historical and is no longer used by this workflow.
- First-pass cohort preparation previously reported 3 batches and approximately 765 isolates; review-row counts varied after manual reconciliation.
- Use the current run's reports, not these historical values, as the authoritative record.

---

# Appendix C — General stop conditions

Stop and investigate rather than continuing if any of the following occurs:

- Environment, project root or release ID is not the intended one.
- Required input is missing, ambiguous, inaccessible or unexpectedly belongs to another cohort.
- CLI help does not match the command template.
- Dry-run/import report shows unexpected IDs, partners, counts, rejects or duplicates.
- Review TSV/template IDs or decisions do not reconcile.
- Cohort processing reports unexplained errors, exclusions or missing outputs.
- Parent validation fails or the parent checkpoint is not scientifically reviewed.
- Child creation appears partial or the parent/child databases are not separate files.
- Continuation manifest points to stale first-pass reads or wrong sample/isolate mapping.
- Child validation, data-level inheritance comparison or final scientific review fails.
- Publication safeguards or approval are incomplete.

**Never try to fix an unexplained failure by rerunning the same stage blindly.** Preserve logs and outputs, identify whether the operation changed the database, and decide whether recovery, a new release or a targeted correction is appropriate.

