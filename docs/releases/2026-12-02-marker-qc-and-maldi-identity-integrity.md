# 2 December 2026 — marker QC and MALDI identity integrity

## Marker QC and review decisions

Marker QC is now mapped to operational status using the analytical QC class only. A manual review outcome such as `APPROVED` no longer converts `FAIL_QC`/`FAILED_QC` into `MARKER_QC_PASSED`. `PASS_WITH_WARNINGS` is retained as `MARKER_QC_PASSED_WITH_WARNINGS`; failed QC remains `MARKER_QC_FAILED`. The manual review decision remains available as separate provenance.

## MALDI-TOF identifier resolution

MALDI rows can provide an explicit canonical identifier using `project_id`, `canonical_sequence_id`, or `branchmanager_id`. Otherwise, `sequence_id` is resolved against a unique `partner_own_id` for the stated partner before being treated as a canonical ID. A match belonging to another partner, or a partner-owned ID matching multiple canonical isolates, is rejected for correction rather than silently creating or associating a duplicate.

Unknown IDs are not registered automatically. To register a genuinely new isolate, provide an explicit canonical `project_id` (or one of its aliases) or set `create_new_isolate=yes`. MALDI import reports now retain the source identifier, resolved project identifier, partner and resolution method.

## Dashboard identity audit

The dashboard retains distinct database records, but flags cases where a canonical project ID is also present as another isolate's partner-owned ID, or where one partner-owned ID maps to multiple project IDs. These warnings require manual reconciliation; no records are automatically merged or deleted.

## Validation

Regression tests cover QC-status mapping, partner-owned ID resolution, cross-partner and ambiguous/new-ID safeguards, previously created standalone partner-ID records, and dashboard identity warnings.
