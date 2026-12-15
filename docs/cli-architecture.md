# CLI architecture and regression testing

## Structure

`branchmanager.cli.parser` owns argument parsing. `branchmanager.cli_core` retains
shared workflow helpers, configuration/release handling, validation and the top-level
dispatch lifecycle. Production workflow implementations are separated into
`branchmanager.commands` modules:

- `filing_cabinet_workflows.py` — baseline registration and configured baselines.
- `performance_review_workflows.py` — the performance assessment workflow.
- `taxonomy_workflows.py` — taxonomy/org-chart and marker-processing workflows.
- `project_import_workflows.py` — project continuation and genome/partner imports.
- `assistant_workflows.py` — cohort preparation, review reconciliation and resume.
- `reporting_workflows.py` — quarterly review, dashboard and assessment regeneration.

The dispatch bridge deliberately retains `cli_core` as a compatibility surface for
existing imports and monkeypatch-based tests. Before invoking an extracted workflow,
it synchronises the shared namespace. This is a low-risk migration boundary; future
work can replace it with explicit dependency injection as individual workflows are
made more independent. Do not remove the bridge without first migrating downstream
imports and the monkeypatch-based regression tests.

## Regression test sequence

Run from the repository root in the project environment:

```bash
python -m compileall -q src/branchmanager
PYTHONPATH=.:src pytest -q tests/test_cli_workflow_module_dispatch.py
PYTHONPATH=.:src pytest -q tests/test_cli_parser_regressions.py tests/test_dashboard_cli.py
PYTHONPATH=.:src pytest -q tests/test_continue_project_versioning.py tests/test_genome_results_import.py
PYTHONPATH=.:src pytest -q tests/test_operational_workflows.py
PYTHONPATH=.:src pytest -q tests/test_cohort_review_decision_restore.py tests/test_review_template_population_cache.py tests/test_manual_failed_qc_override.py
PYTHONPATH=src python -m branchmanager.cli --help
```

Then run the full suite with `PYTHONPATH=.:src pytest -q`. Tests which require external
bioinformatics executables (for example MAFFT and FastTree) should be run in the same
environment used for production, or have those dependencies explicitly mocked.

`test_cli_workflow_module_dispatch.py` guards the extraction itself: it checks that
public command dispatchers point to the extracted modules, that `cli_core.py` remains
below the monolith threshold, and that key parser commands remain registered.
