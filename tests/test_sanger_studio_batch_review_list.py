import json
from pathlib import Path

from branchmanager.sanger_studio import (
    SangerStudio,
    _batch_sample_review_statuses,
)


def _write_tsv(path: Path, fields, rows):
    import csv

    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=fields, delimiter="\t", lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(rows)


def test_batch_sample_review_statuses_preserve_qc_outcomes_and_review_flags():
    statuses = _batch_sample_review_statuses([
        {
            "SequenceID": "ISOLATE_001",
            "QCClass": "FAIL_QC",
            "Status": "filtered_output_length_lt_800",
            "AssemblyStatus": "ASSEMBLED",
            "Recommendation": "RESEQUENCE",
            "OutputLength": "612",
            "Reasons": "output_length_lt_800",
        },
        {
            "SequenceID": "ISOLATE_002",
            "QCClass": "PASS_WITH_WARNINGS",
            "Status": "ASSEMBLED",
            "AssemblyStatus": "ASSEMBLED",
            "Recommendation": "REVIEW",
            "OutputLength": "1450",
            "Reasons": "ambiguous_overlap_conflicts",
        },
        {
            "SequenceID": "ISOLATE_003",
            "QCClass": "PASS_HIGH_CONFIDENCE",
            "Status": "ASSEMBLED",
            "AssemblyStatus": "ASSEMBLED",
            "Recommendation": "ACCEPT",
            "OutputLength": "1502",
            "Reasons": "",
        },
    ])

    assert [row["sequence_id"] for row in statuses] == [
        "ISOLATE_001", "ISOLATE_002", "ISOLATE_003",
    ]
    assert statuses[0]["needs_review"] is True
    assert statuses[1]["needs_review"] is True
    assert statuses[2]["needs_review"] is False
    assert statuses[0]["qc_class"] == "FAIL_QC"
    assert statuses[1]["output_length"] == "1450"


def test_state_restores_latest_batch_qc_statuses_for_sidebar_after_restart(tmp_path):
    studio = SangerStudio(tmp_path, tmp_path / "sanger_studio_runs")
    batch_name = "20261220T120000Z_batch_statuses"
    batch_dir = studio.jobs / batch_name
    batch_dir.mkdir(parents=True)

    _write_tsv(
        batch_dir / "final_taxonomic_assignments.tsv",
        ["sequence_id", "taxonomy_status"],
        [{"sequence_id": "ISOLATE_001", "taxonomy_status": "NOT_ASSEMBLED"}],
    )
    _write_tsv(
        batch_dir / "assembly_report.tsv",
        ["SequenceID", "QCClass", "Status", "AssemblyStatus", "Recommendation", "OutputLength", "Reasons"],
        [
            {
                "SequenceID": "ISOLATE_001", "QCClass": "FAIL_QC",
                "Status": "partial_no_overlap", "AssemblyStatus": "partial_no_overlap",
                "Recommendation": "RESEQUENCE", "OutputLength": "0",
                "Reasons": "no_usable_consensus",
            },
        ],
    )
    studio.latest_batch_state_path.write_text(json.dumps({
        "batch_name": batch_name,
        "job_dir": batch_dir.relative_to(studio.out).as_posix(),
    }), encoding="utf-8")

    # Recreate the Studio instance to exercise the same load path used after a restart.
    reopened = SangerStudio(tmp_path, studio.out)
    statuses = reopened.state()["latest_batch_sample_review_statuses"]

    assert len(statuses) == 1
    assert statuses[0]["sequence_id"] == "ISOLATE_001"
    assert statuses[0]["qc_class"] == "FAIL_QC"
    assert statuses[0]["needs_review"] is True


def test_sanger_studio_sidebar_exposes_qc_status_filter_and_clears_stale_query_after_batch():
    html_path = (
        Path(__file__).resolve().parents[1]
        / "src" / "branchmanager" / "data" / "sanger_studio.html"
    )
    html = html_path.read_text(encoding="utf-8")

    assert 'id="sampleStatusFilter"' in html
    assert 'option value="review">Needs review' in html
    assert 'option value="FAIL_QC">FAIL_QC' in html
    render = html[html.index("function renderSamples"):html.index("function selectSample")]
    assert "latest_batch_sample_review_statuses" in render
    assert "status.needs_review" in render
    assert "pillClass(status.qc_class)" in render
    process_all = html[html.index("async function processAll"):html.index("async function rebuildFinalCohortOutputs")]
    assert "studioState.latest_batch_sample_review_statuses=r.sample_review_statuses||[]" in process_all
    assert "$('#sampleSearch').value=''" in process_all
    assert "renderSamples()" in process_all
    assert "$('#sampleStatusFilter').onchange=renderSamples" in html


def test_dark_theme_overrides_later_light_review_panels():
    html_path = (
        Path(__file__).resolve().parents[1]
        / "src" / "branchmanager" / "data" / "sanger_studio.html"
    )
    html = html_path.read_text(encoding="utf-8")

    light_review_panel = html.index(".review-panel{background:white")
    final_dark_review_panel = html.rindex('[data-theme="dark"] .review-panel')
    assert final_dark_review_panel > light_review_panel
    assert '[data-theme="dark"] .candidate-card,' in html
    assert '[data-theme="dark"] .review-metrics>div' in html
    assert '[data-theme="dark"] .alignment-scroll' in html
