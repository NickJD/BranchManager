"""Regression checks for the cli_core workflow extraction."""
from pathlib import Path

import pytest

from branchmanager import cli_core


@pytest.mark.parametrize(
    ("command_name", "module_name"),
    [
        ("cmd_filing_cabinet", "filing_cabinet_workflows"),
        ("cmd_performance_review", "performance_review_workflows"),
        ("cmd_continue_project", "project_import_workflows"),
        ("cmd_assistant_cohort", "assistant_workflows"),
        ("cmd_quarterly_review", "reporting_workflows"),
        ("cmd_dashboard", "reporting_workflows"),
        ("cmd_org_chart", "taxonomy_workflows"),
    ],
)
def test_cli_command_dispatches_to_extracted_module(command_name, module_name):
    dispatcher = getattr(cli_core, command_name)
    implementation = getattr(dispatcher, "__wrapped__", None)
    assert implementation is not None
    assert implementation.__module__.endswith(module_name)


def test_cli_core_is_an_orchestration_layer_not_a_monolith():
    source = Path(cli_core.__file__)
    assert len(source.read_text(encoding="utf-8").splitlines()) < 2500


def test_parser_still_exposes_major_workflows():
    from branchmanager.cli.parser import build_parser

    parser = build_parser()
    for command in (
        "filing-cabinet", "performance-review", "assistant", "continue-project",
        "import-genome-results", "dashboard", "quarterly-review", "paper-trail",
    ):
        assert command in parser._subparsers._group_actions[0].choices
