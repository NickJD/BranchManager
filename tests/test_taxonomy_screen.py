"""Focused tests for shared-core taxonomy delegation and Sanger read concordance."""
from __future__ import annotations

import importlib.util
import sys
import types
from pathlib import Path

SOURCE = Path(__file__).parents[1] / "src/branchmanager/pipeline/paper_trail.py"

# paper_trail imports FASTA helpers at module import time. Stub these here so
# this focused test can run independently of the complete BranchManager tree.
branchmanager = types.ModuleType("branchmanager")
utils = types.ModuleType("branchmanager.utils")
fasta = types.ModuleType("branchmanager.utils.fasta")
fasta.read_fasta = lambda *args, **kwargs: []
fasta.reverse_complement = lambda seq: seq[::-1]
fasta.write_fasta = lambda *args, **kwargs: None
io_module = types.ModuleType("branchmanager.utils.io")
io_module.open_text = lambda path, mode="r", **kwargs: open(path, mode, **kwargs)
def _test_write_tsv(path, headers, rows):
    import csv
    with open(path, 'w', newline='', encoding='utf-8') as handle:
        writer = csv.DictWriter(handle, fieldnames=headers, delimiter='\t', extrasaction='ignore')
        writer.writeheader()
        for row in rows:
            writer.writerow(row)
io_module.write_tsv = _test_write_tsv
text_module = types.ModuleType("branchmanager.utils.text")
text_module.normalise_header = lambda value: str(value or "").strip().lower().replace(" ", "_")
sys.modules.setdefault("branchmanager", branchmanager)
sys.modules.setdefault("branchmanager.utils", utils)
sys.modules.setdefault("branchmanager.utils.fasta", fasta)
sys.modules.setdefault("branchmanager.utils.io", io_module)
sys.modules.setdefault("branchmanager.utils.text", text_module)

spec = importlib.util.spec_from_file_location("paper_trail_taxonomy_test", SOURCE)
module = importlib.util.module_from_spec(spec)
sys.modules[spec.name] = module
assert spec.loader is not None
spec.loader.exec_module(module)


def parse_taxonomy(lineage: str) -> dict[str, str]:
    result = {}
    for item in (lineage or "").split(";"):
        if "__" in item:
            rank, value = item.split("__", 1)
            result[rank] = value
    return result


def make_read(read_id: str, sequence_id: str):
    return module.SangerRead(
        read_id=read_id, sequence_id=sequence_id, primer="27F", direction="forward",
        source_file="", raw_sequence="A" * 1000, raw_qualities=[40] * 1000,
    )


def test_single_reference_hit_disagreement_is_potential_conflict():
    group = [make_read("read_a", "isolate_1"), make_read("read_b", "isolate_1")]
    summaries = {
        "read_a": {
            "taxonomy": "d__Bacteria;p__Bacillota;c__Clostridia;o__Eubacteriales;f__Clostridiaceae;g__Sarcina",
            "best_identity": 99.8, "best_hit": "ref_a", "best_query_coverage": 99.0,
            "near_best_hit_count": 1, "assigned_rank": "g", "support": "SINGLE_NEAR_BEST_REFERENCE_HIT",
        },
        "read_b": {
            "taxonomy": "d__Bacteria;p__Bacillota;c__Negativicutes;o__Veillonellales;f__Veillonellaceae;g__Veillonella",
            "best_identity": 99.7, "best_hit": "ref_b", "best_query_coverage": 99.0,
            "near_best_hit_count": 1, "assigned_rank": "g", "support": "SINGLE_NEAR_BEST_REFERENCE_HIT",
        },
    }
    result = module._compare_primer_read_taxonomy_group(group, summaries, parse_taxonomy)
    assert result["conflict"] is True
    assert result["status"] == "POTENTIAL_CONFLICT"
    assert result["compared_rank"] == "genus"
    assert "single near-best reference hit" in result["reason"]


def test_multi_reference_disagreement_is_reported_as_conflict():
    group = [make_read("read_a", "isolate_1"), make_read("read_b", "isolate_1")]
    summaries = {
        "read_a": {
            "taxonomy": "d__Bacteria;p__Bacillota;c__Clostridia;o__Eubacteriales;f__Clostridiaceae;g__Sarcina",
            "best_identity": 99.8, "best_hit": "ref_a", "best_query_coverage": 99.0,
            "near_best_hit_count": 3, "assigned_rank": "g", "support": "MULTIPLE_NEAR_BEST_HITS_AGREE_AT_GENUS",
        },
        "read_b": {
            "taxonomy": "d__Bacteria;p__Bacillota;c__Negativicutes;o__Veillonellales;f__Veillonellaceae;g__Veillonella",
            "best_identity": 99.7, "best_hit": "ref_b", "best_query_coverage": 99.0,
            "near_best_hit_count": 2, "assigned_rank": "g", "support": "MULTIPLE_NEAR_BEST_HITS_AGREE_AT_GENUS",
        },
    }
    result = module._compare_primer_read_taxonomy_group(group, summaries, parse_taxonomy)
    assert result["conflict"] is True
    assert result["status"] == "CONFLICT"
    assert result["compared_rank"] == "genus"


def test_genus_disagreement_with_shared_family_is_reported_at_genus():
    group = [make_read("read_a", "isolate_1"), make_read("read_b", "isolate_1")]
    shared_family = "d__Bacteria;p__Bacillota;c__Clostridia;o__Eubacteriales;f__Clostridiaceae;"
    summaries = {
        "read_a": {
            "taxonomy": shared_family + "g__Sarcina", "near_best_hit_count": 2,
            "best_identity": 99.8, "best_hit": "ref_a", "best_query_coverage": 99.0,
        },
        "read_b": {
            "taxonomy": shared_family + "g__OtherGenus", "near_best_hit_count": 2,
            "best_identity": 99.8, "best_hit": "ref_b", "best_query_coverage": 99.0,
        },
    }
    result = module._compare_primer_read_taxonomy_group(group, summaries, parse_taxonomy)
    assert result["status"] == "CONFLICT"
    assert result["compared_rank"] == "genus"


def test_one_unclassified_read_does_not_hide_two_read_agreement():
    group = [
        make_read("read_a", "isolate_1"), make_read("read_b", "isolate_1"),
        make_read("read_c", "isolate_1"),
    ]
    lineage = "d__Bacteria;p__Bacillota;c__Clostridia;o__Eubacteriales;f__Clostridiaceae;g__Sarcina"
    summaries = {
        "read_a": {"taxonomy": lineage, "near_best_hit_count": 2, "best_identity": 99.8,
                   "best_hit": "ref_a", "best_query_coverage": 99.0},
        "read_b": {"taxonomy": lineage, "near_best_hit_count": 2, "best_identity": 99.8,
                   "best_hit": "ref_b", "best_query_coverage": 99.0},
        "read_c": {"taxonomy": "NA", "near_best_hit_count": 0, "best_identity": None,
                   "best_hit": "", "best_query_coverage": None},
    }
    result = module._compare_primer_read_taxonomy_group(group, summaries, parse_taxonomy)
    assert result["status"] == "CONCORDANT"
    assert result["compared_rank"] == "genus"


def test_screen_function_delegates_all_selected_databases_to_core_and_writes_reports(tmp_path, monkeypatch):
    import csv

    reference = tmp_path / "gtdb.fasta"
    reference.write_text(">r1\nACGT\n", encoding="utf-8")
    silva_reference = tmp_path / "silva.fasta"
    silva_reference.write_text(">r2\nACGT\n", encoding="utf-8")
    calls = {}

    class FakeClassifier:
        CLASSIFICATION_SEARCH_TIERS = ((98.0, 95.0), (97.0, 95.0))
        DIAGNOSTIC_SEARCH_TIERS = ((90.0, 85.0),)
        CLASSIFICATION_MIN_CANDIDATES = 3
        TAXONOMY_CONSENSUS_MIN_SUPPORT = 0.70
        TAXONOMY_CONSENSUS_MIN_LEAD = 0.20

        @staticmethod
        def run_all_classifications(**kwargs):
            calls.update(kwargs)
            core_out = Path(kwargs["outdir"])
            core_out.mkdir(parents=True, exist_ok=True)
            results = {}
            for db_name, target, taxonomy in (
                ("GTDB", "gtdb_ref", "d__Bacteria;p__Bacillota;g__Sarcina"),
                ("SILVA", "silva_ref", "d__Bacteria;p__Bacillota;g__Sarcina"),
            ):
                results[db_name] = {
                    "read_a": (target, 99.8, taxonomy, None, 100.0, 98.0, 1000, 1000, 1020, 2, 0,
                               "PROVISIONAL", 80.0, 60.0, "g", "STANDARD_LADDER", 2, "HIGH", "MODERATE", "core result"),
                    "read_b": (target, 99.7, taxonomy, None, 99.0, 97.0, 990, 1000, 1020, 3, 0,
                               "PROVISIONAL", 80.0, 60.0, "g", "STANDARD_LADDER", 2, "HIGH", "MODERATE", "core result"),
                }
                safe = db_name
                (core_out / f"classification_supporting_hits_{safe}.tsv").write_text(
                    "Query\tTarget\tIdentity\tQueryCoverage\tTargetCoverage\tAlignmentLength\tTaxonomy\tNearBest\tEvidenceTier\tRank\n"
                    f"read_a\t{target}\t99.8\t100\t98\t1000\t{taxonomy}\tYES\tSTANDARD_LADDER\t1\n"
                    f"read_b\t{target}\t99.7\t99\t97\t990\t{taxonomy}\tYES\tSTANDARD_LADDER\t1\n",
                    encoding="utf-8",
                )
                (core_out / f"taxonomy_{safe}.tsv").write_text("ID\tTaxon\nread_a\t" + taxonomy + "\n", encoding="utf-8")
            primary = core_out / "taxonomy_GTDB.tsv"
            return str(primary), results

    pipeline = types.ModuleType("branchmanager.pipeline")
    pipeline.classify = FakeClassifier
    branchmanager.pipeline = pipeline
    sys.modules["branchmanager.pipeline"] = pipeline

    output_dir = tmp_path / "paper_trail"
    output_dir.mkdir()
    trimmed_fasta = output_dir / "trimmed.fasta"
    trimmed_fasta.write_text(">read_a\nAAAA\n>read_b\nCCCC\n", encoding="utf-8")
    reads = [make_read("read_a", "isolate_1"), make_read("read_b", "isolate_1")]
    databases = [
        {"name": "GTDB", "reference_fasta": str(reference), "taxonomy_table": "", "enabled": True, "primary": True},
        {"name": "SILVA", "reference_fasta": str(silva_reference), "taxonomy_table": "", "enabled": True, "primary": False},
    ]

    results, report_path = module._screen_primer_read_taxonomy(
        reads, trimmed_fasta, output_dir,
        ref_fasta=str(reference), taxa_tsv=None, threads=2, taxonomy_databases=databases,
    )

    assert calls["primary_name"] == "GTDB"
    assert calls["alt_refs"] == [(str(silva_reference), None, "SILVA")]
    assert calls["threads"] == 2
    assert results["isolate_1"]["status"] == "CONCORDANT"
    assert Path(report_path).is_file()
    screen_dir = output_dir / "read_taxonomy_screen"
    assert (screen_dir / "taxonomy_all_databases.tsv").is_file()
    assert (screen_dir / "read_taxonomy_hits_all_databases.tsv").is_file()
    assert (screen_dir / "databases" / "GTDB" / "taxonomy.tsv").is_file()
    assert (screen_dir / "databases" / "SILVA" / "taxonomy.tsv").is_file()
    with (screen_dir / "taxonomy_all_databases.tsv").open(encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    assert len(rows) == 4
    assert {row["Database"] for row in rows} == {"GTDB", "SILVA"}
