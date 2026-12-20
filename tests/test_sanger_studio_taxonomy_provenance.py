from __future__ import annotations

import hashlib
import json
from pathlib import Path

from branchmanager import sanger_studio
from branchmanager.pipeline import classify
from branchmanager.sanger_studio import SangerStudio, _core_classify_fasta


def _database(tmp_path: Path, name: str) -> dict:
    reference = tmp_path / f"{name}.fasta"
    reference.write_text(f">{name}_ref d__Bacteria;p__Bacillota;g__{name}\nACGT\n", encoding="utf-8")
    taxonomy = tmp_path / f"{name}.tsv"
    taxonomy.write_text("id\ttaxonomy\n", encoding="utf-8")
    return {
        "name": name,
        "reference_fasta": str(reference),
        "taxonomy_table": str(taxonomy),
        "enabled": True,
        "primary": True,
        "source": "test",
    }


def test_selected_taxonomy_databases_refreshes_saved_configuration(tmp_path):
    studio = SangerStudio(tmp_path, tmp_path / "studio")
    gtdb = _database(tmp_path, "GTDB_r232")
    gg2 = _database(tmp_path, "GG2")
    studio.set_taxonomy_databases([gtdb])

    # Simulate a configuration edit made while the Sanger Studio process remains
    # open (for example, an operator or maintenance script updates the JSON).
    studio.taxonomy_databases_path.write_text(
        json.dumps([gg2], indent=2) + "\n",
        encoding="utf-8",
    )

    selected = studio.selected_taxonomy_databases()

    assert [row["name"] for row in selected] == ["GG2"]
    assert studio.screen_ref == gg2["reference_fasta"]
    assert studio.screen_taxa == gg2["taxonomy_table"]


def test_core_sanger_classification_records_exact_taxonomy_inputs(tmp_path, monkeypatch):
    query_fasta = tmp_path / "assembled.fasta"
    query_fasta.write_text(">isolate_1\nACGT\n", encoding="utf-8")
    database = _database(tmp_path, "GG2")
    config_path = tmp_path / "taxonomy_databases.json"
    config_path.write_text(json.dumps([database]) + "\n", encoding="utf-8")
    output_dir = tmp_path / "classification"

    monkeypatch.setattr(sanger_studio.shutil, "which", lambda _name: "/usr/bin/vsearch")

    result_tuple = (
        "GG2_ref",
        99.5,
        "d__Bacteria;p__Bacillota;g__GG2",
        None,
        100.0,
        100.0,
        4,
        4,
        4,
        0,
        0,
        "PROVISIONAL",
        100.0,
        100.0,
        "genus",
        "STANDARD_LADDER",
        1,
        "SUPPORTED",
        "PROVISIONAL",
        "Test support",
    )

    def fake_run_all_classifications(**kwargs):
        assert kwargs["primary_taxa"] == database["taxonomy_table"]
        return str(output_dir / "taxonomy_GG2.tsv"), {"GG2": {"isolate_1": result_tuple}}

    monkeypatch.setattr(classify, "run_all_classifications", fake_run_all_classifications)

    result = _core_classify_fasta(
        query_fasta,
        output_dir,
        [database],
        threads=2,
    )

    manifest_path = Path(result["classification_manifest"])
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    assert manifest["status"] == "COMPLETE"
    assert manifest["taxonomy_classification"]["classifier"] == (
        "branchmanager.pipeline.classify.run_all_classifications"
    )

    inputs = {row["role"]: row for row in manifest["inputs"]}
    assert inputs["taxonomy_query_fasta"]["sha256"] == hashlib.sha256(
        query_fasta.read_bytes()
    ).hexdigest()
    assert inputs["taxonomy_database_configuration"]["sha256"] == hashlib.sha256(
        config_path.read_bytes()
    ).hexdigest()

    database_record = manifest["taxonomy_classification"]["databases"][0]
    assert database_record["name"] == "GG2"
    assert database_record["taxonomy_source"] == "EXTERNAL_MAPPING_TABLE"
    assert database_record["taxonomy_mapping_required"] is True
    assert database_record["reference_fasta"]["sha256"] == hashlib.sha256(
        Path(database["reference_fasta"]).read_bytes()
    ).hexdigest()
    assert database_record["taxonomy_table"]["sha256"] == hashlib.sha256(
        Path(database["taxonomy_table"]).read_bytes()
    ).hexdigest()
    assert len(result["assignment_rows"]) == 1


def test_reference_taxonomy_warnings_are_database_specific(tmp_path):
    warnings = [
        {
            "category": "LOW_HEADER_TAXONOMY_PARSE_RATE",
            "subject_id": "0/3",
            "detail": "No parseable lineages.",
        }
    ]

    gg2_path = Path(classify.write_reference_taxonomy_warnings(
        str(tmp_path), warnings, db_name="GG2",
    ))
    silva_path = Path(classify.write_reference_taxonomy_warnings(
        str(tmp_path), [], db_name="SILVA",
    ))

    assert gg2_path.name == "taxonomy_input_warnings_GG2.tsv"
    assert silva_path.name == "taxonomy_input_warnings_SILVA.tsv"
    assert "0/3" in gg2_path.read_text(encoding="utf-8")
    assert "0/3" not in silva_path.read_text(encoding="utf-8")
    assert not (tmp_path / "taxonomy_input_warnings.tsv").exists()
