from __future__ import annotations

import json
from pathlib import Path

import pytest

from branchmanager.sanger_studio import (
    SangerStudio,
    _core_classify_fasta,
    _normalise_taxonomy_database_entries,
    _taxonomy_database_configuration_errors,
    _taxonomy_database_requires_mapping_table,
    _taxonomy_database_taxonomy_source,
    _validate_taxonomy_database_configuration,
)


def _database(tmp_path: Path, *, name: str = "GG2", reference_name: str = "2024.09.backbone.full-length.fna.gz", taxonomy: str = "") -> dict:
    reference = tmp_path / reference_name
    reference.write_text(">RS-reference-1\\nACGT\\n", encoding="utf-8")
    taxonomy_path = tmp_path / "2024.09.taxonomy.id.tsv.gz"
    if taxonomy:
        taxonomy_path.write_text(taxonomy, encoding="utf-8")
    return {
        "name": name,
        "reference_fasta": str(reference),
        "taxonomy_table": str(taxonomy_path) if taxonomy else "",
        "enabled": True,
        "primary": True,
        "source": "test",
    }


def test_gg2_requires_external_mapping_by_name_or_reference_filename(tmp_path):
    by_name = _database(tmp_path, name="GG2", reference_name="renamed_reference.fna")
    by_filename = _database(tmp_path, name="custom_reference", reference_name="2024.09.backbone.full-length.fna.gz")

    assert _taxonomy_database_requires_mapping_table(by_name)
    assert _taxonomy_database_requires_mapping_table(by_filename)


def test_gg2_without_mapping_is_never_labelled_as_fasta_header_taxonomy(tmp_path):
    database = _database(tmp_path)
    normalised = _normalise_taxonomy_database_entries([database])[0]

    assert normalised["taxonomy_mapping_required"] is True
    assert normalised["taxonomy_source"] == "MISSING_REQUIRED_MAPPING_TABLE"
    assert "requires its external taxonomy mapping table" in _taxonomy_database_configuration_errors([normalised])[0]
    with pytest.raises(ValueError, match="FASTA-header fallback is disabled"):
        _validate_taxonomy_database_configuration([normalised])


def test_gg2_with_external_mapping_is_valid_and_records_source(tmp_path):
    database = _database(tmp_path, taxonomy="id\\ttaxonomy\\nRS-reference-1\\td__Bacteria\\n")
    normalised = _normalise_taxonomy_database_entries([database])[0]

    assert normalised["taxonomy_mapping_required"] is True
    assert normalised["taxonomy_source"] == "EXTERNAL_MAPPING_TABLE"
    assert normalised["taxonomy_table"].endswith("2024.09.taxonomy.id.tsv.gz")
    _validate_taxonomy_database_configuration([normalised])


def test_non_gg2_database_can_still_use_fasta_headers(tmp_path):
    database = _database(
        tmp_path,
        name="GTDB_r232",
        reference_name="gtdb_r232.fna",
    )
    normalised = _normalise_taxonomy_database_entries([database])[0]

    assert normalised["taxonomy_mapping_required"] is False
    assert normalised["taxonomy_source"] == "FASTA_HEADERS"
    _validate_taxonomy_database_configuration([normalised])


def test_core_classifier_rejects_gg2_without_mapping_before_creating_output(tmp_path):
    database = _database(tmp_path)
    query = tmp_path / "query.fasta"
    query.write_text(">isolate_1\\nACGT\\n", encoding="utf-8")
    output = tmp_path / "classification"

    with pytest.raises(ValueError, match="GG2 requires its external taxonomy mapping table"):
        _core_classify_fasta(query, output, [database], threads=1)

    assert not output.exists()


def test_process_all_rejects_incomplete_gg2_before_creating_batch(tmp_path):
    studio = SangerStudio(tmp_path, tmp_path / "studio")
    read_file = tmp_path / "read.ab1"
    read_file.write_bytes(b"placeholder")
    studio.map_rows = [{
        "sequence_id": "isolate_1",
        "file": str(read_file),
        "primer": "27F",
        "direction": "forward",
        "processing_mode": "assemble",
    }]
    studio.set_taxonomy_databases([_database(tmp_path)])

    with pytest.raises(ValueError, match="GG2 requires its external taxonomy mapping table"):
        studio.process_all({})

    assert not list(studio.jobs.glob("*_batch_*"))
