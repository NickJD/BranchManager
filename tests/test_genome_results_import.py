import pytest

from branchmanager.genome_evidence_import import _parse_qc_pass


@pytest.mark.parametrize(
    ("value", "expected"),
    [
        ("1", True),
        ("true", True),
        ("passed", True),
        ("0", False),
        ("false", False),
        ("failed", False),
        ("", None),
        ("NA", None),
        ("not assessed", None),
    ],
)
def test_parse_qc_pass(value, expected):
    assert _parse_qc_pass(value, row_number=2) is expected


def test_parse_qc_pass_rejects_unrecognised_values():
    with pytest.raises(ValueError, match="row 7"):
        _parse_qc_pass("probably", row_number=7)


def _make_db(path):
    from branchmanager.db.interface import Database
    db = Database(str(path))
    db.initialise()
    return db


def _write_results(path, rows):
    import csv
    fields = ["sequence_id", "partner_id", "genome_id", "genome_status", "completeness",
              "contamination", "genome_qc_pass", "gtdb_taxonomy", "ani_cluster", "genome_path", "notes"]
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def test_precomputed_genome_results_registers_new_markerless_partner_isolates(tmp_path):
    from branchmanager.genome_evidence_import import import_precomputed_genome_results

    db = _make_db(tmp_path / "project.sqlite")
    source = tmp_path / "genomes.tsv"
    _write_results(source, [
        {"sequence_id": "AAFC_0001", "partner_id": "AAFC", "genome_id": "LRC159",
         "genome_status": "SEQUENCED", "completeness": "98.19", "contamination": "1.2",
         "genome_qc_pass": "yes", "gtdb_taxonomy": "d__Bacteria;p__Bacillota", "ani_cluster": "N/A",
         "genome_path": "/data/LRC159.fasta", "notes": "test"},
        {"sequence_id": "IAS_0001", "partner_id": "IAS_CAAS", "genome_id": "IAS001",
         "genome_status": "GENOME_QC_FAILED", "completeness": "70", "contamination": "8",
         "genome_qc_pass": "no", "gtdb_taxonomy": "d__Bacteria;p__Bacillota", "ani_cluster": "",
         "genome_path": "/data/IAS001.fasta", "notes": "failed QC retained"},
    ])

    preview = import_precomputed_genome_results(
        db, source, dataset="RumenGateway_Genome_Only", dry_run=True,
    )
    assert preview["records"] == 2
    assert preview["newly_registered"] == 2
    assert preview["qc_pass"] == 1
    assert preview["qc_fail"] == 1
    assert db.get_all_ids() == set()  # dry run has no database side effects

    result = import_precomputed_genome_results(
        db, source, dataset="RumenGateway_Genome_Only", dry_run=False,
    )
    assert result["newly_registered"] == 2
    assert set(db.get_all_ids()) == {"AAFC_0001", "IAS_0001"}
    with db.connect() as conn:
        rows = conn.execute(
            "SELECT id, sequence, dataset FROM sequences ORDER BY id"
        ).fetchall()
        metadata = conn.execute(
            "SELECT id, partner_id, dataset, selected_for_wgs FROM sequencing_metadata ORDER BY id"
        ).fetchall()
        genomes = conn.execute(
            "SELECT sequence_id, genome_id, genome_qc_pass, gtdb_taxonomy FROM genome_records ORDER BY sequence_id"
        ).fetchall()
    assert rows == [
        ("AAFC_0001", "", "RumenGateway_Genome_Only"),
        ("IAS_0001", "", "RumenGateway_Genome_Only"),
    ]
    assert metadata == [
        ("AAFC_0001", "AAFC", "RumenGateway_Genome_Only", 1),
        ("IAS_0001", "IAS_CAAS", "RumenGateway_Genome_Only", 1),
    ]
    assert genomes[0][2] == 1 and genomes[1][2] == 0
    assert all(row[3] for row in genomes)


def test_precomputed_genome_results_rejects_partner_mismatch(tmp_path):
    from branchmanager.genome_evidence_import import import_precomputed_genome_results

    db = _make_db(tmp_path / "project.sqlite")
    db.insert_sequences([("ISO_001", "")], dataset="Partner_A")
    db.upsert_sequencing_metadata([{
        "id": "ISO_001", "partner_id": "Partner_A", "dataset": "Partner_A",
        "selected_for_sequencing": False, "selected_for_wgs": False,
    }])
    source = tmp_path / "genome_results.tsv"
    _write_results(source, [{"sequence_id": "ISO_001", "partner_id": "Partner_B",
                             "genome_id": "GENOME_001", "genome_qc_pass": "yes"}])
    with pytest.raises(ValueError, match="ISO_001.*partner mismatch"):
        import_precomputed_genome_results(
            db, source, dataset="Partner_A", dry_run=True,
        )


def test_precomputed_genome_results_updates_existing_isolate_without_reassignment(tmp_path):
    from branchmanager.genome_evidence_import import import_precomputed_genome_results

    db = _make_db(tmp_path / "project.sqlite")
    db.insert_sequences([("ISO_001", "")], dataset="RumenGateway_Genome_Only")
    db.upsert_sequencing_metadata([{
        "id": "ISO_001", "partner_id": "AAFC", "dataset": "RumenGateway_Genome_Only",
        "selected_for_sequencing": True, "selected_for_wgs": False,
        "project_metadata": {"existing_key": "preserve"},
    }])
    source = tmp_path / "genomes.tsv"
    _write_results(source, [{"sequence_id": "ISO_001", "partner_id": "AAFC", "genome_id": "G001",
                             "genome_qc_pass": "yes", "gtdb_taxonomy": "d__Bacteria"}])
    result = import_precomputed_genome_results(
        db, source, dataset="RumenGateway_Genome_Only", dry_run=False,
    )
    assert result["newly_registered"] == 0
    assert result["existing_updated"] == 1
    metadata = db.get_sequencing_metadata_for_ids(["ISO_001"])["ISO_001"]
    assert metadata["selected_for_sequencing"] is True
    assert metadata["project_metadata"]["existing_key"] == "preserve"
    assert len(db.get_all_ids()) == 1


def test_precomputed_genome_results_rejects_duplicate_ids(tmp_path):
    from branchmanager.genome_evidence_import import import_precomputed_genome_results

    db = _make_db(tmp_path / "project.sqlite")
    source = tmp_path / "genomes.tsv"
    _write_results(source, [
        {"sequence_id": "ISO_001", "partner_id": "AAFC", "genome_id": "G001", "genome_qc_pass": "yes"},
        {"sequence_id": "ISO_001", "partner_id": "AAFC", "genome_id": "G002", "genome_qc_pass": "yes"},
    ])
    with pytest.raises(ValueError, match="Duplicate sequence_id"):
        import_precomputed_genome_results(db, source, dataset="RumenGateway_Genome_Only", dry_run=True)


def test_cumulative_continuation_updates_prior_dataset_and_registers_new_dataset_rows(tmp_path):
    from branchmanager.genome_evidence_import import import_precomputed_genome_results

    db = _make_db(tmp_path / "project.sqlite")
    db.upsert_dataset_role("RumenGateway_Genome_Only", "candidate", genomes_available=True)
    db.insert_sequences([("AAFC_0001", "")], dataset="RumenGateway_Genome_Only")
    db.upsert_sequencing_metadata([{
        "id": "AAFC_0001", "partner_id": "AAFC", "dataset": "RumenGateway_Genome_Only",
        "selected_for_sequencing": False, "selected_for_wgs": True,
    }])
    source = tmp_path / "cumulative.tsv"
    _write_results(source, [
        {"sequence_id": "AAFC_0001", "partner_id": "AAFC", "genome_id": "G001", "genome_qc_pass": "yes"},
        {"sequence_id": "UOM_0001", "partner_id": "UoM", "genome_id": "G002", "genome_qc_pass": "yes"},
    ])
    result = import_precomputed_genome_results(
        db, source, dataset="RumenGateway_Genome_Only_Continuation", dry_run=False,
    )
    assert result["records"] == 2
    assert result["existing_updated"] == 1
    assert result["newly_registered"] == 1
    with db.connect() as conn:
        datasets = dict(conn.execute("SELECT id, dataset FROM sequences"))
    assert datasets == {
        "AAFC_0001": "RumenGateway_Genome_Only",
        "UOM_0001": "RumenGateway_Genome_Only_Continuation",
    }


def test_precomputed_genome_results_rejects_status_qc_contradiction(tmp_path):
    from branchmanager.genome_evidence_import import import_precomputed_genome_results

    db = _make_db(tmp_path / "project.sqlite")
    source = tmp_path / "contradictory.tsv"
    _write_results(source, [{
        "sequence_id": "QUB_9999", "partner_id": "QUB", "genome_id": "GCA_CONFLICT.1",
        "genome_status": "GENOME_QC_PASSED", "completeness": "98", "contamination": "1",
        "genome_qc_pass": "no", "gtdb_taxonomy": "d__Bacteria", "ani_cluster": "",
        "genome_path": "/data/conflict.fna", "notes": "contradictory test row",
    }])
    with pytest.raises(ValueError, match="Conflicting genome_status/genome_qc_pass"):
        import_precomputed_genome_results(db, source, dataset="RumenGateway_Genome_Only", dry_run=True)
    assert db.get_all_ids() == set()
