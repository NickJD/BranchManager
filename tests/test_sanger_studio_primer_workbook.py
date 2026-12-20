from __future__ import annotations

import csv
from pathlib import Path

from openpyxl import Workbook

from branchmanager.sanger_studio import (
    SangerStudio,
    _core_classify_fasta,
    _normalise_taxonomy_database_entries,
)


def test_primer_workbook_maps_ab1_files_with_audited_o_zero_normalisation(tmp_path):
    reads = tmp_path / "reads"
    reads.mkdir()
    (reads / "LOO379_A1.ab1").write_bytes(b"trace")
    (reads / "LOO379_A2.ab1").write_bytes(b"trace")
    (reads / "UNLISTED.ab1").write_bytes(b"trace")

    workbook_path = tmp_path / "primer_mapping.xlsx"
    workbook = Workbook()
    sheet = workbook.active
    sheet.title = "Primer file mapping"
    sheet.append([
        "Partner culture collection isolate ID",
        "Filename of primer sequence (27F)",
        "Filename of primer sequence (1492R)",
    ])
    sheet.append([
        "Ensure that the ID you provide here matches the IDs provided in the Bulk Upload Excel template",
        "Please, leave blank if no file exists for this combination of primer and isolate ID",
        "Please, leave blank if no file exists for this combination of primer and isolate ID",
    ])
    sheet.append(["SW_001", "L00379_A1", "L00379_A2"])
    workbook.save(workbook_path)

    studio = SangerStudio(tmp_path, tmp_path / "out")
    studio.load_input_directory(reads)
    result = studio.load_primer_workbook(workbook_path)

    assert result["read_count"] == 2
    assert len(result["samples"]) == 1
    assert result["samples"][0]["sequence_id"] == "SW_001"
    mapped = result["samples"][0]["reads"]
    assert {row["primer"] for row in mapped} == {"27F", "1492R"}
    assert {row["direction"] for row in mapped} == {"forward", "reverse"}
    assert {row["filename_match_method"] for row in studio.map_rows} == {"O_ZERO_NORMALISED"}
    assert len(result["primer_mapping"]["unmapped_ab1_files"]) == 1
    assert result["primer_mapping"]["unmatched_workbook_entries"] == []
    assert result["primer_mapping"]["ambiguous_workbook_entries"] == []


def test_primer_workbook_rejects_duplicate_mapping_of_one_chromatogram(tmp_path):
    reads = tmp_path / "reads"
    reads.mkdir()
    (reads / "read_A1.ab1").write_bytes(b"trace")

    workbook_path = tmp_path / "primer_mapping.xlsx"
    workbook = Workbook()
    sheet = workbook.active
    sheet.title = "Primer file mapping"
    sheet.append([
        "Partner culture collection isolate ID",
        "Filename of primer sequence (27F)",
        "Filename of primer sequence (1492R)",
    ])
    sheet.append(["SW_001", "read_A1", None])
    sheet.append(["SW_002", "read_A1", None])
    workbook.save(workbook_path)

    studio = SangerStudio(tmp_path, tmp_path / "out")
    studio.load_input_directory(reads)
    import pytest
    with pytest.raises(ValueError, match="more than once"):
        studio.load_primer_workbook(workbook_path)


def _database(tmp_path: Path, name: str) -> dict:
    ref = tmp_path / f"{name}.fasta"
    ref.write_text(f">{name}_ref d__Bacteria;p__Bacillota;g__{name}\nACGT\n", encoding="utf-8")
    taxa = tmp_path / f"{name}.tsv"
    taxa.write_text("id\ttaxonomy\n", encoding="utf-8")
    return {
        "name": name,
        "reference_fasta": str(ref),
        "taxonomy_table": str(taxa),
        "enabled": True,
        "primary": False,
    }


def _core_tuple(hit: str, taxonomy: str, *, status="PROVISIONAL"):
    return (
        hit, 99.5, taxonomy, None, 99.0, 98.0, 1400, 1410, 1420, 7, 0,
        status, 85.0, 70.0, "g", "STANDARD_LADDER", 4, "HIGH",
        "MODERATE", "Core classifier assignment",
    )


def test_normalise_taxonomy_databases_enforces_one_enabled_primary_and_unique_names(tmp_path):
    gtdb = _database(tmp_path, "GTDB_r232")
    gtdb["primary"] = True
    silva = _database(tmp_path, "SILVA_144")
    silva["enabled"] = False
    normalised = _normalise_taxonomy_database_entries([silva, gtdb])
    assert [row["name"] for row in normalised] == ["GTDB_r232", "SILVA_144"]
    assert normalised[0]["enabled"] is True
    assert normalised[0]["primary"] is True
    assert normalised[1]["enabled"] is False


def test_core_adapter_runs_shared_classifier_once_for_each_selected_database(tmp_path, monkeypatch):
    from branchmanager.pipeline import classify

    query = tmp_path / "queries.fasta"
    query.write_text(">ISO_1\nACGTACGT\n>ISO_2\nTTTTCCCC\n", encoding="utf-8")
    gtdb = _database(tmp_path, "GTDB_r232")
    gtdb["primary"] = True
    silva = _database(tmp_path, "SILVA_144")
    disabled = _database(tmp_path, "NCBI_16S")
    disabled["enabled"] = False
    out = tmp_path / "classification"
    calls = {}

    def fake_run_all_classifications(**kwargs):
        calls.update(kwargs)
        results = {
            "GTDB_r232": {
                "ISO_1": _core_tuple("gtdb_ref", "d__Bacteria;p__Bacillota;g__Enterococcus"),
                "ISO_2": _core_tuple("gtdb_ref2", "d__Bacteria;p__Bacillota;g__Lactobacillus"),
            },
            "SILVA_144": {
                "ISO_1": _core_tuple("silva_ref", "d__Bacteria;p__Bacillota;g__Enterococcus"),
                "ISO_2": _core_tuple("silva_ref2", "d__Bacteria;p__Bacillota;g__Lactobacillus"),
            },
        }
        for name in results:
            safe = name.replace("-", "_")
            support = out / f"classification_supporting_hits_{safe}.tsv"
            support.parent.mkdir(parents=True, exist_ok=True)
            support.write_text(
                "Query\tTarget\tIdentity\tQueryCoverage\tTargetCoverage\tAlignmentLength\tTaxonomy\tNearBest\tEvidenceTier\tRank\n"
                f"ISO_1\t{name}_ref\t99.5\t99\t98\t1400\td__Bacteria;p__Bacillota;g__Enterococcus\tYES\tSTANDARD_LADDER\t1\n"
                f"ISO_2\t{name}_ref2\t99.5\t99\t98\t1400\td__Bacteria;p__Bacillota;g__Lactobacillus\tYES\tSTANDARD_LADDER\t1\n",
                encoding="utf-8",
            )
        primary_tsv = out / "taxonomy_GTDB_r232.tsv"
        primary_tsv.write_text("ID\tTaxon\nISO_1\tNA\n", encoding="utf-8")
        return str(primary_tsv), results

    monkeypatch.setattr(classify, "run_all_classifications", fake_run_all_classifications)
    monkeypatch.setattr("branchmanager.sanger_studio.shutil.which", lambda name: "/usr/bin/vsearch")

    result = _core_classify_fasta(query, out, [silva, gtdb, disabled], threads=3)

    assert calls["primary_name"] == "GTDB_r232"
    assert calls["primary_ref"] == gtdb["reference_fasta"]
    assert calls["alt_refs"] == [(silva["reference_fasta"], silva["taxonomy_table"], "SILVA_144")]
    assert calls["threads"] == 3
    assert result["primary_database"] == "GTDB_r232"
    assert result["database_names"] == ["GTDB_r232", "SILVA_144"]
    assert set(result["report_paths"]) == {"GTDB_r232", "SILVA_144"}
    assert set(result["potential_paths"]) == {"GTDB_r232", "SILVA_144"}
    assert Path(result["report_paths"]["GTDB_r232"]).is_file()
    assert Path(result["report_paths"]["SILVA_144"]).is_file()
    with Path(result["combined_report"]).open(encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    assert len(rows) == 4
    assert {row["database"] for row in rows} == {"GTDB_r232", "SILVA_144"}
    assert all(row["qualified_hit_count"] == "1" for row in rows)
    assert all(row["near_best_hit_count"] == "1" for row in rows)


def test_candidate_taxonomy_uses_core_classifier_for_exact_selected_sequence(tmp_path, monkeypatch):
    from branchmanager import sanger_studio

    gtdb = _database(tmp_path, "GTDB_r232")
    silva = _database(tmp_path, "SILVA_144")
    studio = SangerStudio(tmp_path, tmp_path / "out")
    studio.set_taxonomy_databases([gtdb, silva])
    studio.jobs = tmp_path / "inspections"
    studio.jobs.mkdir()
    studio.last_inspection = {"ISO_1": {"assembly_candidates": [
        {"CandidateID": "candidate_A", "ReadIDs": "read1;read2", "Sequence": "ACGTACGT"}
    ]}}
    observed = {}

    def fake_core(input_fasta, outdir, databases, *, threads=4):
        from branchmanager.sanger_studio import _write_tsv
        from branchmanager.sanger_studio import paper_trail
        records = list(paper_trail.read_fasta(str(input_fasta)))
        observed["records"] = records
        observed["databases"] = databases
        query_id = records[0][0]
        outdir = Path(outdir)
        outdir.mkdir(parents=True, exist_ok=True)
        per_database = {
            "GTDB_r232": {query_id: _core_tuple("gtdb_ref", "d__Bacteria;p__Bacillota;g__Enterococcus")},
            "SILVA_144": {query_id: _core_tuple("silva_ref", "d__Bacteria;p__Bacillota;g__Enterococcus")},
        }
        assignment_rows = []
        report_paths, potential_paths = {}, {}
        for db_name in per_database:
            assignment_rows.append({"sequence_id": query_id, "database": db_name, "taxonomy": per_database[db_name][query_id][2], "assignment_status": "PROVISIONAL", "assigned_rank": "g", "qualified_hit_count": 1, "near_best_hit_count": 1})
            report = outdir / f"final_taxonomic_assignments_{db_name}.tsv"
            potential = outdir / f"potential_taxonomic_assignments_{db_name}.tsv"
            _write_tsv(report, ["sequence_id", "database", "taxonomy"], [{"sequence_id": query_id, "database": db_name, "taxonomy": per_database[db_name][query_id][2]}])
            _write_tsv(potential, ["sequence_id", "database", "target_id", "taxonomy"], [{"sequence_id": query_id, "database": db_name, "target_id": f"{db_name}_ref", "taxonomy": per_database[db_name][query_id][2]}])
            report_paths[db_name], potential_paths[db_name] = str(report), str(potential)
        return {
            "primary_database": "GTDB_r232", "per_database": per_database,
            "assignment_rows": assignment_rows, "report_paths": report_paths,
            "potential_paths": potential_paths, "database_names": list(per_database),
            "combined_report": str(outdir / "combined.tsv"),
            "combined_potential_report": str(outdir / "potential_combined.tsv"),
        }

    monkeypatch.setattr(sanger_studio, "_core_classify_fasta", fake_core)
    result = studio.assign_candidate_taxonomy({"sequence_id": "ISO_1", "candidate_id": "candidate_A"})
    assert observed["records"][0][1] == "ACGTACGT"
    assert len(observed["databases"]) == 2
    assert result["taxonomy_database"] == "GTDB_r232"
    assert [row["database"] for row in result["database_assignments"]] == ["GTDB_r232", "SILVA_144"]
    assert {row["TargetID"] for row in result["hits"]} == {"GTDB_r232_ref", "SILVA_144_ref"}


def test_process_all_exports_primary_and_separate_multi_database_taxonomy_reports(tmp_path, monkeypatch):
    from branchmanager import sanger_studio

    reads_dir = tmp_path / "reads"
    reads_dir.mkdir()
    trace = reads_dir / "trace.ab1"
    trace.write_bytes(b"trace")
    gtdb = _database(tmp_path, "GTDB_r232")
    gtdb["primary"] = True
    silva = _database(tmp_path, "SILVA_144")
    studio = SangerStudio(tmp_path, tmp_path / "out")
    studio.set_taxonomy_databases([gtdb, silva])
    studio.map_rows = [{
        "sequence_id": "ISO_1", "file": str(trace), "primer": "27F",
        "direction": "forward", "processing_mode": "best_read",
        "dataset": "SangerStudio", "partner_id": "",
    }]

    def fake_run_paper_trail(_reads, job_dir, **kwargs):
        job_dir = Path(job_dir)
        assembled = job_dir / "assembled.fasta"
        assembled.write_text(">ISO_1\nACGTACGT\n", encoding="utf-8")
        assembly = job_dir / "assembly.tsv"
        assembly.write_text(
            "SequenceID\tQCClass\tAssemblyStatus\tConsensusLength\nISO_1\tPASS\tASSEMBLED\t8\n",
            encoding="utf-8",
        )
        output = {"assembled_fasta": str(assembled), "assembly_tsv": str(assembly),
                  "read_error_pngs": [], "chromatogram_pngs": [], "assembly_pngs": [],
                  "trimmed_fasta": ""}
        for key in ["read_qc_tsv", "per_base_error_tsv", "recommendations_tsv",
                    "marker_review_template_tsv", "failed_review_candidates_fasta",
                    "taxonomy_screen_tsv", "summary", "assembly_placements_tsv", "qc_policy_tsv"]:
            path = job_dir / f"{key}.txt"
            path.write_text("placeholder\n", encoding="utf-8")
            output[key] = str(path)
        return output

    def fake_core(query_fasta, outdir, databases, *, threads=4):
        outdir = Path(outdir)
        outdir.mkdir(parents=True, exist_ok=True)
        taxonomy = {
            "GTDB_r232": "d__Bacteria;p__Bacillota;g__Enterococcus",
            "SILVA_144": "Bacteria;Bacillota;Enterococcus",
        }
        assignment_rows, report_paths, potential_paths = [], {}, {}
        potential_all = []
        for db in databases:
            name = db["name"]
            row = {
                "sequence_id": "ISO_1", "database": name, "best_hit": f"{name}_ref",
                "best_identity": 99.5, "taxonomy": taxonomy[name], "assignment_status": "PROVISIONAL",
                "assigned_rank": "g", "evidence_tier": "STANDARD_LADDER",
                "assignment_evidence_level": "MODERATE", "evidence_interpretation": "core classifier",
                "candidate_count": 3, "qualified_hit_count": 3, "near_best_hit_count": 2,
                "query_coverage": 100.0, "target_coverage": 98.0,
                "reference_fasta": db["reference_fasta"], "taxonomy_table": db["taxonomy_table"],
            }
            assignment_rows.append(row)
            report = outdir / f"final_taxonomic_assignments_{name}.tsv"
            potential = outdir / f"potential_taxonomic_assignments_{name}.tsv"
            potential_row = {"sequence_id": "ISO_1", "database": name, "target_id": f"{name}_ref",
                             "identity_pct": "99.5", "query_coverage_pct": "100", "target_coverage_pct": "98",
                             "taxonomy": taxonomy[name], "near_best": "YES", "evidence_tier": "STANDARD_LADDER"}
            from branchmanager.sanger_studio import _write_tsv
            _write_tsv(report, list(row.keys()), [row])
            _write_tsv(potential, list(potential_row.keys()), [potential_row])
            potential_all.append(potential_row)
            report_paths[name], potential_paths[name] = str(report), str(potential)
        combined = outdir / "final_taxonomic_assignments_all_databases.tsv"
        combined_potential = outdir / "potential_taxonomic_assignments_all_databases.tsv"
        from branchmanager.sanger_studio import _write_tsv
        _write_tsv(combined, list(assignment_rows[0].keys()), assignment_rows)
        _write_tsv(combined_potential, list(potential_all[0].keys()), potential_all)
        return {
            "primary_database": "GTDB_r232", "assignment_rows": assignment_rows,
            "report_paths": report_paths, "potential_paths": potential_paths,
            "combined_report": str(combined), "combined_potential_report": str(combined_potential),
            "classifier_ran": True,
        }

    monkeypatch.setattr(sanger_studio.paper_trail, "run_paper_trail", fake_run_paper_trail)
    monkeypatch.setattr(sanger_studio, "_core_classify_fasta", fake_core)
    result = studio.process_all({"settings": {}, "sequence_type": "16S"})

    assert result["primary_taxonomy_database"] == "GTDB_r232"
    assert set(result["database_assignment_reports"]) == {"GTDB_r232", "SILVA_144"}
    assert set(result["database_potential_reports"]) == {"GTDB_r232", "SILVA_144"}
    assert result["all_databases_assignment_report_url"]
    assert result["all_databases_potential_report_url"]
    primary_rows = sanger_studio._read_tsv(result["final_taxonomic_assignments"])
    assert primary_rows[0]["taxonomy"] == "d__Bacteria;p__Bacillota;g__Enterococcus"
    for database in ("GTDB_r232", "SILVA_144"):
        assert Path(result["database_assignment_reports"][database]["path"]).is_file()
        assert Path(result["database_potential_reports"][database]["path"]).is_file()
    bundle = Path(studio.out) / result["bundle"]
    assert bundle.is_file()
