import json
import os
from pathlib import Path

import pytest

import branchmanager.sanger_studio as sanger_studio


def _write_tsv(path: Path, fields, rows):
    import csv
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open('w', newline='', encoding='utf-8') as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter='\t', lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def _studio_with_latest_batch(tmp_path: Path):
    source_read = tmp_path / 'SW_0139_1492R.ab1'
    source_read.write_bytes(b'AB1 placeholder for path provenance')
    out = tmp_path / 'sanger_studio_runs'
    studio = sanger_studio.SangerStudio(tmp_path, out)
    reference = tmp_path / 'gtdb_r232.fasta'
    reference.write_text('>RS_GCF_TEST d__Bacteria;p__Bacillota;g__Enterococcus_B\nACGT\n', encoding='utf-8')
    studio.screen_ref = str(reference)
    studio.map_rows = [{
        'sequence_id': 'SW_0139', 'file': str(source_read),
        'primer': '1492R', 'direction': 'reverse', 'processing_mode': 'assemble',
    }]
    batch_name = '20261219T120000Z_batch_abcdef'
    batch_dir = studio.jobs / batch_name
    batch_dir.mkdir(parents=True)
    _write_tsv(batch_dir / 'final_taxonomic_assignments.tsv', [
        'sequence_id', 'assembly_status', 'sequence_length', 'taxonomy',
        'assigned_rank', 'taxonomy_status', 'sequence_sha256',
    ], [
        {'sequence_id': 'SW_0139', 'assembly_status': 'partial_no_overlap',
         'sequence_length': '', 'taxonomy': 'NA', 'assigned_rank': 'NA',
         'taxonomy_status': 'NOT_ASSEMBLED', 'sequence_sha256': ''},
        {'sequence_id': 'SW_0140', 'assembly_status': 'ASSEMBLED',
         'sequence_length': '1200', 'taxonomy': 'Streptococcus',
         'assigned_rank': 'g', 'taxonomy_status': 'PROVISIONAL', 'sequence_sha256': 'x'},
    ])
    _write_tsv(batch_dir / 'assembly_report.tsv', ['SequenceID', 'Status'], [
        {'SequenceID': 'SW_0139', 'Status': 'partial_no_overlap'},
        {'SequenceID': 'SW_0140', 'Status': 'ASSEMBLED'},
    ])
    (batch_dir / 'all_assembled_isolates.fasta').write_text(
        '>SW_0140\n' + 'ACGT' * 300 + '\n', encoding='utf-8',
    )
    _write_tsv(batch_dir / 'potential_taxonomic_assignments.tsv', [
        'sequence_id', 'query_id', 'target_id', 'taxonomy', 'identity_pct',
        'query_coverage_pct', 'target_coverage_pct', 'qualified', 'near_best',
    ], [])
    signature = studio._sample_input_signature('SW_0139')
    payload = {
        'batch_name': batch_name,
        'job_dir': (batch_dir.relative_to(out)).as_posix(),
        'sample_input_signatures': {'SW_0139': signature, 'SW_0140': 'other'},
    }
    studio.latest_batch_state_path.write_text(json.dumps(payload), encoding='utf-8')
    payload['resolved_job_dir'] = str(batch_dir.resolve())
    studio.latest_batch_info = payload
    taxonomy_databases = [{
        'name': 'gtdb_r232',
        'reference_fasta': str(reference.resolve()),
        'taxonomy_table': '',
        'enabled': True,
        'primary': True,
        'source': 'test_fixture',
    }]
    (batch_dir / 'run_manifest.json').write_text(json.dumps({
        'taxonomy_database_selection': {'selected_databases': taxonomy_databases},
        'final_consensus_taxonomy': {
            'databases': taxonomy_databases,
            'primary_database': 'gtdb_r232',
            'status': 'CORE_CLASSIFIER_COMPLETED',
        },
    }), encoding='utf-8')
    candidate_sequence = 'ACGT' * 180 + 'A' * 20
    studio.last_inspection['SW_0139'] = {
        'sequence_id': 'SW_0139',
        'status': 'PARTIAL_NO_OVERLAP',
        'assembly_status': 'partial_no_overlap',
        'qc_class': 'PASS_WITH_WARNINGS',
        'assembly_candidates': [{
            'CandidateID': 'SW_0139_single_read_02',
            'ReadIDs': 'READ_SW_0139_1492R_2',
            'Sequence': candidate_sequence,
            'QCClass': 'PASS_WITH_WARNINGS',
            'OutputLength': str(len(candidate_sequence)),
            'Reasons': 'No paired-primer overlap; individual-read fallback.',
        }],
        'reads': [{
            'ReadID': 'READ_SW_0139_1492R_2',
            'Primer': '1492R', 'Direction': 'reverse',
            'SourceFile': str(source_read), 'QCClass': 'PASS_WITH_WARNINGS',
            'TrimmedLength': str(len(candidate_sequence)),
        }],
    }
    return studio, batch_dir, candidate_sequence



def _fake_manual_batch_classifier(calls, taxonomy='d__Bacteria;p__Bacillota;g__Streptococcus'):
    def fake_core_classify_fasta(input_fasta, outdir, databases, *, threads=4):
        records = sanger_studio._read_fasta_records(input_fasta)
        calls.append({
            'records': list(records),
            'databases': [dict(item) for item in databases],
            'threads': threads,
        })
        output = Path(outdir)
        output.mkdir(parents=True, exist_ok=True)
        db_name = str(databases[0]['name'])
        safe_db = sanger_studio._taxonomy_database_safe_name(db_name)
        potential = output / f'potential_taxonomic_assignments_{safe_db}.tsv'
        _write_tsv(potential, [
            'sequence_id', 'database', 'target_id', 'identity_pct',
            'query_coverage_pct', 'target_coverage_pct', 'alignment_length',
            'taxonomy', 'near_best', 'evidence_tier', 'hit_rank',
        ], [{
            'sequence_id': query_id, 'database': db_name,
            'target_id': 'RS_GCF_STREP', 'identity_pct': '99.500',
            'query_coverage_pct': '100.00', 'target_coverage_pct': '90.00',
            'alignment_length': str(len(sequence)), 'taxonomy': taxonomy,
            'near_best': 'YES', 'evidence_tier': 'PRIMARY', 'hit_rank': '1',
        } for query_id, sequence in records])
        report = output / f'final_taxonomic_assignments_{safe_db}.tsv'
        _write_tsv(report, ['sequence_id', 'database', 'taxonomy'], [
            {'sequence_id': query_id, 'database': db_name, 'taxonomy': taxonomy}
            for query_id, _sequence in records
        ])
        result_tuple = (
            'RS_GCF_STREP', 99.5, taxonomy, None, 100.0, 90.0,
            400, 400, 444, 2, 0, 'PROVISIONAL', 100.0, 100.0,
            'g', 'PRIMARY', 4, 'HIGH', 'MODERATE',
            'Four supporting references agree at genus.',
        )
        return {
            'primary_database': db_name,
            'database_names': [db_name],
            'per_database': {
                db_name: {query_id: result_tuple for query_id, _sequence in records}
            },
            'assignment_rows': [{
                'database': db_name, 'sequence_id': query_id,
                'qualified_hit_count': 4, 'near_best_hit_count': 2,
            } for query_id, _sequence in records],
            'potential_paths': {db_name: str(potential)},
            'report_paths': {db_name: str(report)},
            'classification_manifest': str(output / 'classification_manifest.json'),
            'database_provenance': [{
                'name': db_name, 'reference_fasta': databases[0]['reference_fasta'],
                'taxonomy_table': '', 'taxonomy_source': 'FASTA_HEADERS',
            }],
        }
    return fake_core_classify_fasta


def _add_unassembled_candidate(studio, batch_dir, sequence_id='SW_0141'):
    source = Path(studio.root) / f'{sequence_id}_27F.ab1'
    source.write_bytes(b'additional test read provenance')
    studio.map_rows.append({
        'sequence_id': sequence_id, 'file': str(source),
        'primer': '27F', 'direction': 'forward', 'processing_mode': 'assemble',
    })
    signature = studio._sample_input_signature(sequence_id)
    studio.latest_batch_info.setdefault('sample_input_signatures', {})[sequence_id] = signature
    studio.latest_batch_state_path.write_text(json.dumps({
        'batch_name': studio.latest_batch_info['batch_name'],
        'job_dir': batch_dir.relative_to(studio.out).as_posix(),
        'sample_input_signatures': studio.latest_batch_info['sample_input_signatures'],
    }), encoding='utf-8')
    rows = sanger_studio._read_tsv(batch_dir / 'final_taxonomic_assignments.tsv')
    rows.append({
        'sequence_id': sequence_id, 'assembly_status': 'partial_no_overlap',
        'sequence_length': '', 'taxonomy': 'NA', 'assigned_rank': 'NA',
        'taxonomy_status': 'NOT_ASSEMBLED', 'sequence_sha256': '',
    })
    _write_tsv(batch_dir / 'final_taxonomic_assignments.tsv', list(rows[0].keys()), rows)
    studio.last_inspection[sequence_id] = {
        'sequence_id': sequence_id,
        'status': 'PARTIAL_NO_OVERLAP',
        'assembly_status': 'partial_no_overlap',
        'qc_class': 'PASS_WITH_WARNINGS',
        'assembly_candidates': [{
            'CandidateID': f'{sequence_id}_single_read_01',
            'ReadIDs': f'READ_{sequence_id}_27F_1',
            'Sequence': 'TTGC' * 100 + 'A' * 20,
            'QCClass': 'PASS_WITH_WARNINGS',
            'OutputLength': '420',
            'Reasons': 'Single-read fallback for batch classification test.',
        }],
        'reads': [{
            'ReadID': f'READ_{sequence_id}_27F_1',
            'Primer': '27F', 'Direction': 'forward',
            'SourceFile': str(source), 'QCClass': 'PASS_WITH_WARNINGS',
            'TrimmedLength': '420',
        }],
    }
    return source

def test_input_signature_detects_same_size_content_change_with_restored_mtime(tmp_path):
    studio, _, _ = _studio_with_latest_batch(tmp_path)
    source = Path(studio.map_rows[0]['file'])
    before = studio._sample_input_signature('SW_0139')
    original_stat = source.stat()
    source.write_bytes(b'Z' * original_stat.st_size)
    os.utime(source, ns=(original_stat.st_atime_ns, original_stat.st_mtime_ns))
    assert source.stat().st_size == original_stat.st_size
    assert source.stat().st_mtime_ns == original_stat.st_mtime_ns
    assert studio._sample_input_signature('SW_0139') != before


def test_manual_candidate_acceptance_persists_exact_sequence_and_provenance(tmp_path, monkeypatch):
    studio, _, sequence = _studio_with_latest_batch(tmp_path)
    taxonomy_calls = []
    monkeypatch.setattr(
        studio, 'assign_candidate_taxonomy',
        lambda data: taxonomy_calls.append(data) or (_ for _ in ()).throw(
            AssertionError('manual acceptance must not run a taxonomy search')
        ),
    )

    result = studio.accept_selected_sequence({
        'sequence_id': 'SW_0139',
        'candidate_id': 'SW_0139_single_read_02',
        'reviewer': 'ND',
        'notes': 'Best quality chromatogram and usable 16S fragment.',
    })

    assert result['accepted'] is True
    assert result['sequence_type'] == 'MANUAL_PARTIAL_READ'
    assert result['taxonomy'] == 'NA'
    assert result['taxonomy_status'] == 'PENDING_BATCH_CLASSIFICATION'
    assert result['taxonomy_deferred'] is True
    assert taxonomy_calls == []
    assert result['manual_sequence_selection_count'] == 1
    assert studio.manual_sequence_selection_path.is_file()
    assert studio.manual_sequence_selection_history_path.is_file()
    assert studio.manual_sequence_fasta_path.is_file()
    records = sanger_studio._read_fasta_records(studio.manual_sequence_fasta_path)
    assert records == [('SW_0139', sequence)]
    selection = studio.manual_sequence_selections['SW_0139']
    assert selection['selected_read_ids'] == 'READ_SW_0139_1492R_2'
    assert selection['selected_primers'] == '1492R'
    assert selection['candidate_qc_class'] == 'PASS_WITH_WARNINGS'
    assert selection['original_assembly_status'] == 'partial_no_overlap'


def test_rebuild_outputs_include_manual_partial_without_relabelling_assembly(tmp_path, monkeypatch):
    studio, batch_dir, sequence = _studio_with_latest_batch(tmp_path)
    calls = []
    monkeypatch.setattr(sanger_studio, '_core_classify_fasta', _fake_manual_batch_classifier(calls))
    studio.accept_selected_sequence({
        'sequence_id': 'SW_0139', 'candidate_id': 'SW_0139_single_read_02',
        'reviewer': 'ND', 'notes': 'Accepting the best available partial 16S read.',
    })

    result = studio.rebuild_final_cohort_outputs()

    assert len(calls) == 1
    assert len(calls[0]['records']) == 1
    assert calls[0]['records'][0][1] == sequence
    assert calls[0]['databases'][0]['name'] == 'gtdb_r232'
    assert result['manual_taxonomy_stage']['status'] == 'COMPLETE'
    assert result['manual_taxonomy_stage']['classified_count'] == 1
    assert result['assembled_consensus_count'] == 1
    assert result['manually_accepted_sequence_count'] == 1
    assert result['combined_accepted_sequence_count'] == 2
    combined = sanger_studio._read_fasta_records(result['all_accepted_marker_sequences_fasta'])
    assert len(combined) == 2
    assert any(header.startswith('SW_0140|sequence_type=ASSEMBLED_CONSENSUS') for header, _ in combined)
    assert any(header.startswith('SW_0139|sequence_type=MANUAL_PARTIAL_READ') for header, _ in combined)

    final_rows = sanger_studio._read_tsv(Path(result['rebuild_directory']) / 'final_taxonomic_assignments.tsv')
    manual = next(row for row in final_rows if row['sequence_id'] == 'SW_0139')
    assert manual['assembly_status'] == 'partial_no_overlap'
    assert manual['original_assembly_status'] == 'partial_no_overlap'
    assert manual['sequence_included'] == 'YES'
    assert manual['sequence_type'] == 'MANUAL_PARTIAL_READ'
    assert manual['manual_acceptance_status'] == 'ACCEPTED'
    assert manual['taxonomy'].endswith('g__Streptococcus')
    assert manual['manual_reviewer'] == 'ND'

    assembled_only = sanger_studio._read_fasta_records(Path(result['rebuild_directory']) / 'all_assembled_isolates.fasta')
    assert len(assembled_only) == 1
    assert assembled_only[0][0] == 'SW_0140'
    potential = sanger_studio._read_tsv(Path(result['rebuild_directory']) / 'potential_taxonomic_assignments.tsv')
    assert any(row.get('sequence_id') == 'SW_0139' and row.get('target_id') == 'RS_GCF_STREP' for row in potential)
    assert Path(result['bundle']).name in {Path(p).name for p in tmp_path.rglob('*.zip')}


def test_manual_candidates_are_classified_in_one_multisequence_run_and_cached(tmp_path, monkeypatch):
    studio, _batch_dir, sequence = _studio_with_latest_batch(tmp_path)
    _add_unassembled_candidate(studio, _batch_dir)
    calls = []
    monkeypatch.setattr(sanger_studio, '_core_classify_fasta', _fake_manual_batch_classifier(calls))

    studio.accept_selected_sequence({
        'sequence_id': 'SW_0139', 'candidate_id': 'SW_0139_single_read_02',
        'reviewer': 'ND', 'notes': 'First manually reviewed candidate.',
    })
    studio.accept_selected_sequence({
        'sequence_id': 'SW_0141', 'candidate_id': 'SW_0141_single_read_01',
        'reviewer': 'ND', 'notes': 'Second manually reviewed candidate.',
    })

    assert calls == []
    first = studio.rebuild_final_cohort_outputs()
    assert len(calls) == 1
    assert len(calls[0]['records']) == 2
    assert first['manual_taxonomy_stage']['classified_count'] == 2

    second = studio.rebuild_final_cohort_outputs()
    assert len(calls) == 1
    assert second['manual_taxonomy_stage']['status'] == 'CACHED'
    assert second['manual_taxonomy_stage']['cached_count'] == 2


def test_manual_candidate_taxonomy_cache_invalidates_when_reference_changes(tmp_path, monkeypatch):
    studio, batch_dir, _sequence = _studio_with_latest_batch(tmp_path)
    calls = []
    monkeypatch.setattr(sanger_studio, '_core_classify_fasta', _fake_manual_batch_classifier(calls))
    studio.accept_selected_sequence({
        'sequence_id': 'SW_0139', 'candidate_id': 'SW_0139_single_read_02',
        'reviewer': 'ND', 'notes': 'Cache invalidation test.',
    })

    studio.rebuild_final_cohort_outputs()
    assert len(calls) == 1
    reference = Path(studio.screen_ref)
    reference.write_text(reference.read_text(encoding='utf-8') + '>REF2 d__Bacteria;p__Bacillota;g__Streptococcus\nACGT\n', encoding='utf-8')
    result = studio.rebuild_final_cohort_outputs()
    assert len(calls) == 2
    assert result['manual_taxonomy_stage']['classified_count'] == 1


def test_manual_candidate_classification_failure_does_not_discard_acceptance(tmp_path, monkeypatch):
    studio, _batch_dir, _sequence = _studio_with_latest_batch(tmp_path)
    studio.accept_selected_sequence({
        'sequence_id': 'SW_0139', 'candidate_id': 'SW_0139_single_read_02',
        'reviewer': 'ND', 'notes': 'Classifier failure persistence test.',
    })
    monkeypatch.setattr(
        sanger_studio, '_core_classify_fasta',
        lambda *args, **kwargs: (_ for _ in ()).throw(RuntimeError('simulated VSEARCH failure')),
    )

    result = studio.rebuild_final_cohort_outputs()
    assert result['manual_taxonomy_stage']['status'] == 'FAILED'
    assert result['manually_accepted_sequence_count'] == 1
    assert studio.manual_sequence_selections['SW_0139']['taxonomy_status'] == 'SCREEN_FAILED'
    assert studio.manual_sequence_selection_path.is_file()


def test_manual_acceptance_rejects_isolate_with_existing_assembled_consensus(tmp_path):
    studio, _, _ = _studio_with_latest_batch(tmp_path)
    # Give the assembled isolate a valid candidate as well; an accepted fallback
    # must not create a second marker record for a sequence already assembled.
    studio.last_inspection['SW_0140'] = {
        'assembly_candidates': [{'CandidateID': 'candidate', 'ReadIDs': 'READ1', 'Sequence': 'ACGT' * 100}],
        'reads': [{'ReadID': 'READ1', 'Primer': '27F', 'SourceFile': '/tmp/read.ab1'}],
    }
    studio.map_rows.append({
        'sequence_id': 'SW_0140', 'file': studio.map_rows[0]['file'],
        'primer': '27F', 'direction': 'forward', 'processing_mode': 'assemble',
    })
    # Update the fixture's batch signature so the assembled-consensus guard is
    # the condition that rejects this otherwise valid candidate.
    studio.latest_batch_info['sample_input_signatures']['SW_0140'] = studio._sample_input_signature('SW_0140')
    with pytest.raises(ValueError, match='final consensus already exists'):
        studio.accept_selected_sequence({
            'sequence_id': 'SW_0140', 'candidate_id': 'candidate',
            'reviewer': 'ND', 'notes': 'Test duplicate guard.',
        })


def test_manual_acceptance_requires_real_sequence_and_reviewer(tmp_path):
    studio, _, _ = _studio_with_latest_batch(tmp_path)
    studio.last_inspection['SW_0139']['assembly_candidates'][0]['Sequence'] = ''
    with pytest.raises(ValueError, match='no sequence'):
        studio.accept_selected_sequence({
            'sequence_id': 'SW_0139', 'candidate_id': 'SW_0139_single_read_02',
            'reviewer': 'ND', 'notes': 'Test invalid sequence.',
        })

    studio.last_inspection['SW_0139']['assembly_candidates'][0]['Sequence'] = 'ACGT' * 100
    with pytest.raises(ValueError, match='Reviewer'):
        studio.accept_selected_sequence({
            'sequence_id': 'SW_0139', 'candidate_id': 'SW_0139_single_read_02',
            'reviewer': '', 'notes': 'Test reviewer required.',
        })


def test_manual_sequence_acceptance_survives_studio_restart(tmp_path, monkeypatch):
    studio, batch_dir, sequence = _studio_with_latest_batch(tmp_path)
    calls = []
    monkeypatch.setattr(sanger_studio, '_core_classify_fasta', _fake_manual_batch_classifier(
        calls,
        taxonomy='d__Bacteria;p__Bacillota;c__Bacilli;g__Streptococcus',
    ))
    studio.accept_selected_sequence({
        'sequence_id': 'SW_0139', 'candidate_id': 'SW_0139_single_read_02',
        'reviewer': 'ND', 'notes': 'Persisted manual selection test.',
    })

    restarted = sanger_studio.SangerStudio(tmp_path, studio.out)
    assert restarted.latest_batch_info['batch_name'] == studio.latest_batch_info['batch_name']
    assert restarted.manual_sequence_selections['SW_0139']['candidate_id'] == 'SW_0139_single_read_02'
    assert restarted.manual_sequence_selections['SW_0139']['taxonomy_status'] == 'PENDING_BATCH_CLASSIFICATION'
    assert restarted.manual_sequence_selections['SW_0139']['_sequence'] == sequence
    result = restarted.rebuild_final_cohort_outputs()
    assert result['manually_accepted_sequence_count'] == 1
    assert len(calls) == 1
    final_rows = sanger_studio._read_tsv(Path(result['rebuild_directory']) / 'final_taxonomic_assignments.tsv')
    manual = next(row for row in final_rows if row['sequence_id'] == 'SW_0139')
    assert manual['assignment_confidence'] == 'MODERATE'
    assert manual['assignment_basis'] == 'PRIMARY'
    assert manual['best_guess_reason'] == 'Four supporting references agree at genus.'


def test_rebuild_outputs_when_no_isolate_assembled(tmp_path):
    studio, batch_dir, _ = _studio_with_latest_batch(tmp_path)
    (batch_dir / 'all_assembled_isolates.fasta').unlink()
    result = studio.rebuild_final_cohort_outputs()
    assert result['assembled_consensus_count'] == 0
    assert result['combined_accepted_sequence_count'] == 0
    assembled_only = Path(result['rebuild_directory']) / 'all_assembled_isolates.fasta'
    assert assembled_only.is_file()
    assert assembled_only.read_text(encoding='utf-8') == ''


def test_candidate_taxonomy_uses_core_classifier_result_not_read_group_concordance(tmp_path, monkeypatch):
    """Candidate taxonomy must use the same core classifier as consensus sequences."""
    studio, _batch_dir, sequence = _studio_with_latest_batch(tmp_path)
    observed = {}

    def fake_core_classify_fasta(input_fasta, outdir, databases, *, threads=4):
        records = sanger_studio._read_fasta_records(input_fasta)
        assert len(records) == 1
        query_id, screened_sequence = records[0]
        observed['sequence'] = screened_sequence
        observed['databases'] = databases
        observed['threads'] = threads
        potential = Path(outdir) / 'potential_taxonomic_assignments_GTDB_r232.tsv'
        _write_tsv(potential, [
            'sequence_id', 'database', 'target_id', 'identity_pct',
            'query_coverage_pct', 'target_coverage_pct', 'alignment_length',
            'taxonomy', 'near_best', 'evidence_tier', 'hit_rank',
        ], [{
            'sequence_id': query_id, 'database': 'gtdb_r232',
            'target_id': 'RS_GCF_LACTO', 'identity_pct': '99.900',
            'query_coverage_pct': '100.00', 'target_coverage_pct': '75.90',
            'alignment_length': '1189',
            'taxonomy': 'd__Bacteria;p__Bacillota;c__Bacilli;o__Lactobacillales;'
                        'f__Lactobacillaceae;g__Lacticaseibacillus;s__Lacticaseibacillus rhamnosus',
            'near_best': 'YES', 'evidence_tier': 'PRIMARY', 'hit_rank': '1',
        }])
        core_tuple = (
            'RS_GCF_LACTO', 99.9,
            'd__Bacteria;p__Bacillota;c__Bacilli;o__Lactobacillales;'
            'f__Lactobacillaceae;g__Lacticaseibacillus',
            None, 100.0, 75.9, 1189, len(screened_sequence), 1565, 1, 0,
            'UNCERTAIN_BEST_GUESS', 100.0, 100.0, 'g', 'PRIMARY', 5,
            'HIGH', 'MODERATE', 'Five near-best references support Lacticaseibacillus.',
        )
        return {
            'primary_database': 'gtdb_r232',
            'per_database': {'gtdb_r232': {query_id: core_tuple}},
            'assignment_rows': [{
                'database': 'gtdb_r232', 'sequence_id': query_id,
                'qualified_hit_count': 20, 'near_best_hit_count': 5,
            }],
            'potential_paths': {'gtdb_r232': str(potential)},
            'report_paths': {'gtdb_r232': str(Path(outdir) / 'final_taxonomic_assignments_gtdb_r232.tsv')},
            'database_names': ['gtdb_r232'],
        }

    monkeypatch.setattr(sanger_studio, '_core_classify_fasta', fake_core_classify_fasta)
    result = studio.assign_candidate_taxonomy({
        'sequence_id': 'SW_0139',
        'candidate_id': 'SW_0139_single_read_02',
    })

    assert observed['sequence'] == sequence
    assert observed['databases'][0]['name'] == 'gtdb_r232'
    assert result['taxonomy'].endswith('g__Lacticaseibacillus')
    assert result['assigned_rank'] == 'g'
    assert result['status'] == 'UNCERTAIN_BEST_GUESS'
    assert result['assignment_confidence'] == 'MODERATE'
    assert result['qualified_hit_count'] == 20
    assert result['near_best_hit_count'] == 5
    assert result['best_hit'] == 'RS_GCF_LACTO'
    assert result['taxonomy_database'] == 'gtdb_r232'
    assert len(result['hits']) == 1
