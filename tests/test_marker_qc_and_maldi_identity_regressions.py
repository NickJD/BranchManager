from pathlib import Path
import csv

from branchmanager.cli_core import _marker_qc_operational_status
from branchmanager.db.interface import Database
from branchmanager.project_state import import_maldi_identifications


def test_marker_qc_status_is_independent_of_manual_review():
    # Manual review labels are deliberately not accepted by the mapper: only
    # the analytical QC class determines the marker-QC lifecycle status.
    assert _marker_qc_operational_status('FAIL_QC') == 'MARKER_QC_FAILED'
    assert _marker_qc_operational_status('FAILED_QC') == 'MARKER_QC_FAILED'
    assert _marker_qc_operational_status('PASS_HIGH_CONFIDENCE') == 'MARKER_QC_PASSED'
    assert _marker_qc_operational_status('PASS_WITH_WARNINGS') == 'MARKER_QC_PASSED_WITH_WARNINGS'
    assert _marker_qc_operational_status('') == 'TRACE_REVIEW'


def test_maldi_partner_owned_id_resolves_to_existing_canonical_isolate(tmp_path):
    db = Database(str(tmp_path / 'project.db'))
    db.initialise()
    db.insert_sequences([('AGROSAVIA_0007', '')], dataset='AGROSAVIA')
    db.upsert_sequencing_metadata([{
        'id': 'AGROSAVIA_0007', 'partner_id': 'AGROSAVIA', 'dataset': 'AGROSAVIA',
        'project_metadata': {'partner_own_id': 'SD_20'},
    }])

    source = tmp_path / 'maldi.csv'
    with source.open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=['sequence_id', 'partner_id', 'taxon_name'])
        writer.writeheader()
        writer.writerow({'sequence_id': 'SD_20', 'partner_id': 'AGROSAVIA', 'taxon_name': 'Escherichia coli'})

    result = import_maldi_identifications(db, source)

    assert result[0]['result'] == 'IMPORTED'
    assert result[0]['sequence_id'] == 'AGROSAVIA_0007'
    assert result[0]['source_sequence_id'] == 'SD_20'
    assert result[0]['resolution'] == 'PARTNER_OWN_ID_MATCH'
    assert db.get_all_ids() == {'AGROSAVIA_0007'}
    assert db.get_maldi_identifications()[0]['sequence_id'] == 'AGROSAVIA_0007'


def test_maldi_partner_owned_id_does_not_cross_partner_boundary(tmp_path):
    db = Database(str(tmp_path / 'project.db'))
    db.initialise()
    db.insert_sequences([('AGROSAVIA_0007', '')], dataset='AGROSAVIA')
    db.upsert_sequencing_metadata([{
        'id': 'AGROSAVIA_0007', 'partner_id': 'AGROSAVIA', 'dataset': 'AGROSAVIA',
        'project_metadata': {'partner_own_id': 'SD_20'},
    }])

    source = tmp_path / 'maldi.csv'
    with source.open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=['sequence_id', 'partner_id', 'taxon_name'])
        writer.writeheader()
        writer.writerow({'sequence_id': 'SD_20', 'partner_id': 'OTHER_PARTNER', 'taxon_name': 'Escherichia coli'})

    result = import_maldi_identifications(db, source)

    assert result[0]['result'] == 'REJECTED'
    assert db.get_all_ids() == {'AGROSAVIA_0007'}


def test_maldi_unknown_identifier_requires_explicit_new_isolate_declaration(tmp_path):
    db = Database(str(tmp_path / 'project.db'))
    db.initialise()
    source = tmp_path / 'maldi.csv'
    with source.open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=['sequence_id', 'partner_id', 'taxon_name'])
        writer.writeheader()
        writer.writerow({'sequence_id': 'SD_21', 'partner_id': 'AGROSAVIA', 'taxon_name': 'Escherichia coli'})
    result = import_maldi_identifications(db, source)
    assert result[0]['result'] == 'REJECTED'
    assert db.get_all_ids() == set()


def test_maldi_explicit_project_id_can_register_new_isolate(tmp_path):
    db = Database(str(tmp_path / 'project.db'))
    db.initialise()
    source = tmp_path / 'maldi.csv'
    with source.open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=['project_id', 'sequence_id', 'partner_id', 'taxon_name'])
        writer.writeheader()
        writer.writerow({'project_id': 'AGROSAVIA_0020', 'sequence_id': 'SD_20',
                         'partner_id': 'AGROSAVIA', 'taxon_name': 'Escherichia coli'})
    result = import_maldi_identifications(db, source)
    assert result[0]['result'] == 'IMPORTED'
    assert result[0]['sequence_id'] == 'AGROSAVIA_0020'
    assert result[0]['source_sequence_id'] == 'SD_20'
    assert db.get_all_ids() == {'AGROSAVIA_0020'}
    metadata = db.get_sequencing_metadata_for_ids(['AGROSAVIA_0020'])['AGROSAVIA_0020']
    assert metadata['project_metadata']['partner_own_id'] == 'SD_20'


def test_maldi_resolves_partner_id_even_if_previous_bad_import_created_same_id(tmp_path):
    db = Database(str(tmp_path / 'project.db'))
    db.initialise()
    db.insert_sequences([('AGROSAVIA_0007', ''), ('SD_20', '')], dataset='AGROSAVIA')
    db.upsert_sequencing_metadata([
        {'id': 'AGROSAVIA_0007', 'partner_id': 'AGROSAVIA', 'dataset': 'AGROSAVIA',
         'project_metadata': {'partner_own_id': 'SD_20'}},
        {'id': 'SD_20', 'partner_id': 'AGROSAVIA', 'dataset': 'AGROSAVIA',
         'project_metadata': {'addition_method': 'maldi_tof'}},
    ])
    source = tmp_path / 'maldi.csv'
    with source.open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=['sequence_id', 'partner_id', 'taxon_name'])
        writer.writeheader()
        writer.writerow({'sequence_id': 'SD_20', 'partner_id': 'AGROSAVIA', 'taxon_name': 'Escherichia coli'})

    result = import_maldi_identifications(db, source)

    assert result[0]['result'] == 'IMPORTED'
    assert result[0]['sequence_id'] == 'AGROSAVIA_0007'
    assert result[0]['resolution'] == 'PARTNER_OWN_ID_MATCH'
    # Existing erroneous record is not silently deleted or merged.
    assert db.get_all_ids() == {'AGROSAVIA_0007', 'SD_20'}
    assert db.get_maldi_identifications()[0]['sequence_id'] == 'AGROSAVIA_0007'


def test_dashboard_flags_canonical_vs_partner_owned_id_collision(tmp_path):
    import json
    import re

    from branchmanager.reporting import write_performance_review_dashboard

    db = Database(str(tmp_path / 'project.db'))
    db.initialise()
    db.insert_sequences([('AGROSAVIA_0007', ''), ('SD_20', '')], dataset='AGROSAVIA')
    db.upsert_sequencing_metadata([
        {'id': 'AGROSAVIA_0007', 'partner_id': 'AGROSAVIA', 'dataset': 'AGROSAVIA',
         'project_metadata': {'partner_own_id': 'SD_20'}},
        {'id': 'SD_20', 'partner_id': 'AGROSAVIA', 'dataset': 'AGROSAVIA',
         'project_metadata': {'addition_method': 'maldi_tof'}},
    ])
    assessment = tmp_path / 'assessment'
    assessment.mkdir()
    (assessment / 'selection_summary.tsv').write_text(
        'SequenceID\tPartnerID\tRecommendation\nAGROSAVIA_0007\tAGROSAVIA\tNOT SELECTED\n',
        encoding='utf-8',
    )
    (assessment / 'sequence_assessment.tsv').write_text('ID\nAGROSAVIA_0007\n', encoding='utf-8')

    html = write_performance_review_dashboard(
        assessment / 'selection_summary.tsv', tmp_path, database=db.path,
    )
    page = Path(html).read_text(encoding='utf-8')
    match = re.search(r'<script id="dashboard-data" type="application/json">(.*?)</script>', page, re.S)
    data = json.loads(match.group(1))
    explorer = {row['id']: row for row in data['explorer_records']}

    assert 'partner-owned ID' in explorer['AGROSAVIA_0007']['identity_warning']
    assert 'partner-owned ID' in explorer['SD_20']['identity_warning']
    assert 'Identity audit' in page


def test_maldi_create_new_flag_registers_new_isolate(tmp_path):
    db = Database(str(tmp_path / 'project.db'))
    db.initialise()
    source = tmp_path / 'maldi.csv'
    with source.open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=['sequence_id', 'partner_id', 'taxon_name', 'create_new_isolate'])
        writer.writeheader()
        writer.writerow({'sequence_id': 'SD_22', 'partner_id': 'AGROSAVIA',
                         'taxon_name': 'Escherichia coli', 'create_new_isolate': 'yes'})
    result = import_maldi_identifications(db, source)
    assert result[0]['result'] == 'IMPORTED'
    assert result[0]['resolution'] == 'NEW_PROJECT_ID'
    assert db.get_all_ids() == {'SD_22'}
