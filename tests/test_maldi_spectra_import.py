from pathlib import Path

import pytest

from branchmanager.maldi.spectra import parse_bruker_xml, resolve_analyte_mappings, write_mapping_report


class FakeDatabase:
    def __init__(self, aliases=None):
        self.aliases = aliases or {}

    def resolve_sequence_id(self, value):
        return self.aliases.get(str(value).casefold())

    def get_sequencing_metadata_for_ids(self):
        return {}


def test_parse_supplied_bruker_xml_preserves_analytes_and_peaks():
    xml = Path('/mnt/data/261217-1415-1001009116.xml')
    if not xml.exists():
        pytest.skip('uploaded Bruker XML is not available in this test environment')
    parsed = parse_bruker_xml(xml)
    assert parsed['project_info']['name'] == '261217-1415-1001009116'
    assert len(parsed['analytes']) == 9
    assert parsed['analytes'][0]['extern_id'] == '101-8-8'
    assert parsed['analytes'][0]['peak_count'] == 100
    assert parsed['analytes'][0]['peaks'][0]['mass'] == pytest.approx(3127.81)
    assert len(parsed['source_sha256']) == 64


def test_parse_rejects_wrong_root_and_invalid_peak(tmp_path):
    wrong = tmp_path / 'wrong.xml'
    wrong.write_text('<Other/>', encoding='utf-8')
    with pytest.raises(ValueError, match='Unsupported XML root'):
        parse_bruker_xml(wrong)

    bad = tmp_path / 'bad.xml'
    bad.write_text('''<MspMatchResult><Analytes><Analyte externId="x"><Peaklist><Peaks>
    <Peak mass="nan" intensity="1"/>
    </Peaks></Peaklist></Analyte></Analytes></MspMatchResult>''', encoding='utf-8')
    with pytest.raises(ValueError, match='Non-finite'):
        parse_bruker_xml(bad)


@pytest.mark.parametrize(('attributes', 'message'), [
    ('mass="1200" intensity="1" profile="nan"', 'Non-finite'),
    ('mass="1200" intensity="1" sigma="inf"', 'Non-finite'),
    ('mass="1200" intensity="1" sigma="-0.1"', 'out-of-range'),
])
def test_parse_rejects_invalid_optional_peak_measurements(tmp_path, attributes, message):
    xml = tmp_path / 'invalid_optional.xml'
    xml.write_text(
        f'<MspMatchResult><Analytes><Analyte externId="x"><Peaklist><Peaks>'
        f'<Peak {attributes}/>'
        f'</Peaks></Peaklist></Analyte></Analytes></MspMatchResult>',
        encoding='utf-8',
    )
    with pytest.raises(ValueError, match=message):
        parse_bruker_xml(xml)


def test_mapping_uses_workbook_identity_and_canonical_database_id():
    analytes = [{
        'run_id': 'run1', 'extern_id': 'Culture-77', 'intern_id': 'internal-1',
        'target_position': 'B5', 'source_file': '/spectra/run1.xml',
        'source_sha256': 'abc', 'peak_count': 100,
    }]
    workbook_rows = [{
        'source_id': 'PARTNER_12', 'partner_id': 'PARTNER', 'source_row': 8,
        'project_metadata': {'partner_culture_id': 'Culture-77', 'partner_workbook_source': '/meta.xlsx'},
    }]
    result = resolve_analyte_mappings(
        analytes, workbook_rows, FakeDatabase({'partner_12': 'BM_001'})
    )[0]
    assert result['mapping_status'] == 'MATCHED'
    assert result['sequence_id'] == 'BM_001'
    assert result['partner_id'] == 'PARTNER'
    assert result['metadata_source_row'] == '8'


def test_mapping_does_not_guess_ambiguous_or_unregistered_records():
    analytes = [
        {'extern_id': 'duplicate', 'peak_count': 3},
        {'extern_id': 'unknown', 'peak_count': 0},
    ]
    workbook_rows = [
        {'source_id': 'P_1', 'source_row': 2, 'project_metadata': {'partner_culture_id': 'duplicate'}},
        {'source_id': 'P_2', 'source_row': 3, 'project_metadata': {'partner_culture_id': 'duplicate'}},
    ]
    results = resolve_analyte_mappings(analytes, workbook_rows, FakeDatabase())
    assert results[0]['mapping_status'] == 'AMBIGUOUS'
    assert results[0]['sequence_id'] == ''
    assert results[1]['mapping_status'] == 'UNMATCHED'


def test_mapping_report_is_tab_delimited_and_keeps_unmatched(tmp_path):
    rows = [{'run_id': 'r', 'extern_id': 'x', 'mapping_status': 'UNMATCHED', 'sequence_id': ''}]
    output = write_mapping_report(tmp_path / 'mapping.tsv', rows)
    content = output.read_text(encoding='utf-8')
    assert 'mapping_status' in content.splitlines()[0]
    assert '\tUNMATCHED\t' in content


def test_mapping_can_resolve_workbook_source_id_from_existing_partner_metadata():
    class MetadataDatabase(FakeDatabase):
        def get_sequencing_metadata_for_ids(self):
            return {
                'BM_009': {
                    'source_id': 'PartnerRecord_9',
                    'project_metadata': {'partner_culture_id': 'Culture-9'},
                }
            }

    analytes = [{'extern_id': 'Culture-9', 'peak_count': 12}]
    workbook_rows = [{
        'source_id': 'PartnerRecord_9', 'partner_id': 'PARTNER', 'source_row': 9,
        'project_metadata': {'partner_culture_id': 'Culture-9'},
    }]
    result = resolve_analyte_mappings(analytes, workbook_rows, MetadataDatabase())[0]
    assert result['mapping_status'] == 'MATCHED'
    assert result['sequence_id'] == 'BM_009'
