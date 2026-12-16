# This file is part of FragalyseQt.
#
# FragalyseQt is free software: you can redistribute it and/or modify it under
# the terms of the GNU Affero General Public License as published by the Free
# Software Foundation, either version 3 of the License, or (at your option)
# any later version.
#
# FragalyseQt is distributed in the hope that it will be useful, but WITHOUT
# ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
# FITNESS FOR A PARTICULAR PURPOSE. See the GNU Affero General Public License
# for more details.
#
# You should have received a copy of the GNU Affero General Public License
# along with FragalyseQt. If not, see <https://www.gnu.org/licenses/>.

import os
import pytest
from fragalyseqt.freqdb import (
    FrequencyTable,
    import_freq_csv,
    import_freq_fam,
    save_freq_table,
    load_freq_table,
    list_freq_tables,
    get_allele_freq,
)

NIST_CSV = os.path.join(os.path.dirname(__file__), '..', 'docs',
           'SPECS_AND_REFERENCES', 'NIST_1036_Combined_1036.csv')


def test_import_csv_returns_frequency_table():
    t = import_freq_csv(NIST_CSV, 'test', '', 'Combined')
    assert isinstance(t, FrequencyTable)


def test_import_csv_has_markers():
    t = import_freq_csv(NIST_CSV, 'test', '', 'Combined')
    assert len(t.markers) > 0
    for marker, alleles in t.markers.items():
        assert isinstance(marker, str) and marker
        assert len(alleles) > 0


def test_import_csv_freq_sum_per_marker():
    t = import_freq_csv(NIST_CSV, 'test', '', 'Combined')
    for marker, alleles in t.markers.items():
        assert abs(sum(alleles.values()) - 1.0) < 0.001, marker


def test_import_csv_microvariant_key():
    t = import_freq_csv(NIST_CSV, 'test', '', 'Combined')
    assert '15.2' in t.markers['D3S1358']


def test_import_csv_integer_key_no_dot_zero():
    t = import_freq_csv(NIST_CSV, 'test', '', 'Combined')
    assert '12' in t.markers['CSF1PO']
    assert '12.0' not in t.markers['CSF1PO']


def test_import_csv_tab_delimiter(tmp_path):
    tsv = tmp_path / 'test.tsv'
    tsv.write_text('marker\tallele\tfrequency\nD3S1358\t15\t0.5\nD3S1358\t16\t0.5\n')
    t = import_freq_csv(str(tsv), 'test', '', 'pop')
    assert '15' in t.markers['D3S1358']


def test_import_csv_bad_frequency_raises(tmp_path):
    bad = tmp_path / 'bad.csv'
    bad.write_text('marker,allele,frequency\nCSF1PO,12,1.5\n')
    with pytest.raises(ValueError):
        import_freq_csv(str(bad), 'test', '', 'pop')


def test_import_csv_missing_column_raises(tmp_path):
    bad = tmp_path / 'bad.csv'
    bad.write_text('marker,allele\nCSF1PO,12\n')
    with pytest.raises(ValueError):
        import_freq_csv(str(bad), 'test', '', 'pop')


def test_save_load_roundtrip(tmp_path):
    t = import_freq_csv(NIST_CSV, 'NIST Combined', 'GlobalFiler', 'Combined')
    path = str(tmp_path / 'table.json')
    save_freq_table(t, path)
    t2 = load_freq_table(path)
    assert t2.name == t.name
    assert t2.markers == t.markers
    assert t2.theta == t.theta


def test_list_freq_tables(tmp_path):
    t = import_freq_csv(NIST_CSV, 'test', '', 'Combined')
    save_freq_table(t, str(tmp_path / 'freqtables' / 'a.json'))
    save_freq_table(t, str(tmp_path / 'freqtables' / 'b.json'))
    assert len(list_freq_tables(str(tmp_path))) == 2


def test_get_allele_freq_known():
    t = import_freq_csv(NIST_CSV, 'test', '', 'Combined')
    assert get_allele_freq(t, 'CSF1PO', '12') > 0.3


def test_get_allele_freq_missing_allele_returns_min_freq():
    t = import_freq_csv(NIST_CSV, 'test', '', 'Combined')
    assert get_allele_freq(t, 'CSF1PO', '99') == t.min_freq


def test_get_allele_freq_missing_marker_returns_min_freq():
    t = import_freq_csv(NIST_CSV, 'test', '', 'Combined')
    assert get_allele_freq(t, 'NONEXISTENT', '12') == t.min_freq


def test_get_allele_freq_normalizes_input():
    t = import_freq_csv(NIST_CSV, 'test', '', 'Combined')
    assert get_allele_freq(t, 'CSF1PO', '12.0') == get_allele_freq(t, 'CSF1PO', '12')


# The two .fam reference frequency databases below are published by the
# Familias developers (familias.no) under terms that are unclear for
# redistribution, so they are intentionally NOT bundled in this repository.
# Instead, this module downloads them on demand into a local cache
# (tests/.fam_cache/, git-ignored) the first time the fam-import tests run,
# and reuses the cached copy afterwards. If the network/host is unreachable
# the fam-import tests are skipped rather than failed, so the rest of the
# suite (and offline/CI runs without network egress) is unaffected.

_FAM_CACHE_DIR = os.path.join(os.path.dirname(__file__), '.fam_cache')

_FAM_SOURCES = {
    'Norwegian_DB.fam': 'https://familias.no/documents/2491/Norwegian_DB.fam',
    'popSTR_South_America_DB.fam':
        'https://familias.no/documents/2501/popSTR_South_America_DB.fam',
}


def _fam_fixture(filename: str) -> str:
    # Return a local path to the named .fam fixture, downloading it into
    # the cache directory on first use. Skips the calling test (rather than
    # failing it) if the file can't be fetched — e.g. no network access.
    cached = os.path.join(_FAM_CACHE_DIR, filename)
    if os.path.isfile(cached) and os.path.getsize(cached) > 0:
        return cached

    url = _FAM_SOURCES[filename]
    try:
        from urllib.request import urlopen, Request
        req = Request(url, headers={'User-Agent': 'FragalyseQt-tests'})
        with urlopen(req, timeout=15) as resp:
            data = resp.read()
        if not data:
            raise ValueError('empty response body')
        os.makedirs(_FAM_CACHE_DIR, exist_ok=True)
        with open(cached, 'wb') as fh:
            fh.write(data)
    except Exception as exc:
        pytest.skip(f"Could not download {filename} from {url}: {exc}")
    return cached


@pytest.fixture(scope='module')
def norwegian_fam():
    return _fam_fixture('Norwegian_DB.fam')


@pytest.fixture(scope='module')
def southam_fam():
    return _fam_fixture('popSTR_South_America_DB.fam')


def test_import_fam_returns_frequency_table(norwegian_fam):
    t = import_freq_fam(norwegian_fam, 'Norwegian')
    assert isinstance(t, FrequencyTable)


def test_import_fam_population_from_file(norwegian_fam):
    t = import_freq_fam(norwegian_fam, 'Norwegian')
    assert t.population == 'Norwegian'


def test_import_fam_marker_count_norwegian(norwegian_fam):
    t = import_freq_fam(norwegian_fam, 'Norwegian')
    assert len(t.markers) == 35


def test_import_fam_marker_count_southam(southam_fam):
    t = import_freq_fam(southam_fam, 'SouthAm')
    assert len(t.markers) == 70


def test_import_fam_freq_sum_per_marker(norwegian_fam):
    t = import_freq_fam(norwegian_fam, 'Norwegian')
    for marker, alleles in t.markers.items():
        assert abs(sum(alleles.values()) - 1.0) < 0.001, marker


def test_import_fam_microvariant_key(norwegian_fam):
    t = import_freq_fam(norwegian_fam, 'Norwegian')
    assert '8.3' in t.markers['TH01']


def test_import_fam_integer_key_no_dot_zero(norwegian_fam):
    t = import_freq_fam(norwegian_fam, 'Norwegian')
    assert '14' in t.markers['D3S1358']
    assert '14.0' not in t.markers['D3S1358']


def test_import_fam_population_override(norwegian_fam):
    t = import_freq_fam(norwegian_fam, 'Norwegian', population='Nordic')
    assert t.population == 'Nordic'


def test_import_fam_empty_file_raises(tmp_path):
    bad = tmp_path / 'empty.fam'
    bad.write_text('')
    with pytest.raises(ValueError):
        import_freq_fam(str(bad), 'test')


# ---------------------------------------------------------------------------
# STRidER XML/CSV parsers, 5/(2N) floor, and MutationRateTable tests
# ---------------------------------------------------------------------------

STRIDER_CSV = os.path.join(
    os.path.dirname(__file__), '..', 'docs',
    'SPECS_AND_REFERENCES', 'FREQ_SOURCE',
    'STRidER_frequencies_2025-08-06.csv',
)


def test_strider_xml_parse_and_5_over_2n(tmp_path):
    from fragalyseqt.freqdb import (
        parse_strider_xml_bytes,
        get_locus_min_freq,
        update_strider_offline,
        update_strider_online,
    )
    xml_bytes = (
        b'<?xml version="1.0" encoding="UTF-8"?>'
        b'<frequencies created_timestamp="2026-12-15T07:51:42+01:00" '
        b'validity="2025-08-06T00:00:00+02:00">'
        b'<marker><name>D1S1656</name>'
        b'<origin name="Entire Database" n="17479">'
        b'<frequency allele="15">0.5</frequency>'
        b'<frequency allele="16.3">0.5</frequency>'
        b'</origin>'
        b'<origin name="Europe" n="1000">'
        b'<frequency allele="15">0.6</frequency>'
        b'<frequency allele="16">0.4</frequency>'
        b'</origin>'
        b'</marker></frequencies>'
    )
    tables = parse_strider_xml_bytes(xml_bytes)
    assert len(tables) == 2
    t_all = next(t for t in tables if t.population == 'Entire Database')
    assert t_all.name == 'STRidER 2025 — Entire Database'
    assert t_all.source_version == '2025-08-06'
    assert t_all.sample_sizes['D1S1656'] == 17479
    # 5 / (2 * 17479) rare-allele floor
    expected_floor = 5.0 / (2.0 * 17479.0)
    assert abs(get_locus_min_freq(t_all, 'D1S1656') - expected_floor) < 1e-12
    assert abs(get_allele_freq(t_all, 'D1S1656', '99') - expected_floor) < 1e-12
    # Marker without sample_sizes falls back to table.min_freq
    assert get_locus_min_freq(t_all, 'UNKNOWN') == t_all.min_freq

    # Offline update writes JSON files and preserves sample_sizes roundtrip
    xml_file = tmp_path / 'strider.xml'
    xml_file.write_bytes(xml_bytes)
    ft_dir = tmp_path / 'ft'
    imported = update_strider_offline(str(xml_file), str(ft_dir))
    assert len(imported) == 2
    reloaded = load_freq_table(str(ft_dir / 'STRidER_2025_Combined.json'))
    assert reloaded.sample_sizes['D1S1656'] == 17479

    # Online update works over HTTPS (mocked urlopen) and rejects file:// URIs
    class _FakeResp:
        def __init__(self, data: bytes, final_url: str):
            self._data = data
            self._url = final_url
            self._pos = 0

        def geturl(self):
            return self._url

        def read(self, n=-1):
            if n is None or n < 0:
                out = self._data[self._pos:]
                self._pos = len(self._data)
                return out
            out = self._data[self._pos:self._pos + n]
            self._pos += len(out)
            return out

        def __enter__(self):
            return self

        def __exit__(self, *args):
            return False

    ft_online = tmp_path / 'ft_online'
    with pytest.raises(ValueError, match='only http:// and https://'):
        update_strider_online(
            str(ft_online),
            url=xml_file.as_uri(),
            populations=['Europe'],
        )

    import urllib.request
    orig_urlopen = urllib.request.urlopen

    def _fake_urlopen(req, timeout=None):
        return _FakeResp(xml_bytes, req.full_url)

    urllib.request.urlopen = _fake_urlopen
    try:
        online_tables = update_strider_online(
            str(ft_online),
            url='https://strider.online/frequencies/xml',
            populations=['Europe'],
        )
    finally:
        urllib.request.urlopen = orig_urlopen
    assert len(online_tables) == 1
    assert online_tables[0].population == 'Europe'


def test_strider_xml_refuses_dtd():
    from fragalyseqt.freqdb import parse_strider_xml_bytes
    from fragalyseqt.safexml import XMLSecurityError
    evil = (
        b'<?xml version="1.0"?>'
        b'<!DOCTYPE frequencies [<!ENTITY xxe "boom">]>'
        b'<frequencies></frequencies>'
    )
    with pytest.raises(XMLSecurityError):
        parse_strider_xml_bytes(evil)


@pytest.mark.skipif(
    not os.path.isfile(STRIDER_CSV),
    reason='STRidER reference CSV not present',
)
def test_import_strider_csv_multi_population(tmp_path):
    from fragalyseqt.freqdb import import_strider_csv, update_strider_offline
    tables = import_strider_csv(
        STRIDER_CSV,
        populations=['Entire Database', 'Europe'],
    )
    assert len(tables) == 2
    comb = next(t for t in tables if t.population == 'Entire Database')
    assert 'D1S1656' in comb.markers
    assert '15.3' in comb.markers['D1S1656']
    assert comb.sample_sizes['D1S1656'] == 17479
    assert abs(sum(comb.markers['D1S1656'].values()) - 1.0) < 0.002

    out_dir = tmp_path / 'ft_csv'
    saved = update_strider_offline(
        STRIDER_CSV, str(out_dir), populations=['Entire Database'])
    assert len(saved) == 1


def test_bundled_mutation_rates_cover_shipped_markers(tmp_path):
    from glob import glob
    from os.path import dirname, join
    from fragalyseqt.freqdb import (
        load_bundled_mutation_rates,
        load_freq_table,
        save_mutation_rate_table,
        load_mutation_rate_table,
        get_locus_mutation_spec,
    )
    mt = load_bundled_mutation_rates()
    assert len(mt.markers) == 57
    assert 'AABB' in mt.name
    assert 'STRidER' not in mt.name
    assert mt.version == '2025'
    sources_by_id = {s.get('id'): s for s in (mt.sources or [])}
    for sid in ('AABB-2025', 'Becker-2007', 'Dauber-2012', 'Lu-2012',
                'Turrina-2015', 'Jin-2016', 'Huang-2021', 'Dawid-2002',
                'Kling-2014', 'Jeffreys-1946', 'Ohta-1973', 'Moran-1975'):
        assert sid in sources_by_id
    assert sources_by_id['Becker-2007']['doi'] == '10.1016/j.fsigen.2007.04.001'
    assert sources_by_id['Dawid-2002']['doi'] == '10.1111/1467-9469.00307'
    assert '731-733' in sources_by_id['Turrina-2015']['citation']

    # Authoritative AABB 2025 core loci
    spec_fga = get_locus_mutation_spec(mt, 'FGA')
    assert spec_fga is not None
    assert abs(spec_fga.rate - 0.001114) < 1e-9
    assert spec_fga.male_rate > spec_fga.female_rate
    assert spec_fga.mutations == 2185
    assert spec_fga.meioses == 1960616
    assert spec_fga.source == 'AABB-2025'

    spec_th01 = get_locus_mutation_spec(mt, 'TH01')
    assert spec_th01 is not None
    assert abs(spec_th01.rate - 0.000039) < 1e-9

    # Pooled peer-reviewed literature loci (from docs/SPECS_AND_REFERENCES/MR/)
    spec_d8 = get_locus_mutation_spec(mt, 'D8S1132')
    assert spec_d8 is not None
    assert spec_d8.mutations == 25
    assert spec_d8.meioses == 14117
    assert abs(spec_d8.rate - round(25 / 14117, 6)) < 1e-9
    assert 'Becker-2007' in spec_d8.source and 'Huang-2021' in spec_d8.source

    spec_d11 = get_locus_mutation_spec(mt, 'D11S2368')
    assert spec_d11 is not None
    assert spec_d11.mutations == 26
    assert spec_d11.meioses == 12822

    spec_d2 = get_locus_mutation_spec(mt, 'D2S1360')
    assert spec_d2 is not None
    assert spec_d2.mutations == 0
    assert spec_d2.meioses == 658
    assert spec_d2.rate > 0.0  # Jeffreys posterior mean 0.5/(N+1)

    # Core CODIS/ESS + extended AABB + literature loci & normalised lookup
    for marker in ('CSF1PO', 'D12S391', 'D1S1656', 'D2S441', 'D6S1043',
                   'SE33', 'Penta D', 'Penta E', 'VWA', 'F13A01', 'LPL',
                   'D3S1744', 'D4S2366', 'D5S2500', 'D7S1517', 'D7S3048',
                   'D10S2325', 'D13S325', 'D15S659', 'D18S1364',
                   'D21S2055', 'D22GATA198B05'):
        assert get_locus_mutation_spec(mt, marker) is not None

    # Verify normalized coverage across all 53 shipped STRidER freqtable markers
    import fragalyseqt.freqdb as freqdb_mod
    ft_dir = join(dirname(freqdb_mod.__file__), 'freqtables')
    all_ft_markers = set()
    for path in sorted(glob(join(ft_dir, '*.json'))):
        all_ft_markers.update(load_freq_table(path).markers.keys())
    uncovered = sorted(
        m for m in all_ft_markers if get_locus_mutation_spec(mt, m) is None
    )
    assert len(all_ft_markers) == 53
    assert uncovered == ['D19S253', 'D20S482', 'D5S2800']

    # Round-trip preserves per-locus provenance and table-level citations
    out = tmp_path / 'aabb_roundtrip.json'
    save_mutation_rate_table(mt, str(out))
    reloaded = load_mutation_rate_table(str(out))
    assert reloaded.sources == mt.sources
    re_fga = get_locus_mutation_spec(reloaded, 'FGA')
    assert re_fga.mutations == 2185
    assert re_fga.meioses == 1960616
    assert re_fga.source == 'AABB-2025'
    re_d8 = get_locus_mutation_spec(reloaded, 'D8S1132')
    assert re_d8.mutations == 25
    assert re_d8.meioses == 14117
    assert re_d8.source == spec_d8.source


def test_mutation_rates_import_csv_xml_json_and_online(tmp_path):
    from fragalyseqt.freqdb import (
        parse_mutation_rates_csv_text,
        parse_mutation_rates_xml_bytes,
        save_mutation_rate_table,
        load_mutation_rate_table,
        update_mutation_rates_offline,
        update_mutation_rates_online,
        get_locus_mutation_spec,
    )
    csv_txt = (
        'Marker;Rate;Female_Rate;Male_Rate;Range;Rate2\n'
        'D3S1358;0,0012;0,0003;0,0021;0,1;0,00001\n'
        'FGA;0,0028;0,0007;0,0049;0,1;0,00001\n'
    )
    t_csv = parse_mutation_rates_csv_text(csv_txt, name='Custom CSV')
    assert abs(get_locus_mutation_spec(t_csv, 'FGA').rate - 0.0028) < 1e-9

    xml_b = (
        b'<mutation_rates name="XML Mut" version="2026-01">'
        b'<marker name="TH01" rate="0.0001" female_rate="0.00005" '
        b'male_rate="0.00015" range="0.1" rate2="1e-5"/>'
        b'</mutation_rates>'
    )
    t_xml = parse_mutation_rates_xml_bytes(xml_b)
    assert t_xml.version == '2026-01'
    assert abs(get_locus_mutation_spec(t_xml, 'TH01').rate - 0.0001) < 1e-9

    jpath = tmp_path / 'mut.json'
    save_mutation_rate_table(t_csv, str(jpath))
    t_loaded = load_mutation_rate_table(str(jpath))
    assert t_loaded.name == 'Custom CSV'
    assert 'D3S1358' in t_loaded.markers

    csv_file = tmp_path / 'rates.csv'
    csv_file.write_text(csv_txt, encoding='utf-8')
    mdir = tmp_path / 'mutdir'
    update_mutation_rates_offline(str(csv_file), str(mdir), name='Offline CSV')
    assert (mdir / 'Offline_CSV.json').is_file()

    mdir_online = tmp_path / 'mutdir_online'
    with pytest.raises(ValueError, match='only http:// and https://'):
        update_mutation_rates_online(
            str(mdir_online), url=jpath.as_uri(), name='Online JSON')

    import urllib.request
    orig_urlopen = urllib.request.urlopen
    jbytes = jpath.read_bytes()

    class _FakeMutResp:
        def __init__(self, data: bytes, final_url: str):
            self._data = data
            self._url = final_url

        def geturl(self):
            return self._url

        def read(self, n=-1):
            return self._data if (n is None or n < 0) else self._data[:n]

        def __enter__(self):
            return self

        def __exit__(self, *args):
            return False

    urllib.request.urlopen = lambda req, timeout=None: _FakeMutResp(
        jbytes, req.full_url)
    try:
        t_on = update_mutation_rates_online(
            str(mdir_online),
            url='https://example.org/mut.json',
            name='Online JSON',
        )
    finally:
        urllib.request.urlopen = orig_urlopen
    assert t_on.name == 'Online JSON'
    assert (mdir_online / 'Online_JSON.json').is_file()


def test_import_mutation_rates_from_fam(norwegian_fam):
    from fragalyseqt.freqdb import (
        import_mutation_rates_fam,
        get_locus_mutation_spec,
    )
    mt = import_mutation_rates_fam(norwegian_fam)
    assert len(mt.markers) == 35
    spec = get_locus_mutation_spec(mt, 'D18S51')
    assert spec is not None
    assert abs(spec.rate - 0.001) < 1e-9
    assert abs(spec.range - 0.1) < 1e-9


def test_strider_pooled_alleles_helpers_and_lookup():
    from fragalyseqt.freqdb import (
        parse_pooled_allele,
        is_pooled_allele,
        marker_allele_bounds,
        allele_compatible_with_pooled,
        classify_allele_lookup,
        get_locus_min_freq,
    )

    assert parse_pooled_allele('1') == ('short', None)
    assert parse_pooled_allele('1.0') == ('short', None)
    assert parse_pooled_allele('<5') == ('short', 5.0)
    assert parse_pooled_allele('< 5,2') == ('short', 5.2)
    assert parse_pooled_allele('99') == ('long', None)
    assert parse_pooled_allele('99.0') == ('long', None)
    assert parse_pooled_allele('>26') == ('long', 26.0)
    assert parse_pooled_allele('15.3') == (None, None)

    assert is_pooled_allele('1') is True
    assert is_pooled_allele('99') is True
    assert is_pooled_allele('<5') is True
    assert is_pooled_allele('>26') is True
    assert is_pooled_allele('12') is False

    # Table with both pooled bins: '1' has larger freq than 5/(2N),
    # while '99' is smaller than 5/(2N) so floor_f must act as conservative lower bound.
    m_freqs = {
        '1': 0.004,
        '5': 0.10,
        '12': 0.50,
        '26': 0.3958,
        '99': 0.0002,
    }
    assert marker_allele_bounds(m_freqs) == (5.0, 26.0)

    assert allele_compatible_with_pooled('4', '1', m_freqs) is True
    assert allele_compatible_with_pooled('4.2', '1', m_freqs) is True
    assert allele_compatible_with_pooled('5', '1', m_freqs) is False
    assert allele_compatible_with_pooled('27', '99', m_freqs) is True
    assert allele_compatible_with_pooled('26', '99', m_freqs) is False
    assert allele_compatible_with_pooled('<5', '1', m_freqs) is True
    assert allele_compatible_with_pooled('>26', '1', m_freqs) is False
    assert allele_compatible_with_pooled('4', '<5') is True
    assert allele_compatible_with_pooled('6', '<5') is False

    tbl = FrequencyTable(
        name='STRidER Test',
        panel='',
        population='Test',
        markers={'Penta E': m_freqs, 'D3S1358': {'14': 0.4, '15': 0.6}},
        sample_sizes={'Penta E': 1000, 'D3S1358': 1000},
    )
    floor_f = get_locus_min_freq(tbl, 'Penta E')
    assert abs(floor_f - 5.0 / 2000.0) < 1e-12  # 0.0025

    # Exact named allele
    assert classify_allele_lookup(tbl, 'Penta E', '12') == (0.50, 'exact')

    # Unobserved short tail allele (<5) maps to pooled '1' bin (0.004 > 0.0025)
    f_short, src_short = classify_allele_lookup(tbl, 'Penta E', '4')
    assert src_short == 'pooled_short'
    assert abs(f_short - 0.004) < 1e-12
    assert abs(get_allele_freq(tbl, 'Penta E', '4') - 0.004) < 1e-12

    # Explicit pooled short designations ('1', '<5') map to pooled_short
    assert classify_allele_lookup(tbl, 'Penta E', '1') == (0.004, 'pooled_short')
    assert classify_allele_lookup(tbl, 'Penta E', '<5') == (0.004, 'pooled_short')

    # Unobserved long tail allele (>26) maps to pooled '99' bin, floored by 5/(2N)
    f_long, src_long = classify_allele_lookup(tbl, 'Penta E', '28')
    assert src_long == 'pooled_long'
    assert abs(f_long - floor_f) < 1e-12
    assert classify_allele_lookup(tbl, 'Penta E', '99') == (floor_f, 'pooled_long')
    assert classify_allele_lookup(tbl, 'Penta E', '>26') == (floor_f, 'pooled_long')

    # Unobserved interior allele (between 5 and 26) does NOT use pooled tail bins
    assert classify_allele_lookup(tbl, 'Penta E', '15.1') == (floor_f, 'min_freq')

    # Marker without pooled bins falls back to min_freq for '1'/'99'/out-of-range
    assert classify_allele_lookup(tbl, 'D3S1358', '1') == (floor_f, 'min_freq')
    assert classify_allele_lookup(tbl, 'D3S1358', '99') == (floor_f, 'min_freq')
    assert classify_allele_lookup(tbl, 'D3S1358', '10') == (floor_f, 'min_freq')

