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

"""Regression tests for security and crash fixes identified during audit."""

import ast
import os
import stat

import pytest


# ---------------------------------------------------------------------------
# 1. Localization key parity, no duplicates, and uk locale recognition
# ---------------------------------------------------------------------------

def test_localize_key_parity_across_all_locales(monkeypatch):
    from fragalyseqt.localize import localizefq

    locales = [
        'en_US.UTF-8',
        'ru_RU.UTF-8',
        'uk_UA.UTF-8',
        'uk.UTF-8',
        'ro_RO.UTF-8',
        'fr_FR.UTF-8',
        'bg_BG.UTF-8',
        'de_DE.UTF-8',
        'zh_CN.UTF-8',
        'C',
        'POSIX',
    ]

    def _load(loc):
        monkeypatch.setenv('LANG', loc)
        d = {}
        localizefq(d)
        return d

    en = _load('en_US.UTF-8')
    en_keys = set(en.keys())
    assert len(en_keys) >= 170

    for loc in locales:
        d = _load(loc)
        missing = sorted(en_keys - set(d.keys()))
        extra = sorted(set(d.keys()) - en_keys)
        assert not missing, f'{loc} missing keys: {missing}'
        assert not extra, f'{loc} unexpected extra keys: {extra}'

    # uk.UTF-8 (without _UA country suffix) must map to Ukrainian, not English
    uk_short = _load('uk.UTF-8')
    uk_full = _load('uk_UA.UTF-8')
    assert uk_short == uk_full
    assert uk_short['ch_inact_msg'] != en['ch_inact_msg']


def test_localize_no_duplicate_keys_in_any_branch():
    src_path = os.path.join(
        os.path.dirname(__file__), '..', 'src', 'fragalyseqt', 'localize.py')
    with open(src_path, encoding='utf-8') as f:
        tree = ast.parse(f.read(), filename=src_path)

    def _check_block(stmts, lineno):
        seen = {}
        for st in stmts:
            if (isinstance(st, ast.Assign)
                    and len(st.targets) == 1
                    and isinstance(st.targets[0], ast.Subscript)
                    and isinstance(st.targets[0].value, ast.Name)
                    and st.targets[0].value.id == 'iface'
                    and isinstance(st.targets[0].slice, ast.Constant)
                    and isinstance(st.targets[0].slice.value, str)):
                k = st.targets[0].slice.value
                assert k not in seen, (
                    f'Duplicate iface[{k!r}] in branch starting line {lineno} '
                    f'(lines {seen[k]} and {st.lineno})'
                )
                seen[k] = st.lineno

    fn = next(n for n in tree.body if isinstance(n, ast.FunctionDef)
              and n.name == 'localizefq')
    for st in fn.body:
        if isinstance(st, ast.If):
            cur = st
            while isinstance(cur, ast.If):
                _check_block(cur.body, cur.lineno)
                if len(cur.orelse) == 1 and isinstance(cur.orelse[0], ast.If):
                    cur = cur.orelse[0]
                else:
                    if cur.orelse:
                        _check_block(cur.orelse, cur.orelse[0].lineno)
                    break


# ---------------------------------------------------------------------------
# 2. Remote URL fetch hardening (scheme, redirect, max_bytes)
# ---------------------------------------------------------------------------

@pytest.mark.parametrize('bad_url', [
    'file:///etc/passwd',
    'ftp://example.org/file.xml',
    'data:text/plain;base64,SGVsbG8=',
    'javascript:alert(1)',
    'http://',
    'relative/path.xml',
])
def test_fetch_http_bytes_rejects_disallowed_schemes(bad_url):
    from fragalyseqt.freqdb import _fetch_http_bytes

    with pytest.raises(ValueError, match='only http:// and https://'):
        _fetch_http_bytes(bad_url)


def test_fetch_http_bytes_rejects_oversized_and_bad_redirect(monkeypatch):
    import urllib.request
    from fragalyseqt.freqdb import _fetch_http_bytes

    class _FakeResp:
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

    # Oversized payload rejected
    monkeypatch.setattr(
        urllib.request, 'urlopen',
        lambda req, timeout=None: _FakeResp(b'x' * 2048, req.full_url),
    )
    with pytest.raises(ValueError, match='exceeds maximum allowed size'):
        _fetch_http_bytes('https://example.org/big.xml', max_bytes=1024)

    # Redirect to file:// rejected
    monkeypatch.setattr(
        urllib.request, 'urlopen',
        lambda req, timeout=None: _FakeResp(b'secret', 'file:///etc/passwd'),
    )
    with pytest.raises(ValueError, match='Disallowed redirect scheme'):
        _fetch_http_bytes('https://example.org/redir')


# ---------------------------------------------------------------------------
# 3. SOAP settings file permissions (0o600 on POSIX)
# ---------------------------------------------------------------------------

@pytest.mark.skipif(os.name != 'posix', reason='POSIX file modes only')
def test_soap_settings_saved_with_0600_permissions(tmp_path, monkeypatch):
    from fragalyseqt import soapsettings

    settings_file = tmp_path / 'soap_settings.json'
    monkeypatch.setattr(soapsettings, '_USER_DATA', str(tmp_path))
    monkeypatch.setattr(soapsettings, '_SETTINGS_FILE', str(settings_file))

    soapsettings.save_soap_settings({
        'enabled': True,
        'host': '127.0.0.1',
        'port': 8742,
        'token': 'super-secret-token',
        'timeout': 30,
    })

    mode = stat.S_IMODE(os.stat(settings_file).st_mode)
    assert mode == 0o600


# ---------------------------------------------------------------------------
# 4. PDF HTML escaping (quotes & non-str)
# ---------------------------------------------------------------------------

def test_pdfreport_html_escape_quotes_and_non_str():
    from fragalyseqt.pdfreport import _html_escape

    assert _html_escape('<script>"a\'&</script>') == (
        '&lt;script&gt;&quot;a&#x27;&amp;&lt;/script&gt;'
    )
    assert _html_escape(12345) == '12345'


# ---------------------------------------------------------------------------
# 5. Crash fixes: fillhid, fillfrf, stutterfilter, database
# ---------------------------------------------------------------------------

def test_parse_hid_missing_file_raises_filenotfound_not_unboundlocal(tmp_path):
    from fragalyseqt.fillhid import parse_hid

    missing = str(tmp_path / 'does_not_exist.hid')
    with pytest.raises(FileNotFoundError):
        parse_hid(missing, {'DATA1': None, 'Dye#1': None}, {})


def test_parse_frf_without_sample_name_or_title_does_not_crash(tmp_path):
    from fragalyseqt.fillfrf import parse_frf

    frf = tmp_path / 'minimal.frf'
    frf.write_text(
        '<?xml version="1.0" encoding="UTF-8"?>'
        '<FrfData>'
        '<DyesWavelength><int>520</int></DyesWavelength>'
        '<Data><Point><Data><int>100</int></Data></Point>'
        '<Point><Data><int>120</int></Data></Point></Data>'
        '</FrfData>',
        encoding='utf-8',
    )
    res = parse_frf(str(frf))
    assert res['SpNm1'] == b''
    assert res['Dye#1'] == 1
    assert res['DATA1'] == [0, 20]


def test_stutterfilter_handles_missing_stutter_and_zero_parent_height():
    from fragalyseqt.stutterfilter import apply_stutter_filter

    panel = {
        'D3S1358': {
            'dye': 'blue',
            'min_size': 100.0,
            'max_size': 160.0,
            # no "stutter" key at all
        },
        'vWA': {
            'dye': 'blue',
            'min_size': 160.0,
            'max_size': 220.0,
            'stutter': [
                {'type': 'minus', 'ratio': 0.15, 'min_bp': 3.25, 'max_bp': 4.75},
                {'type': 'plus', 'ratio': 0.05, 'min_bp': 3.25, 'max_bp': 4.75},
            ],
        },
    }
    res = apply_stutter_filter(
        peaksizes=[120.0, 180.0, 184.0, 179.8],
        peakheights=[500.0, 10.0, 0.0, 5.0],
        peakchannels=[1, 1, 1, 1],
        peakalleles=['D3S1358:15', 'vWA:14', 'vWA:15', 'vWA:OL'],
        panel=panel,
        dye_names=['6-FAM'],
    )
    assert res[0] == 'D3S1358:15'
    # Parent height is 0.0 -> must not raise ZeroDivisionError
    assert res[1] == 'vWA:14'
    assert res[3] == 'vWA:OL'


def test_database_missing_file_or_run_raises_keyerror(tmp_path):
    from fragalyseqt.database import SQLiteBackend

    db = SQLiteBackend(str(tmp_path / 'test.db'))
    try:
        with pytest.raises(KeyError):
            db.get_file_info(999999)
        with pytest.raises(KeyError):
            db.get_run_info(999999)
    finally:
        db.close()
