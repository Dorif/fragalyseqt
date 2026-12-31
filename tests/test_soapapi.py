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

# End-to-end tests for the SOAP API (soapbridge, soapserver, WSDL):
#   * WSDL <-> server operation & type consistency
#   * ExportDDEM (single/multi-specimen, session & DB profile sources)
#   * GetAnalysisParams & SetAnalysisParams (including allele_min_height,
#     homo_min_height, size_call and strict validation)
#   * Regression tests for fixed SOAP bugs (ImportRefProfile database arg,
#     GetRefProfile / CompareIdentity / CompareKinship WSDL wrappers,
#     readonly tabs in GetSessionList & TriggerReanalysis, negative session_id,
#     multi-DB profile operations, PeakRecord.saturated)

import os
import threading
import urllib.error
import urllib.request
from http.server import HTTPServer
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip('pyqtgraph')

os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')

from fragalyseqt import soapserver as ss  # noqa: E402
from fragalyseqt.codisexport import build_ddem_xml  # noqa: E402
from fragalyseqt.database import RefProfileBackend, SQLiteBackend  # noqa: E402
from fragalyseqt.forensicstats import AlleleCall  # noqa: E402
from fragalyseqt.main import FragalyseApp  # noqa: E402
from fragalyseqt.refprofile import (  # noqa: E402
    ReferenceProfile,
    profiles_from_codis_xml,
    store_profile,
)
from fragalyseqt.safexml import fromstring as xml_fromstring  # noqa: E402
from fragalyseqt.soapbridge import SOAPBridge  # noqa: E402

NS_SOAP = ss.NS_SOAP
NS_FQ = ss.NS_FQ
_S = f'{{{NS_SOAP}}}'
_F = f'{{{NS_FQ}}}'
_DDEM_NS = 'urn:NDNADImportFile-schema'
_D = f'{{{_DDEM_NS}}}'
_WSDL_PATH = (
    Path(__file__).resolve().parent.parent
    / 'src' / 'fragalyseqt' / 'soap_service.wsdl'
)

_SAMPLE_HID = os.path.join(
    os.path.dirname(__file__), '..', 'docs', 'TEST_FILES', 'NIST',
    'Single_Source', 'Promega PowerPlex Fusion 6C', 'PPF6C_2800M.hid',
)


def _envelope(body_xml: str) -> bytes:
    return (
        '<?xml version="1.0" encoding="UTF-8"?>'
        f'<soap:Envelope xmlns:soap="{NS_SOAP}" xmlns:fq="{NS_FQ}">'
        f'<soap:Body>{body_xml}</soap:Body>'
        '</soap:Envelope>'
    ).encode('utf-8')


class _LiveSOAP:
    """Runs _SOAPHandler against a real SOAPBridge + FragalyseApp."""

    def __init__(self, qapp, window):
        self._qapp = qapp
        self.window = window
        self.bridge = SOAPBridge(window, timeout=15)
        self._prev = (
            ss._SOAPHandler.bridge,
            ss._SOAPHandler.token,
            ss._SOAPHandler.wsdl,
        )
        ss._SOAPHandler.bridge = self.bridge
        ss._SOAPHandler.token = None
        ss._SOAPHandler.wsdl = _WSDL_PATH.read_bytes()
        self._http = HTTPServer(('127.0.0.1', 0), ss._SOAPHandler)
        port = self._http.server_address[1]
        self.url = f'http://127.0.0.1:{port}/FragalyseQtService'
        self._thread = threading.Thread(
            target=self._http.serve_forever,
            kwargs={'poll_interval': 0.01},
            daemon=True,
        )
        self._thread.start()

    def call(self, body_xml: str):
        """Send a SOAP request while pumping Qt events on the main thread."""
        box = {}
        done = threading.Event()
        raw = _envelope(body_xml)

        def _worker():
            req = urllib.request.Request(
                self.url, data=raw,
                headers={'Content-Type': 'text/xml; charset=utf-8'},
                method='POST',
            )
            try:
                with urllib.request.urlopen(req, timeout=15) as resp:
                    box['status'] = resp.status
                    box['body'] = resp.read()
            except urllib.error.HTTPError as exc:
                box['status'] = exc.code
                box['body'] = exc.read()
            finally:
                done.set()

        t = threading.Thread(target=_worker, daemon=True)
        t.start()
        while not done.wait(0.01):
            self._qapp.processEvents()
        t.join()
        root = xml_fromstring(box['body'])
        return box['status'], root

    def close(self):
        self._http.shutdown()
        self._http.server_close()
        (
            ss._SOAPHandler.bridge,
            ss._SOAPHandler.token,
            ss._SOAPHandler.wsdl,
        ) = self._prev


@pytest.fixture
def soap_env(qapp, tmp_path):
    window = FragalyseApp()
    old_db = window._db
    old_refdb = window._refdb
    window._db = SQLiteBackend(str(tmp_path / 'casework.db'))
    window._refdb = RefProfileBackend(str(tmp_path / 'refprofiles.db'))
    if old_db is not None:
        old_db.close()
    if old_refdb is not None:
        old_refdb.close()
    live = _LiveSOAP(qapp, window)
    yield live
    live.close()
    if window._soap_server is not None:
        window._soap_server.stop()
        window._soap_server = None
    window._db.close()
    window._refdb.close()
    window.close()
    window.deleteLater()
    qapp.processEvents()


def _seed_session_alleles(state):
    """Populate deterministic sized peaks & allele calls on a FileState."""
    state.Dye = ['FL', 'JOE', 'TMR-ET', 'CXR-ET', 'WEN']
    state.dyerange = range(5)
    state.peakchannels = np.array([1, 1, 2, 2, 3, 4])
    state.peakpositions = np.array(
        [1000.0, 1050.0, 1200.0, 1250.0, 1500.0, 1600.0])
    state.peaksizes = np.array([106.0, 112.0, 130.0, 138.0, 170.0, 200.0])
    state.peakheights = np.array([1200.0, 1150.0, 900.0, 880.0, 1500.0, 700.0])
    state.peakfwhms = np.array([5.0] * 6)
    state.peakareas = np.array([6000.0] * 6)
    state.peaksaturated = np.array([False, False, False, False, True, False])
    state.peakalleles = [
        'AMEL:X', 'AMEL:Y',
        'D8S1179:12', 'D8S1179:14',
        'D22S1045:15',
        'D6S1043:11',  # outside DDEM_LOCI_09, must be excluded from DDEM
    ]


# ---------------------------------------------------------------------------
# 1. WSDL <-> server consistency
# ---------------------------------------------------------------------------

def test_wsdl_matches_soapserver_operations_and_types():
    wsdl_root = xml_fromstring(_WSDL_PATH.read_bytes())
    wns = '{http://schemas.xmlsoap.org/wsdl/}'
    xns = '{http://www.w3.org/2001/XMLSchema}'

    port_ops = {
        el.attrib['name']
        for el in wsdl_root.findall(f'.//{wns}portType/{wns}operation')
    }
    binding_ops = {
        el.attrib['name']
        for el in wsdl_root.findall(f'.//{wns}binding/{wns}operation')
    }
    handler_ops = {
        name[4:] for name in dir(ss._SOAPHandler) if name.startswith('_op_')
    }
    assert port_ops == binding_ops == handler_ops
    assert 'ExportDDEM' in port_ops

    # Every portType operation must have matching request/response elements.
    schema = wsdl_root.find(f'.//{xns}schema')
    top_elements = {
        el.attrib['name'] for el in schema.findall(f'{xns}element')
    }
    for op in port_ops:
        assert op in top_elements, f'Missing request element for {op}'
        assert f'{op}Response' in top_elements, (
            f'Missing response element for {op}'
        )

    # Check AnalysisParams & PeakRecord fields in WSDL.
    ctypes = {
        ct.attrib['name']: [
            e.attrib['name']
            for e in ct.findall(f'{xns}sequence/{xns}element')
        ]
        for ct in schema.findall(f'{xns}complexType')
    }
    assert ctypes['AnalysisParams'] == [
        'min_height', 'min_width', 'min_prominence',
        'halfwindow_width', 'peak_window', 'baseline_correction',
        'size_standard', 'sizing_method', 'panel',
        'allele_min_height', 'homo_min_height', 'size_call',
    ]
    assert 'saturated' in ctypes['PeakRecord']
    assert 'spu' in ctypes['PeakRecord']
    assert 'DDEMSpecimen' in ctypes


# ---------------------------------------------------------------------------
# 2. ExportDDEM tests
# ---------------------------------------------------------------------------

def test_export_ddem_single_and_multi_specimen(soap_env, tmp_path):
    win = soap_env.window
    # Open a real tab or seed a synthetic FileState tab
    from fragalyseqt.fragalyseqt import FileState
    st = FileState()
    st.abif_raw = {'DATA1': [0, 10, 0], 'Dye#1': 5}
    tab_w = win._create_tab_content(st)
    win.file_states.append(st)
    win.file_tab.addTab(tab_w, 'sample_01.hid')
    _seed_session_alleles(st)

    # Also store a reference profile in casework DB
    prof = ReferenceProfile(
        name='DB_SPEC_02',
        role='受害人',
        notes='Case note',
        calls=[
            AlleleCall('D3S1358', '15', '17'),
            AlleleCall('vWA', '18', None),
            AlleleCall('D6S1043', '11', '12'),  # outside DDEM_LOCI_09
        ],
    )
    pid = store_profile(win._db, prof)

    # Single specimen from session
    status, root = soap_env.call(
        '<fq:ExportDDEM>'
        '<fq:dest_lab>LAB_NAT01</fq:dest_lab>'
        '<fq:source_lab>LAB_PROV08</fq:source_lab>'
        '<fq:submit_user>analyst_01</fq:submit_user>'
        '<fq:submit_dt>2026-12-07T14:30:00</fq:submit_dt>'
        '<fq:batch_id>BATCH_01</fq:batch_id>'
        '<fq:kit>GoldenEye 20A</fq:kit>'
        '<fq:specimen>'
        '  <fq:session_id>0</fq:session_id>'
        '  <fq:specimen_id>SPEC_S0</fq:specimen_id>'
        '  <fq:category>嫌疑人</fq:category>'
        '  <fq:comment>Swab A</fq:comment>'
        '  <fq:case_id>CASE_2026_1</fq:case_id>'
        '  <fq:source_id>Yes</fq:source_id>'
        '  <fq:partial>true</fq:partial>'
        '  <fq:reading_by>reviewer_02</fq:reading_by>'
        '  <fq:reading_dt>2026-12-07T15:00:00</fq:reading_dt>'
        '</fq:specimen>'
        '</fq:ExportDDEM>'
    )
    assert status == 200
    xml_text = root.findtext(f'.//{_F}ExportDDEMResponse/{_F}xml_content')
    assert xml_text is not None
    ddem_root = xml_fromstring(xml_text.encode('utf-8'))
    assert ddem_root.tag == f'{_D}NDNADImportFile'
    assert ddem_root.findtext(f'{_D}HEADERVERSION') == '0.9'
    assert ddem_root.findtext(f'{_D}MESSAGETYPE') == 'Import'
    assert ddem_root.findtext(f'{_D}DESTINATIONLAB') == 'LAB_NAT01'
    assert ddem_root.findtext(f'{_D}SOURCELAB') == 'LAB_PROV08'
    assert ddem_root.findtext(f'{_D}BATCHID') == 'BATCH_01'
    # Leading/trailing whitespace in DDEM KitType must be preserved
    assert ddem_root.findtext(f'{_D}KIT') == ' GoldenEye 20A '

    specs = ddem_root.findall(f'{_D}SPECIMEN')
    assert len(specs) == 1
    sp0 = specs[0]
    assert sp0.get('CASEID') == 'CASE_2026_1'
    assert sp0.get('SOURCEID') == 'Yes'
    assert sp0.get('PARTIAL') == 'true'
    assert sp0.findtext(f'{_D}SPECIMENID') == 'SPEC_S0'
    assert sp0.findtext(f'{_D}SPECIMENCATEGORY') == '嫌疑人'
    assert sp0.findtext(f'{_D}SPECIMENCOMMENT') == 'Swab A'

    loci = sp0.findall(f'{_D}LOCUS')
    loc_names = {el.findtext(f'{_D}LOCUSNAME') for el in loci}
    assert loc_names == {'AMEL', 'D8S1179', 'D22S1045'}
    for loc_el in loci:
        assert loc_el.get('BATCHID') == 'BATCH_01'
        assert loc_el.get('KIT') == ' GoldenEye 20A '
        assert loc_el.findtext(f'{_D}READINGBY') == 'reviewer_02'
        assert loc_el.findtext(f'{_D}READINGDATETIME') == '2026-12-07T15:00:00'

    # Roundtrip via profiles_from_codis_xml
    out_xml = tmp_path / 'soap_ddem.xml'
    out_xml.write_text(xml_text, encoding='utf-8')
    imported = profiles_from_codis_xml(str(out_xml))
    assert len(imported) == 1
    assert imported[0].name == 'SPEC_S0'
    assert imported[0].role == '嫌疑人'
    assert {c.marker for c in imported[0].calls} == {
        'AMEL', 'D8S1179', 'D22S1045'
    }

    # Multi-specimen: open session + DB profile from casework
    status2, root2 = soap_env.call(
        '<fq:ExportDDEM>'
        '<fq:dest_lab>LAB_NAT01</fq:dest_lab>'
        '<fq:source_lab>LAB_PROV08</fq:source_lab>'
        '<fq:submit_user>analyst_01</fq:submit_user>'
        '<fq:submit_dt>2026-12-07T14:30:00</fq:submit_dt>'
        '<fq:specimen>'
        '  <fq:session_id>0</fq:session_id>'
        '  <fq:category>嫌疑人</fq:category>'
        '</fq:specimen>'
        '<fq:specimen>'
        f'  <fq:profile_id>{pid}</fq:profile_id>'
        '  <fq:database>casework</fq:database>'
        '</fq:specimen>'
        '</fq:ExportDDEM>'
    )
    assert status2 == 200
    xml_text2 = root2.findtext(f'.//{_F}ExportDDEMResponse/{_F}xml_content')
    ddem2 = xml_fromstring(xml_text2.encode('utf-8'))
    specs2 = ddem2.findall(f'{_D}SPECIMEN')
    assert len(specs2) == 2
    assert specs2[0].findtext(f'{_D}SPECIMENID') == 'sample_01'
    assert specs2[1].findtext(f'{_D}SPECIMENID') == 'DB_SPEC_02'
    assert specs2[1].findtext(f'{_D}SPECIMENCATEGORY') == '受害人'
    loc_names2 = {
        el.findtext(f'{_D}LOCUSNAME') for el in specs2[1].findall(f'{_D}LOCUS')
    }
    assert loc_names2 == {'D3S1358', 'vWA'}


def test_export_ddem_validation_errors(soap_env):
    win = soap_env.window
    from fragalyseqt.fragalyseqt import FileState
    st = FileState()
    st.abif_raw = {'DATA1': [0, 10, 0], 'Dye#1': 5}
    tab_w = win._create_tab_content(st)
    win.file_states.append(st)
    win.file_tab.addTab(tab_w, 's0.hid')
    _seed_session_alleles(st)

    # Missing specimens
    status, root = soap_env.call(
        '<fq:ExportDDEM>'
        '<fq:dest_lab>L1</fq:dest_lab>'
        '<fq:source_lab>L2</fq:source_lab>'
        '<fq:submit_user>u1</fq:submit_user>'
        '</fq:ExportDDEM>'
    )
    assert status == 500
    assert root.findtext('.//faultcode') == 'soap:Client'

    # Invalid DDEM category
    status, root = soap_env.call(
        '<fq:ExportDDEM>'
        '<fq:dest_lab>L1</fq:dest_lab>'
        '<fq:source_lab>L2</fq:source_lab>'
        '<fq:submit_user>u1</fq:submit_user>'
        '<fq:specimen>'
        '  <fq:session_id>0</fq:session_id>'
        '  <fq:category>NotACategory</fq:category>'
        '</fq:specimen>'
        '</fq:ExportDDEM>'
    )
    assert status == 500
    assert root.findtext('.//faultcode') == 'soap:Client'

    # Duplicate specimen_id
    status, root = soap_env.call(
        '<fq:ExportDDEM>'
        '<fq:dest_lab>L1</fq:dest_lab>'
        '<fq:source_lab>L2</fq:source_lab>'
        '<fq:submit_user>u1</fq:submit_user>'
        '<fq:specimen>'
        '  <fq:session_id>0</fq:session_id>'
        '  <fq:specimen_id>DUP_1</fq:specimen_id>'
        '  <fq:category>嫌疑人</fq:category>'
        '</fq:specimen>'
        '<fq:specimen>'
        '  <fq:session_id>0</fq:session_id>'
        '  <fq:specimen_id>DUP_1</fq:specimen_id>'
        '  <fq:category>嫌疑人</fq:category>'
        '</fq:specimen>'
        '</fq:ExportDDEM>'
    )
    assert status == 500
    assert root.findtext('.//faultcode') == 'soap:Client'
    assert 'DUP_1' in (root.findtext('.//faultstring') or '')

    # Negative session_id rejected (must not wrap around Python list)
    status, root = soap_env.call(
        '<fq:ExportDDEM>'
        '<fq:dest_lab>L1</fq:dest_lab>'
        '<fq:source_lab>L2</fq:source_lab>'
        '<fq:submit_user>u1</fq:submit_user>'
        '<fq:specimen>'
        '  <fq:session_id>-1</fq:session_id>'
        '  <fq:category>嫌疑人</fq:category>'
        '</fq:specimen>'
        '</fq:ExportDDEM>'
    )
    assert status == 500
    assert root.findtext('.//faultcode') == 'soap:Client'


# ---------------------------------------------------------------------------
# 3. GetAnalysisParams & SetAnalysisParams
# ---------------------------------------------------------------------------

def test_get_and_set_analysis_params_with_new_fields(soap_env):
    win = soap_env.window
    from fragalyseqt.fragalyseqt import FileState
    st = FileState()
    # Provide minimal synthetic data so reanalyse() runs cleanly
    st.abif_raw = {
        'DATA1': [0] * 100,
        'DATA2': [0] * 100,
        'Dye#1': 2,
    }
    st.udatac = ['DATA1', 'DATA2']
    st.Dye = ['6-FAM', 'VIC']
    st.dyerange = range(2)
    tab_w = win._create_tab_content(st)
    win.file_states.append(st)
    win.file_tab.addTab(tab_w, 'params_test.fsa')

    # Read defaults
    status, root = soap_env.call(
        '<fq:GetAnalysisParams><fq:session_id>0</fq:session_id>'
        '</fq:GetAnalysisParams>'
    )
    assert status == 200
    p_el = root.find(f'.//{_F}GetAnalysisParamsResponse/{_F}params')
    assert p_el is not None
    # Verify integer formatting (no '.0' from pyqtgraph SpinBox float)
    assert p_el.findtext(f'{_F}min_height') == '75'
    assert p_el.findtext(f'{_F}min_width') == '4'
    assert p_el.findtext(f'{_F}min_prominence') == '75'
    assert p_el.findtext(f'{_F}halfwindow_width') == '15'
    assert p_el.findtext(f'{_F}allele_min_height') == '100'
    assert p_el.findtext(f'{_F}homo_min_height') == '200'
    assert p_el.findtext(f'{_F}baseline_correction') == 'false'
    assert p_el.findtext(f'{_F}pullup_filter') is None
    assert p_el.findtext(f'{_F}pullup_shape_guard') is None
    assert p_el.findtext(f'{_F}size_call') == 'false'

    # Update new and existing params
    status, root = soap_env.call(
        '<fq:SetAnalysisParams>'
        '<fq:session_id>0</fq:session_id>'
        '<fq:params>'
        '  <fq:min_height>120</fq:min_height>'
        '  <fq:peak_window>61</fq:peak_window>'
        '  <fq:allele_min_height>150</fq:allele_min_height>'
        '  <fq:homo_min_height>350</fq:homo_min_height>'
        '  <fq:baseline_correction>true</fq:baseline_correction>'
        '  <fq:size_call>false</fq:size_call>'
        '</fq:params>'
        '</fq:SetAnalysisParams>'
    )
    assert status == 200
    assert root.findtext(
        f'.//{_F}SetAnalysisParamsResponse/{_F}success') == 'true'

    # Read back and verify
    status, root = soap_env.call(
        '<fq:GetAnalysisParams><fq:session_id>0</fq:session_id>'
        '</fq:GetAnalysisParams>'
    )
    assert status == 200
    p_el = root.find(f'.//{_F}GetAnalysisParamsResponse/{_F}params')
    assert p_el.findtext(f'{_F}min_height') == '120'
    assert p_el.findtext(f'{_F}peak_window') == '61'
    assert p_el.findtext(f'{_F}allele_min_height') == '150'
    assert p_el.findtext(f'{_F}homo_min_height') == '350'
    assert p_el.findtext(f'{_F}baseline_correction') == 'true'
    assert st.do_BCD is True

    # Validation: out-of-range allele_min_height (min is 1)
    status, root = soap_env.call(
        '<fq:SetAnalysisParams>'
        '<fq:session_id>0</fq:session_id>'
        '<fq:params><fq:allele_min_height>0</fq:allele_min_height></fq:params>'
        '</fq:SetAnalysisParams>'
    )
    assert status == 500
    assert root.findtext('.//faultcode') == 'soap:Client'

    # Validation: invalid boolean string
    status, root = soap_env.call(
        '<fq:SetAnalysisParams>'
        '<fq:session_id>0</fq:session_id>'
        '<fq:params><fq:baseline_correction>maybe</fq:baseline_correction>'
        '</fq:params>'
        '</fq:SetAnalysisParams>'
    )
    assert status == 500
    assert root.findtext('.//faultcode') == 'soap:Client'

    # Validation: unknown sizing_method
    status, root = soap_env.call(
        '<fq:SetAnalysisParams>'
        '<fq:session_id>0</fq:session_id>'
        '<fq:params><fq:sizing_method>NonExistent</fq:sizing_method>'
        '</fq:params>'
        '</fq:SetAnalysisParams>'
    )
    assert status == 500
    assert root.findtext('.//faultcode') == 'soap:Client'


# ---------------------------------------------------------------------------
# 4. Bug-fix regression tests (DB routing, WSDL wrappers, readonly, bounds)
# ---------------------------------------------------------------------------

def test_import_and_crud_ref_profiles_with_database_and_wrappers(soap_env):
    from base64 import b64encode

    ddem_xml = build_ddem_xml(
        [{
            'specimen_id': 'IMP_001',
            'category': '嫌疑人',
            'comment': 'Imported via SOAP',
            'case_id': 'CASE_IMP',
            'source_id': 'Yes',
            'partial': False,
            'loci': {
                'D3S1358': ['15', '17'],
                'vWA': ['18'],
                'FGA': ['21', '23'],
            },
        }],
        dest_lab='LAB_A',
        source_lab='LAB_B',
        submit_user='op1',
        submit_dt='2026-12-07T12:00:00',
    )
    xml_b64 = b64encode(ddem_xml.encode('utf-8')).decode('ascii')

    # Missing database must be rejected with soap:Client
    status, root = soap_env.call(
        '<fq:ImportRefProfile>'
        f'<fq:xml_b64>{xml_b64}</fq:xml_b64>'
        '</fq:ImportRefProfile>'
    )
    assert status == 500
    assert root.findtext('.//faultcode') == 'soap:Client'

    # Import into casework DB (previously broke: role passed as database)
    status, root = soap_env.call(
        '<fq:ImportRefProfile>'
        f'<fq:xml_b64>{xml_b64}</fq:xml_b64>'
        '<fq:database>casework</fq:database>'
        '<fq:role>受害人</fq:role>'
        '</fq:ImportRefProfile>'
    )
    assert status == 200
    pids = [
        int(el.text)
        for el in root.findall(
            f'.//{_F}ImportRefProfileResponse/{_F}profile_id')
    ]
    assert len(pids) == 1
    cw_pid = pids[0]

    # Import into refprofiles database too
    status, root = soap_env.call(
        '<fq:ImportRefProfile>'
        f'<fq:xml_b64>{xml_b64}</fq:xml_b64>'
        '<fq:database>refprofiles</fq:database>'
        '</fq:ImportRefProfile>'
    )
    assert status == 200
    ref_pids = [
        int(el.text)
        for el in root.findall(
            f'.//{_F}ImportRefProfileResponse/{_F}profile_id')
    ]
    assert len(ref_pids) == 1
    ref_pid = ref_pids[0]

    # ListRefProfiles filtered by database
    status, root = soap_env.call(
        '<fq:ListRefProfiles><fq:database>casework</fq:database>'
        '</fq:ListRefProfiles>'
    )
    assert status == 200
    cw_list = root.findall(f'.//{_F}ListRefProfilesResponse/{_F}profile')
    assert len(cw_list) == 1
    assert cw_list[0].findtext(f'{_F}role') == '受害人'
    assert cw_list[0].findtext(f'{_F}database') == 'casework'

    # GetRefProfile must wrap response in <profile> per WSDL
    status, root = soap_env.call(
        '<fq:GetRefProfile>'
        f'<fq:profile_id>{cw_pid}</fq:profile_id>'
        '<fq:database>casework</fq:database>'
        '</fq:GetRefProfile>'
    )
    assert status == 200
    prof_el = root.find(f'.//{_F}GetRefProfileResponse/{_F}profile')
    assert prof_el is not None
    assert prof_el.findtext(f'{_F}id') == str(cw_pid)
    assert prof_el.findtext(f'{_F}name') == 'IMP_001'
    assert prof_el.findtext(f'{_F}role') == '受害人'
    calls = prof_el.findall(f'{_F}allele_call')
    assert len(calls) == 3

    # UpdateRefProfile in casework DB
    status, root = soap_env.call(
        '<fq:UpdateRefProfile>'
        f'<fq:profile_id>{cw_pid}</fq:profile_id>'
        '<fq:database>casework</fq:database>'
        '<fq:name>IMP_001_UPDATED</fq:name>'
        '</fq:UpdateRefProfile>'
    )
    assert status == 200
    new_cw_pid = int(root.findtext(
        f'.//{_F}UpdateRefProfileResponse/{_F}new_profile_id'))
    assert new_cw_pid != cw_pid

    # DeleteRefProfile in refprofiles DB
    status, root = soap_env.call(
        '<fq:DeleteRefProfile>'
        f'<fq:profile_id>{ref_pid}</fq:profile_id>'
        '<fq:database>refprofiles</fq:database>'
        '</fq:DeleteRefProfile>'
    )
    assert status == 200
    assert root.findtext(
        f'.//{_F}DeleteRefProfileResponse/{_F}success') == 'true'


def test_compare_identity_and_kinship_result_wrapper(soap_env):
    win = soap_env.window
    p1 = store_profile(
        win._refdb,
        ReferenceProfile(
            name='Q_PROF',
            role='Suspect',
            calls=[
                AlleleCall('D3S1358', '15', '17'),
                AlleleCall('vWA', '16', '18'),
            ],
        ),
    )
    p2 = store_profile(
        win._refdb,
        ReferenceProfile(
            name='R_PROF',
            role='Evidence',
            calls=[
                AlleleCall('D3S1358', '15', '17'),
                AlleleCall('vWA', '16', '18'),
            ],
        ),
    )

    # Pick any available bundled frequency table
    status, root = soap_env.call('<fq:ListFreqTables/>')
    assert status == 200
    tables = [
        el.text
        for el in root.findall(f'.//{_F}ListFreqTablesResponse/{_F}table_name')
    ]
    assert tables, 'Expected at least one bundled frequency table'
    table_name = tables[0]

    # CompareIdentity must wrap result in <result> per WSDL
    status, root = soap_env.call(
        '<fq:CompareIdentity>'
        f'<fq:profile_id_q>{p1}</fq:profile_id_q>'
        '<fq:database_q>refprofiles</fq:database_q>'
        f'<fq:profile_id_r>{p2}</fq:profile_id_r>'
        '<fq:database_r>refprofiles</fq:database_r>'
        f'<fq:table_name>{table_name}</fq:table_name>'
        '</fq:CompareIdentity>'
    )
    assert status == 200
    res_el = root.find(f'.//{_F}CompareIdentityResponse/{_F}result')
    assert res_el is not None
    assert int(res_el.findtext(f'{_F}n_loci')) >= 1
    assert res_el.findtext(f'{_F}combined_stat') is not None

    # CompareKinship must also wrap result in <result> per WSDL
    status, root = soap_env.call(
        '<fq:CompareKinship>'
        f'<fq:profile_id_q>{p1}</fq:profile_id_q>'
        '<fq:database_q>refprofiles</fq:database_q>'
        f'<fq:profile_id_r>{p2}</fq:profile_id_r>'
        '<fq:database_r>refprofiles</fq:database_r>'
        f'<fq:table_name>{table_name}</fq:table_name>'
        '<fq:relationship>Parent-Child</fq:relationship>'
        '</fq:CompareKinship>'
    )
    assert status == 200
    res_el = root.find(f'.//{_F}CompareKinshipResponse/{_F}result')
    assert res_el is not None
    assert int(res_el.findtext(f'{_F}n_loci')) >= 1

    # CompareKinship with mutations enabled (both bundled table and math SMM)
    # and an isolated-population theta > 0.05
    for mut_tbl in ('', 'math'):
        status, root = soap_env.call(
            '<fq:CompareKinship>'
            f'<fq:profile_id_q>{p1}</fq:profile_id_q>'
            '<fq:database_q>refprofiles</fq:database_q>'
            f'<fq:profile_id_r>{p2}</fq:profile_id_r>'
            '<fq:database_r>refprofiles</fq:database_r>'
            f'<fq:table_name>{table_name}</fq:table_name>'
            '<fq:relationship>Parent-Child</fq:relationship>'
            '<fq:theta>0.15</fq:theta>'
            '<fq:theta_source>isolated test</fq:theta_source>'
            '<fq:account_mutations>true</fq:account_mutations>'
            f'<fq:mutation_table>{mut_tbl}</fq:mutation_table>'
            '</fq:CompareKinship>'
        )
        assert status == 200
        res_el = root.find(f'.//{_F}CompareKinshipResponse/{_F}result')
        assert res_el is not None
        assert float(res_el.findtext(f'{_F}combined_stat')) > 0.0


def test_compare_soap_uses_table_theta_by_default(soap_env, tmp_path, monkeypatch):
    import fragalyseqt.fragalyseqt as fq
    from fragalyseqt.comparison import compare_identity, compare_kinship
    from fragalyseqt.forensicstats import RELATIONSHIPS
    from fragalyseqt.freqdb import FrequencyTable, save_freq_table

    ft_dir = tmp_path / 'custom_ft'
    custom_tbl = FrequencyTable(
        name='Isolated Custom Pop',
        panel='',
        population='Isolated',
        markers={
            'D3S1358': {'15': 0.25, '17': 0.25, '16': 0.5},
            'vWA': {'16': 0.2, '18': 0.3, '17': 0.5},
        },
        theta=0.09,
    )
    save_freq_table(custom_tbl, str(ft_dir / 'isolated.json'))
    monkeypatch.setattr(fq, '_FREQTABLES_DIR', str(ft_dir))

    calls = [
        AlleleCall('D3S1358', '15', '17'),
        AlleleCall('vWA', '16', '18'),
    ]
    win = soap_env.window
    p1 = store_profile(
        win._refdb,
        ReferenceProfile(name='ISO_Q', role='Suspect', calls=calls),
    )
    p2 = store_profile(
        win._refdb,
        ReferenceProfile(name='ISO_R', role='Evidence', calls=calls),
    )

    # CompareIdentity without <theta> must pick up custom_tbl.theta (0.09)
    status, root = soap_env.call(
        '<fq:CompareIdentity>'
        f'<fq:profile_id_q>{p1}</fq:profile_id_q>'
        '<fq:database_q>refprofiles</fq:database_q>'
        f'<fq:profile_id_r>{p2}</fq:profile_id_r>'
        '<fq:database_r>refprofiles</fq:database_r>'
        '<fq:table_name>Isolated Custom Pop</fq:table_name>'
        '</fq:CompareIdentity>'
    )
    assert status == 200
    stat_id = float(root.findtext(
        f'.//{_F}CompareIdentityResponse/{_F}result/{_F}combined_stat'))
    expected_id = compare_identity(calls, calls, custom_tbl, theta=0.09)
    wrong_id = compare_identity(calls, calls, custom_tbl, theta=0.01)
    assert stat_id == pytest.approx(expected_id.combined_stat, rel=1e-6)
    assert stat_id != pytest.approx(wrong_id.combined_stat, rel=1e-3)

    # Explicit <theta>0.0</theta> overrides table.theta
    status, root = soap_env.call(
        '<fq:CompareIdentity>'
        f'<fq:profile_id_q>{p1}</fq:profile_id_q>'
        '<fq:database_q>refprofiles</fq:database_q>'
        f'<fq:profile_id_r>{p2}</fq:profile_id_r>'
        '<fq:database_r>refprofiles</fq:database_r>'
        '<fq:table_name>Isolated Custom Pop</fq:table_name>'
        '<fq:theta>0.0</fq:theta>'
        '</fq:CompareIdentity>'
    )
    assert status == 200
    stat_id_zero = float(root.findtext(
        f'.//{_F}CompareIdentityResponse/{_F}result/{_F}combined_stat'))
    expected_id_zero = compare_identity(calls, calls, custom_tbl, theta=0.0)
    assert stat_id_zero == pytest.approx(
        expected_id_zero.combined_stat, rel=1e-6)

    # CompareKinship without <theta> must also pick up custom_tbl.theta (0.09)
    status, root = soap_env.call(
        '<fq:CompareKinship>'
        f'<fq:profile_id_q>{p1}</fq:profile_id_q>'
        '<fq:database_q>refprofiles</fq:database_q>'
        f'<fq:profile_id_r>{p2}</fq:profile_id_r>'
        '<fq:database_r>refprofiles</fq:database_r>'
        '<fq:table_name>Isolated Custom Pop</fq:table_name>'
        '<fq:relationship>Parent-Child</fq:relationship>'
        '</fq:CompareKinship>'
    )
    assert status == 200
    stat_ki = float(root.findtext(
        f'.//{_F}CompareKinshipResponse/{_F}result/{_F}combined_stat'))
    expected_ki = compare_kinship(
        calls, calls, custom_tbl, RELATIONSHIPS['Parent-Child'], theta=0.09)
    wrong_ki = compare_kinship(
        calls, calls, custom_tbl, RELATIONSHIPS['Parent-Child'], theta=0.01)
    assert stat_ki == pytest.approx(expected_ki.combined_stat, rel=1e-6)
    assert stat_ki != pytest.approx(wrong_ki.combined_stat, rel=1e-3)


def test_readonly_session_negative_id_and_saturated_peak(soap_env):
    from numpy import array as nparray
    from fragalyseqt.fragalyseqt import FileState

    win = soap_env.window
    st = FileState()
    st.readonly = True
    st.abif_raw = {}  # readonly DB tabs have empty dict
    st.Dye = ['6-FAM', 'VIC']
    st.dyerange = range(2)
    st.peakchannels = nparray([1, 2])
    st.peakpositions = nparray([1200.0, 2200.0])
    st.peaksizes = nparray([135.2, 210.5])
    st.peakheights = nparray([5000.0, 42000.0])
    st.peakfwhms = nparray([5.0, 7.5])
    st.peakareas = nparray([26612.5, 335317.5])
    st.peaksaturated = nparray([False, True], dtype=bool)
    st.peakspu = [0, 1]
    st.peakalleles = ['D3S1358:15', 'FGA:22']

    tab_w = win._create_tab_content(st)
    win.file_states.append(st)
    win.file_tab.addTab(tab_w, 'ro_sample.hid [RO]')

    # GetSessionList must not crash on empty abif_raw
    status, root = soap_env.call('<fq:GetSessionList/>')
    assert status == 200
    sessions = root.findall(f'.//{_F}GetSessionListResponse/{_F}session')
    assert len(sessions) == 1
    assert sessions[0].findtext(f'{_F}file_name') == 'ro_sample.hid [RO]'
    assert sessions[0].findtext(f'{_F}instrument') != ''

    # GetPeakTable exposes saturated and spu flags
    status, root = soap_env.call(
        '<fq:GetPeakTable><fq:session_id>0</fq:session_id></fq:GetPeakTable>'
    )
    assert status == 200
    peaks = root.findall(f'.//{_F}GetPeakTableResponse/{_F}peak')
    assert len(peaks) == 2
    assert peaks[0].findtext(f'{_F}saturated') == 'false'
    assert peaks[1].findtext(f'{_F}saturated') == 'true'
    assert peaks[0].findtext(f'{_F}spu') == '0'
    assert peaks[1].findtext(f'{_F}spu') == '1'

    # SetAnalysisParams on readonly session must fail with soap:Client
    status, root = soap_env.call(
        '<fq:SetAnalysisParams>'
        '<fq:session_id>0</fq:session_id>'
        '<fq:params><fq:min_height>100</fq:min_height></fq:params>'
        '</fq:SetAnalysisParams>'
    )
    assert status == 500
    assert root.findtext('.//faultcode') == 'soap:Client'

    # Negative session_id must be rejected cleanly (no wrap-around)
    status, root = soap_env.call(
        '<fq:GetAnalysisParams><fq:session_id>-1</fq:session_id>'
        '</fq:GetAnalysisParams>'
    )
    assert status == 500
    assert root.findtext('.//faultcode') == 'soap:Client'


# ---------------------------------------------------------------------------
# 5. Analysis settings profiles (CRUD, conflict/rename/overwrite, apply)
# ---------------------------------------------------------------------------

def test_analysis_profiles_crud_conflict_overwrite_and_apply(soap_env):
    from fragalyseqt.fragalyseqt import FileState

    win = soap_env.window
    st = FileState()
    st.abif_raw = {'DATA1': [0] * 100, 'DATA2': [0] * 100, 'Dye#1': 2}
    st.udatac = ['DATA1', 'DATA2']
    st.Dye = ['6-FAM', 'VIC']
    st.dyerange = range(2)
    tab_w = win._create_tab_content(st)
    win.file_states.append(st)
    win.file_tab.addTab(tab_w, 'profile_api.fsa')

    # Initially only the built-in virtual Default profile exists
    status, root = soap_env.call('<fq:ListAnalysisProfiles/>')
    assert status == 200
    items = root.findall(f'.//{_F}ListAnalysisProfilesResponse/{_F}profile')
    assert len(items) == 1
    assert items[0].findtext(f'{_F}profile_id') == '0'
    assert items[0].findtext(f'{_F}name') == 'Default'
    assert items[0].findtext(f'{_F}is_default') == 'true'

    # GetAnalysisProfile works for Default by id=0 and by name
    status, root = soap_env.call(
        '<fq:GetAnalysisProfile><fq:profile_id>0</fq:profile_id>'
        '</fq:GetAnalysisProfile>'
    )
    assert status == 200
    prof_el = root.find(f'.//{_F}GetAnalysisProfileResponse/{_F}profile')
    assert prof_el.findtext(f'{_F}name') == 'Default'
    assert prof_el.findtext(f'{_F}params/{_F}min_height') == '75'

    # Configure tab and save its settings as a named profile
    status, _ = soap_env.call(
        '<fq:SetAnalysisParams>'
        '<fq:session_id>0</fq:session_id>'
        '<fq:params>'
        '  <fq:min_height>240</fq:min_height>'
        '  <fq:peak_window>71</fq:peak_window>'
        '  <fq:allele_min_height>160</fq:allele_min_height>'
        '  <fq:baseline_correction>true</fq:baseline_correction>'
        '</fq:params>'
        '</fq:SetAnalysisParams>'
    )
    assert status == 200

    status, root = soap_env.call(
        '<fq:SaveAnalysisProfile>'
        '<fq:name>RoutineSTR</fq:name>'
        '<fq:session_id>0</fq:session_id>'
        '<fq:created_by>api_tester</fq:created_by>'
        '</fq:SaveAnalysisProfile>'
    )
    assert status == 200
    sresp = root.find(f'.//{_F}SaveAnalysisProfileResponse')
    assert sresp.findtext(f'{_F}status') == 'saved'
    assert sresp.findtext(f'{_F}saved') == 'true'
    assert sresp.findtext(f'{_F}conflict') == 'false'
    assert sresp.findtext(f'{_F}overwritten') == 'false'
    assert sresp.findtext(f'{_F}name') == 'RoutineSTR'
    first_id = int(sresp.findtext(f'{_F}profile_id'))
    assert first_id > 0
    assert st.profile_combo.findData('RoutineSTR') > 0

    # Duplicate name (case-insensitive) without overwrite/new_name -> conflict
    status, root = soap_env.call(
        '<fq:SaveAnalysisProfile>'
        '<fq:name>routinestr</fq:name>'
        '<fq:params><fq:min_height>450</fq:min_height></fq:params>'
        '</fq:SaveAnalysisProfile>'
    )
    assert status == 200
    cresp = root.find(f'.//{_F}SaveAnalysisProfileResponse')
    assert cresp.findtext(f'{_F}status') == 'conflict'
    assert cresp.findtext(f'{_F}saved') == 'false'
    assert cresp.findtext(f'{_F}conflict') == 'true'
    assert int(cresp.findtext(f'{_F}existing_profile_id')) == first_id

    # Rename path creates a distinct profile without superseding RoutineSTR
    status, root = soap_env.call(
        '<fq:SaveAnalysisProfile>'
        '<fq:name>RoutineSTR</fq:name>'
        '<fq:new_name>RoutineSTR_v2</fq:new_name>'
        '<fq:params><fq:min_height>450</fq:min_height></fq:params>'
        '</fq:SaveAnalysisProfile>'
    )
    assert status == 200
    rresp = root.find(f'.//{_F}SaveAnalysisProfileResponse')
    assert rresp.findtext(f'{_F}status') == 'saved'
    assert rresp.findtext(f'{_F}name') == 'RoutineSTR_v2'
    assert rresp.findtext(f'{_F}overwritten') == 'false'
    assert rresp.find(f'{_F}supersedes_id') is None

    # Overwrite path appends a new version superseding first_id
    status, root = soap_env.call(
        '<fq:SaveAnalysisProfile>'
        '<fq:name>RoutineSTR</fq:name>'
        '<fq:overwrite>true</fq:overwrite>'
        '<fq:params>'
        '  <fq:min_height>600</fq:min_height>'
        '  <fq:baseline_correction>false</fq:baseline_correction>'
        '</fq:params>'
        '</fq:SaveAnalysisProfile>'
    )
    assert status == 200
    oresp = root.find(f'.//{_F}SaveAnalysisProfileResponse')
    assert oresp.findtext(f'{_F}status') == 'saved'
    assert oresp.findtext(f'{_F}overwritten') == 'true'
    second_id = int(oresp.findtext(f'{_F}profile_id'))
    assert second_id != first_id
    assert int(oresp.findtext(f'{_F}supersedes_id')) == first_id

    # Append-only history preserved: old id still holds min_height=240
    status, root = soap_env.call(
        '<fq:GetAnalysisProfile>'
        f'<fq:profile_id>{first_id}</fq:profile_id>'
        '</fq:GetAnalysisProfile>'
    )
    assert status == 200
    old_el = root.find(f'.//{_F}GetAnalysisProfileResponse/{_F}profile')
    assert old_el.findtext(f'{_F}params/{_F}min_height') == '240'
    assert old_el.findtext(f'{_F}params/{_F}baseline_correction') == 'true'

    # Current version by name holds the overwritten values
    status, root = soap_env.call(
        '<fq:GetAnalysisProfile><fq:name>RoutineSTR</fq:name>'
        '</fq:GetAnalysisProfile>'
    )
    assert status == 200
    cur_el = root.find(f'.//{_F}GetAnalysisProfileResponse/{_F}profile')
    assert int(cur_el.findtext(f'{_F}profile_id')) == second_id
    assert cur_el.findtext(f'{_F}params/{_F}min_height') == '600'

    # ListAnalysisProfiles shows Default + 2 current user profiles
    status, root = soap_env.call('<fq:ListAnalysisProfiles/>')
    assert status == 200
    names = [
        el.findtext(f'{_F}name')
        for el in root.findall(
            f'.//{_F}ListAnalysisProfilesResponse/{_F}profile')
    ]
    assert names == ['Default', 'RoutineSTR', 'RoutineSTR_v2']

    # ApplyAnalysisProfile applies saved settings and updates combo selection
    status, root = soap_env.call(
        '<fq:ApplyAnalysisProfile>'
        '<fq:session_id>0</fq:session_id>'
        '<fq:name>RoutineSTR</fq:name>'
        '</fq:ApplyAnalysisProfile>'
    )
    assert status == 200
    aresp = root.find(f'.//{_F}ApplyAnalysisProfileResponse')
    assert aresp.findtext(f'{_F}success') == 'true'
    assert aresp.findtext(f'{_F}profile_name') == 'RoutineSTR'
    assert aresp.findtext(f'{_F}params/{_F}min_height') == '600'
    assert st.profile_combo.currentData() == 'RoutineSTR'

    # Applying Default restores default settings
    status, root = soap_env.call(
        '<fq:ApplyAnalysisProfile>'
        '<fq:session_id>0</fq:session_id>'
        '<fq:name>Default</fq:name>'
        '</fq:ApplyAnalysisProfile>'
    )
    assert status == 200
    dresp = root.find(f'.//{_F}ApplyAnalysisProfileResponse')
    assert dresp.findtext(f'{_F}params/{_F}min_height') == '75'
    assert dresp.findtext(f'{_F}params/{_F}baseline_correction') == 'false'
    assert st.profile_combo.currentData() == 'Default'

    # Validation faults: reserved name Default, nonexistent profile, bad combo
    for bad_body in (
        '<fq:SaveAnalysisProfile><fq:name>Default</fq:name>'
        '<fq:params><fq:min_height>100</fq:min_height></fq:params>'
        '</fq:SaveAnalysisProfile>',
        '<fq:SaveAnalysisProfile><fq:name>RoutineSTR</fq:name>'
        '<fq:overwrite>true</fq:overwrite><fq:new_name>Other</fq:new_name>'
        '<fq:params><fq:min_height>100</fq:min_height></fq:params>'
        '</fq:SaveAnalysisProfile>',
        '<fq:GetAnalysisProfile><fq:name>NoSuchProfile</fq:name>'
        '</fq:GetAnalysisProfile>',
    ):
        status, root = soap_env.call(bad_body)
        assert status == 500
        assert root.findtext('.//faultcode') == 'soap:Client'


def test_compare_kinship_soap_alt_relationship_and_pdf(soap_env, tmp_path):
    import base64
    from fragalyseqt.comparison import compare_kinship
    from fragalyseqt.forensicstats import AlleleCall, RELATIONSHIPS
    from fragalyseqt.freqdb import FrequencyTable, save_freq_table
    from fragalyseqt.refprofile import ReferenceProfile, store_profile
    import fragalyseqt.fragalyseqt as fq

    win = soap_env.window
    calls = [
        AlleleCall('D3S1358', '15', '17'),
        AlleleCall('vWA', '14', '15'),
        AlleleCall('FGA', '22', '23'),
    ]
    p1 = store_profile(
        win._refdb,
        ReferenceProfile(name='KinA', role='Reference', notes=None, calls=calls))
    p2 = store_profile(
        win._refdb,
        ReferenceProfile(name='KinB', role='Reference', notes=None, calls=calls))

    tbl = FrequencyTable(
        name='SoapH1H2Pop',
        panel='',
        population='SoapH1H2Pop',
        markers={
            'D3S1358': {'15': 0.331, '17': 0.239},
            'vWA': {'14': 0.200, '15': 0.035},
            'FGA': {'22': 0.178, '23': 0.150},
        },
        theta=0.01,
    )
    ft_dir = str(tmp_path / 'freqtables_h1h2')
    save_freq_table(tbl, f'{ft_dir}/soap_h1h2.json')
    orig_dir = fq._FREQTABLES_DIR
    fq._FREQTABLES_DIR = ft_dir
    try:
        # CompareKinship H1=Full Siblings vs H2=Half Siblings
        status, root = soap_env.call(
            '<fq:CompareKinship>'
            f'<fq:profile_id_q>{p1}</fq:profile_id_q>'
            '<fq:database_q>refprofiles</fq:database_q>'
            f'<fq:profile_id_r>{p2}</fq:profile_id_r>'
            '<fq:database_r>refprofiles</fq:database_r>'
            '<fq:table_name>SoapH1H2Pop</fq:table_name>'
            '<fq:relationship>Full Siblings</fq:relationship>'
            '<fq:alt_relationship>Half Siblings</fq:alt_relationship>'
            '<fq:theta>0.0</fq:theta>'
            '</fq:CompareKinship>'
        )
        assert status == 200
        res_el = root.find(f'.//{_F}CompareKinshipResponse/{_F}result')
        stat = float(res_el.findtext(f'{_F}combined_stat'))
        verbal = res_el.findtext(f'{_F}verbal_scale')
        expected = compare_kinship(
            calls, calls, tbl, RELATIONSHIPS['Full Siblings'], theta=0.0,
            alt_rel=RELATIONSHIPS['Half Siblings'])
        assert stat == pytest.approx(expected.combined_stat, rel=1e-6)
        assert verbal == expected.verbal_scale
        assert 'for H1 (Full Siblings)' in verbal

        # ExportKinshipPDF accepts alt_relationship and returns a valid PDF
        status, root = soap_env.call(
            '<fq:ExportKinshipPDF>'
            f'<fq:profile_id_q>{p1}</fq:profile_id_q>'
            '<fq:database_q>refprofiles</fq:database_q>'
            f'<fq:profile_id_r>{p2}</fq:profile_id_r>'
            '<fq:database_r>refprofiles</fq:database_r>'
            '<fq:table_name>SoapH1H2Pop</fq:table_name>'
            '<fq:relationship>Unrelated</fq:relationship>'
            '<fq:alt_relationship>Full Siblings</fq:alt_relationship>'
            '<fq:theta>0.0</fq:theta>'
            '</fq:ExportKinshipPDF>'
        )
        assert status == 200
        pdf_b64 = root.findtext(
            f'.//{_F}ExportKinshipPDFResponse/{_F}pdf_b64')
        assert base64.b64decode(pdf_b64).startswith(b'%PDF-')

        # Unknown alt_relationship returns a soap:Client fault
        status, root = soap_env.call(
            '<fq:CompareKinship>'
            f'<fq:profile_id_q>{p1}</fq:profile_id_q>'
            '<fq:database_q>refprofiles</fq:database_q>'
            f'<fq:profile_id_r>{p2}</fq:profile_id_r>'
            '<fq:database_r>refprofiles</fq:database_r>'
            '<fq:table_name>SoapH1H2Pop</fq:table_name>'
            '<fq:relationship>Full Siblings</fq:relationship>'
            '<fq:alt_relationship>NoSuchRel</fq:alt_relationship>'
            '</fq:CompareKinship>'
        )
        assert status == 500
        assert root.findtext('.//faultcode') == 'soap:Client'
    finally:
        fq._FREQTABLES_DIR = orig_dir
