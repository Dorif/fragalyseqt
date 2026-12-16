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

from threading import Event, Lock, Thread, current_thread
from http.server import ThreadingHTTPServer, BaseHTTPRequestHandler
from xml.etree.ElementTree import tostring, Element, SubElement
from .safexml import fromstring, XMLSecurityError
from hmac import compare_digest
from re import compile as _re_compile, IGNORECASE
from os.path import dirname, join

NS_SOAP = 'http://schemas.xmlsoap.org/soap/envelope/'
NS_FQ = 'http://fragalyseqt.dorif.dev/soap/v1'
_S = f'{{{NS_SOAP}}}'
_F = f'{{{NS_FQ}}}'

# An unauthenticated request must never be able to make this process do
# expensive work.  The body is therefore capped before it is read: 16 MiB is
# far above any real request (the largest is a base64 CODIS profile) and far
# below what would hurt to receive and discard.
MAX_BODY_BYTES = 16 << 20

# The token lives inside the SOAP header, so authenticating strictly before
# parsing means finding it without a parser.  Only the first part of the body
# is scanned: the header precedes the body in a well-formed envelope, and a
# bounded scan cannot be turned into a denial of service of its own.
_TOKEN_SCAN_BYTES = 64 << 10
_TOKEN_RE = _re_compile(
    rb'<(?:[A-Za-z_][\w.-]*:)?token\b[^>]*>([^<]{0,4096})</'
    rb'(?:[A-Za-z_][\w.-]*:)?token\s*>', IGNORECASE)


def token_from_body(raw):
    """The auth token as it appears in the raw request body, or None.

    A deliberately shallow scan: it looks for one element by name and never
    builds a document.  Anything it finds is only ever compared against the
    configured token, so a malformed or hostile body cannot do more than
    fail that comparison.
    """
    match = _TOKEN_RE.search(raw[:_TOKEN_SCAN_BYTES])
    if match is None:
        return None
    try:
        return match.group(1).decode('utf-8').strip()
    except UnicodeDecodeError:
        return None


def token_from_headers(headers):
    """The auth token carried by an HTTP header, or None.

    Supported so that a client can authenticate without the token being
    inside the document at all -- the only way to be certain no parser has
    touched attacker input before the request is authorised.
    """
    direct = headers.get('X-Auth-Token')
    if direct:
        return direct.strip()
    authorization = headers.get('Authorization', '')
    if authorization[:7].lower() == 'bearer ':
        return authorization[7:].strip()
    return None


def token_matches(offered, expected):
    """Constant-time comparison of an offered token against the real one.

    Encoded first because the standard comparison rejects non-ASCII strings
    outright, and a caller must not be able to turn a hostile token into an
    error instead of a plain refusal.
    """
    if not offered or not expected:
        return False
    return compare_digest(offered.encode('utf-8'), expected.encode('utf-8'))


def _env():
    env = Element(f'{_S}Envelope',
                  {'xmlns:soap': NS_SOAP, 'xmlns:fq': NS_FQ})
    body = SubElement(env, f'{_S}Body')
    return env, body


def _fault(code, message):
    env, body = _env()
    fault = SubElement(body, f'{_S}Fault')
    SubElement(fault, 'faultcode').text = code
    SubElement(fault, 'faultstring').text = str(message)
    return tostring(env, encoding='unicode', xml_declaration=False)


def parse_envelope(data):
    # Return (operation_name, params_dict, auth_token_or_None).
    root = fromstring(data)
    token = None
    header = root.find(f'{_S}Header')
    if header is not None:
        auth = header.find(f'{_F}Auth')
        if auth is not None:
            tok = auth.find(f'{_F}token')
            if tok is not None:
                token = tok.text
    body = root.find(f'{_S}Body')
    if body is None:
        raise ValueError('Missing SOAP Body')
    children = list(body)
    if not children:
        raise ValueError('Empty SOAP Body')
    op_el = children[0]
    local = op_el.tag.split('}')[1] if '}' in op_el.tag else op_el.tag
    params = {}
    for child in op_el:
        key = child.tag.split('}')[1] if '}' in child.tag else child.tag
        # Handle nested elements (e.g. <params> in SetAnalysisParams or
        # repeated <specimen> elements in ExportDDEM).
        if len(child):
            val = {
                (c.tag.split('}')[1] if '}' in c.tag else c.tag): c.text
                for c in child
            }
        else:
            val = child.text
        if key in params:
            if not isinstance(params[key], list):
                params[key] = [params[key]]
            params[key].append(val)
        else:
            params[key] = val
    return local, params, token


class _SOAPHandler(BaseHTTPRequestHandler):
    # Defaults for direct test instantiation; SOAPServerThread creates a
    # per-instance subclass so concurrent servers never clobber each other.
    bridge = None
    token = None
    wsdl = None
    timeout = 30

    def log_message(self, fmt, *args):
        pass  # suppress per-request console output

    def do_GET(self):
        if '?wsdl' in self.path or '?WSDL' in self.path:
            self.send_response(200)
            self.send_header('Content-Type', 'text/xml; charset=utf-8')
            self.send_header('Content-Length', str(len(self.wsdl)))
            self.end_headers()
            self.wfile.write(self.wsdl)
        else:
            self.send_response(404)
            self.end_headers()

    def do_POST(self):
        # Order matters and is the point of this method: a request is sized,
        # then authenticated, and only then parsed.  XML parsing is the most
        # expensive and most attackable step here, so it must never run for
        # a caller that has not proved it is allowed to be here.
        try:
            length = int(self.headers.get('Content-Length', 0))
        except ValueError:
            self.send_response(400)
            self.end_headers()
            return
        if length < 0 or length > MAX_BODY_BYTES:
            # 413 before reading: an oversized body is refused, not consumed.
            self.send_response(413)
            self.end_headers()
            return
        raw = self.rfile.read(length)

        by_header = None
        if self.token:
            # The token may arrive in an HTTP header -- which needs no
            # document at all -- or, as before, inside the SOAP header, which
            # is located by a bounded scan of the raw bytes rather than by
            # parsing.  Either way the check happens before the parser runs.
            by_header = token_from_headers(self.headers)
            offered = by_header or token_from_body(raw)
            if not token_matches(offered, self.token):
                self.send_response(401)
                self.end_headers()
                return

        try:
            op, params, token = parse_envelope(raw)
        except XMLSecurityError as exc:
            self._xml(400, _fault('soap:Client', str(exc)))
            return
        except Exception as exc:
            self._xml(500, _fault('soap:Server', f'Parse error: {exc}'))
            return
        if self.token and not by_header and not token_matches(token,
                                                              self.token):
            # The parsed document is authoritative: a body whose real SOAP
            # header does not match what the pre-parse scan accepted is
            # refused here.  Skipped when the caller authenticated over HTTP,
            # since such a request need not carry a token in the document.
            self.send_response(401)
            self.end_headers()
            return
        handler = getattr(self, f'_op_{op}', None)
        if handler is None:
            self._xml(500, _fault('soap:Client', f'Unknown operation: {op}'))
            return
        try:
            self._xml(200, handler(params))
        except IndexError:
            self._xml(500, _fault('soap:Client', 'session_id out of range'))
        except ValueError as exc:
            self._xml(500, _fault('soap:Client', str(exc)))
        except KeyError as exc:
            msg = exc.args[0] if exc.args else str(exc)
            self._xml(500, _fault('soap:Client', str(msg)))
        except TimeoutError as exc:
            self._xml(500, _fault('soap:Server', str(exc)))
        except Exception as exc:
            self._xml(500, _fault('soap:Server', str(exc)))

    def _xml(self, code, body):
        data = body.encode('utf-8') if isinstance(body, str) else body
        self.send_response(code)
        self.send_header('Content-Type', 'text/xml; charset=utf-8')
        self.send_header('Content-Length', str(len(data)))
        self.end_headers()
        self.wfile.write(data)

    # ------------------------------------------------------------------
    # Helpers
    # ------------------------------------------------------------------

    @staticmethod
    def _resp(name):
        env, body = _env()
        resp = SubElement(body, f'{_F}{name}Response')
        return env, resp

    @staticmethod
    def _str(env):
        return tostring(env, encoding='unicode', xml_declaration=False)

    @staticmethod
    def _fields(parent, tag, d):
        el = SubElement(parent, f'{_F}{tag}')
        for k, v in d.items():
            SubElement(el, f'{_F}{k}').text = (
                'true' if v is True else 'false' if v is False else str(v))
        return el

    @staticmethod
    def _req(params, key):
        val = params.get(key)
        if val is None or (isinstance(val, str) and not val.strip()):
            raise ValueError(f'Missing required parameter: {key}')
        return val

    # ------------------------------------------------------------------
    # Read operations
    # ------------------------------------------------------------------

    def _op_GetSessionList(self, _params):
        env, resp = self._resp('GetSessionList')
        for info in self.bridge.get_session_list():
            self._fields(resp, 'session', info)
        return self._str(env)

    def _op_GetPeakTable(self, params):
        env, resp = self._resp('GetPeakTable')
        sid = int(self._req(params, 'session_id'))
        for peak in self.bridge.get_peak_table(sid):
            self._fields(resp, 'peak', peak)
        return self._str(env)

    def _op_GetAnalysisParams(self, params):
        env, resp = self._resp('GetAnalysisParams')
        sid = int(self._req(params, 'session_id'))
        self._fields(resp, 'params',
                     self.bridge.get_analysis_params(sid))
        return self._str(env)

    def _op_ExportCSV(self, params):
        env, resp = self._resp('ExportCSV')
        sid = int(self._req(params, 'session_id'))
        SubElement(resp, f'{_F}csv_content').text = (
            self.bridge.export_csv(sid))
        return self._str(env)

    def _op_ExportDDEM(self, params):
        env, resp = self._resp('ExportDDEM')
        SubElement(resp, f'{_F}xml_content').text = (
            self.bridge.export_ddem(params))
        return self._str(env)

    def _op_GetRawSignal(self, params):
        env, resp = self._resp('GetRawSignal')
        sid = int(self._req(params, 'session_id'))
        ch = int(self._req(params, 'channel'))
        for v in self.bridge.get_raw_signal(sid, ch):
            SubElement(resp, f'{_F}sample').text = str(v)
        return self._str(env)

    # ------------------------------------------------------------------
    # Write operations
    # ------------------------------------------------------------------

    def _op_SubmitFile(self, params):
        sid = self.bridge.submit_file(self._req(params, 'file_name'),
                                      self._req(params, 'content_b64'))
        env, resp = self._resp('SubmitFile')
        SubElement(resp, f'{_F}session_id').text = str(sid)
        return self._str(env)

    def _op_SetAnalysisParams(self, params):
        sid = int(self._req(params, 'session_id'))
        nested = params.get('params')
        if not isinstance(nested, dict):
            raise ValueError('Missing or invalid params block')
        ok = self.bridge.set_analysis_params(sid, nested)
        env, resp = self._resp('SetAnalysisParams')
        SubElement(resp, f'{_F}success').text = 'true' if ok else 'false'
        return self._str(env)

    def _op_TriggerReanalysis(self, params):
        sid = int(self._req(params, 'session_id'))
        ok = self.bridge.trigger_reanalysis(sid)
        env, resp = self._resp('TriggerReanalysis')
        SubElement(resp, f'{_F}success').text = 'true' if ok else 'false'
        return self._str(env)

    def _op_TriggerBatchProcess(self, params):
        sid = int(self._req(params, 'session_id'))
        ok = self.bridge.trigger_batch_process(sid)
        env, resp = self._resp('TriggerBatchProcess')
        SubElement(resp, f'{_F}success').text = 'true' if ok else 'false'
        return self._str(env)

    def _op_CloseSession(self, params):
        sid = int(self._req(params, 'session_id'))
        ok = self.bridge.close_session(sid)
        env, resp = self._resp('CloseSession')
        SubElement(resp, f'{_F}success').text = 'true' if ok else 'false'
        return self._str(env)

    # ------------------------------------------------------------------
    # Panel operations
    # ------------------------------------------------------------------

    def _op_ListPanels(self, _params):
        env, resp = self._resp('ListPanels')
        for name in self.bridge.list_panels():
            SubElement(resp, f'{_F}panel_name').text = name
        return self._str(env)

    def _op_ImportPanel(self, params):
        names = self.bridge.import_panel(
            panels_name=params.get('panels_file_name') or 'panel.txt',
            panels_b64=self._req(params, 'panels_content_b64'),
            bins_name=params.get('bins_file_name') or '',
            bins_b64=params.get('bins_content_b64') or '',
            stutter_name=params.get('stutter_file_name') or '',
            stutter_b64=params.get('stutter_content_b64') or '',
        )
        env, resp = self._resp('ImportPanel')
        for name in names:
            SubElement(resp, f'{_F}panel_name').text = name
        return self._str(env)

    # ------------------------------------------------------------------
    # Database operations
    # ------------------------------------------------------------------

    def _op_SaveSession(self, params):
        sid = self.bridge.save_session(self._req(params, 'name'))
        env, resp = self._resp('SaveSession')
        SubElement(resp, f'{_F}session_id').text = str(sid)
        return self._str(env)

    def _op_ListSessions(self, _params):
        env, resp = self._resp('ListSessions')
        for s in self.bridge.list_sessions():
            self._fields(resp, 'session', {
                'session_id': s['id'],
                'name': s['name'],
                'created_at': s['created_at'],
                'created_by': s['created_by'],
            })
        return self._str(env)

    def _op_OpenSession(self, params):
        result = self.bridge.open_session(int(self._req(params, 'session_id')))
        env, resp = self._resp('OpenSession')
        SubElement(resp, f'{_F}success').text = 'true'
        SubElement(resp, f'{_F}readonly').text = (
            'true' if result['readonly'] else 'false')
        SubElement(resp, f'{_F}tabs').text = str(result['tabs'])
        return self._str(env)

    def _op_DeleteSession(self, params):
        ok = self.bridge.delete_session(int(self._req(params, 'session_id')))
        env, resp = self._resp('DeleteSession')
        SubElement(resp, f'{_F}success').text = 'true' if ok else 'false'
        return self._str(env)

    # ------------------------------------------------------------------
    # Analysis profile operations
    # ------------------------------------------------------------------

    def _op_ListAnalysisProfiles(self, _params):
        env, resp = self._resp('ListAnalysisProfiles')
        for prof in self.bridge.list_analysis_profiles():
            self._fields(resp, 'profile', {
                'profile_id': prof['profile_id'],
                'name': prof['name'],
                'is_default': prof['is_default'],
                'created_at': prof['created_at'],
                'created_by': prof['created_by'],
            })
        return self._str(env)

    def _op_GetAnalysisProfile(self, params):
        data = self.bridge.get_analysis_profile(
            profile_id=(params or {}).get('profile_id'),
            name=(params or {}).get('name'),
        )
        env, resp = self._resp('GetAnalysisProfile')
        prof_el = SubElement(resp, f'{_F}profile')
        for k in ('profile_id', 'name', 'is_default',
                  'created_at', 'created_by'):
            val = data[k]
            SubElement(prof_el, f'{_F}{k}').text = (
                'true' if val is True
                else 'false' if val is False
                else str(val))
        self._fields(prof_el, 'params', data['params'])
        return self._str(env)

    def _op_SaveAnalysisProfile(self, params):
        self._req(params, 'name')
        res = self.bridge.save_analysis_profile(params)
        env, resp = self._resp('SaveAnalysisProfile')
        SubElement(resp, f'{_F}status').text = str(res['status'])
        SubElement(resp, f'{_F}saved').text = (
            'true' if res['saved'] else 'false')
        SubElement(resp, f'{_F}conflict').text = (
            'true' if res['conflict'] else 'false')
        SubElement(resp, f'{_F}name').text = str(res['name'])
        if res.get('profile_id') is not None:
            SubElement(resp, f'{_F}profile_id').text = str(res['profile_id'])
        if res.get('existing_profile_id') is not None:
            SubElement(resp, f'{_F}existing_profile_id').text = str(
                res['existing_profile_id'])
        if res.get('supersedes_id') is not None:
            SubElement(resp, f'{_F}supersedes_id').text = str(
                res['supersedes_id'])
        SubElement(resp, f'{_F}overwritten').text = (
            'true' if res['overwritten'] else 'false')
        if res.get('message'):
            SubElement(resp, f'{_F}message').text = str(res['message'])
        return self._str(env)

    def _op_ApplyAnalysisProfile(self, params):
        sid = int(self._req(params, 'session_id'))
        res = self.bridge.apply_analysis_profile(
            sid,
            profile_id=(params or {}).get('profile_id'),
            name=(params or {}).get('name'),
        )
        env, resp = self._resp('ApplyAnalysisProfile')
        SubElement(resp, f'{_F}success').text = (
            'true' if res['success'] else 'false')
        SubElement(resp, f'{_F}profile_name').text = str(res['profile_name'])
        self._fields(resp, 'params', res['params'])
        return self._str(env)

    # ------------------------------------------------------------------
    # Frequency tables and reference profiles
    # ------------------------------------------------------------------

    def _op_ImportFreqTable(self, params):
        name = self.bridge.import_freq_table(
            params.get('file_name') or 'table.csv',
            self._req(params, 'content_b64'),
            params.get('table_name') or '',
        )
        env, resp = self._resp('ImportFreqTable')
        SubElement(resp, f'{_F}table_name').text = name
        return self._str(env)

    def _op_ListFreqTables(self, _params):
        env, resp = self._resp('ListFreqTables')
        for name in self.bridge.list_freq_tables():
            SubElement(resp, f'{_F}table_name').text = name
        return self._str(env)

    def _op_ListRefProfiles(self, params):
        env, resp = self._resp('ListRefProfiles')
        database = (params or {}).get('database') or ''
        for p in self.bridge.list_ref_profiles(database):
            self._fields(resp, 'profile', p)
        return self._str(env)

    def _op_ImportRefProfile(self, params):
        xml_b64 = self._req(params, 'xml_b64')
        database = params.get('database') or ''
        role = params.get('role') or ''
        ids = self.bridge.import_ref_profile(xml_b64, database, role)
        env, resp = self._resp('ImportRefProfile')
        for pid in ids:
            SubElement(resp, f'{_F}profile_id').text = str(pid)
        return self._str(env)

    def _op_ExportIdentityPDF(self, params):
        pdf_b64 = self.bridge.export_identity_pdf(params)
        env, resp = self._resp('ExportIdentityPDF')
        SubElement(resp, f'{_F}pdf_b64').text = pdf_b64
        return self._str(env)

    def _op_ExportKinshipPDF(self, params):
        pdf_b64 = self.bridge.export_kinship_pdf(params)
        env, resp = self._resp('ExportKinshipPDF')
        SubElement(resp, f'{_F}pdf_b64').text = pdf_b64
        return self._str(env)

    def _op_CompareIdentity(self, params):
        result = self.bridge.compare_identity(params)
        env, resp = self._resp('CompareIdentity')
        res_el = SubElement(resp, f'{_F}result')
        self._comparison_result_to_xml(res_el, result)
        return self._str(env)

    def _op_CompareKinship(self, params):
        result = self.bridge.compare_kinship(params)
        env, resp = self._resp('CompareKinship')
        res_el = SubElement(resp, f'{_F}result')
        self._comparison_result_to_xml(res_el, result)
        return self._str(env)

    def _op_StoreRefProfile(self, params):
        pid = self.bridge.store_ref_profile(params)
        env, resp = self._resp('StoreRefProfile')
        SubElement(resp, f'{_F}profile_id').text = str(pid)
        return self._str(env)

    def _op_SearchProfiles(self, params):
        results = self.bridge.search_profiles_soap(params)
        env, resp = self._resp('SearchProfiles')
        for r in results:
            match_el = SubElement(resp, f'{_F}match')
            SubElement(match_el, f'{_F}profile_id').text = str(r['id'])
            SubElement(match_el, f'{_F}name').text = r['name']
            SubElement(match_el, f'{_F}role').text = r['role']
            SubElement(match_el, f'{_F}matched').text = str(r['matched'])
            SubElement(match_el, f'{_F}common').text = str(r['common'])
            status = 'exact' if r['matched'] == r['common'] else 'partial'
            SubElement(match_el, f'{_F}status').text = status
            if r.get('database'):
                SubElement(match_el, f'{_F}database').text = r['database']
        return self._str(env)

    def _op_GetRefProfile(self, params):
        pid = int(self._req(params, 'profile_id'))
        database = params.get('database') or ''
        data = self.bridge.get_ref_profile(pid, database)
        env, resp = self._resp('GetRefProfile')
        prof_el = SubElement(resp, f'{_F}profile')
        for k in ('id', 'name', 'role', 'notes', 'created_at'):
            SubElement(prof_el, f'{_F}{k}').text = str(data[k])
        for call in data['calls']:
            call_el = SubElement(prof_el, f'{_F}allele_call')
            SubElement(call_el, f'{_F}marker').text = call['marker']
            SubElement(call_el, f'{_F}allele1').text = call['allele1']
            SubElement(call_el, f'{_F}allele2').text = call['allele2']
        return self._str(env)

    def _op_UpdateRefProfile(self, params):
        profile_id = int(self._req(params, 'profile_id'))
        database = params.get('database') or ''
        new_id = self.bridge.update_ref_profile(profile_id, params, database)
        env, resp = self._resp('UpdateRefProfile')
        SubElement(resp, f'{_F}new_profile_id').text = str(new_id)
        return self._str(env)

    def _op_DeleteRefProfile(self, params):
        pid = int(self._req(params, 'profile_id'))
        database = params.get('database') or ''
        ok = self.bridge.delete_ref_profile(pid, database)
        env, resp = self._resp('DeleteRefProfile')
        SubElement(resp, f'{_F}success').text = 'true' if ok else 'false'
        return self._str(env)

    @staticmethod
    def _comparison_result_to_xml(resp, result):
        SubElement(resp, f'{_F}combined_stat').text = str(result.combined_stat)
        SubElement(resp, f'{_F}log10_stat').text = str(result.log10_stat)
        SubElement(resp, f'{_F}verbal_scale').text = result.verbal_scale
        SubElement(resp, f'{_F}n_loci').text = str(result.n_loci)
        SubElement(resp, f'{_F}n_excluded').text = str(result.n_excluded)
        SubElement(resp, f'{_F}n_only_q').text = str(result.n_only_q)
        SubElement(resp, f'{_F}n_only_r').text = str(result.n_only_r)
        for locus in result.loci:
            loc = SubElement(resp, f'{_F}locus')
            SubElement(loc, f'{_F}marker').text = locus.marker
            SubElement(loc, f'{_F}alleles_q').text = '/'.join(
                str(a) for a in locus.alleles_q if a is not None)
            SubElement(loc, f'{_F}alleles_r').text = '/'.join(
                str(a) for a in locus.alleles_r if a is not None)
            SubElement(loc, f'{_F}freq_a1').text = f'{locus.freq_a1:.6f}'
            SubElement(loc, f'{_F}freq_a2').text = (
                f'{locus.freq_a2:.6f}' if locus.freq_a2 is not None else '')
            SubElement(loc, f'{_F}locus_stat').text = (
                f'{locus.locus_stat:.6f}' if locus.included else '')
            SubElement(loc, f'{_F}included').text = (
                'true' if locus.included else 'false')
            SubElement(loc, f'{_F}note').text = locus.note


class _SOAPHTTPServer(ThreadingHTTPServer):
    allow_reuse_address = True
    daemon_threads = True


class SOAPServerThread(Thread):
    def __init__(self, bridge, host='127.0.0.1', port=8742, token=None,
                 request_timeout=30):
        super().__init__(daemon=True, name='SOAPServerThread')
        self._bridge = bridge
        self._host = host
        self._port = port
        self._token = token or None
        self._request_timeout = request_timeout
        self._lock = Lock()
        self._stop_requested = Event()
        self._ready = Event()
        self._start_error = None
        self._server = None
        wsdl_path = join(dirname(__file__), 'soap_service.wsdl')
        with open(wsdl_path, 'rb') as f:
            self._wsdl = f.read()

    @property
    def server_address(self):
        with self._lock:
            return (self._server.server_address
                    if self._server is not None else None)

    def wait_ready(self, timeout=5.0) -> bool:
        if not self._ready.wait(timeout):
            return False
        if self._start_error is not None:
            raise self._start_error
        return self._server is not None

    def run(self):
        handler_cls = type(
            '_BoundSOAPHandler',
            (_SOAPHandler,),
            {
                'bridge': self._bridge,
                'token': self._token,
                'wsdl': self._wsdl,
                'timeout': self._request_timeout,
            },
        )
        srv = None
        try:
            with self._lock:
                if self._stop_requested.is_set():
                    self._ready.set()
                    return
                srv = _SOAPHTTPServer((self._host, self._port), handler_cls)
                self._server = srv
            self._ready.set()
            srv.serve_forever(poll_interval=0.1)
        except Exception as exc:
            self._start_error = exc
            self._ready.set()
        finally:
            with self._lock:
                if self._server is srv:
                    self._server = None
            if srv is not None:
                try:
                    srv.server_close()
                except Exception:
                    pass

    def stop(self, timeout=5.0):
        self._stop_requested.set()
        if self.ident is not None:
            self._ready.wait(timeout)
        with self._lock:
            srv = self._server
        if srv is not None:
            srv.shutdown()
            srv.server_close()
        if self.ident is not None and current_thread() is not self:
            self.join(timeout=timeout)
