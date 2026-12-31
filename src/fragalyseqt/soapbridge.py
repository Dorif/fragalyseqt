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

from __future__ import annotations
from threading import RLock, Event
from base64 import b64decode
from csv import writer as csv_writer
from datetime import datetime
from io import StringIO
from tempfile import NamedTemporaryFile
from os import unlink
from os.path import splitext
from re import sub as _re_sub
from typing import Optional
from pyqtgraph.Qt.QtCore import QObject, QThread, Qt, Signal
from .setvar import set_graph_name


def _parse_bool(value, name: str) -> bool:
    if isinstance(value, bool):
        return value
    if isinstance(value, str):
        norm = value.strip().lower()
        if norm in ('true', '1'):
            return True
        if norm in ('false', '0'):
            return False
    raise ValueError(
        f'Invalid boolean value for {name}: {value!r} '
        '(expected true/false/1/0)')


def _opt_int(value, name: str):
    if value is None:
        return None
    if isinstance(value, str) and not value.strip():
        return None
    try:
        return int(value)
    except (TypeError, ValueError) as exc:
        raise ValueError(f'Invalid integer value for {name}: {value!r}') from exc


class SOAPBridge(QObject):
    # Thread-safe facade exposing FileState data to the SOAP server thread.

    # All operations that inspect or mutate Qt widgets or FileState instances
    # are marshalled onto the Qt main thread via a queued signal (executing
    # directly when already on the bridge's thread to avoid self-deadlock).
    # Pure database operations rely on the backend's internal RLock.

    _dispatch = Signal(object)

    def __init__(self, main_window, timeout=30):
        super().__init__()
        self._w = main_window
        self._timeout = timeout
        self._lock = RLock()
        self._closed = False
        self._pending_events = set()
        queued = (getattr(Qt, 'QueuedConnection', None)
                  or Qt.ConnectionType.QueuedConnection)
        self._dispatch.connect(self._execute, queued)

    def _execute(self, func):
        func()

    def set_timeout(self, seconds):
        with self._lock:
            self._timeout = seconds

    def shutdown(self):
        """Reject new cross-thread calls and wake any waiting HTTP workers."""
        with self._lock:
            self._closed = True
            pending = list(self._pending_events)
        for ev in pending:
            ev.set()

    def reopen(self):
        """Allow cross-thread calls again after a server restart."""
        with self._lock:
            self._closed = False

    def _run_in_main_thread(self, func):
        if QThread.currentThread() == self.thread():
            with self._lock:
                if self._closed:
                    raise RuntimeError('SOAP bridge is shutting down')
            return func()
        result = [None]
        error = [None]
        completed = [False]
        done = Event()

        with self._lock:
            if self._closed:
                raise RuntimeError('SOAP bridge is shutting down')
            timeout = self._timeout
            self._pending_events.add(done)

        def wrapped():
            try:
                with self._lock:
                    if self._closed:
                        error[0] = RuntimeError(
                            'SOAP bridge is shutting down')
                        return
                result[0] = func()
                completed[0] = True
            except Exception as exc:
                error[0] = exc
            finally:
                done.set()

        try:
            self._dispatch.emit(wrapped)
            if not done.wait(timeout):
                raise TimeoutError(
                    'Qt main thread did not respond within timeout')
            if error[0] is not None:
                raise error[0]
            if not completed[0]:
                raise RuntimeError('SOAP bridge is shutting down')
            return result[0]
        finally:
            with self._lock:
                self._pending_events.discard(done)

    # ------------------------------------------------------------------
    # Read operations — Qt/FileState reads marshalled to Qt main thread
    # ------------------------------------------------------------------

    def _get_state(self, session_id):
        idx = _opt_int(session_id, 'session_id')
        if idx is None or idx < 0 or idx >= len(self._w.file_states):
            raise IndexError(f'session_id out of range: {session_id}')
        return idx, self._w.file_states[idx]

    def get_session_list(self):
        from .localize import localizefq
        _msg = {}
        localizefq(_msg)
        no_panel = _msg.get('nopanel', 'No panel')

        def _do():
            result = []
            for i, s in enumerate(self._w.file_states):
                panel_name = s.panel_combo.currentText()
                result.append({
                    'session_id': i,
                    'file_name': self._w.file_tab.tabText(i),
                    'instrument': set_graph_name(s.abif_raw),
                    'dye_count': len(s.dyerange),
                    'has_sizing': len(s.peaksizes) > 0,
                    'has_panel': bool(s.panel_data and panel_name != no_panel),
                    'panel_name': panel_name,
                })
            return result

        return self._run_in_main_thread(_do)

    def get_peak_table(self, session_id):
        def _do():
            _, s = self._get_state(session_id)
            peaks = []
            for i in range(len(s.peakchannels)):
                ch = int(s.peakchannels[i])
                dye = s.Dye[ch - 1] if 0 < ch <= len(s.Dye) else str(ch)
                size_bp = (float(s.peaksizes[i])
                           if i < len(s.peaksizes) else float('nan'))
                allele = (s.peakalleles[i]
                          if i < len(s.peakalleles) else '')
                spu = (int(bool(s.peakspu[i]))
                       if i < len(s.peakspu) else 0)
                saturated = (bool(s.peaksaturated[i])
                             if i < len(s.peaksaturated) else False)
                peaks.append({
                    'channel': ch,
                    'dye_name': dye,
                    'position_dp': float(s.peakpositions[i]),
                    'size_bp': size_bp,
                    'height': float(s.peakheights[i]),
                    'fwhm': float(s.peakfwhms[i]),
                    'area': float(s.peakareas[i]),
                    'allele': allele,
                    'spu': spu,
                    'saturated': saturated,
                })
            return peaks

        return self._run_in_main_thread(_do)

    def get_analysis_params(self, session_id):
        def _do():
            _, s = self._get_state(session_id)
            return {
                'min_height': int(round(s.getheight.value())),
                'min_width': int(round(s.getwidth.value())),
                'min_prominence': int(round(s.getprominence.value())),
                'halfwindow_width': int(round(s.gethalfwin.value())),
                'peak_window': int(round(s.getpkwlen.value())),
                'baseline_correction': bool(s.bcd.isChecked()),
                'size_standard': s.ILS.currentText(),
                'sizing_method': s.SM.currentText(),
                'panel': s.panel_combo.currentText(),
                'allele_min_height': int(round(s.allele_min_height.value())),
                'homo_min_height': int(round(s.homo_min_height.value())),
                'size_call': bool(
                    s.sizecall.isChecked() or len(s.peaksizes) > 0),
            }

        return self._run_in_main_thread(_do)

    def export_csv(self, session_id):
        def _do():
            _, s = self._get_state(session_id)
            header, rows = self._w._build_csv_data(s)
            return list(header), [list(r) for r in rows]

        header, rows = self._run_in_main_thread(_do)
        buf = StringIO()
        w = csv_writer(buf)
        w.writerow(header)
        w.writerows(rows)
        return buf.getvalue()

    def export_ddem(self, params: dict) -> str:
        from .codisexport import (
            DDEM_LOCI_09,
            _allele_sort_key,
            build_ddem_xml,
            extract_loci,
            to_codis_locus,
        )
        from .refprofile import get_profile

        dest_lab = (params.get('dest_lab') or '').strip()
        source_lab = (params.get('source_lab') or '').strip()
        submit_user = (params.get('submit_user') or '').strip()
        submit_dt = ((params.get('submit_dt') or '').strip()
                     or datetime.now().strftime('%Y-%m-%dT%H:%M:%S'))
        batch_id = (params.get('batch_id') or '').strip()
        kit = params.get('kit') or ''

        raw_specs = params.get('specimen')
        if raw_specs is None:
            raise ValueError('At least one specimen is required')
        if isinstance(raw_specs, dict):
            spec_list = [raw_specs]
        elif isinstance(raw_specs, list):
            spec_list = raw_specs
        else:
            raise ValueError('Invalid specimen payload')

        rows = []
        for spec in spec_list:
            if not isinstance(spec, dict):
                raise ValueError(
                    'Each specimen must be a structured element')
            sid = _opt_int(spec.get('session_id'), 'session_id')
            pid = _opt_int(spec.get('profile_id'), 'profile_id')
            if (sid is None) == (pid is None):
                raise ValueError(
                    'Provide exactly one of session_id or profile_id '
                    'for each specimen')
            if sid is not None:
                def _read_session(session_id=sid):
                    idx, s = self._get_state(session_id)
                    loci = extract_loci(s, valid_loci=DDEM_LOCI_09)
                    name = splitext(self._w.file_tab.tabText(idx))[0]
                    return loci, name

                loci_map, default_spec_id = self._run_in_main_thread(
                    _read_session)
                default_cat = ''
            else:
                db = self._resolve_db_optional(spec.get('database'))
                prof = get_profile(db, pid)
                loci_map = {}
                for call in prof.calls:
                    loc = to_codis_locus(call.marker, DDEM_LOCI_09)
                    if loc is None:
                        continue
                    alleles = loci_map.setdefault(loc, [])
                    for val in (call.allele1, call.allele2):
                        if val and val not in alleles:
                            alleles.append(val)
                for loc, alleles in list(loci_map.items()):
                    loci_map[loc] = sorted(
                        alleles, key=_allele_sort_key)[:8]
                default_spec_id = prof.name
                default_cat = prof.role or ''

            reading_by = (spec.get('reading_by') or '').strip()
            reading_dt = (spec.get('reading_dt') or '').strip()
            if reading_by or reading_dt:
                loci_payload = [
                    {
                        'name': lname,
                        'alleles': alleles,
                        'reading_by': reading_by or submit_user,
                        'reading_dt': reading_dt or submit_dt,
                    }
                    for lname, alleles in loci_map.items()
                ]
            else:
                loci_payload = loci_map

            partial_raw = spec.get('partial')
            if partial_raw is None or (
                    isinstance(partial_raw, str)
                    and not partial_raw.strip()):
                partial = None
            else:
                partial = _parse_bool(partial_raw, 'partial')

            rows.append({
                'specimen_id': ((spec.get('specimen_id') or '').strip()
                                or default_spec_id),
                'category': ((spec.get('category') or '').strip()
                             or default_cat),
                'comment': (spec.get('comment') or '').strip(),
                'case_id': (spec.get('case_id') or '').strip(),
                'source_id': (spec.get('source_id') or '').strip(),
                'partial': partial,
                'loci': loci_payload,
            })

        return build_ddem_xml(
            rows,
            dest_lab=dest_lab,
            source_lab=source_lab,
            submit_user=submit_user,
            submit_dt=submit_dt,
            batch_id=batch_id,
            kit=kit,
        )

    def get_raw_signal(self, session_id, channel):
        def _do():
            _, s = self._get_state(session_id)
            if not s.ch or channel < 1 or channel > len(s.ch):
                return []
            return list(s.ch[channel - 1])

        return self._run_in_main_thread(_do)

    # ------------------------------------------------------------------
    # Write operations — dispatched to Qt main thread
    # ------------------------------------------------------------------

    def submit_file(self, file_name, content_b64):
        if not file_name or not str(file_name).strip():
            raise ValueError('file_name is required')
        if not content_b64:
            raise ValueError('content_b64 is required')
        content = b64decode(content_b64)
        suffix = splitext(file_name)[1] or '.fsa'

        def _do():
            with NamedTemporaryFile(suffix=suffix, delete=False) as f:
                f.write(content)
                tmp_path = f.name
            try:
                return self._w._load_file(tmp_path, tab_name=file_name)
            finally:
                try:
                    unlink(tmp_path)
                except OSError:
                    pass

        return self._run_in_main_thread(_do)

    def set_analysis_params(self, session_id, params):
        if not isinstance(params, dict):
            raise ValueError('params must be a mapping')

        def _do():
            _, s = self._get_state(session_id)
            if s.readonly:
                raise ValueError(
                    'Cannot modify parameters of a read-only session')
            int_specs = [
                (s.getheight, 'min_height', 1, 64000),
                (s.getwidth, 'min_width', 1, 16000),
                (s.getprominence, 'min_prominence', 1, 64000),
                (s.gethalfwin, 'halfwindow_width', 1, 1000),
                (s.getpkwlen, 'peak_window', 1, 4000),
                (s.allele_min_height, 'allele_min_height', 1, 64000),
                (s.homo_min_height, 'homo_min_height', 0, 64000),
            ]
            parsed_ints = []
            for widget, key, lo, hi in int_specs:
                if key in params:
                    val = _opt_int(params[key], key)
                    if val is None or val < lo or val > hi:
                        raise ValueError(
                            f'{key} must be an integer between {lo} and {hi}')
                    parsed_ints.append((widget, val))

            parsed_bcd = None
            if 'baseline_correction' in params:
                parsed_bcd = _parse_bool(
                    params['baseline_correction'], 'baseline_correction')

            parsed_size_call = None
            if 'size_call' in params:
                parsed_size_call = _parse_bool(
                    params['size_call'], 'size_call')

            parsed_combos = []
            for widget, key in ((s.ILS, 'size_standard'),
                                (s.SM, 'sizing_method'),
                                (s.panel_combo, 'panel')):
                if key in params:
                    val = params[key]
                    if val is None or widget.findText(str(val)) < 0:
                        raise ValueError(f'Unknown {key}: {val!r}')
                    parsed_combos.append((widget, str(val)))

            for widget, val in parsed_ints:
                widget.blockSignals(True)
                widget.setValue(val)
                widget.blockSignals(False)
            if parsed_bcd is not None:
                s.bcd.blockSignals(True)
                s.bcd.setChecked(parsed_bcd)
                s.bcd.blockSignals(False)
                s.do_BCD = parsed_bcd
            for widget, val in parsed_combos:
                widget.blockSignals(True)
                widget.setCurrentText(val)
                widget.blockSignals(False)

            if parsed_size_call is not None:
                want_sizing = parsed_size_call
            else:
                want_sizing = bool(
                    s.sizecall.isChecked() or len(s.peaksizes) > 0)
            s.sizecall.blockSignals(True)
            s.sizecall.setChecked(want_sizing)
            s.sizecall.blockSignals(False)

            self._w.reanalyse(s, explicit_sizecall=True)
            return True

        return self._run_in_main_thread(_do)

    def trigger_reanalysis(self, session_id):
        def _do():
            _, s = self._get_state(session_id)
            if s.readonly:
                raise ValueError('Cannot reanalyse a read-only session')
            self._w.reanalyse(s)
            return True
        return self._run_in_main_thread(_do)

    def trigger_batch_process(self, session_id):
        def _do():
            idx, _ = self._get_state(session_id)
            orig = self._w.file_tab.currentIndex()
            self._w.file_tab.setCurrentIndex(idx)
            try:
                self._w.process_whole_batch()
            finally:
                self._w.file_tab.setCurrentIndex(orig)
            return True
        return self._run_in_main_thread(_do)

    def close_session(self, session_id):
        def _do():
            idx, _ = self._get_state(session_id)
            self._w.file_tab.setCurrentIndex(idx)
            self._w._close_tab_action()
            return True
        return self._run_in_main_thread(_do)

    # ------------------------------------------------------------------
    # Panel operations
    # ------------------------------------------------------------------

    def list_panels(self) -> list:
        # Return names of all panels currently in the library.
        from .panelparser import load_panel_library
        from .fragalyseqt import _PANEL_LIBRARY
        return list(load_panel_library(_PANEL_LIBRARY).keys())

    def import_panel(self, panels_name: str, panels_b64: str,
                     bins_name: str = '', bins_b64: str = '',
                     stutter_name: str = '', stutter_b64: str = '') -> list:
        # Import a panel into the library. Returns list of imported names.
        def _do():
            tmpfiles = []
            try:
                def _write_tmp(name, b64):
                    suffix = splitext(name)[1] or '.txt'
                    with NamedTemporaryFile(suffix=suffix, delete=False) as f:
                        f.write(b64decode(b64))
                        tmpfiles.append(f.name)
                        return f.name
                panels_path = _write_tmp(panels_name, panels_b64)
                bins_path = _write_tmp(bins_name, bins_b64) if bins_b64 else ''
                stutter_path = (
                    _write_tmp(stutter_name, stutter_b64)
                    if stutter_b64 else ''
                )
                return self._w._do_import_panel(
                    panels_path, bins_path, stutter_path)
            finally:
                for f in tmpfiles:
                    try:
                        unlink(f)
                    except OSError:
                        pass

        return self._run_in_main_thread(_do)

    # ------------------------------------------------------------------
    # Database operations
    # ------------------------------------------------------------------

    def save_session(self, name: str) -> int:
        clean_name = (name or '').strip()
        if not clean_name:
            raise ValueError('name is required')

        def _do():
            return self._w._do_save_session(clean_name)
        return self._run_in_main_thread(_do)

    def list_sessions(self) -> list:
        return self._w._get_db().get_session_list()

    def open_session(self, session_id: int) -> dict:
        from .database import verify_session
        db = self._w._get_db()
        statuses = verify_session(db, session_id)
        readonly = not all(st.status == 'ok' for st in statuses)

        def _do():
            return self._w._do_open_session(session_id, readonly=readonly)
        return self._run_in_main_thread(_do)

    def delete_session(self, session_id: int) -> bool:
        def _do():
            self._w._get_db().hide_session(session_id)
            return True
        return self._run_in_main_thread(_do)

    # ------------------------------------------------------------------
    # Analysis profile operations
    # ------------------------------------------------------------------

    @staticmethod
    def _no_panel_label() -> str:
        from .localize import localizefq
        msg = {}
        localizefq(msg)
        return msg.get('nopanel', 'No panel loaded')

    def _state_params_for_profile(self, state) -> dict:
        no_panel = self._no_panel_label()
        panel_name = state.panel_combo.currentText()
        if panel_name == no_panel:
            panel_name = ''
        return {
            'min_height': int(round(state.getheight.value())),
            'min_width': int(round(state.getwidth.value())),
            'min_prominence': int(round(state.getprominence.value())),
            'halfwindow_width': int(round(state.gethalfwin.value())),
            'peak_window': int(round(state.getpkwlen.value())),
            'baseline_correction': bool(state.bcd.isChecked()),
            'size_standard': state.ILS.currentText(),
            'sizing_method': state.SM.currentText(),
            'panel': panel_name,
            'allele_min_height': int(round(state.allele_min_height.value())),
            'homo_min_height': int(round(state.homo_min_height.value())),
            'size_call': bool(
                state.sizecall.isChecked() or len(state.peaksizes) > 0),
        }

    def list_analysis_profiles(self) -> list:
        from .analysisprofiles import DEFAULT_PROFILE_NAME
        rows = self._w._get_db().get_analysis_profile_list()
        result = [{
            'profile_id': 0,
            'name': DEFAULT_PROFILE_NAME,
            'is_default': True,
            'created_at': '',
            'created_by': 'system',
        }]
        for r in rows:
            result.append({
                'profile_id': r['id'],
                'name': r['name'],
                'is_default': False,
                'created_at': r['created_at'],
                'created_by': r['created_by'],
            })
        return result

    def get_analysis_profile(self, profile_id=None, name=None) -> dict:
        from .analysisprofiles import (
            DEFAULT_ANALYSIS_PARAMS,
            DEFAULT_PROFILE_NAME,
            params_from_row,
        )
        pid = _opt_int(profile_id, 'profile_id')
        clean_name = (name or '').strip()
        if (pid is None) == (not clean_name):
            raise ValueError('Provide exactly one of profile_id or name')
        if pid == 0 or (
            clean_name
            and clean_name.casefold() == DEFAULT_PROFILE_NAME.casefold()
        ):
            return {
                'profile_id': 0,
                'name': DEFAULT_PROFILE_NAME,
                'is_default': True,
                'created_at': '',
                'created_by': 'system',
                'params': dict(DEFAULT_ANALYSIS_PARAMS),
            }
        db = self._w._get_db()
        if pid is not None:
            if pid < 0:
                raise ValueError(f'Invalid profile_id: {profile_id}')
            row = db.get_analysis_profile(pid)
        else:
            row = db.find_analysis_profile_by_name(clean_name)
            if row is None:
                raise KeyError(
                    f'Analysis profile not found: {clean_name}')
        return {
            'profile_id': row['id'],
            'name': row['name'],
            'is_default': False,
            'created_at': row['created_at'],
            'created_by': row['created_by'],
            'params': params_from_row(row),
        }

    def save_analysis_profile(self, payload: dict) -> dict:
        import getpass
        from .analysisprofiles import (
            AnalysisProfileConflict,
            save_analysis_profile as _save_profile,
        )
        if not isinstance(payload, dict):
            raise ValueError('payload must be a mapping')
        name = payload.get('name')
        sid = _opt_int(payload.get('session_id'), 'session_id')
        explicit_params = payload.get('params')
        if sid is None and explicit_params is None:
            raise ValueError('Provide session_id or params')
        if explicit_params is not None and not isinstance(
                explicit_params, dict):
            raise ValueError('params must be a mapping')
        ow_raw = payload.get('overwrite')
        if ow_raw is None or (isinstance(ow_raw, str) and not ow_raw.strip()):
            overwrite = False
        else:
            overwrite = _parse_bool(ow_raw, 'overwrite')
        nn_raw = payload.get('new_name')
        new_name = (
            str(nn_raw)
            if nn_raw is not None and str(nn_raw).strip() != ''
            else None
        )
        created_by = (payload.get('created_by') or '').strip()
        if not created_by:
            created_by = getpass.getuser()

        def _do():
            merged = {}
            if sid is not None:
                _, s = self._get_state(sid)
                merged = self._state_params_for_profile(s)
            if explicit_params is not None:
                merged.update(explicit_params)
            no_panel = self._no_panel_label()
            if merged.get('panel') == no_panel:
                merged['panel'] = ''
            db = self._w._get_db()
            try:
                res = _save_profile(
                    db,
                    name,
                    merged,
                    created_by=created_by,
                    overwrite=overwrite,
                    new_name=new_name,
                )
            except AnalysisProfileConflict as exc:
                return {
                    'status': 'conflict',
                    'saved': False,
                    'conflict': True,
                    'profile_id': None,
                    'existing_profile_id': exc.profile_id,
                    'supersedes_id': None,
                    'overwritten': False,
                    'name': exc.name,
                    'message': str(exc),
                }
            if hasattr(self._w, '_refresh_analysis_profile_combos'):
                self._w._refresh_analysis_profile_combos()
            return {
                'status': 'saved',
                'saved': True,
                'conflict': False,
                'profile_id': res['profile_id'],
                'existing_profile_id': None,
                'supersedes_id': res['supersedes_id'],
                'overwritten': res['overwritten'],
                'name': res['name'],
                'message': '',
            }

        return self._run_in_main_thread(_do)

    def apply_analysis_profile(self, session_id, profile_id=None,
                               name=None) -> dict:
        prof = self.get_analysis_profile(profile_id=profile_id, name=name)
        no_panel = self._no_panel_label()
        apply_params = dict(prof['params'])
        if not apply_params.get('panel'):
            apply_params['panel'] = no_panel

        def _do():
            _, s = self._get_state(session_id)
            if s.readonly:
                raise ValueError(
                    'Cannot modify parameters of a read-only session')
            if hasattr(self._w, '_apply_analysis_profile_to_state'):
                self._w._apply_analysis_profile_to_state(
                    s, apply_params, profile_name=prof['name'], strict=True)
            else:
                self._apply_params_direct(s, apply_params)
            return {
                'success': True,
                'profile_name': prof['name'],
                'params': self.get_analysis_params(session_id),
            }

        return self._run_in_main_thread(_do)

    def _apply_params_direct(self, s, params: dict) -> None:
        int_specs = [
            (s.getheight, 'min_height', 1, 64000),
            (s.getwidth, 'min_width', 1, 16000),
            (s.getprominence, 'min_prominence', 1, 64000),
            (s.gethalfwin, 'halfwindow_width', 1, 1000),
            (s.getpkwlen, 'peak_window', 1, 4000),
            (s.allele_min_height, 'allele_min_height', 1, 64000),
            (s.homo_min_height, 'homo_min_height', 0, 64000),
        ]
        parsed_ints = []
        for widget, key, lo, hi in int_specs:
            val = _opt_int(params[key], key)
            if val is None or val < lo or val > hi:
                raise ValueError(
                    f'{key} must be an integer between {lo} and {hi}')
            parsed_ints.append((widget, val))
        parsed_combos = []
        for widget, key in ((s.ILS, 'size_standard'),
                            (s.SM, 'sizing_method'),
                            (s.panel_combo, 'panel')):
            val = params[key]
            if val is None or widget.findText(str(val)) < 0:
                raise ValueError(f'Unknown {key}: {val!r}')
            parsed_combos.append((widget, str(val)))
        for widget, val in parsed_ints:
            widget.blockSignals(True)
            widget.setValue(val)
            widget.blockSignals(False)
        bcd = bool(params['baseline_correction'])
        s.bcd.blockSignals(True)
        s.bcd.setChecked(bcd)
        s.bcd.blockSignals(False)
        s.do_BCD = bcd
        for widget, val in parsed_combos:
            widget.blockSignals(True)
            widget.setCurrentText(val)
            widget.blockSignals(False)
        s.sizecall.blockSignals(True)
        s.sizecall.setChecked(bool(params['size_call']))
        s.sizecall.blockSignals(False)
        self._w.reanalyse(s, explicit_sizecall=True)

    # ------------------------------------------------------------------
    # Frequency table and reference profile operations
    # ------------------------------------------------------------------

    def _load_freq_table_by_name(self, name: str):
        from os import listdir
        from os.path import isdir, join
        from .fragalyseqt import _FREQTABLES_DIR
        from .freqdb import load_freq_table
        if isdir(_FREQTABLES_DIR):
            for fname in listdir(_FREQTABLES_DIR):
                if fname.endswith('.json'):
                    t = load_freq_table(join(_FREQTABLES_DIR, fname))
                    if t.name == name:
                        return t
        raise ValueError(f'Frequency table not found: {name!r}')

    def _get_calls_soap(self, session_id=None, profile_id=None,
                        database=None):
        from .comparison import allele_calls_from_state
        from .refprofile import get_profile
        sid = _opt_int(session_id, 'session_id')
        pid = _opt_int(profile_id, 'profile_id')
        if sid is not None:
            def _read_calls():
                _, state = self._get_state(sid)
                return allele_calls_from_state(state)

            return self._run_in_main_thread(_read_calls)
        if pid is not None:
            db = self._resolve_db_optional(database)
            return get_profile(db, pid).calls
        raise ValueError('Provide session_id or profile_id')

    def list_freq_tables(self) -> list:
        from os import listdir
        from os.path import isdir, join
        from .fragalyseqt import _FREQTABLES_DIR
        from .freqdb import load_freq_table
        names = []
        if not isdir(_FREQTABLES_DIR):
            return names
        for fname in sorted(listdir(_FREQTABLES_DIR)):
            if fname.endswith('.json'):
                try:
                    t = load_freq_table(join(_FREQTABLES_DIR, fname))
                    names.append(t.name)
                except Exception:
                    pass
        return names

    def list_ref_profiles(self, database: str = '') -> list:
        db = self._resolve_db_optional(database)
        db_name = (database or '').strip().lower() or 'refprofiles'
        result = []
        for p in db.list_reference_profiles():
            alleles = db.get_reference_alleles(p['id'])
            result.append({
                'id': p['id'],
                'name': p['name'],
                'role': p['role'] or '',
                'n_loci': len(alleles),
                'database': db_name,
            })
        return result

    def import_freq_table(self, file_name: str, content_b64: str,
                          table_name: str) -> str:
        from os.path import splitext, join
        from .freqdb import import_freq_csv, import_freq_fam, save_freq_table
        from .fragalyseqt import _FREQTABLES_DIR

        clean_name = (table_name or '').strip()
        if not clean_name:
            raise ValueError('table_name is required')
        if not content_b64:
            raise ValueError('content_b64 is required')
        content = b64decode(content_b64)
        suffix = splitext(file_name or '')[1] or '.csv'
        with NamedTemporaryFile(suffix=suffix, delete=False) as f:
            f.write(content)
            tmp = f.name
        try:
            if suffix.lower() == '.fam':
                t = import_freq_fam(tmp, clean_name)
            else:
                t = import_freq_csv(tmp, clean_name, '', '')
        finally:
            try:
                unlink(tmp)
            except OSError:
                pass

        safe_stem = _re_sub(r'[^\w.-]+', '_', clean_name).strip('._')
        if not safe_stem:
            raise ValueError(
                'table_name contains no valid filename characters')
        dest = join(_FREQTABLES_DIR, safe_stem + '.json')
        save_freq_table(t, dest)
        return t.name

    _VALID_DATABASES = ('casework', 'refprofiles')

    def _resolve_db(self, database: str):
        # Resolve the mandatory "database" parameter to a backend instance.
        # Raises ValueError when the value is missing or not recognised so
        # callers receive a clear error rather than silently writing to the
        # wrong store — important in forensic / medical contexts.
        if not database or not str(database).strip():
            raise ValueError(
                'database is required; must be one of: '
                + ', '.join(f'"{v}"' for v in self._VALID_DATABASES))
        db_key = str(database).strip().lower()
        if db_key == 'casework':
            return self._w._get_db()
        if db_key == 'refprofiles':
            return self._w._get_refdb()
        raise ValueError(
            f'Unknown database {database!r}; '
            'must be "casework" or "refprofiles".')

    def _resolve_db_optional(self, database: Optional[str] = None):
        if not database or not str(database).strip():
            return self._w._get_refdb()
        return self._resolve_db(database)

    def import_ref_profile(self, xml_b64: str, database: str,
                           role: str = '') -> list:
        db = self._resolve_db(database)
        if not xml_b64:
            raise ValueError('xml_b64 is required')
        content = b64decode(xml_b64)
        with NamedTemporaryFile(suffix='.xml', delete=False) as f:
            f.write(content)
            tmp = f.name
        try:
            from .refprofile import profiles_from_codis_xml, store_profile
            profiles = profiles_from_codis_xml(tmp)
        finally:
            try:
                unlink(tmp)
            except OSError:
                pass

        def _do():
            ids = []
            for p in profiles:
                if role:
                    p.role = role
                ids.append(store_profile(db, p))
            return ids

        return self._run_in_main_thread(_do)

    def _result_to_pdf_b64(self, result) -> str:
        from base64 import b64encode
        from tempfile import NamedTemporaryFile
        from .pdfreport import export_comparison_pdf

        def _do():
            with NamedTemporaryFile(suffix='.pdf', delete=False) as f:
                tmp = f.name
            try:
                export_comparison_pdf(result, tmp)
                with open(tmp, 'rb') as f:
                    return b64encode(f.read()).decode('ascii')
            finally:
                try:
                    unlink(tmp)
                except OSError:
                    pass

        return self._run_in_main_thread(_do)

    def _load_mutation_rate_table_by_name(self, name: str):
        from .fragalyseqt import _MUTATIONRATES_DIR
        from .freqdb import (list_mutation_rate_tables,
                             load_mutation_rate_table,
                             load_bundled_mutation_rates)
        for path in list_mutation_rate_tables(_MUTATIONRATES_DIR):
            t = load_mutation_rate_table(path)
            if t.name == name:
                return t
        bundled = load_bundled_mutation_rates()
        if bundled.name == name:
            return bundled
        raise ValueError(f'Mutation rate table not found: {name!r}')

    def compare_identity(self, params: dict):
        from .comparison import compare_identity
        calls_q = self._get_calls_soap(
            params.get('session_id_q'), params.get('profile_id_q'),
            params.get('database_q'))
        calls_r = self._get_calls_soap(
            params.get('session_id_r'), params.get('profile_id_r'),
            params.get('database_r'))
        table_name = (params.get('table_name') or '').strip()
        if not table_name:
            raise ValueError('table_name is required')
        table = self._load_freq_table_by_name(table_name)
        theta_raw = params.get('theta')
        theta = (float(theta_raw)
                 if theta_raw is not None and str(theta_raw).strip() != ''
                 else float(table.theta))
        theta_source = (params.get('theta_source') or '').strip()
        return compare_identity(
            calls_q, calls_r, table, theta, theta_source=theta_source)

    def export_identity_pdf(self, params: dict) -> str:
        return self._result_to_pdf_b64(self.compare_identity(params))

    def export_kinship_pdf(self, params: dict) -> str:
        return self._result_to_pdf_b64(self.compare_kinship(params))

    def compare_kinship(self, params: dict):
        from .comparison import compare_kinship
        from .forensicstats import RELATIONSHIPS
        from .freqdb import load_bundled_mutation_rates
        calls1 = self._get_calls_soap(
            params.get('session_id_q'), params.get('profile_id_q'),
            params.get('database_q'))
        calls2 = self._get_calls_soap(
            params.get('session_id_r'), params.get('profile_id_r'),
            params.get('database_r'))
        table_name = (params.get('table_name') or '').strip()
        if not table_name:
            raise ValueError('table_name is required')
        table = self._load_freq_table_by_name(table_name)
        theta_raw = params.get('theta')
        theta = (float(theta_raw)
                 if theta_raw is not None and str(theta_raw).strip() != ''
                 else float(table.theta))
        theta_source = (params.get('theta_source') or '').strip()
        rel_name = params.get('relationship') or 'Unrelated'
        if rel_name not in RELATIONSHIPS:
            raise ValueError(f'Unknown relationship: {rel_name!r}')
        alt_rel_name = (params.get('alt_relationship') or '').strip()
        if alt_rel_name:
            if alt_rel_name not in RELATIONSHIPS:
                raise ValueError(
                    f'Unknown alternative relationship: {alt_rel_name!r}')
            alt_rel = RELATIONSHIPS[alt_rel_name]
        else:
            alt_rel = None
        acct_raw = params.get('account_mutations')
        acct_mut = str(acct_raw).strip().lower() in ('1', 'true', 'yes')
        mut_table = None
        if acct_mut:
            mt_name = (params.get('mutation_table') or '').strip()
            if mt_name.lower() in ('none', 'math', 'smm'):
                mut_table = None
            elif mt_name:
                mut_table = self._load_mutation_rate_table_by_name(mt_name)
            else:
                mut_table = load_bundled_mutation_rates()
        fb_raw = params.get('allow_math_fallback')
        allow_fb = (True if fb_raw is None or str(fb_raw).strip() == ''
                    else str(fb_raw).strip().lower()
                    not in ('0', 'false', 'no'))
        return compare_kinship(
            calls1, calls2, table, RELATIONSHIPS[rel_name], theta,
            alt_rel=alt_rel,
            account_mutations=acct_mut,
            mutation_table=mut_table,
            allow_math_fallback=allow_fb,
            theta_source=theta_source,
        )

    def store_ref_profile(self, params: dict) -> int:
        from .refprofile import ReferenceProfile, store_profile
        db = self._resolve_db(params.get('database') or '')
        calls = self._get_calls_soap(
            params.get('session_id'), params.get('profile_id_q'),
            params.get('database_q'))
        name = (params.get('name') or '').strip()
        if not name:
            raise ValueError('name is required')
        role = params.get('role') or None
        notes = params.get('notes') or None
        profile = ReferenceProfile(
            name=name, role=role, notes=notes, calls=calls)

        def _do():
            return store_profile(db, profile)

        return self._run_in_main_thread(_do)

    def search_profiles_soap(self, params: dict) -> list:
        from .comparison import search_profiles
        calls = self._get_calls_soap(
            params.get('session_id'), params.get('profile_id_q'),
            params.get('database_q'))
        db_raw = params.get('database')
        db = self._resolve_db_optional(db_raw)
        db_name = (db_raw or '').strip().lower() or 'refprofiles'
        results = search_profiles(db, calls)
        for item in results:
            item['database'] = db_name
        return results

    def get_ref_profile(self, profile_id: int, database: str = '') -> dict:
        from .refprofile import get_profile
        db = self._resolve_db_optional(database)
        p = get_profile(db, profile_id)
        return {
            'id': p.id,
            'name': p.name,
            'role': p.role or '',
            'notes': p.notes or '',
            'created_at': p.created_at or '',
            'calls': [
                {'marker': c.marker,
                 'allele1': c.allele1,
                 'allele2': c.allele2 or ''}
                for c in p.calls
            ],
        }

    def update_ref_profile(self, profile_id: int, params: dict,
                           database: str = '') -> int:
        from .refprofile import update_profile
        db = self._resolve_db_optional(database)
        kwargs = {k: v for k, v in params.items()
                  if k in ('name', 'role', 'notes') and v is not None}

        def _do():
            return update_profile(db, profile_id, **kwargs)

        return self._run_in_main_thread(_do)

    def delete_ref_profile(self, profile_id: int, database: str = '') -> bool:
        from .refprofile import delete_profile
        db = self._resolve_db_optional(database)

        def _do():
            db.get_reference_profile(profile_id)
            delete_profile(db, profile_id)
            return True

        return self._run_in_main_thread(_do)
