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

"""Database, saved-session, analysis-profile, and SOAP lifecycle mixin."""

from os import makedirs
from os.path import basename
from threading import RLock

from numpy import around, array as nparray, isnan, nan
from scipy.interpolate import splev, splrep

from .analysisprofiles import (
    DEFAULT_ANALYSIS_PARAMS,
    DEFAULT_PROFILE_NAME,
    normalize_analysis_params,
    params_from_row,
    save_analysis_profile,
)
from .database import (
    AlleleCallRecord,
    AnalysisRunRecord,
    ChannelSignalRecord,
    DatabaseBackend,
    DyeChannelRecord,
    InstrumentFileRecord,
    PeakCallRecord,
    RefProfileBackend,
    SavedSessionRecord,
    SessionTabRecord,
    compress_signal,
    compute_hashes,
    decompress_signal,
    open_backend,
    verify_session,
)
from .filestate import FileState
from .setvar import set_graph_name


def _fq():
    """Return the main fragalyseqt module dynamically for monkeypatch parity."""
    from . import fragalyseqt
    return fragalyseqt


class SessionMixin:
    """Mixin for Ui_MainWindow: DBs, sessions, analysis profiles, SOAP."""

    # ------------------------------------------------------------------
    # Database / session helpers
    # ------------------------------------------------------------------

    def _get_db_lock(self):
        lock = getattr(self, '_db_lock', None)
        if lock is None:
            lock = RLock()
            self._db_lock = lock
        return lock

    def _get_db(self) -> DatabaseBackend:
        fq = _fq()
        with self._get_db_lock():
            if self._db is None:
                makedirs(fq._USER_DATA, exist_ok=True)
                self._db = open_backend({
                    'backend': 'sqlite',
                    'path': fq._CASEWORK_DB_PATH,
                })
            return self._db

    def _get_refdb(self) -> RefProfileBackend:
        fq = _fq()
        with self._get_db_lock():
            if self._refdb is None:
                makedirs(fq._USER_DATA, exist_ok=True)
                self._refdb = RefProfileBackend(fq._REFPROFILE_DB_PATH)
            return self._refdb

    def _profile_sources(self) -> list:
        """Every database that can hold reference profiles.

        Returns (source_key, label, db) triples in the same order the save
        dialog offers them, so profile listing, searching and comparison all
        see the same two databases under the same names.
        """
        fq = _fq()
        return [
            ('casework', fq.ifacemsg['save_profile_db_casework'],
             self._get_db()),
            ('refdb', fq.ifacemsg['save_profile_db_refprofiles'],
             self._get_refdb()),
        ]

    def _save_session(self):
        if not self.file_states:
            return
        fq = _fq()
        dlg = fq.SaveSessionDialog(parent=self)
        if not dlg.exec():
            return
        name = dlg.get_name()
        if not name:
            return
        self._do_save_session(name)

    def _do_save_session(self, name: str) -> int:
        # Save current open tabs to DB. Returns new session_id.
        import getpass
        created_by = getpass.getuser()
        db = self._get_db()
        existing = db.find_session_by_name(name)
        with db.transaction():
            session_id = db.store_session(SavedSessionRecord(
                created_by=created_by, name=name,
                supersedes_id=existing['id'] if existing else None,
            ))
            for tab_order, s in enumerate(self.file_states):
                if s.readonly and s.db_run_id is not None:
                    # Reuse existing run record — no need to re-hash
                    db.store_session_tab(SessionTabRecord(
                        session_id=session_id, tab_order=tab_order,
                        run_id=s.db_run_id,
                    ))
                    continue
                if not s.file_path:
                    continue
                hashes = compute_hashes(s.file_path)
                file_id = db.store_file(InstrumentFileRecord(
                    created_by=created_by, file_name=basename(s.file_path),
                    file_path=s.file_path, file_size=hashes['size'],
                    hash_md5=hashes['hash_md5'], hash_sha1=hashes['hash_sha1'],
                    hash_sha256=hashes['hash_sha256'],
                    hash_sha3_256=hashes['hash_sha3_256'],
                    instrument=set_graph_name(s.abif_raw),
                ))
                # Dye channels (only if not already stored for this file_id)
                existing_dyes = db.get_dye_channels(file_id)
                if not existing_dyes:
                    for i, dye_name in enumerate(s.Dye):
                        db.store_dye_channel(DyeChannelRecord(
                            file_id=file_id, channel=i + 1, dye_name=dye_name,
                        ))
                # Channel signals (only if not already stored)
                if not db.get_channel_signals(file_id) and s.ch:
                    for i, signal in enumerate(s.ch):
                        if len(signal):
                            db.store_channel_signal(ChannelSignalRecord(
                                file_id=file_id,
                                channel=i + 1,
                                signal=compress_signal(signal),
                            ))
                run_id = db.store_analysis_run(AnalysisRunRecord(
                    file_id=file_id, created_by=created_by,
                    min_height=s.getheight.value(),
                    min_prominence=s.getprominence.value(),
                    min_width=s.getwidth.value(),
                    halfwindow_width=s.gethalfwin.value(),
                    peak_window=s.getpkwlen.value(),
                    baseline_correction=s.do_BCD,
                    sizing_method=s.SM.currentText(),
                    size_standard=s.ILS.currentText(),
                    panel=s.panel_combo.currentText(),
                    supersedes_id=s.db_run_id,
                ))
                s.db_run_id = run_id
                # Peaks
                n = len(s.peakchannels)
                for i in range(n):
                    ch = int(s.peakchannels[i])
                    dye = s.Dye[ch - 1] if 0 < ch <= len(s.Dye) else str(ch)
                    bp = float(s.peaksizes[i]) if len(s.peaksizes) > 0 else None
                    allele_full = s.peakalleles[i] if s.peakalleles else ''
                    is_ladder = allele_full == 'ILS'
                    saturated = (
                        bool(s.peaksaturated[i])
                        if i < len(s.peaksaturated) else False
                    )
                    spu = (
                        int(bool(s.peakspu[i]))
                        if i < len(s.peakspu) else 0
                    )
                    peak_id = db.store_peak_call(PeakCallRecord(
                        run_id=run_id, created_by=created_by, channel=ch,
                        dye_name=dye, position_dp=float(s.peakpositions[i]),
                        position_bp=bp, height=float(s.peakheights[i]),
                        area=float(s.peakareas[i]),
                        fwhm=float(s.peakfwhms[i]),
                        is_ladder=is_ladder, saturated=saturated, spu=spu,
                    ))
                    # Stutter peaks are cleared to "" by apply_stutter_filter,
                    # so allele_full here is always "MARKER:ALLELE" (two parts).
                    if allele_full and not is_ladder and allele_full != 'OL':
                        parts = allele_full.split(':', 1)
                        marker_name = parts[0] if len(parts) > 1 else ''
                        allele_label = (
                            parts[1] if len(parts) > 1 else allele_full
                        )
                        db.store_allele_call(AlleleCallRecord(
                            peak_id=peak_id, created_by=created_by,
                            allele=allele_label, marker=marker_name,
                        ))
                db.store_session_tab(SessionTabRecord(
                    session_id=session_id, tab_order=tab_order, run_id=run_id,
                ))
        return session_id

    def _open_session(self):
        fq = _fq()
        db = self._get_db()
        sessions = db.get_session_list()
        if not sessions:
            fq.msgbox('', fq.ifacemsg.get('nosessions'), 1)
            return
        dlg = fq.OpenSessionDialog(sessions, parent=self)
        if not dlg.exec():
            return
        session_id = dlg.get_selected_session_id()
        if session_id is None:
            return
        statuses = verify_session(db, session_id)
        all_ok = all(st.status == 'ok' for st in statuses)
        if not all_ok:
            vdlg = fq.VerificationDialog(statuses, parent=self)
            if not vdlg.exec():
                return
        self._do_open_session(session_id, readonly=not all_ok)

    def _do_open_session(self, session_id: int,
                         readonly: bool = False) -> dict:
        # Restore a session. Returns {'readonly': bool, 'tabs': int}.
        db = self._get_db()
        tabs = db.get_session_tabs(session_id)
        for tab in tabs:
            run = db.get_run_info(tab['run_id'])
            file_info = db.get_file_info(run['file_id'])
            if readonly:
                self._restore_readonly_tab(run, file_info)
            else:
                self._restore_full_tab(run, file_info)
        return {'readonly': readonly, 'tabs': len(tabs)}

    def _restore_full_tab(self, run: dict, file_info: dict):
        # Load file from disk and apply stored analysis parameters.
        sid = self._load_file(file_info['file_path'])
        if sid < 0:
            return
        s = self.file_states[sid]
        s.db_run_id = run['id']
        widgets = [
            (s.getheight, 'min_height', int),
            (s.getwidth, 'min_width', int),
            (s.getprominence, 'min_prominence', int),
            (s.gethalfwin, 'halfwindow_width', int),
            (s.getpkwlen, 'peak_window', int),
        ]
        for widget, key, cast in widgets:
            if run.get(key) is not None:
                widget.blockSignals(True)
                widget.setValue(cast(run[key]))
                widget.blockSignals(False)
        bcd = bool(run.get('baseline_correction', 0))
        s.bcd.blockSignals(True)
        s.bcd.setChecked(bcd)
        s.bcd.blockSignals(False)
        s.do_BCD = bcd
        for widget, key in (
            (s.ILS, 'size_standard'),
            (s.SM, 'sizing_method'),
            (s.panel_combo, 'panel'),
        ):
            if run.get(key):
                widget.blockSignals(True)
                widget.setCurrentText(run[key])
                widget.blockSignals(False)
        self.reanalyse(s)

    def _restore_readonly_tab(self, run: dict, file_info: dict):
        # Reconstruct a tab entirely from database data (no source file).
        db = self._get_db()
        peak_rows = db.get_peak_calls_for_run(run['id'])
        allele_rows = db.get_allele_calls_for_run(run['id'])
        dye_rows = db.get_dye_channels(file_info['id'])
        allele_map = {r['peak_id']: r for r in allele_rows}
        s = FileState()
        s.readonly = True
        s.abif_raw = {}
        s.db_run_id = run['id']
        s.file_path = file_info['file_path']
        s.Dye = [r['dye_name'] for r in dye_rows]
        s.dyerange = range(len(s.Dye))
        s.udatac, channels, areas, alleles = [], [], [], []
        pos_dp, pos_bp, heights, fwhms, saturated, spu_vals = (
            [], [], [], [], [], [],
        )
        for p in peak_rows:
            pos_dp.append(p['position_dp'])
            pos_bp.append(
                p['position_bp'] if p['position_bp'] is not None else nan
            )
            heights.append(p['height'])
            fwhms.append(p['fwhm'])
            channels.append(p['channel'])
            areas.append(p['area'])
            saturated.append(
                bool(p['saturated'])
                if 'saturated' in p.keys() and p['saturated'] is not None
                else False
            )
            spu_vals.append(
                int(bool(p['spu']))
                if 'spu' in p.keys() and p['spu'] is not None
                else 0
            )
            if p['is_ladder']:
                alleles.append('ILS')
            elif p['id'] in allele_map:
                ac = allele_map[p['id']]
                marker = ac.get('marker')
                label = ac.get('allele')
                alleles.append(f'{marker}:{label}' if marker else label)
            else:
                alleles.append('')
        s.peakpositions = nparray(pos_dp)
        s.peakheights = nparray(heights)
        s.peakheights_raw = nparray(heights, dtype=float)
        s.peakfwhms = nparray(fwhms)
        s.peakchannels = nparray(channels)
        s.peakareas = nparray(areas)
        s.peaksaturated = nparray(saturated, dtype=bool)
        s.peakspu = spu_vals
        s.peakalleles = alleles
        bp_arr = nparray(pos_bp)
        s.peaksizes = bp_arr if not all(isnan(bp_arr)) else nparray([])
        # Raw channel signals -> electropherogram in read-only mode
        signal_rows = db.get_channel_signals(file_info['id'])
        if signal_rows:
            s.ch = [decompress_signal(r['signal']) for r in signal_rows]
            s.x_plot = list(range(1, len(s.ch[0]) + 1))
            ladder_pts = sorted(
                (p['position_dp'], p['position_bp'])
                for p in peak_rows
                if p['is_ladder'] and p['position_bp'] is not None
            )
            if len(ladder_pts) >= 2:
                dp_pts = [pt[0] for pt in ladder_pts]
                bp_pts = [pt[1] for pt in ladder_pts]
                spl = splrep(dp_pts, bp_pts, k=min(3, len(ladder_pts) - 1))
                s.x_plot = list(around(splev(s.x_plot, spl), 3))
                s.should_sizecall = True
        tab_widget = self._create_tab_content(s)
        self._disable_tab_controls(s)
        tab_label = basename(file_info['file_path']) + ' [RO]'
        self.file_states.append(s)
        self.file_tab.addTab(tab_widget, tab_label)
        self.file_tab.setCurrentIndex(len(self.file_states) - 1)
        # Fill table with stored data (skips findpeaks + allele binning)
        self.retab(s)
        self.replot(s)

    def _disable_tab_controls(self, s: FileState):
        # Grey out all analysis controls for a read-only tab.
        for w in ([
            s.profile_combo, s.save_profile_btn,
            s.getheight, s.getwidth, s.getprominence, s.gethalfwin,
            s.getpkwlen, s.bcd,
            s.ILS, s.SM, s.sizecall, s.panel_combo,
            s.allele_min_height, s.homo_min_height,
            s.batch_btn,
        ] + s.hidech):
            if w is not None:
                w.setEnabled(False)

    # ------------------------------------------------------------------
    # Named analysis-settings profiles
    # ------------------------------------------------------------------

    @staticmethod
    def _find_profile_combo_index(combo, profile_name) -> int:
        idx = combo.findData(profile_name)
        if idx < 0 and isinstance(profile_name, str):
            cf = profile_name.casefold()
            for i in range(combo.count()):
                data = combo.itemData(i)
                if isinstance(data, str) and data.casefold() == cf:
                    return i
        return idx

    def _populate_profile_combo(self, combo, selected_name=None):
        fq = _fq()
        rows = self._get_db().get_analysis_profile_list()
        default_label = fq.ifacemsg.get(
            'analysis_profile_default', DEFAULT_PROFILE_NAME)
        combo.blockSignals(True)
        try:
            combo.clear()
            combo.addItem(default_label, DEFAULT_PROFILE_NAME)
            for row in rows:
                combo.addItem(row['name'], row['name'])
            target = selected_name or DEFAULT_PROFILE_NAME
            idx = self._find_profile_combo_index(combo, target)
            combo.setCurrentIndex(idx if idx >= 0 else 0)
        finally:
            combo.blockSignals(False)

    def _refresh_analysis_profile_combos(self, active_state=None,
                                         active_name=None):
        for s in self.file_states:
            if s.profile_combo is None:
                continue
            if s is active_state and active_name is not None:
                target = active_name
            else:
                target = s.profile_combo.currentData()
            self._populate_profile_combo(s.profile_combo, selected_name=target)

    def _collect_analysis_profile_params(self, state) -> dict:
        fq = _fq()
        no_panel = fq.ifacemsg['nopanel']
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
            'size_call': True,
        }

    def _apply_analysis_profile_to_state(self, state, params,
                                         profile_name=None,
                                         strict: bool = False):
        if state is None or state.readonly:
            return
        fq = _fq()
        no_panel = fq.ifacemsg['nopanel']
        raw_params = dict(params)
        if raw_params.get('panel') == no_panel:
            raw_params['panel'] = ''
        norm = normalize_analysis_params(raw_params)
        panel_display = norm['panel'] or no_panel

        combo_updates = []
        missing = []
        for widget, key, val in (
            (state.ILS, 'size_standard', norm['size_standard']),
            (state.SM, 'sizing_method', norm['sizing_method']),
            (state.panel_combo, 'panel', panel_display),
        ):
            if widget.findText(val) >= 0:
                combo_updates.append((widget, val))
            elif strict:
                raise ValueError(f'Unknown {key}: {val!r}')
            else:
                missing.append(f'{key}={val}')

        widgets = [
            state.getheight, state.getwidth, state.getprominence,
            state.gethalfwin, state.getpkwlen, state.bcd, state.ILS, state.SM,
            state.sizecall, state.panel_combo, state.allele_min_height,
            state.homo_min_height,
        ]
        for w in widgets:
            w.blockSignals(True)
        try:
            state.getheight.setValue(norm['min_height'])
            state.getwidth.setValue(norm['min_width'])
            state.getprominence.setValue(norm['min_prominence'])
            state.gethalfwin.setValue(norm['halfwindow_width'])
            state.getpkwlen.setValue(norm['peak_window'])
            state.bcd.setChecked(norm['baseline_correction'])
            state.do_BCD = norm['baseline_correction']
            for widget, val in combo_updates:
                widget.setCurrentText(val)
            state.allele_min_height.setValue(norm['allele_min_height'])
            state.homo_min_height.setValue(norm['homo_min_height'])
            state.sizecall.setChecked(norm['size_call'])
        finally:
            for w in widgets:
                w.blockSignals(False)

        if profile_name is not None and state.profile_combo is not None:
            self._populate_profile_combo(
                state.profile_combo, selected_name=profile_name)

        if state.abif_raw is not None:
            self.reanalyse(state, explicit_sizecall=True)

        if missing:
            fq.msgbox(
                '',
                fq.ifacemsg.get(
                    'analysis_profile_missing_items',
                    'Some items referenced by this profile are unavailable: '
                    '{items}.',
                ).format(items=', '.join(missing)),
                1,
            )

    def _on_analysis_profile_selected(self, state):
        if state is None or state.readonly or state.profile_combo is None:
            return
        selected = state.profile_combo.currentData()
        if not selected or selected == DEFAULT_PROFILE_NAME:
            self._apply_analysis_profile_to_state(
                state,
                DEFAULT_ANALYSIS_PARAMS,
                profile_name=DEFAULT_PROFILE_NAME,
                strict=False,
            )
            return
        row = self._get_db().find_analysis_profile_by_name(selected)
        if row is None:
            self._populate_profile_combo(
                state.profile_combo, selected_name=DEFAULT_PROFILE_NAME)
            return
        params = params_from_row(row)
        params['size_call'] = True
        self._apply_analysis_profile_to_state(
            state,
            params,
            profile_name=row['name'],
            strict=False,
        )

    def _save_analysis_profile(self, state=None):
        import getpass
        fq = _fq()
        s = state if state is not None else self._state
        if s is None or s.readonly:
            return
        db = self._get_db()
        existing_names = [
            row['name'] for row in db.get_analysis_profile_list()
        ]
        current_sel = (
            s.profile_combo.currentData()
            if s.profile_combo is not None else DEFAULT_PROFILE_NAME
        )
        initial_name = (
            '' if not current_sel or current_sel == DEFAULT_PROFILE_NAME
            else current_sel
        )
        dlg = fq.SaveAnalysisProfileDialog(
            existing_names=existing_names,
            ifacemsg=fq.ifacemsg,
            initial_name=initial_name,
            parent=self,
        )
        if not dlg.exec():
            return
        params = self._collect_analysis_profile_params(s)
        res = save_analysis_profile(
            db,
            dlg.selected_name,
            params,
            created_by=getpass.getuser(),
            overwrite=dlg.overwrite_confirmed,
        )
        self._refresh_analysis_profile_combos(
            active_state=s, active_name=res['name'])
        fq.msgbox(
            fq.ifacemsg.get(
                'analysis_profile_save_title', 'Save Analysis Settings'),
            fq.ifacemsg.get(
                'analysis_profile_saved', 'Analysis settings profile saved.'),
            0,
        )

    def _soap_settings(self):
        fq = _fq()
        settings = fq.load_soap_settings()
        dlg = fq.SOAPSettingsDialog(settings, parent=self)
        if dlg.exec():
            new_settings = dlg.get_settings()
            fq.save_soap_settings(new_settings)
            self._apply_soap_settings(new_settings)

    def _apply_soap_settings(self, settings):
        if self._soap_bridge is not None:
            self._soap_bridge.shutdown()
        if self._soap_server is not None:
            self._soap_server.stop()
            self._soap_server = None
        if not settings.get('enabled'):
            return
        from .soapbridge import SOAPBridge
        from .soapserver import SOAPServerThread
        if self._soap_bridge is None:
            self._soap_bridge = SOAPBridge(self)
        else:
            self._soap_bridge.reopen()
        timeout = settings.get('timeout', 30)
        self._soap_bridge.set_timeout(timeout)
        self._soap_server = SOAPServerThread(
            bridge=self._soap_bridge,
            host=settings.get('host', '127.0.0.1'),
            port=settings.get('port', 8742),
            token=settings.get('token') or None,
            request_timeout=timeout,
        )
        self._soap_server.start()

    def shutdown_resources(self):
        """Stop background SOAP server and close SQLite handles cleanly."""
        if getattr(self, '_soap_bridge', None) is not None:
            self._soap_bridge.shutdown()
        if getattr(self, '_soap_server', None) is not None:
            self._soap_server.stop()
            self._soap_server = None
        with self._get_db_lock():
            if getattr(self, '_db', None) is not None:
                self._db.close()
            if getattr(self, '_refdb', None) is not None:
                self._refdb.close()
