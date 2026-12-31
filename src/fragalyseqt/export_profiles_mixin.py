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

"""Export (CSV, session CSV, internal ABI, CODIS/DDEM) and profile actions."""

from csv import writer as csvwriter
from os import makedirs
from os.path import basename, join, splitext

from numpy import any as npany, transpose
from pyqtgraph.Qt.QtWidgets import (
    QComboBox,
    QDialogButtonBox,
    QFormLayout,
    QHeaderView,
    QLabel,
    QLineEdit,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
)
from pyqtgraph.Qt.QtCore import Qt

from .setvar import chk_key_valid


def _fq():
    """Return the main fragalyseqt module dynamically for monkeypatch parity."""
    from . import fragalyseqt
    return fragalyseqt


class ExportProfilesMixin:
    """Mixin for Ui_MainWindow: CSV/CODIS exports, freqtables, ref profiles."""

    def _build_csv_data(self, s):
        # Return (header, rows) for a FileState, ready to write as CSV.
        header = ['Peak Channel', 'Peak Position (Datapoints)', 'Peak Height',
                  'Peak FWHM', 'Peak Area (Datapoints)']
        ch_names = [s.Dye[int(ch) - 1] if 0 < int(ch) <= len(s.Dye)
                    else str(ch) for ch in s.peakchannels]
        pdarray = [ch_names, s.peakpositions, s.peakheights,
                   s.peakfwhms, s.peakareas]
        if len(s.peaksizes) > 0:
            pdarray.append(s.peaksizes)
            header += ['Peak Size (Bases)']
        if any(s.peakalleles):
            pdarray.append(s.peakalleles)
            header += ['Allele']
        # Unified SPU column (always shown): 1 if spectral pull-up/pull-down
        # was confirmed (pure, partial, partial_below_rfu), 0 otherwise.
        n_peaks = len(s.peakchannels)
        raw_spu = getattr(s, 'peakspu', None)
        spu_col = (
            [int(bool(x)) for x in raw_spu]
            if raw_spu is not None and len(raw_spu) == n_peaks
            else [0] * n_peaks
        )
        pdarray.append(spu_col)
        header += ['SPU']
        # Saturated column (only when some peak clipped): height/FWHM/area for
        # those peaks are Gaussian-flank estimates, not measured values.
        if len(s.peaksaturated) and bool(npany(s.peaksaturated)):
            pdarray.append(['Y' if x else 'N' for x in s.peaksaturated])
            header += ['Saturated']
        return header, transpose(pdarray)

    def export_csv(self):
        fq = _fq()
        s = self._state
        if s is None or s.abif_raw is None:
            return
        header, peak_data = self._build_csv_data(s)
        csvname, _ = fq.FileDialog.getSaveFileName(
            self, fq.ifacemsg['savecsv'], fq.homedir, 'CSV(*.csv)')
        if not csvname:
            return
        with open(csvname, 'w', encoding='UTF8', newline='') as f:
            w = csvwriter(f)
            w.writerow(header)
            w.writerows(peak_data)

    def export_session(self):
        fq = _fq()
        if not self.file_states:
            return
        folder = fq.FileDialog.getExistingDirectory(
            self, fq.ifacemsg['choosefolder'], fq.homedir)
        if not folder:
            return
        seen = {}
        for i, s in enumerate(self.file_states):
            stem = splitext(self.file_tab.tabText(i))[0]
            count = seen.get(stem, 0) + 1
            seen[stem] = count
            fname = stem if count == 1 else f'{stem}_{count}'
            csvpath = join(folder, fname + '.csv')
            header, peak_data = self._build_csv_data(s)
            with open(csvpath, 'w', encoding='UTF8', newline='') as f:
                w = csvwriter(f)
                w.writerow(header)
                w.writerows(peak_data)

    def export_internal(self):
        # Exporting internal analysis data for ABI 3500 / SeqStudio files.
        fq = _fq()
        s = self._state
        if s is None or s.abif_raw is None:
            return
        if not chk_key_valid("Peak1", s.abif_raw):
            fq.msgbox(fq.ifacemsg['unsuppeq'], fq.ifacemsg['unsuppeqmsg'], 1)
            return
        header = ['Peak Channel', 'Peak Position (Datapoints)', 'Peak Height',
                  'Peak FWHM', 'Peak Area (Datapoints)',
                  'Peak Size (Bases)', 'Peak Area (Bases)']
        peak_chn = []
        for channel in s.abif_raw["Peak1"]:
            idx = min(max(channel - 1, 0), len(s.Dye) - 1)
            peak_chn.append(s.Dye[idx])
        pdarray = [peak_chn, s.abif_raw["Peak2"], s.abif_raw["Peak7"],
                   s.abif_raw["Peak5"], s.abif_raw["Peak10"],
                   s.abif_raw["Peak12"], s.abif_raw["Peak17"]]
        peak_data = transpose(pdarray)
        csvname, _ = fq.FileDialog.getSaveFileName(
            self, fq.ifacemsg['savecsv'], fq.homedir, 'CSV(*.csv)')
        if not csvname:
            return
        with open(csvname, 'w', encoding='UTF8', newline='') as f:
            w = csvwriter(f)
            w.writerow(header)
            w.writerows(peak_data)

    def show_freq_tables(self):
        fq = _fq()
        dlg = fq.FreqTableManagerDialog(
            fq._FREQTABLES_DIR, fq.ifacemsg, parent=self,
            mutationrates_dir=fq._MUTATIONRATES_DIR)
        dlg.exec()

    def show_ref_profiles(self):
        fq = _fq()
        dlg = fq.RefProfileManagerDialog(
            self._get_refdb(), fq.ifacemsg, parent=self)
        dlg.exec()

    def import_freq_table(self):
        fq = _fq()
        from .freqdb import import_freq_csv, import_freq_fam, save_freq_table
        from pyqtgraph.Qt.QtWidgets import QFileDialog, QInputDialog

        path, _ = QFileDialog.getOpenFileName(
            self, fq.ifacemsg['importfreqtable'], '',
            'Frequency tables (*.csv *.tsv *.fam);;'
            'CSV / TSV (*.csv *.tsv);;Familias (*.fam);;All files (*)')
        if not path:
            return
        default_name = splitext(basename(path))[0]
        dlg = QInputDialog(self)
        dlg.setWindowTitle(fq.ifacemsg['importfreqtable'])
        dlg.setLabelText('Table name:')
        dlg.setTextValue(default_name)
        if not dlg.exec():
            return
        name = dlg.textValue().strip()
        if not name:
            return
        try:
            ext = splitext(path)[1].lower()
            if ext == '.fam':
                t = import_freq_fam(path, name.strip())
            else:
                t = import_freq_csv(path, name.strip(), '', '')
            makedirs(fq._FREQTABLES_DIR, exist_ok=True)
            dest = join(
                fq._FREQTABLES_DIR, name.strip().replace(' ', '_') + '.json')
            save_freq_table(t, dest)
            fq_msg = fq.ifacemsg['importfreqtable']
            from .boxes import msgbox
            msgbox(fq_msg,
                   f'{t.name}: {len(t.markers)} markers imported.', 0)
        except Exception as exc:
            from .boxes import msgbox
            msgbox(fq.ifacemsg['importfreqtable'], str(exc), 2)

    def save_profile_to_db(self):
        fq = _fq()
        s = self._state
        if s is None:
            return
        from .comparison import allele_calls_from_state
        from .refprofile import ReferenceProfile, store_profile
        from .codisexport import SPECIMEN_CATEGORIES

        calls = allele_calls_from_state(s)
        if not calls:
            from .boxes import msgbox
            msgbox(fq.ifacemsg['save_profile_dlg'],
                   fq.ifacemsg['save_profile_empty'], 1)
            return

        dlg = fq.QDialog(parent=self)
        dlg.setWindowTitle(fq.ifacemsg['save_profile_dlg'])
        dlg.setMinimumWidth(380)
        form = QFormLayout(dlg)
        form.setSpacing(8)

        name_edit = QLineEdit()
        role_combo = QComboBox()
        role_combo.addItem('')
        for cat in SPECIMEN_CATEGORIES:
            role_combo.addItem(cat)
        notes_edit = QLineEdit()
        db_combo = QComboBox()
        db_combo.addItem(fq.ifacemsg['save_profile_db_casework'])
        db_combo.addItem(fq.ifacemsg['save_profile_db_refprofiles'])

        form.addRow(fq.ifacemsg['save_profile_name'], name_edit)
        form.addRow(fq.ifacemsg['save_profile_role'], role_combo)
        form.addRow(fq.ifacemsg['save_profile_notes'], notes_edit)
        form.addRow(fq.ifacemsg['save_profile_db'], db_combo)

        try:
            btns = QDialogButtonBox(
                QDialogButtonBox.Ok | QDialogButtonBox.Cancel)
        except AttributeError:
            btns = QDialogButtonBox(
                QDialogButtonBox.StandardButton.Ok
                | QDialogButtonBox.StandardButton.Cancel)
        btns.accepted.connect(dlg.accept)
        btns.rejected.connect(dlg.reject)
        form.addRow(btns)

        if not dlg.exec():
            return
        name = name_edit.text().strip()
        if not name:
            return
        role = role_combo.currentText() or None
        notes = notes_edit.text().strip() or None

        profile = ReferenceProfile(
            name=name, role=role, notes=notes, calls=calls)
        target_db = (self._get_refdb()
                     if db_combo.currentIndex() == 1
                     else self._get_db())
        store_profile(target_db, profile)
        from .boxes import msgbox
        msgbox(fq.ifacemsg['save_profile_dlg'],
               fq.ifacemsg['save_profile_saved'], 0)

    def _pick_query_profile(self, sources):
        """Ask which stored profile to use as the search query.

        Used when no file is open. Returns (calls, origin), where origin is
        the (source_key, profile_id) the query came from so the search can
        leave it out of its own results. Returns None if the user cancelled
        or there is nothing stored to search with.
        """
        fq = _fq()
        from .boxes import msgbox
        from .refprofile import get_profile, list_profiles_multi

        saved = list_profiles_multi(sources)
        if not saved:
            msgbox(fq.ifacemsg['search_profile_dlg'],
                   fq.ifacemsg['search_profile_nothing_to_search'], 1)
            return None

        dlg = fq.QDialog(parent=self)
        dlg.setWindowTitle(fq.ifacemsg['search_profile_dlg'])
        dlg.setMinimumWidth(420)
        form = QFormLayout(dlg)
        form.setSpacing(8)

        combo = QComboBox()
        multi = len(sources) > 1
        for p in saved:
            label = f"[{p['role'] or '—'}] {p['name']}"
            # Names repeat across databases, so say which one it is.
            if multi and p['source_label']:
                label = f"{label} · {p['source_label']}"
            combo.addItem(label, (p['source'], p['id']))
        form.addRow(fq.ifacemsg['search_profile_query'], combo)

        try:
            btns = QDialogButtonBox(
                QDialogButtonBox.Ok | QDialogButtonBox.Cancel)
        except AttributeError:
            btns = QDialogButtonBox(
                QDialogButtonBox.StandardButton.Ok
                | QDialogButtonBox.StandardButton.Cancel)
        btns.accepted.connect(dlg.accept)
        btns.rejected.connect(dlg.reject)
        form.addRow(btns)

        if not dlg.exec():
            return None
        source_key, profile_id = combo.itemData(combo.currentIndex())
        dbs = {key: sdb for key, _label, sdb in sources}
        calls = get_profile(dbs[source_key], profile_id).calls
        return calls, (source_key, profile_id)

    def search_profile_in_db(self):
        # Searching does not require an open file: the query profile may just
        # as well be one already stored in a database, e.g. when looking for
        # material from a previously analysed case.
        fq = _fq()
        from .comparison import allele_calls_from_state, search_profiles_multi

        sources = self._profile_sources()
        s = self._state
        origin = None
        if s is not None:
            calls = allele_calls_from_state(s)
        else:
            picked = self._pick_query_profile(sources)
            if picked is None:
                return
            calls, origin = picked
        if not calls:
            from .boxes import msgbox
            msgbox(fq.ifacemsg['search_profile_dlg'],
                   fq.ifacemsg['save_profile_empty'], 1)
            return

        # Search every profile database, not just the reference one, so a
        # profile saved alongside its case is found too.
        results = search_profiles_multi(sources, calls)
        if origin is not None:
            # A profile picked as the query would otherwise top its
            # own result list as a trivial 100% match.
            results = [r for r in results
                       if (r['source'], r['id']) != origin]

        dlg = fq.QDialog(parent=self)
        dlg.setWindowTitle(fq.ifacemsg['search_profile_dlg'])
        dlg.setMinimumSize(560, 320)
        layout = QVBoxLayout(dlg)

        if not results:
            layout.addWidget(QLabel(fq.ifacemsg['search_profile_no_match']))
        else:
            tbl = QTableWidget(len(results), 5)
            tbl.setHorizontalHeaderLabels([
                fq.ifacemsg['search_profile_col_name'],
                fq.ifacemsg['search_profile_col_role'],
                fq.ifacemsg['search_profile_col_match'],
                fq.ifacemsg['search_profile_col_status'],
                fq.ifacemsg['save_profile_db'],
            ])
            hdr = tbl.horizontalHeader()
            QHV = QHeaderView
            try:
                hdr.setSectionResizeMode(0, QHV.Stretch)
                hdr.setSectionResizeMode(1, QHV.ResizeToContents)
                hdr.setSectionResizeMode(2, QHV.ResizeToContents)
                hdr.setSectionResizeMode(3, QHV.ResizeToContents)
                hdr.setSectionResizeMode(4, QHV.ResizeToContents)
            except AttributeError:
                hdr.setSectionResizeMode(0, QHV.ResizeMode.Stretch)
                hdr.setSectionResizeMode(1, QHV.ResizeMode.ResizeToContents)
                hdr.setSectionResizeMode(2, QHV.ResizeMode.ResizeToContents)
                hdr.setSectionResizeMode(3, QHV.ResizeMode.ResizeToContents)
                hdr.setSectionResizeMode(4, QHV.ResizeMode.ResizeToContents)
            tbl.verticalHeader().setVisible(False)
            try:
                no_edit = Qt.ItemIsEditable
            except AttributeError:
                no_edit = Qt.ItemFlag.ItemIsEditable
            for row, r in enumerate(results):
                if r['matched'] == r['common']:
                    status = fq.ifacemsg['search_profile_exact']
                else:
                    status = fq.ifacemsg['search_profile_partial']
                cells = [
                    r['name'], r['role'],
                    f"{r['matched']} / {r['common']}", status,
                    r.get('source_label', ''),
                ]
                for col, text in enumerate(cells):
                    item = QTableWidgetItem(text)
                    item.setFlags(item.flags() & ~no_edit)
                    tbl.setItem(row, col, item)
            layout.addWidget(tbl)

        try:
            btns = QDialogButtonBox(QDialogButtonBox.Close)
        except AttributeError:
            btns = QDialogButtonBox(QDialogButtonBox.StandardButton.Close)
        btns.rejected.connect(dlg.reject)
        layout.addWidget(btns)
        dlg.exec()

    def compare_profiles(self):
        # Comparison does not require open files: profiles saved in either
        # database (or imported from CODIS XML) can be compared on their own.
        # Only refuse when there is nothing to compare at all.
        fq = _fq()
        tab_names = [self.file_tab.tabText(i)
                     for i in range(self.file_tab.count())]
        sources = self._profile_sources()
        from .refprofile import list_profiles_multi
        n_saved = len(list_profiles_multi(sources))
        if len(self.file_states) + n_saved < 2:
            fq.msgbox(fq.ifacemsg['cmp_title'],
                      fq.ifacemsg['cmp_nothing_to_compare'], 1)
            return
        dlg = fq.ComparisonDialog(
            self.file_states, tab_names, fq._FREQTABLES_DIR, fq.ifacemsg,
            sources=sources, parent=self,
            mutationrates_dir=fq._MUTATIONRATES_DIR)
        dlg.exec()

    def export_codis(self):
        fq = _fq()
        if not self.file_states:
            return
        tab_names = [self.file_tab.tabText(i)
                     for i in range(self.file_tab.count())]
        dlg = fq.CODISExportDialog(
            self.file_states, tab_names, fq.ifacemsg, parent=self)
        dlg.exec()
