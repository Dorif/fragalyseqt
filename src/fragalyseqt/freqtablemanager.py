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

from os import listdir
from os.path import isdir, join, splitext, basename, dirname
import re
from pyqtgraph.Qt.QtWidgets import (QDialog, QHBoxLayout, QVBoxLayout, QLabel,
                                    QTableWidget, QInputDialog, QFileDialog,
                                    QHeaderView, QDialogButtonBox,
                                    QTableWidgetItem, QTabWidget, QWidget,
                                    QPushButton,)
from pyqtgraph.Qt.QtCore import Qt
from .freqdb import (load_freq_table, import_freq_csv, import_freq_fam,
                     import_freq_gm, _is_gm_format, _is_strider_csv,
                     save_freq_table, update_strider_online,
                     update_strider_offline, STRIDER_FREQ_XML_URL,
                     load_mutation_rate_table, list_mutation_rate_tables,
                     load_bundled_mutation_rates,
                     update_mutation_rates_offline,
                     update_mutation_rates_online,
                     DEFAULT_MUTATION_RATES_URL,)
from .boxes import msgbox


def _no_edit_flag():
    try:
        return Qt.ItemIsEditable
    except AttributeError:
        return Qt.ItemFlag.ItemIsEditable


def _set_table_ro(tbl: QTableWidget):
    tbl.setSelectionBehavior(
        QTableWidget.SelectRows if hasattr(QTableWidget, 'SelectRows')
        else QTableWidget.SelectionBehavior.SelectRows)
    tbl.setEditTriggers(
        QTableWidget.NoEditTriggers if hasattr(QTableWidget, 'NoEditTriggers')
        else QTableWidget.EditTrigger.NoEditTriggers)
    tbl.verticalHeader().setVisible(False)


def _stretch_first_col(tbl: QTableWidget, n_cols: int):
    hdr = tbl.horizontalHeader()
    try:
        hdr.setSectionResizeMode(0, QHeaderView.Stretch)
        for c in range(1, n_cols):
            hdr.setSectionResizeMode(c, QHeaderView.ResizeToContents)
    except AttributeError:
        hdr.setSectionResizeMode(0, QHeaderView.ResizeMode.Stretch)
        for c in range(1, n_cols):
            hdr.setSectionResizeMode(
                c, QHeaderView.ResizeMode.ResizeToContents)


class FreqTableManagerDialog(QDialog):
    def __init__(self, freqtables_dir: str, iface: dict, parent=None,
                 mutationrates_dir: str | None = None):
        super().__init__(parent)
        self._ftdir = freqtables_dir
        self._mrdir = (mutationrates_dir
                       if mutationrates_dir is not None
                       else join(dirname(freqtables_dir), 'mutationrates'))
        self._iface = iface
        self._tables = []
        self._mut_tables = []
        self.setWindowTitle(iface['freq_tables_menu'])
        self.setMinimumSize(860, 480)
        self._build_ui()
        self._load_tables()
        self._load_mutation_tables()

    def _t(self, key: str, fallback: str) -> str:
        return self._iface.get(key, fallback)

    def _build_ui(self):
        root = QVBoxLayout(self)

        self._tabs = QTabWidget()

        # ---- Tab 1: Frequency Tables ----
        freq_page = QWidget()
        freq_vbox = QVBoxLayout(freq_page)
        split = QHBoxLayout()

        self._list_tbl = QTableWidget(0, 4)
        self._list_tbl.setHorizontalHeaderLabels(
            ['Name', 'Population', 'Markers', 'θ'])
        _set_table_ro(self._list_tbl)
        _stretch_first_col(self._list_tbl, 4)
        self._list_tbl.currentCellChanged.connect(
            lambda row, col, prow, pcol: self._on_select(row))

        right = QVBoxLayout()
        self._detail_label = QLabel('Select a table to view its markers.')
        self._detail_label.setWordWrap(True)
        self._detail_tbl = QTableWidget(0, 2)
        self._detail_tbl.setHorizontalHeaderLabels(['Marker', 'Alleles'])
        _set_table_ro(self._detail_tbl)
        _stretch_first_col(self._detail_tbl, 2)
        right.addWidget(self._detail_label)
        right.addWidget(self._detail_tbl)

        split.addWidget(self._list_tbl, 2)
        split.addLayout(right, 3)
        freq_vbox.addLayout(split)

        freq_actions = QHBoxLayout()
        import_btn = QPushButton(self._t('importfreqtable', 'Import Table'))
        import_btn.clicked.connect(self._import_table)
        strider_off_btn = QPushButton(
            self._t('strider_update_offline', 'Import STRidER XML/CSV'))
        strider_off_btn.clicked.connect(self._update_strider_offline)
        strider_on_btn = QPushButton(
            self._t('strider_update_online', 'Update STRidER Online'))
        strider_on_btn.clicked.connect(self._update_strider_online)
        freq_actions.addWidget(import_btn)
        freq_actions.addWidget(strider_off_btn)
        freq_actions.addWidget(strider_on_btn)
        freq_actions.addStretch()
        freq_vbox.addLayout(freq_actions)

        self._tabs.addTab(
            freq_page, self._t('freq_tab_title', 'Frequency Tables'))

        # ---- Tab 2: Mutation Rates ----
        mut_page = QWidget()
        mut_vbox = QVBoxLayout(mut_page)
        mut_split = QHBoxLayout()

        self._mut_list_tbl = QTableWidget(0, 3)
        self._mut_list_tbl.setHorizontalHeaderLabels(
            ['Name', 'Source / Version', 'Markers'])
        _set_table_ro(self._mut_list_tbl)
        _stretch_first_col(self._mut_list_tbl, 3)
        self._mut_list_tbl.currentCellChanged.connect(
            lambda row, col, prow, pcol: self._on_select_mutation(row))

        mut_right = QVBoxLayout()
        self._mut_detail_label = QLabel(
            'Select a mutation rate table to view per-locus rates.')
        self._mut_detail_label.setWordWrap(True)
        self._mut_detail_tbl = QTableWidget(0, 5)
        self._mut_detail_tbl.setHorizontalHeaderLabels(
            ['Marker', 'μ (combined)', 'μ (female)', 'μ (male)', 'Range'])
        _set_table_ro(self._mut_detail_tbl)
        _stretch_first_col(self._mut_detail_tbl, 5)
        mut_right.addWidget(self._mut_detail_label)
        mut_right.addWidget(self._mut_detail_tbl)

        mut_split.addWidget(self._mut_list_tbl, 2)
        mut_split.addLayout(mut_right, 3)
        mut_vbox.addLayout(mut_split)

        mut_actions = QHBoxLayout()
        mut_off_btn = QPushButton(
            self._t('mut_import_offline', 'Import Mutation Rates'))
        mut_off_btn.clicked.connect(self._import_mutation_offline)
        mut_on_btn = QPushButton(
            self._t('mut_update_online', 'Update Mutation Rates Online'))
        mut_on_btn.clicked.connect(self._update_mutation_online)
        mut_actions.addWidget(mut_off_btn)
        mut_actions.addWidget(mut_on_btn)
        mut_actions.addStretch()
        mut_vbox.addLayout(mut_actions)

        self._tabs.addTab(
            mut_page, self._t('mut_tab_title', 'Mutation Rates'))

        root.addWidget(self._tabs)

        try:
            btns = QDialogButtonBox(QDialogButtonBox.Close)
        except AttributeError:
            btns = QDialogButtonBox(QDialogButtonBox.StandardButton.Close)
        btns.rejected.connect(self.reject)
        root.addWidget(btns)

    def _load_tables(self):
        self._tables.clear()
        if isdir(self._ftdir):
            for fname in sorted(listdir(self._ftdir)):
                if not fname.endswith('.json'):
                    continue
                try:
                    t = load_freq_table(join(self._ftdir, fname))
                    self._tables.append(t)
                except Exception:
                    pass

        self._list_tbl.setRowCount(len(self._tables))
        no_edit = _no_edit_flag()

        for row, t in enumerate(self._tables):
            for col, text in enumerate([t.name, t.population,
                                        str(len(t.markers)),
                                        f'{t.theta:.3f}',]):
                item = QTableWidgetItem(text)
                item.setFlags(item.flags() & ~no_edit)
                self._list_tbl.setItem(row, col, item)
        if self._tables:
            self._list_tbl.selectRow(0)
            self._on_select(0)

    def _load_mutation_tables(self):
        self._mut_tables.clear()
        seen_names: set[str] = set()
        for path in list_mutation_rate_tables(self._mrdir):
            try:
                mt = load_mutation_rate_table(path)
                self._mut_tables.append(mt)
                seen_names.add(mt.name)
            except Exception:
                pass
        if not self._mut_tables:
            try:
                bundled = load_bundled_mutation_rates()
                if bundled.name not in seen_names:
                    self._mut_tables.append(bundled)
            except Exception:
                pass

        self._mut_list_tbl.setRowCount(len(self._mut_tables))
        no_edit = _no_edit_flag()
        for row, mt in enumerate(self._mut_tables):
            src_ver = ' · '.join(p for p in (mt.source, mt.version) if p)
            for col, text in enumerate([mt.name, src_ver,
                                        str(len(mt.markers))]):
                item = QTableWidgetItem(text)
                item.setFlags(item.flags() & ~no_edit)
                self._mut_list_tbl.setItem(row, col, item)
        if self._mut_tables:
            self._mut_list_tbl.selectRow(0)
            self._on_select_mutation(0)

    def _import_table(self):
        path, _ = QFileDialog.getOpenFileName(
            self, self._t('importfreqtable', 'Import Table'), '',
            'Frequency tables (*.csv *.tsv *.fam *.txt *.xml);;'
            'STRidER XML / CSV (*.xml *.csv);;'
            'CSV / TSV (*.csv *.tsv);;'
            'Familias (*.fam);;'
            'GeneMarker (*.txt);;'
            'All files (*)')
        if not path:
            return
        ext = splitext(path)[1].lower()
        if ext == '.xml' or (ext == '.csv' and _is_strider_csv(path)):
            self._run_strider_offline_file(path)
            return
        default_name = splitext(basename(path))[0]
        dlg = QInputDialog(self)
        dlg.setWindowTitle(self._t('importfreqtable', 'Import Table'))
        dlg.setLabelText('Table name:')
        dlg.setTextValue(default_name)
        if not dlg.exec():
            return
        name = dlg.textValue().strip()
        if not name:
            return
        try:
            if ext == '.fam':
                t = import_freq_fam(path, name)
            elif _is_gm_format(path):
                t = import_freq_gm(path, name)
            else:
                t = import_freq_csv(path, name, '', '')
            safe_stem = re.sub(r'[^\w.-]+', '_', name).strip('._')
            if not safe_stem:
                raise ValueError(
                    'Table name contains no valid filename characters.')
            dest = join(self._ftdir, safe_stem + '.json')
            save_freq_table(t, dest)
            self._load_tables()
            msgbox(self._t('importfreqtable', 'Import Table'),
                   f'{t.name}: {len(t.markers)} markers imported.', 0)
        except Exception as exc:
            msgbox(self._t('importfreqtable', 'Import Table'), str(exc), 2)

    def _update_strider_offline(self):
        title = self._t('strider_update_offline', 'Import STRidER XML/CSV')
        path, _ = QFileDialog.getOpenFileName(
            self, title, '',
            'STRidER releases (*.xml *.csv);;XML (*.xml);;CSV (*.csv);;'
            'All files (*)')
        if not path:
            return
        self._run_strider_offline_file(path)

    def _run_strider_offline_file(self, path: str):
        title = self._t('strider_update_offline', 'Import STRidER XML/CSV')
        try:
            tables = update_strider_offline(path, self._ftdir)
            self._load_tables()
            msg = self._t(
                'strider_updated_msg',
                'STRidER updated: {n} population table(s) saved.',
            ).format(n=len(tables))
            msgbox(title, msg, 0)
        except Exception as exc:
            msgbox(title, str(exc), 2)

    def _update_strider_online(self):
        title = self._t('strider_update_online', 'Update STRidER Online')
        dlg = QInputDialog(self)
        dlg.setWindowTitle(title)
        dlg.setLabelText('STRidER XML / CSV URL:')
        dlg.setTextValue(STRIDER_FREQ_XML_URL)
        if not dlg.exec():
            return
        url = dlg.textValue().strip()
        if not url:
            return
        try:
            tables = update_strider_online(self._ftdir, url=url)
            self._load_tables()
            msg = self._t(
                'strider_updated_msg',
                'STRidER updated: {n} population table(s) saved.',
            ).format(n=len(tables))
            msgbox(title, msg, 0)
        except Exception as exc:
            msgbox(title, str(exc), 2)

    def _import_mutation_offline(self):
        title = self._t('mut_import_offline', 'Import Mutation Rates')
        path, _ = QFileDialog.getOpenFileName(
            self, title, '',
            'Mutation rate tables (*.json *.csv *.tsv *.fam *.xml);;'
            'JSON (*.json);;CSV / TSV (*.csv *.tsv);;Familias (*.fam);;'
            'XML (*.xml);;All files (*)')
        if not path:
            return
        default_name = splitext(basename(path))[0]
        dlg = QInputDialog(self)
        dlg.setWindowTitle(title)
        dlg.setLabelText('Table name (optional):')
        dlg.setTextValue(default_name)
        if not dlg.exec():
            return
        name = dlg.textValue().strip()
        try:
            mt = update_mutation_rates_offline(path, self._mrdir, name=name)
            self._load_mutation_tables()
            msg = self._t(
                'mut_updated_msg',
                'Mutation rates saved: {name} ({n} markers).',
            ).format(name=mt.name, n=len(mt.markers))
            msgbox(title, msg, 0)
        except Exception as exc:
            msgbox(title, str(exc), 2)

    def _update_mutation_online(self):
        title = self._t('mut_update_online', 'Update Mutation Rates Online')
        dlg = QInputDialog(self)
        dlg.setWindowTitle(title)
        dlg.setLabelText('Mutation rates URL (JSON / XML / CSV / .fam):')
        dlg.setTextValue(DEFAULT_MUTATION_RATES_URL)
        if not dlg.exec():
            return
        url = dlg.textValue().strip()
        if not url:
            return
        try:
            mt = update_mutation_rates_online(self._mrdir, url=url)
            self._load_mutation_tables()
            msg = self._t(
                'mut_updated_msg',
                'Mutation rates saved: {name} ({n} markers).',
            ).format(name=mt.name, n=len(mt.markers))
            msgbox(title, msg, 0)
        except Exception as exc:
            msgbox(title, str(exc), 2)

    def _on_select(self, row: int):
        if row < 0 or row >= len(self._tables):
            return
        t = self._tables[row]
        ver = f'  ·  v={t.source_version}' if t.source_version else ''
        self._detail_label.setText(
            f'{t.name}  ·  {t.population}  ·  θ={t.theta}'
            f'  ·  min_freq={t.min_freq}{ver}')
        markers = sorted(t.markers.items())
        self._detail_tbl.setRowCount(len(markers))
        no_edit = _no_edit_flag()
        for i, (marker, alleles) in enumerate(markers):
            n_info = ''
            if t.sample_sizes and marker in t.sample_sizes:
                n_info = f' (N={t.sample_sizes[marker]})'
            for col, text in enumerate([marker, f'{len(alleles)}{n_info}']):
                item = QTableWidgetItem(text)
                item.setFlags(item.flags() & ~no_edit)
                self._detail_tbl.setItem(i, col, item)

    def _on_select_mutation(self, row: int):
        if row < 0 or row >= len(self._mut_tables):
            return
        mt = self._mut_tables[row]
        meta = '  ·  '.join(
            p for p in (mt.name, mt.source, mt.version) if p)
        self._mut_detail_label.setText(meta)
        markers = sorted(mt.markers.items())
        self._mut_detail_tbl.setRowCount(len(markers))
        no_edit = _no_edit_flag()
        for i, (marker, spec) in enumerate(markers):
            f_str = (f'{spec.female_rate:.4g}'
                     if spec.female_rate is not None else '—')
            m_str = (f'{spec.male_rate:.4g}'
                     if spec.male_rate is not None else '—')
            for col, text in enumerate([
                marker,
                f'{spec.rate:.4g}',
                f_str,
                m_str,
                f'{spec.range:.3g}',
            ]):
                item = QTableWidgetItem(text)
                item.setFlags(item.flags() & ~no_edit)
                self._mut_detail_tbl.setItem(i, col, item)
