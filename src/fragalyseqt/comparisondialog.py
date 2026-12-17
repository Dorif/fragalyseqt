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

from math import isfinite, isinf, isnan, floor, log10
from os.path import isdir, join, dirname
from os import listdir
from pyqtgraph.Qt.QtWidgets import (QDialog, QVBoxLayout, QHBoxLayout, QLabel,
                                    QGridLayout, QComboBox, QPushButton,
                                    QRadioButton, QDoubleSpinBox, QSpinBox,
                                    QCheckBox, QDialogButtonBox, QGroupBox,
                                    QFormLayout, QTableWidget,
                                    QTableWidgetItem, QHeaderView, QWidget,
                                    QFileDialog,)
from pyqtgraph.Qt.QtGui import QColor
from pyqtgraph.Qt.QtCore import Qt
from .boxes import msgbox
from .forensicstats import (RELATIONSHIPS, THETA_SPINBOX_MAX,
                            estimate_theta_wc,
                            estimate_theta_small_population,)
from .freqdb import (load_freq_table, load_mutation_rate_table,
                     list_mutation_rate_tables, load_bundled_mutation_rates,)
from .comparison import (allele_calls_from_state, compare_identity,
                         compare_kinship, export_comparison_csv,)
from .pdfreport import export_comparison_pdf
from .refprofile import (list_profiles_multi, get_profile, store_profile,
                         profiles_from_codis_xml)

_SUP_TABLE = str.maketrans('0123456789-', '⁰¹²³⁴⁵⁶⁷⁸⁹⁻')

# Frequency table preselected when the comparison dialog opens. Must match the
# "name" field of src/fragalyseqt/freqtables/STRidER_2025_Combined.json.
_DEFAULT_TABLE_NAME = 'STRidER 2025 — Entire Database'


def _fmt_lr(val: float) -> str:
    if isnan(val):
        return 'N/A'
    if not isfinite(val):
        return '∞' if val > 0 else '-∞'
    if val == 0:
        return '0'
    exp = int(floor(log10(abs(val))))
    if abs(exp) < 4:
        return f'{val:.4g}'
    mantissa = val / 10 ** exp
    sup = str(exp).translate(_SUP_TABLE)
    return f'{mantissa:.2f}×10{sup}'


class ThetaEstimatorDialog(QDialog):
    """Dialog to estimate a realistic Balding–Nichols θ (FST) value either
    empirically across loaded subpopulation frequency tables (Weir & Cockerham
    1984) or from small/isolated population parameters (Ne, migration m, or
    generations of pure drift t).
    """

    def __init__(self, tables: list, iface: dict, parent=None):
        super().__init__(parent)
        self._tables = list(tables)
        self._msg = iface
        self.estimated_theta: float | None = None
        self.estimated_source: str = ''
        self.setWindowTitle(
            iface.get('cmp_theta_dlg_title', 'Estimate Balding–Nichols θ (FST)'))
        self.setMinimumWidth(460)
        self._build_ui()
        self._recompute()

    def _t(self, key: str, fallback: str) -> str:
        return self._msg.get(key, fallback)

    def _build_ui(self):
        layout = QVBoxLayout(self)
        layout.setSpacing(8)

        self._emp_radio = QRadioButton(
            self._t('cmp_theta_empirical',
                    'Empirical FST across loaded populations (Weir–Cockerham)'))
        self._iso_radio = QRadioButton(
            self._t('cmp_theta_small_pop',
                    'Small / isolated population (Ne & migration / drift)'))

        self._emp_estimate = None
        self._emp_error = ''
        try:
            self._emp_estimate = estimate_theta_wc(self._tables)
        except Exception as exc:
            self._emp_error = str(exc)

        if self._emp_estimate is not None:
            self._emp_radio.setChecked(True)
        else:
            self._emp_radio.setEnabled(False)
            self._iso_radio.setChecked(True)

        layout.addWidget(self._emp_radio)
        self._emp_info = QLabel()
        self._emp_info.setWordWrap(True)
        if self._emp_estimate is not None:
            est = self._emp_estimate
            self._emp_info.setText(
                f'θ ≈ {est.theta:.4f}  ({est.method}, '
                f'{est.n_populations} pop., {est.n_loci} loci)')
        else:
            self._emp_info.setText(self._emp_error)
        layout.addWidget(self._emp_info)

        layout.addWidget(self._iso_radio)

        iso_box = QGroupBox()
        form = QFormLayout(iso_box)

        self._ne_spin = QSpinBox()
        self._ne_spin.setRange(5, 1_000_000)
        self._ne_spin.setSingleStep(50)
        self._ne_spin.setValue(200)

        self._mig_spin = QDoubleSpinBox()
        self._mig_spin.setRange(0.0, 0.5)
        self._mig_spin.setDecimals(5)
        self._mig_spin.setSingleStep(0.001)
        self._mig_spin.setValue(0.005)

        self._gen_spin = QSpinBox()
        self._gen_spin.setRange(0, 10_000)
        self._gen_spin.setSingleStep(5)
        self._gen_spin.setValue(0)

        form.addRow(
            self._t('cmp_theta_ne', 'Effective population size (Ne):'),
            self._ne_spin)
        form.addRow(
            self._t('cmp_theta_mig', 'Migration rate per generation (m):'),
            self._mig_spin)
        form.addRow(
            self._t('cmp_theta_gen', 'Isolation generations (0 = equilibrium):'),
            self._gen_spin)
        self._iso_box = iso_box
        layout.addWidget(iso_box)

        self._preview_lbl = QLabel()
        self._preview_lbl.setWordWrap(True)
        layout.addWidget(self._preview_lbl)

        self._emp_radio.toggled.connect(self._recompute)
        self._iso_radio.toggled.connect(self._recompute)
        self._ne_spin.valueChanged.connect(self._recompute)
        self._mig_spin.valueChanged.connect(self._recompute)
        self._gen_spin.valueChanged.connect(self._recompute)

        try:
            ok_btn = QDialogButtonBox.Ok
            cancel_btn = QDialogButtonBox.Cancel
        except AttributeError:
            ok_btn = QDialogButtonBox.StandardButton.Ok
            cancel_btn = QDialogButtonBox.StandardButton.Cancel
        btns = QDialogButtonBox(ok_btn | cancel_btn)
        btns.accepted.connect(self.accept)
        btns.rejected.connect(self.reject)
        layout.addWidget(btns)

    def _recompute(self):
        iso_active = self._iso_radio.isChecked()
        self._iso_box.setEnabled(iso_active)
        self._mig_spin.setEnabled(iso_active and self._gen_spin.value() == 0)
        if not iso_active and self._emp_estimate is not None:
            est = self._emp_estimate
            self.estimated_theta = est.theta
            self.estimated_source = (
                f'{est.method}, {est.n_populations} pop., {est.n_loci} loci')
            self._preview_lbl.setText(
                f'<b>θ = {est.theta:.4f}</b> ({self.estimated_source})')
            return
        ne = self._ne_spin.value()
        gen = self._gen_spin.value()
        mig = self._mig_spin.value()
        val = estimate_theta_small_population(
            effective_n=ne,
            migration_rate=mig,
            generations_isolated=gen if gen > 0 else None,
        )
        self.estimated_theta = val
        if gen > 0:
            self.estimated_source = f'drift Ne={ne}, t={gen} gen'
        else:
            self.estimated_source = f'island model Ne={ne}, m={mig:g}'
        self._preview_lbl.setText(
            f'<b>θ = {val:.4f}</b> ({self.estimated_source})')


class ComparisonDialog(QDialog):
    def __init__(self, file_states, tab_names, freqtables_dir, iface,
                 db=None, parent=None, sources=None,
                 mutationrates_dir=None):
        super().__init__(parent)
        self._states = file_states
        self._tab_names = tab_names
        self._ftdir = freqtables_dir
        self._mrdir = (mutationrates_dir
                       or join(dirname(freqtables_dir), 'mutationrates'))
        self._msg = iface
        # Profiles may live in more than one database. `sources` is a list of
        # (source_key, label, db) triples; a bare `db=` still works and is
        # treated as a single unlabelled source.
        if sources is None:
            sources = [('db', '', db)] if db is not None else []
        self._sources = [s for s in sources if s[2] is not None]
        self._dbs = {key: sdb for key, _label, sdb in self._sources}
        # The database CODIS imports go to, and the one a bare db= refers to.
        self._db = self._sources[-1][2] if self._sources else None
        self._tables: dict = {}
        self._mut_tables: dict = {}
        self._theta_source: str = ''
        self._setting_theta = False
        self._last_result = None
        self.setWindowTitle(iface['cmp_title'])
        self.setMinimumWidth(720)
        self._build_ui()
        self._refresh_tables()
        self._refresh_mutation_tables()

    def _t(self, key: str, fallback: str) -> str:
        return self._msg.get(key, fallback)

    def _build_ui(self):
        layout = QVBoxLayout(self)
        layout.setSpacing(8)

        grid = QGridLayout()
        grid.setVerticalSpacing(6)
        grid.setHorizontalSpacing(8)

        self._prof1_combo = QComboBox()
        self._prof2_combo = QComboBox()
        self._populate_profile_combo(self._prof1_combo, default_second=False)
        self._populate_profile_combo(self._prof2_combo, default_second=True)

        self._table_combo = QComboBox()
        self._table_combo.currentIndexChanged.connect(self._on_table_changed)

        ft_row = QWidget()
        ft_layout = QHBoxLayout(ft_row)
        ft_layout.setContentsMargins(0, 0, 0, 0)
        ft_layout.addWidget(self._table_combo, 1)
        if self._db is not None:
            import_codis_btn = QPushButton(self._msg['cmp_import_codis'])
            import_codis_btn.clicked.connect(self._import_codis)
            ft_layout.addWidget(import_codis_btn)

        self._theta_spin = QDoubleSpinBox()
        self._theta_spin.setRange(0.0, THETA_SPINBOX_MAX)
        self._theta_spin.setDecimals(4)
        self._theta_spin.setSingleStep(0.005)
        self._theta_spin.setValue(0.01)
        self._theta_spin.valueChanged.connect(self._on_theta_manual_change)

        theta_row = QWidget()
        theta_layout = QHBoxLayout(theta_row)
        theta_layout.setContentsMargins(0, 0, 0, 0)
        theta_layout.addWidget(self._theta_spin, 1)
        self._estimate_theta_btn = QPushButton(
            self._t('cmp_estimate_theta', 'Estimate θ…'))
        self._estimate_theta_btn.clicked.connect(self._open_theta_estimator)
        theta_layout.addWidget(self._estimate_theta_btn)

        grid.addWidget(QLabel(self._msg['cmp_prof1']), 0, 0)
        grid.addWidget(self._prof1_combo, 0, 1)
        grid.addWidget(QLabel(self._msg['cmp_prof2']), 1, 0)
        grid.addWidget(self._prof2_combo, 1, 1)
        grid.addWidget(QLabel(self._msg['cmp_freqtable']), 2, 0)
        grid.addWidget(ft_row, 2, 1)
        grid.addWidget(QLabel(self._msg['cmp_theta']), 3, 0)
        grid.addWidget(theta_row, 3, 1)
        layout.addLayout(grid)

        mode_row = QHBoxLayout()
        self._mode_id = QRadioButton(self._msg['cmp_identity'])
        self._mode_ki = QRadioButton(self._msg['cmp_kinship'])
        self._mode_id.setChecked(True)
        mode_row.addWidget(self._mode_id)
        mode_row.addWidget(self._mode_ki)
        mode_row.addStretch()
        layout.addLayout(mode_row)

        rel_row = QHBoxLayout()
        self._rel_label = QLabel(
            self._t('cmp_h1', self._msg['cmp_relationship']))
        self._rel_combo = QComboBox()
        for name in RELATIONSHIPS:
            self._rel_combo.addItem(name)
        self._rel_combo.setCurrentText('Half Siblings')
        self._alt_rel_label = QLabel(
            self._t('cmp_h2', 'Alternative H2:'))
        self._alt_rel_combo = QComboBox()
        for name in RELATIONSHIPS:
            self._alt_rel_combo.addItem(name)
        self._alt_rel_combo.setCurrentText('Unrelated')
        rel_row.addWidget(self._rel_label)
        rel_row.addWidget(self._rel_combo)
        rel_row.addWidget(self._alt_rel_label)
        rel_row.addWidget(self._alt_rel_combo)
        rel_row.addStretch()
        layout.addLayout(rel_row)

        self._same_hyp_label = QLabel(
            self._t(
                'cmp_same_hyp_warn',
                'H1 and H2 are identical — LR is always 1 (Inconclusive).',
            ))
        self._same_hyp_label.setStyleSheet('color: #b46400;')
        self._same_hyp_label.setWordWrap(True)
        self._same_hyp_label.setVisible(False)
        layout.addWidget(self._same_hyp_label)

        mut_row = QHBoxLayout()
        self._mut_check = QCheckBox(
            self._t('cmp_account_mut', 'Account for mutations'))
        self._mut_check.setChecked(True)
        self._mut_label = QLabel(
            self._t('cmp_mut_table', 'Mutation rates:'))
        self._mut_combo = QComboBox()
        mut_row.addWidget(self._mut_check)
        mut_row.addWidget(self._mut_label)
        mut_row.addWidget(self._mut_combo, 1)
        layout.addLayout(mut_row)

        self._mut_fallback_check = QCheckBox(
            self._t('cmp_mut_math_fallback',
                    'Estimate missing locus rates mathematically (SMM)'))
        self._mut_fallback_check.setChecked(True)
        layout.addWidget(self._mut_fallback_check)

        self._mode_id.toggled.connect(self._on_mode_changed)
        self._rel_combo.currentIndexChanged.connect(self._on_mode_changed)
        self._alt_rel_combo.currentIndexChanged.connect(self._on_mode_changed)
        self._mut_check.toggled.connect(self._on_mode_changed)
        self._mut_combo.currentIndexChanged.connect(self._on_mode_changed)
        self._on_mode_changed()

        calc_btn = QPushButton(self._msg['cmp_calculate'])
        calc_btn.clicked.connect(self._calculate)
        layout.addWidget(calc_btn)

        self._results_widget = QWidget()
        res_layout = QVBoxLayout(self._results_widget)
        res_layout.setContentsMargins(0, 8, 0, 0)

        summary = QGridLayout()
        self._lr_val = QLabel()
        self._log10_val = QLabel()
        self._concl_val = QLabel()
        self._loci_val = QLabel()
        summary.addWidget(QLabel(self._msg['cmp_combined_lr']), 0, 0)
        summary.addWidget(self._lr_val, 0, 1)
        summary.addWidget(QLabel(self._msg['cmp_log10_lr']), 0, 2)
        summary.addWidget(self._log10_val, 0, 3)
        summary.addWidget(QLabel(self._msg['cmp_conclusion']), 1, 0)
        summary.addWidget(self._concl_val, 1, 1, 1, 3)
        summary.addWidget(self._loci_val, 2, 0, 1, 4)
        res_layout.addLayout(summary)

        self._tbl = QTableWidget()
        self._tbl.setColumnCount(7)
        self._tbl.setHorizontalHeaderLabels(['Marker', 'Profile 1',
                                             'Profile 2', 'p(a1)', 'p(a2)',
                                             'LR / KI', 'Note',])
        self._tbl.setMinimumHeight(180)
        hdr = self._tbl.horizontalHeader()
        try:
            hdr.setSectionResizeMode(QHeaderView.Stretch)
        except AttributeError:
            hdr.setSectionResizeMode(QHeaderView.ResizeMode.Stretch)
        self._tbl.verticalHeader().setVisible(False)
        res_layout.addWidget(self._tbl)

        btn_row = QHBoxLayout()
        export_btn = QPushButton(self._msg['cmp_export_csv'])
        export_btn.clicked.connect(self._export_csv)
        pdf_btn = QPushButton(self._msg['cmp_export_pdf'])
        pdf_btn.clicked.connect(self._export_pdf)
        close_btn = QPushButton('Close')
        close_btn.clicked.connect(self.reject)
        btn_row.addWidget(export_btn)
        btn_row.addWidget(pdf_btn)
        btn_row.addStretch()
        btn_row.addWidget(close_btn)
        res_layout.addLayout(btn_row)

        layout.addWidget(self._results_widget)
        self._results_widget.setVisible(False)

    def _populate_profile_combo(self, combo, default_second=False):
        combo.clear()
        for i, name in enumerate(self._tab_names):
            combo.addItem(name, ('tab', i))
        # Saved profiles from EVERY database, so the user can compare a
        # casework profile against a reference one in a single go.
        saved = list_profiles_multi(self._sources)
        if saved:
            # A separator only belongs BETWEEN two non-empty groups. With
            # no files open the saved profiles must start at index 0,
            # otherwise the combo opens on a blank separator row whose
            # itemData is None and no profile is selected at all.
            if combo.count():
                combo.insertSeparator(combo.count())
            multi = len(self._sources) > 1
            for p in saved:
                label = f"[{p['role'] or '—'}] {p['name']}"
                # Names repeat across databases, so say which one it is.
                if multi and p['source_label']:
                    label = f"{label} · {p['source_label']}"
                combo.addItem(label, ('profile', (p['source'], p['id'])))
        # Preselect a real entry, skipping separators: the second combo takes
        # the second selectable item so the dialog never opens with one and
        # the same profile compared against itself.
        selectable = [i for i in range(combo.count())
                      if combo.itemData(i) is not None]
        if not selectable:
            return
        if default_second and len(selectable) > 1:
            combo.setCurrentIndex(selectable[1])
        else:
            combo.setCurrentIndex(selectable[0])

    def _get_calls_for_combo(self, combo):
        data = combo.itemData(combo.currentIndex())
        if data is None:
            return []
        kind, ref = data
        if kind == 'tab':
            return allele_calls_from_state(self._states[ref])
        source_key, profile_id = ref
        # Profile ids are unique only within one database, so read the
        # profile back from the database it actually came from.
        return get_profile(self._dbs[source_key], profile_id).calls

    def _import_codis(self):
        path, _ = QFileDialog.getOpenFileName(
            self, self._msg['cmp_import_codis'], '',
            'XML (*.xml);;All files (*)')
        if not path:
            return
        try:
            profiles = profiles_from_codis_xml(path)
            if not profiles:
                msgbox(self._msg['cmp_title'], 'No specimens found in XML.', 1)
                return
            for p in profiles:
                store_profile(self._db, p)
            msgbox(self._msg['cmp_title'],
                   self._msg['cmp_codis_imported'].format(n=len(profiles)), 0)
            self._populate_profile_combo(self._prof1_combo,
                                         default_second=False)
            self._populate_profile_combo(self._prof2_combo, default_second=True)
        except Exception as exc:
            msgbox(self._msg['cmp_title'], str(exc), 2)

    def _on_theta_manual_change(self, _value):
        if not self._setting_theta:
            self._theta_source = ''

    def _apply_table_theta(self):
        table = self._tables.get(self._table_combo.currentText())
        if table is None or table.theta is None:
            return
        val = max(0.0, min(THETA_SPINBOX_MAX, float(table.theta)))
        self._setting_theta = True
        try:
            self._theta_spin.setValue(val)
        finally:
            self._setting_theta = False
        self._theta_source = ''

    def _on_table_changed(self, _index=None):
        self._apply_table_theta()

    def _open_theta_estimator(self):
        dlg = ThetaEstimatorDialog(
            list(self._tables.values()), self._msg, parent=self)
        if dlg.exec() and dlg.estimated_theta is not None:
            self._setting_theta = True
            try:
                self._theta_spin.setValue(dlg.estimated_theta)
            finally:
                self._setting_theta = False
            self._theta_source = dlg.estimated_source

    def _on_mode_changed(self):
        ki = self._mode_ki.isChecked()
        self._rel_label.setEnabled(ki)
        self._rel_combo.setEnabled(ki)
        self._alt_rel_label.setEnabled(ki)
        self._alt_rel_combo.setEnabled(ki)
        same_hyp = (ki and self._rel_combo.currentText()
                    == self._alt_rel_combo.currentText())
        self._same_hyp_label.setVisible(same_hyp)
        self._mut_check.setEnabled(ki)
        mut_on = ki and self._mut_check.isChecked()
        self._mut_label.setEnabled(mut_on)
        self._mut_combo.setEnabled(mut_on)
        math_only = self._mut_combo.currentData() is None
        self._mut_fallback_check.setEnabled(mut_on and not math_only)

    def _refresh_mutation_tables(self):
        self._mut_combo.clear()
        self._mut_tables.clear()
        paths = list_mutation_rate_tables(self._mrdir)
        for p in paths:
            try:
                mt = load_mutation_rate_table(p)
                self._mut_tables[mt.name] = mt
                self._mut_combo.addItem(mt.name, mt.name)
            except Exception:
                pass
        if not self._mut_tables:
            try:
                mt = load_bundled_mutation_rates()
                self._mut_tables[mt.name] = mt
                self._mut_combo.addItem(mt.name, mt.name)
            except Exception:
                pass
        self._mut_combo.addItem(
            self._t('cmp_mut_none_math',
                    'None (mathematical SMM estimate only)'),
            None,
        )
        self._mut_combo.setCurrentIndex(0)
        self._on_mode_changed()

    def _refresh_tables(self):
        self._table_combo.blockSignals(True)
        try:
            self._table_combo.clear()
            self._tables.clear()
            if isdir(self._ftdir):
                for fname in sorted(listdir(self._ftdir)):
                    if not fname.endswith('.json'):
                        continue
                    try:
                        t = load_freq_table(join(self._ftdir, fname))
                        self._tables[t.name] = t
                        self._table_combo.addItem(t.name)
                    except Exception:
                        pass
            self._select_default_table()
        finally:
            self._table_combo.blockSignals(False)
        self._apply_table_theta()

    def _select_default_table(self):
        # Preselect the STRidER 2025 whole-database table: it is the broadest
        # reference set shipped with FragalyseQt and the sensible starting
        # point for casework, whereas plain alphabetical order would land on
        # whichever population happens to sort first. Matched on the table's
        # declared name (not the file name) so renaming a file cannot silently
        # change the default; if that table is absent the first entry stays
        # selected.
        for i in range(self._table_combo.count()):
            if self._table_combo.itemText(i) == _DEFAULT_TABLE_NAME:
                self._table_combo.setCurrentIndex(i)
                return

    def _calculate(self):
        table = self._tables.get(self._table_combo.currentText())
        if table is None:
            msgbox(self._msg['cmp_title'], self._msg['cmp_no_table'], 1)
            return
        try:
            calls1 = self._get_calls_for_combo(self._prof1_combo)
            calls2 = self._get_calls_for_combo(self._prof2_combo)
        except Exception as exc:
            msgbox(self._msg['cmp_title'], str(exc), 2)
            return

        theta = self._theta_spin.value()
        if self._mode_id.isChecked():
            result = compare_identity(
                calls1, calls2, table, theta,
                theta_source=self._theta_source)
        else:
            rel = RELATIONSHIPS[self._rel_combo.currentText()]
            alt_rel = RELATIONSHIPS[self._alt_rel_combo.currentText()]
            acct_mut = self._mut_check.isChecked()
            mut_key = self._mut_combo.currentData()
            mut_table = self._mut_tables.get(mut_key) if mut_key else None
            # When the user explicitly selects "None (mathematical SMM estimate
            # only)", always enable the mathematical fallback so every locus
            # gets an Ohta–Kimura SMM estimate.
            allow_math = (True if mut_table is None
                          else self._mut_fallback_check.isChecked())
            result = compare_kinship(
                calls1, calls2, table, rel, theta,
                alt_rel=alt_rel,
                account_mutations=acct_mut,
                mutation_table=mut_table,
                allow_math_fallback=allow_math,
                theta_source=self._theta_source,
            )

        self._last_result = result
        self._show_result(result)

    def _show_result(self, result):
        self._lr_val.setText(_fmt_lr(result.combined_stat))
        self._log10_val.setText(
            f'{result.log10_stat:.2f}' if isfinite(result.log10_stat) else '—')
        self._concl_val.setText(result.verbal_scale)
        # Loci that genetically contradict each other, as opposed to loci
        # that simply could not be evaluated. Spelling out how many there are
        # keeps 'Supports exclusion' from looking unexplained.
        n_contradicting = sum(
            1 for locus in result.loci
            if not locus.included
            and ('profile mismatch' in locus.note
                 or 'sex discordance' in locus.note))

        extra_lines = []
        if result.mode == 'kinship' and result.relationship:
            h2_name = result.alt_relationship or 'Unrelated'
            extra_lines.append(f'H1: {result.relationship} vs H2: {h2_name}')
        if result.theta_source:
            extra_lines.append(
                f'θ = {result.theta:.4f} ({result.theta_source})')
        if result.mode == 'kinship' and result.mutations_enabled:
            msrc = result.mutation_source or 'Enabled'
            extra_lines.append(
                f'Mutations: {msrc}'
                + (f' (discordant rescued: {result.n_mutated})'
                   if result.n_mutated else ''))

        self._loci_val.setText(
            self._msg['cmp_loci_stat'].format(
                n=result.n_loci, m=result.n_excluded)
            + (f'\n{self._msg["cmp_only_in_1"]} {result.n_only_q}   '
               f'{self._msg["cmp_only_in_2"]} {result.n_only_r}'
               if result.n_only_q or result.n_only_r else '')
            + (f'\n{self._msg["cmp_contradicting"].format(n=n_contradicting)}'
               if n_contradicting else '')
            + (('\n' + '  ·  '.join(extra_lines)) if extra_lines else ''))

        grey = QColor(150, 150, 150)
        red = QColor(200, 40, 40)
        amber = QColor(180, 100, 0)
        try:
            no_edit = Qt.ItemIsEditable
        except AttributeError:
            no_edit = Qt.ItemFlag.ItemIsEditable

        self._tbl.setRowCount(len(result.loci))
        for row, l in enumerate(result.loci):
            q_str = '/'.join(str(a) for a in l.alleles_q if a is not None)
            r_str = '/'.join(str(a) for a in l.alleles_r if a is not None)
            p2_str = f'{l.freq_a2:.4f}' if l.freq_a2 is not None else '—'
            if not l.included:
                stat_str = 'excl.'
            elif isnan(l.locus_stat):
                stat_str = 'both excl.'
            elif isinf(l.locus_stat):
                stat_str = '∞'
            else:
                stat_str = f'{l.locus_stat:.4f}'
            for col, text in enumerate(
                    [l.marker, q_str, r_str,
                     f'{l.freq_a1:.4f}', p2_str, stat_str, l.note]):
                item = QTableWidgetItem(text)
                item.setFlags(item.flags() & ~no_edit)
                if not l.included:
                    # A contradiction must not look like a locus that was
                    # merely skipped: it is the reason for the conclusion.
                    contradicts = ('profile mismatch' in l.note
                                   or 'sex discordance' in l.note)
                    item.setForeground(red if contradicts else grey)
                elif isnan(l.locus_stat):
                    item.setForeground(red)
                elif l.note.startswith('mutation ('):
                    item.setForeground(amber)
                self._tbl.setItem(row, col, item)

        self._results_widget.setVisible(True)
        self.adjustSize()

    def _export_csv(self):
        if self._last_result is None:
            return
        path, _ = QFileDialog.getSaveFileName(
            self, self._msg['cmp_save_csv'],
            'comparison.csv', 'CSV (*.csv)')
        if not path:
            return
        with open(path, 'w', encoding='utf-8', newline='') as f:
            f.write(export_comparison_csv(self._last_result))

    def _export_pdf(self):
        if self._last_result is None:
            return
        path, _ = QFileDialog.getSaveFileName(
            self, self._msg['cmp_save_pdf'],
            'comparison.pdf', 'PDF (*.pdf)')
        if not path:
            return
        try:
            export_comparison_pdf(self._last_result, path)
        except Exception as exc:
            msgbox(self._msg['cmp_title'], str(exc), 2)
