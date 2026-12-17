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

"""Qt dialog for exporting CODIS CMF (3.2 / 3.3 / Rapid) and DDEM 0.9 XML."""

from datetime import datetime
from os.path import splitext

from pyqtgraph import FileDialog
from pyqtgraph.Qt.QtCore import Qt
from pyqtgraph.Qt.QtWidgets import (
    QComboBox,
    QDialog,
    QDialogButtonBox,
    QGridLayout,
    QHBoxLayout,
    QHeaderView,
    QLabel,
    QLineEdit,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
    QWidget,
)

from . import codisexport as _ce


class CODISExportDialog(QDialog):
    def __init__(self, file_states, tab_names, iface, parent=None):
        super().__init__(parent)
        self._states = file_states
        self._tab_names = tab_names
        self._msg = iface
        self.setWindowTitle(self._t("codiscmftitle", "CODIS CMF Export"))
        self.setMinimumWidth(760)
        self._build_ui()
        self._on_format_changed()

    # ── Localisation helper ────────────────────────────────────────────────
    def _t(self, key, default):
        # New CMF-3.3/Rapid strings fall back to English when a translation is
        # absent for the active language.
        return self._msg.get(key, default)

    # ── Qt enum helpers (PyQt5 vs PyQt6/PySide6) ───────────────────────────
    @staticmethod
    def _checked_state():
        try:
            return Qt.Checked
        except AttributeError:
            return Qt.CheckState.Checked

    @staticmethod
    def _unchecked_state():
        try:
            return Qt.Unchecked
        except AttributeError:
            return Qt.CheckState.Unchecked

    # ── UI construction ────────────────────────────────────────────────────
    def _build_ui(self):
        root_layout = QVBoxLayout(self)
        root_layout.setSpacing(8)

        # Format selector
        fmt_grid = QGridLayout()
        fmt_grid.setHorizontalSpacing(8)
        self._format = QComboBox()
        self._format.addItems(_ce.EXPORT_FORMATS)
        self._format.currentIndexChanged.connect(self._on_format_changed)
        fmt_grid.addWidget(QLabel(self._t("codisformat", "Format:")), 0, 0)
        fmt_grid.addWidget(self._format, 0, 1)
        fmt_grid.setColumnStretch(2, 1)
        root_layout.addLayout(fmt_grid)

        # Header / session fields (shared by all formats)
        grid = QGridLayout()
        grid.setHorizontalSpacing(8)
        grid.setVerticalSpacing(6)

        self._dest_ori = QLineEdit()
        self._dest_ori.setMaxLength(10)
        self._source_lab = QLineEdit()
        self._source_lab.setMaxLength(10)
        self._submit_user = QLineEdit()
        self._submit_user.setMaxLength(20)
        self._batch_id = QLineEdit()
        self._batch_id.setMaxLength(32)
        self._kit = QLineEdit()
        self._kit.setMaxLength(32)
        self._ddem_kit = QComboBox()
        self._ddem_kit.addItem("", "")
        for k in _ce.DDEM_KITS:
            self._ddem_kit.addItem(k.strip(), k)
        kit_wrap = QWidget()
        kit_layout = QHBoxLayout(kit_wrap)
        kit_layout.setContentsMargins(0, 0, 0, 0)
        kit_layout.addWidget(self._kit)
        kit_layout.addWidget(self._ddem_kit)
        self._dt = QLineEdit()
        self._dt.setText(datetime.now().strftime("%Y-%m-%dT%H:%M:%S"))

        self._dest_ori_lbl = QLabel(self._msg["codisdestori"])
        fields = [
            (0, 0, self._dest_ori_lbl,                  self._dest_ori),
            (0, 2, QLabel(self._msg["codissourcelab"]), self._source_lab),
            (1, 0, QLabel(self._msg["codisanalyst"]),   self._submit_user),
            (1, 2, QLabel(self._msg["codisbatch"]),     self._batch_id),
            (2, 0, QLabel(self._msg["codiskit"]),       kit_wrap),
            (2, 2, QLabel(self._msg["codisdt"]),        self._dt),
        ]
        for row, col, label_widget, widget in fields:
            grid.addWidget(label_widget, row, col)
            grid.addWidget(widget,       row, col + 1)
        root_layout.addLayout(grid)

        # Rapid-only header block (Message ID + device fields)
        self._rapid_box = QWidget()
        rgrid = QGridLayout(self._rapid_box)
        rgrid.setContentsMargins(0, 0, 0, 0)
        rgrid.setHorizontalSpacing(8)
        rgrid.setVerticalSpacing(6)
        self._msg_id = QLineEdit("1")
        self._instr_id = QLineEdit()
        self._instr_id.setMaxLength(32)
        self._manuf = QLineEdit()
        self._manuf.setMaxLength(32)
        self._model = QLineEdit()
        self._model.setMaxLength(32)
        self._softver = QLineEdit()
        self._softver.setMaxLength(32)
        rapid_fields = [
            (0, 0, self._t("codismsgid", "Message ID:"),         self._msg_id),
            (0, 2, self._t("codisinstrid", "Instrument ID:"),    self._instr_id),
            (1, 0, self._t("codismanuf", "Manufacturer:"),       self._manuf),
            (1, 2, self._t("codismodel", "Model:"),              self._model),
            (2, 0, self._t("codissoftver", "Software version:"), self._softver),
        ]
        for row, col, label, widget in rapid_fields:
            rgrid.addWidget(QLabel(label), row, col)
            rgrid.addWidget(widget,        row, col + 1)
        rgrid.setColumnStretch(1, 1)
        rgrid.setColumnStretch(3, 1)
        root_layout.addWidget(self._rapid_box)

        root_layout.addWidget(QLabel(self._msg["codisspecimens"]))

        # Specimen table: cols 4–6 are Rapid-only, cols 7–9 are DDEM-only.
        self._COL_UNIQUE, self._COL_FPDT, self._COL_OFFENSE = 4, 5, 6
        self._COL_CASEID, self._COL_SOURCEID, self._COL_PARTIAL = 7, 8, 9
        self._table = QTableWidget(len(self._states), 10)
        self._table.setHorizontalHeaderLabels([
            "✓",
            self._msg["codisfile"],
            self._msg["codisspecimenid"],
            self._msg["codiscategory"],
            self._t("codisuniqueevent", "Unique Event ID"),
            self._t("codisfingerprintdt", "Fingerprint date/time"),
            self._t("codisarrestoffense", "Arrest offense"),
            self._t("ddemcaseid", "Case ID"),
            self._t("ddemsourceid", "Source ID"),
            self._t("ddempartial", "Partial"),
        ])
        hdr = self._table.horizontalHeader()
        try:
            _to_contents = QHeaderView.ResizeToContents
            _stretch = QHeaderView.Stretch
        except AttributeError:
            _to_contents = QHeaderView.ResizeMode.ResizeToContents
            _stretch = QHeaderView.ResizeMode.Stretch
        hdr.setSectionResizeMode(0, _to_contents)
        for c in range(1, 9):
            hdr.setSectionResizeMode(c, _stretch)
        hdr.setSectionResizeMode(self._COL_PARTIAL, _to_contents)
        self._table.verticalHeader().setVisible(False)

        _checked = self._checked_state()
        _unchecked = self._unchecked_state()
        try:
            _checkable = Qt.ItemIsUserCheckable | Qt.ItemIsEnabled
            _no_edit = Qt.ItemIsEditable
        except AttributeError:
            _checkable = (Qt.ItemFlag.ItemIsUserCheckable
                          | Qt.ItemFlag.ItemIsEnabled)
            _no_edit = Qt.ItemFlag.ItemIsEditable

        dt_default = self._dt.text()
        self._cat_combos = []
        self._source_id_combos = []
        for i, (_state, name) in enumerate(zip(self._states, self._tab_names)):
            chk_item = QTableWidgetItem()
            chk_item.setCheckState(_checked)
            chk_item.setFlags(_checkable)
            self._table.setItem(i, 0, chk_item)

            name_item = QTableWidgetItem(name)
            name_item.setFlags(name_item.flags() & ~_no_edit)
            self._table.setItem(i, 1, name_item)

            spec_id = splitext(name)[0][:24]
            self._table.setItem(i, 2, QTableWidgetItem(spec_id))

            cat_combo = QComboBox()
            cat_combo.addItems(_ce.SPECIMEN_CATEGORIES)
            self._table.setCellWidget(i, 3, cat_combo)
            self._cat_combos.append(cat_combo)

            # Rapid-only cells, prefilled with sensible defaults.
            self._table.setItem(i, self._COL_UNIQUE, QTableWidgetItem(spec_id))
            self._table.setItem(i, self._COL_FPDT, QTableWidgetItem(dt_default))
            self._table.setItem(i, self._COL_OFFENSE, QTableWidgetItem(""))

            # DDEM-only cells.
            self._table.setItem(i, self._COL_CASEID, QTableWidgetItem(""))
            src_combo = QComboBox()
            src_combo.addItems(_ce.DDEM_SOURCE_IDS)
            self._table.setCellWidget(i, self._COL_SOURCEID, src_combo)
            self._source_id_combos.append(src_combo)
            partial_item = QTableWidgetItem()
            partial_item.setCheckState(_unchecked)
            partial_item.setFlags(_checkable)
            self._table.setItem(i, self._COL_PARTIAL, partial_item)

        root_layout.addWidget(self._table)

        # Warnings for tabs missing panel or sized peaks
        warn_parts = []
        if any(not s.panel_data for s in self._states):
            warn_parts.append(self._msg["codisnopanel"])
        if any(len(s.peaksizes) == 0 for s in self._states):
            warn_parts.append(self._msg["codisnosize"])
        if warn_parts:
            warn_lbl = QLabel("\n".join(warn_parts))
            warn_lbl.setStyleSheet("color: orange;")
            warn_lbl.setWordWrap(True)
            root_layout.addWidget(warn_lbl)

        # Dialog buttons
        try:
            btns = QDialogButtonBox(
                QDialogButtonBox.Ok | QDialogButtonBox.Cancel)
            export_btn = btns.button(QDialogButtonBox.Ok)
        except AttributeError:
            btns = QDialogButtonBox(
                QDialogButtonBox.StandardButton.Ok
                | QDialogButtonBox.StandardButton.Cancel)
            export_btn = btns.button(QDialogButtonBox.StandardButton.Ok)
        export_btn.setText(self._msg["codisexport"])
        btns.accepted.connect(self._do_export)
        btns.rejected.connect(self.reject)
        root_layout.addWidget(btns)

    # ── Format switching ───────────────────────────────────────────────────
    def _on_format_changed(self, *_):
        fmt = self._format.currentText()
        is_rapid = fmt == _ce.FORMAT_RAPID
        is_ddem = fmt == _ce.FORMAT_DDEM_09
        self._rapid_box.setVisible(is_rapid)
        self._kit.setVisible(not is_ddem)
        self._ddem_kit.setVisible(is_ddem)
        self._dest_ori_lbl.setText(
            self._t("ddemdestlab", "Destination Lab:")
            if is_ddem else self._msg["codisdestori"]
        )
        for col in (self._COL_UNIQUE, self._COL_FPDT, self._COL_OFFENSE):
            self._table.setColumnHidden(col, not is_rapid)
        for col in (self._COL_CASEID, self._COL_SOURCEID, self._COL_PARTIAL):
            self._table.setColumnHidden(col, not is_ddem)

        # Specimen-category list differs between standard, Rapid CMF and DDEM.
        if is_ddem:
            for combo in self._cat_combos:
                previous = combo.currentData() or combo.currentText()
                combo.blockSignals(True)
                combo.clear()
                for zh, en in _ce.DDEM_CATEGORY_ITEMS:
                    combo.addItem(f"{zh} ({en})", zh)
                idx = combo.findData(previous)
                if idx >= 0:
                    combo.setCurrentIndex(idx)
                combo.blockSignals(False)
        else:
            categories = (_ce.RAPID_SPECIMEN_CATEGORIES if is_rapid
                          else _ce.SPECIMEN_CATEGORIES)
            for combo in self._cat_combos:
                previous = combo.currentData() or combo.currentText()
                combo.blockSignals(True)
                combo.clear()
                combo.addItems(categories)
                if previous in categories:
                    combo.setCurrentText(previous)
                combo.blockSignals(False)

    # ── Export logic ─────────────────────────────────────────────────────────
    def _selected_rows(self):
        # Yield (table_index, FileState) for every checked, non-empty-loci row.
        checked = self._checked_state()
        for i, state in enumerate(self._states):
            if self._table.item(i, 0).checkState() == checked:
                yield i, state

    def _cell_text(self, row, col):
        item = self._table.item(row, col)
        return (item.text() if item else "").strip()

    def _do_export(self):
        export_format = self._format.currentText()
        if export_format == _ce.FORMAT_RAPID:
            xml_str = self._build_rapid()
        elif export_format == _ce.FORMAT_DDEM_09:
            xml_str = self._build_ddem()
        else:
            xml_str = self._build_standard(export_format)
        if xml_str is None:
            return  # a validation error was already reported

        if export_format == _ce.FORMAT_DDEM_09:
            title = self._t("ddemsave", "Save DDEM XML")
            file_filter = "DDEM XML (*.xml)"
        else:
            title = self._msg["codissave"]
            file_filter = "CODIS XML (*.xml)"
        fname, _ = FileDialog.getSaveFileName(self, title, "", file_filter)
        if not fname:
            return
        if not fname.lower().endswith(".xml"):
            fname += ".xml"
        with open(fname, "w", encoding="UTF-8") as f:
            f.write(xml_str)
        self.accept()

    def _build_standard(self, export_format):
        dest_ori = self._dest_ori.text().strip()
        source_lab = self._source_lab.text().strip()
        submit_user = self._submit_user.text().strip()
        submit_dt = self._dt.text().strip()
        if not all([dest_ori, source_lab, submit_user, submit_dt]):
            _ce.msgbox("", self._msg["codisvalidation"], 1)
            return None

        valid_loci = _ce.valid_loci_for(export_format)
        rows = []
        for i, state in self._selected_rows():
            spec_id = self._cell_text(i, 2)
            if not spec_id:
                _ce.msgbox("", self._msg["codisemptyid"], 1)
                return None
            loci = _ce.extract_loci(state, valid_loci)
            if not loci:
                continue  # a specimen with no loci is not a valid CMF specimen
            rows.append({
                "specimen_id": spec_id,
                "category": self._cat_combos[i].currentText(),
                "comment": "",
                "loci": loci,
            })

        if not rows:
            _ce.msgbox("", self._msg["codisnorows"], 1)
            return None

        version = "3.3" if export_format == _ce.FORMAT_CMF_33 else "3.2"
        return _ce.build_codis_xml(
            rows, dest_ori, source_lab, submit_user, submit_dt,
            self._batch_id.text().strip(), self._kit.text().strip(),
            version=version)

    def _build_rapid(self):
        dest_ori = self._dest_ori.text().strip()
        source_ori = self._source_lab.text().strip()
        msg_creator = self._submit_user.text().strip()
        msg_dt = self._dt.text().strip()
        msg_id = self._msg_id.text().strip()
        instr_id = self._instr_id.text().strip()

        rapid_msg = self._t(
            "codisrapidvalidation",
            "Rapid Import requires Destination ORI, Source ORI, Message "
            "Creator User ID, Message date/time, Message ID and Instrument "
            "ID, plus per specimen: Unique Event ID, Fingerprint date/time "
            "and Arrest offense.")
        if not all([dest_ori, source_ori, msg_creator, msg_dt, instr_id]) \
                or not msg_id.isdigit() or int(msg_id) < 1:
            _ce.msgbox("", rapid_msg, 1)
            return None

        instrument = {
            "id": instr_id,
            "manufacturer": self._manuf.text().strip(),
            "model": self._model.text().strip(),
            "software_version": self._softver.text().strip(),
        }

        rows = []
        for i, state in self._selected_rows():
            spec_id = self._cell_text(i, 2)
            if not spec_id:
                _ce.msgbox("", self._msg["codisemptyid"], 1)
                return None
            unique_event = self._cell_text(i, self._COL_UNIQUE)
            fingerprint_dt = self._cell_text(i, self._COL_FPDT)
            arrest_offense = self._cell_text(i, self._COL_OFFENSE)
            if not all([unique_event, fingerprint_dt, arrest_offense]):
                _ce.msgbox("", rapid_msg, 1)
                return None
            loci = _ce.extract_loci(state, _ce.CODIS_LOCI_33)
            if not loci:
                continue
            rows.append({
                "specimen_id": spec_id,
                "category": self._cat_combos[i].currentText(),
                "unique_event": unique_event,
                "fingerprint_dt": fingerprint_dt,
                "arrest_offense": arrest_offense,
                "comment": "",
                "loci": loci,
            })

        if not rows:
            _ce.msgbox("", self._msg["codisnorows"], 1)
            return None

        return _ce.build_rapid_cmf_xml(
            rows, dest_ori, source_ori, msg_creator, msg_dt, int(msg_id),
            instrument, self._batch_id.text().strip(),
            self._kit.text().strip())

    def _build_ddem(self):
        dest_lab = self._dest_ori.text().strip()
        source_lab = self._source_lab.text().strip()
        submit_user = self._submit_user.text().strip()
        submit_dt = self._dt.text().strip()
        ddem_msg = self._t(
            "ddemvalidation",
            "DDEM 0.9 requires Destination Lab (1-10 chars), Source Lab "
            "(1-10 chars), Submit User ID (1-20 chars), and ISO-8601 "
            "date/time (1900-2079).")
        if not all([dest_lab, source_lab, submit_user, submit_dt]):
            _ce.msgbox("", ddem_msg, 1)
            return None

        checked = self._checked_state()
        rows = []
        seen_ids = set()
        for i, state in self._selected_rows():
            spec_id = self._cell_text(i, 2)
            if not spec_id:
                _ce.msgbox("", self._msg["codisemptyid"], 1)
                return None
            loci = _ce.extract_loci(state, _ce.DDEM_LOCI_09)
            if not loci:
                continue
            if spec_id in seen_ids:
                _ce.msgbox(
                    "",
                    self._t("ddemdupid",
                            "Duplicate Specimen ID: {id}").format(id=spec_id),
                    1,
                )
                return None
            seen_ids.add(spec_id)
            cat_combo = self._cat_combos[i]
            category = cat_combo.currentData() or cat_combo.currentText()
            partial_item = self._table.item(i, self._COL_PARTIAL)
            partial = (partial_item is not None
                       and partial_item.checkState() == checked)
            rows.append({
                "specimen_id": spec_id,
                "category": category,
                "comment": "",
                "case_id": self._cell_text(i, self._COL_CASEID)[:32],
                "source_id": self._source_id_combos[i].currentText(),
                "partial": partial,
                "loci": loci,
            })

        if not rows:
            _ce.msgbox("", self._msg["codisnorows"], 1)
            return None

        kit = self._ddem_kit.currentData() or ""
        try:
            return _ce.build_ddem_xml(
                rows, dest_lab, source_lab, submit_user, submit_dt,
                self._batch_id.text().strip(), kit)
        except ValueError as exc:
            _ce.msgbox("", str(exc), 1)
            return None
