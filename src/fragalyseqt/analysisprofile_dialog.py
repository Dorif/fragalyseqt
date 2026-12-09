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

"""Dialog for saving a named analysis-settings profile with conflict prompt."""
from __future__ import annotations

from pyqtgraph.Qt.QtWidgets import (
    QDialog,
    QDialogButtonBox,
    QFormLayout,
    QLineEdit,
    QMessageBox,
)

from .analysisprofiles import DEFAULT_PROFILE_NAME
from .boxes import msgbox


def _save_cancel_buttons():
    if hasattr(QDialogButtonBox, 'StandardButton'):
        sb = QDialogButtonBox.StandardButton
        return sb.Save | sb.Cancel
    return QDialogButtonBox.Save | QDialogButtonBox.Cancel


def _msgbox_role(name: str):
    if hasattr(QMessageBox, 'ButtonRole'):
        return getattr(QMessageBox.ButtonRole, name)
    return getattr(QMessageBox, name)


def _msgbox_icon(name: str):
    if hasattr(QMessageBox, 'Icon'):
        return getattr(QMessageBox.Icon, name)
    return getattr(QMessageBox, name)


class SaveAnalysisProfileDialog(QDialog):
    """Prompt for a profile name with rename/overwrite conflict check."""

    def __init__(self, existing_names=None, ifacemsg=None,
                 initial_name: str = '', parent=None):
        super().__init__(parent)
        self.ifacemsg = ifacemsg or {}
        self.existing_names = {
            n.strip().casefold()
            for n in (existing_names or ())
            if n and n.strip()
        }
        self._reserved_names = {
            DEFAULT_PROFILE_NAME.casefold(),
            self.ifacemsg.get(
                'analysis_profile_default', DEFAULT_PROFILE_NAME
            ).strip().casefold(),
        }
        self.selected_name: str = ''
        self.overwrite_confirmed: bool = False

        self.setWindowTitle(
            self.ifacemsg.get(
                'analysis_profile_save_title', 'Save Analysis Settings'
            )
        )
        self.setMinimumWidth(360)

        layout = QFormLayout(self)
        self.name_edit = QLineEdit()
        if initial_name:
            self.name_edit.setText(initial_name)
            self.name_edit.selectAll()
        layout.addRow(
            self.ifacemsg.get('analysis_profile_name_label', 'Profile name:'),
            self.name_edit,
        )

        self.button_box = QDialogButtonBox(_save_cancel_buttons())
        self.button_box.accepted.connect(self.accept)
        self.button_box.rejected.connect(self.reject)
        layout.addRow(self.button_box)

    def _ask_conflict_resolution(self, name: str) -> str:
        """Ask whether to overwrite an existing profile, rename, or cancel.

        Returns one of ``'overwrite'``, ``'rename'``, or ``'cancel'``.
        """
        mbox = QMessageBox(self)
        mbox.setIcon(_msgbox_icon('Question'))
        mbox.setWindowTitle(
            self.ifacemsg.get(
                'analysis_profile_exists_title', 'Profile Already Exists'
            )
        )
        template = self.ifacemsg.get(
            'analysis_profile_exists_msg',
            'A settings profile named "{name}" already exists.\n'
            'Overwrite it (a new version will be appended to history) '
            'or choose a different name?',
        )
        mbox.setText(template.format(name=name))
        overwrite_btn = mbox.addButton(
            self.ifacemsg.get('analysis_profile_overwrite', 'Overwrite'),
            _msgbox_role('AcceptRole'),
        )
        rename_btn = mbox.addButton(
            self.ifacemsg.get('analysis_profile_rename', 'Rename'),
            _msgbox_role('ActionRole'),
        )
        cancel_btn = mbox.addButton(
            QMessageBox.StandardButton.Cancel
            if hasattr(QMessageBox, 'StandardButton')
            else QMessageBox.Cancel
        )
        mbox.setDefaultButton(rename_btn)
        mbox.exec()
        clicked = mbox.clickedButton()
        if clicked is overwrite_btn:
            return 'overwrite'
        if clicked is rename_btn:
            return 'rename'
        if clicked is cancel_btn:
            return 'cancel'
        return 'cancel'

    def accept(self):
        name = self.name_edit.text().strip()
        title = self.ifacemsg.get(
            'analysis_profile_save_title', 'Save Analysis Settings'
        )
        if not name:
            msgbox(
                title,
                self.ifacemsg.get(
                    'analysis_profile_empty', 'Please enter a profile name.'
                ),
                1,
            )
            self.name_edit.setFocus()
            return
        if name.casefold() in self._reserved_names:
            msgbox(
                title,
                self.ifacemsg.get(
                    'analysis_profile_reserved',
                    'The built-in Default profile cannot be overwritten. '
                    'Please enter a different name.',
                ),
                1,
            )
            self.name_edit.setFocus()
            self.name_edit.selectAll()
            return
        if name.casefold() in self.existing_names:
            choice = self._ask_conflict_resolution(name)
            if choice == 'overwrite':
                self.selected_name = name
                self.overwrite_confirmed = True
                super().accept()
                return
            if choice == 'rename':
                self.overwrite_confirmed = False
                self.name_edit.setFocus()
                self.name_edit.selectAll()
                return
            self.overwrite_confirmed = False
            self.reject()
            return

        self.selected_name = name
        self.overwrite_confirmed = False
        super().accept()
