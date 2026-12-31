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

"""Headless GUI tests for named analysis-settings profiles."""

import os

import pytest

pytest.importorskip('pyqtgraph')

os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')

from fragalyseqt import analysisprofile_dialog as apd  # noqa: E402
from fragalyseqt import fragalyseqt as fq  # noqa: E402
from fragalyseqt.analysisprofiles import (  # noqa: E402
    DEFAULT_ANALYSIS_PARAMS,
    DEFAULT_PROFILE_NAME,
    params_from_row,
    save_analysis_profile,
)
from fragalyseqt.database import RefProfileBackend, SQLiteBackend  # noqa: E402
from fragalyseqt.fragalyseqt import FileState, ifacemsg  # noqa: E402
from fragalyseqt.main import FragalyseApp  # noqa: E402


_KIT_DIR = os.path.join(
    os.path.dirname(__file__), '..', 'docs', 'TEST_FILES', 'NIST',
    'Single_Source', 'Promega PowerPlex Fusion 6C',
)
_SAMPLE_HID = os.path.join(_KIT_DIR, 'PPF6C_2800M.hid')
_SAMPLE_HID_2 = os.path.join(_KIT_DIR, 'PPF6C_NTD01.hid')


@pytest.fixture
def isolated_window(qapp, tmp_path):
    win = FragalyseApp()
    old_db = win._db
    old_refdb = win._refdb
    win._db = SQLiteBackend(str(tmp_path / 'casework.db'))
    win._refdb = RefProfileBackend(str(tmp_path / 'refprofiles.db'))
    if old_db is not None:
        old_db.close()
    if old_refdb is not None:
        old_refdb.close()
    yield win
    if win._soap_server is not None:
        win._soap_server.stop()
        win._soap_server = None
    win._db.close()
    win._refdb.close()
    win.close()
    win.deleteLater()
    qapp.processEvents()


def _add_synthetic_tab(win, name='sample.fsa'):
    st = FileState()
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
    win.file_tab.addTab(tab_w, name)
    win.file_tab.setCurrentIndex(len(win.file_states) - 1)
    return st


def test_new_tab_opens_with_default_profile_at_top_of_settings(
        isolated_window):
    win = isolated_window
    # Pre-populate DB with a custom profile before opening any tab (simulates
    # restarting the program when saved profiles already exist).
    save_analysis_profile(
        win._db,
        'HighSensitivity',
        {'min_height': 400, 'baseline_correction': True},
        created_by='tester',
    )

    st = _add_synthetic_tab(win, 'run1.fsa')
    layout = st.sidebar_controls.layout()
    combo_pos = layout.getItemPosition(layout.indexOf(st.profile_combo))
    save_pos = layout.getItemPosition(layout.indexOf(st.save_profile_btn))
    height_pos = layout.getItemPosition(layout.indexOf(st.getheight))

    # Profile dropdown + Save button sit above the parameter controls.
    assert combo_pos[0] < height_pos[0]
    assert save_pos[0] == combo_pos[0]

    # Default profile is selected on open, with default parameter values.
    assert st.profile_combo.currentIndex() == 0
    assert st.profile_combo.currentData() == DEFAULT_PROFILE_NAME
    combo_values = [
        st.profile_combo.itemData(i) for i in range(st.profile_combo.count())
    ]
    assert combo_values == [DEFAULT_PROFILE_NAME, 'HighSensitivity']

    assert int(round(st.getheight.value())) == (
        DEFAULT_ANALYSIS_PARAMS['min_height'])
    assert int(round(st.getwidth.value())) == (
        DEFAULT_ANALYSIS_PARAMS['min_width'])
    assert int(round(st.getprominence.value())) == (
        DEFAULT_ANALYSIS_PARAMS['min_prominence'])
    assert int(round(st.gethalfwin.value())) == (
        DEFAULT_ANALYSIS_PARAMS['halfwindow_width'])
    assert int(round(st.getpkwlen.value())) == (
        DEFAULT_ANALYSIS_PARAMS['peak_window'])
    assert st.bcd.isChecked() is DEFAULT_ANALYSIS_PARAMS['baseline_correction']
    assert st.do_BCD is DEFAULT_ANALYSIS_PARAMS['baseline_correction']
    assert int(round(st.allele_min_height.value())) == (
        DEFAULT_ANALYSIS_PARAMS['allele_min_height'])
    assert int(round(st.homo_min_height.value())) == (
        DEFAULT_ANALYSIS_PARAMS['homo_min_height'])


def test_settings_panel_labels_keep_compact_height_on_tall_window(
        isolated_window):
    from pyqtgraph.Qt.QtWidgets import QApplication, QLabel

    win = isolated_window
    win.resize(1920, 1080)
    st = _add_synthetic_tab(win, 'tall.fsa')
    win.show()
    QApplication.processEvents()

    layout = st.sidebar_controls.layout()
    labels = [
        layout.itemAt(i).widget()
        for i in range(layout.count())
        if isinstance(layout.itemAt(i).widget(), QLabel)
    ]
    assert labels
    for lbl in labels:
        assert lbl.height() <= max(40, lbl.sizeHint().height() * 2)

    # Profile label + selector stay at the top, not pushed down by a huge gap.
    assert st.profile_combo.y() < 80
    assert st.getheight.y() < 140
    # Extra vertical space goes below the last button.
    batch_bottom = st.batch_btn.y() + st.batch_btn.height()
    assert batch_bottom < st.sidebar_controls.height() - 100


def test_selecting_profile_applies_settings_and_default_restores(
        isolated_window, monkeypatch):
    win = isolated_window
    monkeypatch.setattr(fq, 'msgbox', lambda *a, **kw: None)
    save_analysis_profile(
        win._db,
        'MLPA_Profile',
        {
            'min_height': 310,
            'min_width': 6,
            'min_prominence': 210,
            'halfwindow_width': 25,
            'peak_window': 71,
            'baseline_correction': True,
            'size_standard': 'GS500LIZ',
            'sizing_method': 'Cubic spline sizing',
            'panel': '',
            'allele_min_height': 260,
            'homo_min_height': 480,
            'size_call': False,
        },
        created_by='tester',
    )

    st = _add_synthetic_tab(win, 'mlpa.fsa')
    idx = st.profile_combo.findData('MLPA_Profile')
    assert idx > 0
    st.profile_combo.setCurrentIndex(idx)

    assert int(round(st.getheight.value())) == 310
    assert int(round(st.getwidth.value())) == 6
    assert int(round(st.getprominence.value())) == 210
    assert int(round(st.gethalfwin.value())) == 25
    assert int(round(st.getpkwlen.value())) == 71
    assert st.bcd.isChecked() is True
    assert st.do_BCD is True
    assert st.ILS.currentText() == 'GS500LIZ'
    assert st.SM.currentText() == 'Cubic spline sizing'
    assert st.panel_combo.currentText() == ifacemsg['nopanel']
    assert int(round(st.allele_min_height.value())) == 260
    assert int(round(st.homo_min_height.value())) == 480

    # Switching back to Default restores built-in defaults.
    st.profile_combo.setCurrentIndex(0)
    assert int(round(st.getheight.value())) == (
        DEFAULT_ANALYSIS_PARAMS['min_height'])
    assert int(round(st.getwidth.value())) == (
        DEFAULT_ANALYSIS_PARAMS['min_width'])
    assert int(round(st.getprominence.value())) == (
        DEFAULT_ANALYSIS_PARAMS['min_prominence'])
    assert int(round(st.gethalfwin.value())) == (
        DEFAULT_ANALYSIS_PARAMS['halfwindow_width'])
    assert int(round(st.getpkwlen.value())) == (
        DEFAULT_ANALYSIS_PARAMS['peak_window'])
    assert st.bcd.isChecked() is False
    assert st.do_BCD is False
    assert st.ILS.currentText() == DEFAULT_ANALYSIS_PARAMS['size_standard']
    assert st.SM.currentText() == DEFAULT_ANALYSIS_PARAMS['sizing_method']
    assert int(round(st.allele_min_height.value())) == (
        DEFAULT_ANALYSIS_PARAMS['allele_min_height'])
    assert int(round(st.homo_min_height.value())) == (
        DEFAULT_ANALYSIS_PARAMS['homo_min_height'])


def test_save_dialog_enforces_uniqueness_rename_overwrite_and_reserved(
        qapp, monkeypatch):
    warnings = []
    monkeypatch.setattr(
        apd, 'msgbox',
        lambda header, msg, kind: warnings.append((header, msg, kind)),
    )

    dlg = apd.SaveAnalysisProfileDialog(
        existing_names=['Routine'],
        ifacemsg=ifacemsg,
    )
    accepted = []
    rejected = []
    dlg.accepted.connect(lambda: accepted.append(True))
    dlg.rejected.connect(lambda: rejected.append(True))

    # Empty name rejected with warning
    dlg.name_edit.setText('   ')
    dlg.accept()
    assert accepted == []
    assert len(warnings) == 1

    # Reserved Default name rejected case-insensitively
    dlg.name_edit.setText('default')
    dlg.accept()
    assert accepted == []
    assert len(warnings) == 2

    # Duplicate name -> Rename keeps dialog open so user can pick a new name
    monkeypatch.setattr(dlg, '_ask_conflict_resolution', lambda _n: 'rename')
    dlg.name_edit.setText('ROUTINE')
    dlg.accept()
    assert accepted == []
    assert rejected == []
    assert dlg.overwrite_confirmed is False

    # Entering a unique name now succeeds
    dlg.name_edit.setText('Routine_v2')
    dlg.accept()
    assert accepted == [True]
    assert dlg.selected_name == 'Routine_v2'
    assert dlg.overwrite_confirmed is False
    dlg.close()
    dlg.deleteLater()

    # Duplicate name -> Overwrite accepts with overwrite_confirmed=True
    dlg2 = apd.SaveAnalysisProfileDialog(
        existing_names=['Routine'],
        ifacemsg=ifacemsg,
    )
    accepted2 = []
    dlg2.accepted.connect(lambda: accepted2.append(True))
    monkeypatch.setattr(
        dlg2, '_ask_conflict_resolution', lambda _n: 'overwrite')
    dlg2.name_edit.setText('Routine')
    dlg2.accept()
    assert accepted2 == [True]
    assert dlg2.selected_name == 'Routine'
    assert dlg2.overwrite_confirmed is True
    dlg2.close()
    dlg2.deleteLater()

    # Duplicate name -> Cancel rejects the dialog
    dlg3 = apd.SaveAnalysisProfileDialog(
        existing_names=['Routine'],
        ifacemsg=ifacemsg,
    )
    rejected3 = []
    dlg3.rejected.connect(lambda: rejected3.append(True))
    monkeypatch.setattr(dlg3, '_ask_conflict_resolution', lambda _n: 'cancel')
    dlg3.name_edit.setText('Routine')
    dlg3.accept()
    assert rejected3 == [True]
    assert dlg3.overwrite_confirmed is False
    dlg3.close()
    dlg3.deleteLater()
    qapp.processEvents()


def test_save_profile_updates_all_tabs_and_appends_version_on_overwrite(
        isolated_window, monkeypatch):
    win = isolated_window
    tab1 = _add_synthetic_tab(win, 'a.fsa')
    tab2 = _add_synthetic_tab(win, 'b.fsa')
    notices = []
    monkeypatch.setattr(
        fq, 'msgbox',
        lambda header, msg, kind: notices.append((header, msg, kind)),
    )

    tab1.getheight.setValue(222)
    tab1.bcd.setChecked(True)

    class FakeSaveNew:
        def __init__(self, existing_names=None, ifacemsg=None,
                     initial_name='', parent=None):
            self.selected_name = 'CustomSTR'
            self.overwrite_confirmed = False

        def exec(self):
            return True

    monkeypatch.setattr(fq, 'SaveAnalysisProfileDialog', FakeSaveNew)
    win._save_analysis_profile(tab1)

    assert tab1.profile_combo.currentData() == 'CustomSTR'
    assert tab2.profile_combo.currentData() == DEFAULT_PROFILE_NAME
    assert tab2.profile_combo.findData('CustomSTR') > 0

    first_row = win._db.find_analysis_profile_by_name('CustomSTR')
    assert first_row is not None
    assert params_from_row(first_row)['min_height'] == 222
    assert params_from_row(first_row)['baseline_correction'] is True

    # Overwrite the same profile name -> append-only new row superseding old
    tab1.getheight.setValue(444)

    class FakeOverwrite:
        def __init__(self, existing_names=None, ifacemsg=None,
                     initial_name='', parent=None):
            assert 'CustomSTR' in list(existing_names or ())
            assert initial_name == 'CustomSTR'
            self.selected_name = 'CustomSTR'
            self.overwrite_confirmed = True

        def exec(self):
            return True

    monkeypatch.setattr(fq, 'SaveAnalysisProfileDialog', FakeOverwrite)
    win._save_analysis_profile(tab1)

    current_rows = win._db.get_analysis_profile_list()
    assert len(current_rows) == 1
    assert current_rows[0]['id'] != first_row['id']
    assert current_rows[0]['supersedes_id'] == first_row['id']
    assert params_from_row(current_rows[0])['min_height'] == 444

    # Historical row remains untouched in the append-only table.
    old_row = win._db.get_analysis_profile(first_row['id'])
    assert params_from_row(old_row)['min_height'] == 222


def test_readonly_tab_disables_profile_controls(isolated_window):
    win = isolated_window
    st = _add_synthetic_tab(win, 'ro.fsa')
    win._disable_tab_controls(st)
    assert st.profile_combo.isEnabled() is False
    assert st.save_profile_btn.isEnabled() is False


def test_batch_process_selects_active_profile_in_all_tabs(
        isolated_window, monkeypatch):
    win = isolated_window
    monkeypatch.setattr(fq, 'msgbox', lambda *a, **kw: None)
    save_analysis_profile(
        win._db,
        'BatchProfile',
        {
            'min_height': 320,
            'min_width': 5,
            'min_prominence': 190,
            'halfwindow_width': 20,
            'peak_window': 65,
            'baseline_correction': True,
            'size_standard': 'GS500LIZ',
            'sizing_method': 'Cubic spline sizing',
            'panel': '',
            'allele_min_height': 250,
            'homo_min_height': 450,
            'size_call': False,
        },
        created_by='tester',
    )

    tab1 = _add_synthetic_tab(win, 's1.fsa')
    tab2 = _add_synthetic_tab(win, 's2.fsa')
    tab3 = _add_synthetic_tab(win, 's3.fsa')
    ro_tab = _add_synthetic_tab(win, 'ro.fsa')
    ro_tab.readonly = True
    win._disable_tab_controls(ro_tab)

    # Simulate a tab whose dropdown predates a newly saved profile.
    save_analysis_profile(
        win._db,
        'LateProfile',
        {
            'min_height': 410,
            'baseline_correction': False,
            'size_call': False,
        },
        created_by='tester',
    )
    win._populate_profile_combo(
        tab1.profile_combo, selected_name=DEFAULT_PROFILE_NAME)

    win.file_tab.setCurrentIndex(0)
    idx = tab1.profile_combo.findData('BatchProfile')
    assert idx > 0
    tab1.profile_combo.setCurrentIndex(idx)

    assert tab2.profile_combo.currentData() == DEFAULT_PROFILE_NAME
    assert tab3.profile_combo.currentData() == DEFAULT_PROFILE_NAME

    tab1.batch_btn.click()

    for tab in (tab1, tab2, tab3):
        assert tab.profile_combo.currentData() == 'BatchProfile'
        assert tab.profile_combo.currentText() == 'BatchProfile'
        assert int(round(tab.getheight.value())) == 320
        assert int(round(tab.getwidth.value())) == 5
        assert int(round(tab.getprominence.value())) == 190
        assert int(round(tab.gethalfwin.value())) == 20
        assert int(round(tab.getpkwlen.value())) == 65
        assert tab.bcd.isChecked() is True
        assert tab.do_BCD is True
        assert int(round(tab.allele_min_height.value())) == 250
        assert int(round(tab.homo_min_height.value())) == 450

    # Read-only tab must stay untouched.
    assert ro_tab.profile_combo.currentData() == DEFAULT_PROFILE_NAME

    # Profile missing from a target tab's combo gets populated and selected.
    late_idx = tab1.profile_combo.findData('LateProfile')
    assert late_idx > 0
    assert tab2.profile_combo.findData('LateProfile') == -1
    tab1.profile_combo.setCurrentIndex(late_idx)
    win.process_whole_batch()
    for tab in (tab1, tab2, tab3):
        assert tab.profile_combo.currentData() == 'LateProfile'
        assert int(round(tab.getheight.value())) == 410

    # Switching back to Default and batch-processing resets other tabs too.
    tab1.profile_combo.setCurrentIndex(0)
    win.process_whole_batch()
    for tab in (tab1, tab2, tab3):
        assert tab.profile_combo.currentData() == DEFAULT_PROFILE_NAME
        assert int(round(tab.getheight.value())) == (
            DEFAULT_ANALYSIS_PARAMS['min_height'])


def test_selecting_preset_auto_runs_sizing_and_preserves_on_param_tweak(
        isolated_window, monkeypatch):
    # Regression: a saved preset with no panel (or saved with size_call=False
    # before SizeCall was clicked) must still run sizing automatically when
    # selected, without requiring a manual SizeCall click, and tweaking a
    # parameter afterwards must keep sizing active.
    dialogs = []
    monkeypatch.setattr(
        fq, 'msgbox',
        lambda header, msg, kind: dialogs.append((header, msg, kind)),
    )
    win = isolated_window
    save_analysis_profile(
        win._db,
        'Fusion6C_NoPanel',
        {
            'min_height': 75,
            'min_width': 4,
            'min_prominence': 75,
            'halfwindow_width': 15,
            'peak_window': 51,
            'baseline_correction': False,
            'size_standard': 'WEN-500',
            'sizing_method': 'Local Southern',
            'panel': '',
            'allele_min_height': 100,
            'homo_min_height': 200,
            'size_call': False,
        },
        created_by='tester',
    )

    idx = win._load_file(_SAMPLE_HID)
    st = win.file_states[idx]
    assert len(st.peaksizes) == 0

    preset_idx = st.profile_combo.findData('Fusion6C_NoPanel')
    assert preset_idx > 0
    st.profile_combo.setCurrentIndex(preset_idx)

    assert dialogs == []
    assert st.ILS.currentText() == 'WEN-500'
    assert len(st.peaksizes) > 0
    assert st.sizecall.isChecked() is False

    # Saving a preset from GUI always persists size_call=True.
    collected = win._collect_analysis_profile_params(st)
    assert collected['size_call'] is True

    # Tweaking a parameter after sizing keeps sizing active instead of
    # dropping peaksizes back to empty.
    st.getheight.setValue(150)
    assert len(st.peaksizes) > 0

    # Returning to Default resets back to unsized view.
    st.profile_combo.setCurrentIndex(0)
    assert len(st.peaksizes) == 0


def test_batch_after_selecting_preset_sizes_all_tabs_without_manual_sizecall(
        isolated_window, monkeypatch):
    # Regression: selecting a saved preset (even with panel="" and stored
    # size_call=False) and clicking "Process whole batch" must size every
    # tab without having to press SizeCall manually first.
    dialogs = []
    monkeypatch.setattr(
        fq, 'msgbox',
        lambda header, msg, kind: dialogs.append((header, msg, kind)),
    )
    win = isolated_window
    save_analysis_profile(
        win._db,
        'Fusion6C_Batch',
        {
            'min_height': 75,
            'min_width': 4,
            'min_prominence': 75,
            'halfwindow_width': 15,
            'peak_window': 51,
            'baseline_correction': False,
            'size_standard': 'WEN-500',
            'sizing_method': 'Local Southern',
            'panel': '',
            'allele_min_height': 100,
            'homo_min_height': 200,
            'size_call': False,
        },
        created_by='tester',
    )

    idx1 = win._load_file(_SAMPLE_HID)
    idx2 = win._load_file(_SAMPLE_HID_2)
    st1 = win.file_states[idx1]
    st2 = win.file_states[idx2]
    win.file_tab.setCurrentIndex(idx1)

    assert len(st1.peaksizes) == 0
    assert len(st2.peaksizes) == 0

    preset_idx = st1.profile_combo.findData('Fusion6C_Batch')
    assert preset_idx > 0
    st1.profile_combo.setCurrentIndex(preset_idx)
    assert len(st1.peaksizes) > 0

    st1.batch_btn.click()

    assert dialogs == []
    assert st2.profile_combo.currentData() == 'Fusion6C_Batch'
    assert st2.ILS.currentText() == 'WEN-500'
    assert len(st2.peaksizes) > 0


