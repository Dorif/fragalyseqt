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

# Tests for the profile comparison dialog: the preselected frequency table and
# comparing profiles straight from the reference database with no files open.

import os

import pytest

pytest.importorskip('pyqtgraph')

os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')

from fragalyseqt.database import RefProfileBackend  # noqa: E402
from fragalyseqt.forensicstats import AlleleCall  # noqa: E402
from fragalyseqt.refprofile import ReferenceProfile, store_profile  # noqa: E402

_FREQTABLES_DIR = os.path.join(os.path.dirname(__file__), '..', 'src',
                               'fragalyseqt', 'freqtables')

_CALLS = [
    AlleleCall('D3S1358', '15', '17'),
    AlleleCall('vWA', '18', None),
    AlleleCall('FGA', '22', '24'),
]


@pytest.fixture
def iface():
    # localizefq() picks the language from $LANG, so the dialog strings differ
    # per machine. The dialog only needs the keys to exist, and a plain dict
    # subclass keeps the test independent of the ambient locale.
    class _Msg(dict):
        def __missing__(self, key):
            return key

    from fragalyseqt.localize import localizefq
    msg = _Msg()
    localizefq(msg)
    return msg


@pytest.fixture
def db(tmp_path):
    backend = RefProfileBackend(str(tmp_path / 'ref.db'))
    yield backend
    backend.close()


def _store(db, name, role):
    return store_profile(db, ReferenceProfile(name=name, role=role,
                                              notes=None, calls=list(_CALLS)))


def _dialog(iface, tab_names=(), states=(), db=None, sources=None):
    from fragalyseqt.comparisondialog import ComparisonDialog
    return ComparisonDialog(list(states), list(tab_names), _FREQTABLES_DIR,
                            iface, db=db, sources=sources)


def _selected(combo):
    return combo.itemData(combo.currentIndex())


class TestDefaultFrequencyTable:
    def test_strider_entire_database_is_preselected(self, qapp, iface):
        from fragalyseqt.comparisondialog import _DEFAULT_TABLE_NAME
        dlg = _dialog(iface)
        assert dlg._table_combo.count() > 1
        assert dlg._table_combo.currentText() == _DEFAULT_TABLE_NAME

    def test_default_table_name_matches_a_shipped_table(self, qapp, iface):
        # Guards against the constant drifting away from the JSON "name".
        from fragalyseqt.comparisondialog import _DEFAULT_TABLE_NAME
        dlg = _dialog(iface)
        assert _DEFAULT_TABLE_NAME in dlg._tables

    def test_default_table_is_usable_for_calculation(self, qapp, iface):
        dlg = _dialog(iface)
        table = dlg._tables.get(dlg._table_combo.currentText())
        assert table is not None
        assert table.markers


class TestCompareWithoutOpenFiles:
    def test_saved_profiles_offered_with_no_files_open(self, qapp, iface, db):
        _store(db, 'Suspect A', 'Suspect, Known')
        _store(db, 'Victim B', 'Victim, Known')
        dlg = _dialog(iface, db=db)
        assert _selected(dlg._prof1_combo) is not None
        assert _selected(dlg._prof2_combo) is not None

    def test_two_combos_do_not_preselect_the_same_profile(self, qapp, iface,
                                                          db):
        # Otherwise the dialog opens comparing a profile against itself.
        _store(db, 'Suspect A', 'Suspect, Known')
        _store(db, 'Victim B', 'Victim, Known')
        dlg = _dialog(iface, db=db)
        assert _selected(dlg._prof1_combo) != _selected(dlg._prof2_combo)

    def test_no_leading_separator_when_no_files_open(self, qapp, iface, db):
        # A separator as the first row would leave itemData() == None and no
        # profile selected at all.
        _store(db, 'Suspect A', 'Suspect, Known')
        dlg = _dialog(iface, db=db)
        assert dlg._prof1_combo.itemData(0) is not None

    def test_calls_resolve_from_database_profiles(self, qapp, iface, db):
        _store(db, 'Suspect A', 'Suspect, Known')
        _store(db, 'Victim B', 'Victim, Known')
        dlg = _dialog(iface, db=db)
        calls = dlg._get_calls_for_combo(dlg._prof1_combo)
        assert [c.marker for c in calls] == [c.marker for c in _CALLS]

    def test_identity_comparison_runs_without_files(self, qapp, iface, db):
        from fragalyseqt.comparison import compare_identity
        _store(db, 'Suspect A', 'Suspect, Known')
        _store(db, 'Victim B', 'Victim, Known')
        dlg = _dialog(iface, db=db)
        table = dlg._tables[dlg._table_combo.currentText()]
        result = compare_identity(
            dlg._get_calls_for_combo(dlg._prof1_combo),
            dlg._get_calls_for_combo(dlg._prof2_combo),
            table, 0.01)
        # Both profiles carry identical calls, so loci must actually be
        # compared and the identity LR must favour the same-source hypothesis.
        assert result.n_loci > 0
        assert result.combined_stat > 1.0

    def test_open_files_still_take_precedence(self, qapp, iface, db):
        # Regression guard: with files open the first two tabs stay the
        # default, exactly as before saved profiles could be preselected.
        _store(db, 'Suspect A', 'Suspect, Known')
        dlg = _dialog(iface, tab_names=('FileA', 'FileB'),
                      states=({}, {}), db=db)
        assert _selected(dlg._prof1_combo) == ('tab', 0)
        assert _selected(dlg._prof2_combo) == ('tab', 1)

    def test_separator_present_when_both_groups_exist(self, qapp, iface, db):
        _store(db, 'Suspect A', 'Suspect, Known')
        dlg = _dialog(iface, tab_names=('FileA',), states=({},), db=db)
        datas = [dlg._prof1_combo.itemData(i)
                 for i in range(dlg._prof1_combo.count())]
        assert ('tab', 0) in datas
        assert None in datas  # the separator between files and profiles

    def test_dialog_builds_with_neither_files_nor_database(self, qapp, iface):
        dlg = _dialog(iface)
        assert dlg._prof1_combo.count() == 0
        assert dlg._table_combo.count() > 0


class TestBothDatabasesInDialog:
    # Profiles live in two databases; the dialog must offer both and resolve
    # each entry against the database it actually came from.

    @pytest.fixture
    def casework(self, tmp_path):
        from fragalyseqt.database import SQLiteBackend
        backend = SQLiteBackend(str(tmp_path / 'casework.db'))
        yield backend
        backend.close()

    @pytest.fixture
    def sources(self, casework, db):
        return [('casework', 'Casework', casework),
                ('refdb', 'Reference profiles', db)]

    def test_profiles_from_both_databases_are_offered(self, qapp, iface,
                                                      casework, db, sources):
        _store(casework, 'From case', 'Suspect, Known')
        _store(db, 'From reference', 'Victim, Known')
        dlg = _dialog(iface, sources=sources)
        texts = [dlg._prof1_combo.itemText(i)
                 for i in range(dlg._prof1_combo.count())]
        assert any('From case' in t for t in texts)
        assert any('From reference' in t for t in texts)

    def test_entries_are_labelled_with_their_database(self, qapp, iface,
                                                      casework, db, sources):
        _store(casework, 'From case', 'Suspect, Known')
        _store(db, 'From reference', 'Victim, Known')
        dlg = _dialog(iface, sources=sources)
        texts = [dlg._prof1_combo.itemText(i)
                 for i in range(dlg._prof1_combo.count())]
        assert any('Casework' in t for t in texts)
        assert any('Reference profiles' in t for t in texts)

    def test_item_data_carries_the_source_key(self, qapp, iface,
                                              casework, db, sources):
        _store(casework, 'From case', 'Suspect, Known')
        _store(db, 'From reference', 'Victim, Known')
        dlg = _dialog(iface, sources=sources)
        datas = [dlg._prof1_combo.itemData(i)
                 for i in range(dlg._prof1_combo.count())]
        assert ('profile', ('casework', 1)) in datas
        assert ('profile', ('refdb', 1)) in datas

    def test_same_id_in_both_databases_resolves_to_the_right_profile(
            self, qapp, iface, casework, db, sources):
        # Ids are unique only WITHIN a database: both profiles below are id 1.
        # Losing the source key would silently compare the wrong person.
        other = [AlleleCall('D3S1358', '14', '16'),
                 AlleleCall('vWA', '19', '20')]
        store_profile(casework, ReferenceProfile(
            name='Case person', role='Suspect, Known', notes=None,
            calls=list(other)))
        _store(db, 'Reference person', 'Victim, Known')
        dlg = _dialog(iface, sources=sources)

        by_source = {}
        for i in range(dlg._prof1_combo.count()):
            data = dlg._prof1_combo.itemData(i)
            if data is not None:
                by_source[data[1][0]] = i

        dlg._prof1_combo.setCurrentIndex(by_source['casework'])
        case_calls = dlg._get_calls_for_combo(dlg._prof1_combo)
        dlg._prof1_combo.setCurrentIndex(by_source['refdb'])
        ref_calls = dlg._get_calls_for_combo(dlg._prof1_combo)

        assert [c.allele1 for c in case_calls] == ['14', '19']
        assert [c.allele1 for c in ref_calls] == ['15', '18', '22']

    def test_no_database_label_when_only_one_source(self, qapp, iface, db):
        # A single source needs no disambiguating suffix.
        _store(db, 'Solo', 'Suspect, Known')
        dlg = _dialog(iface, sources=[('refdb', 'Reference profiles', db)])
        assert '·' not in dlg._prof1_combo.itemText(0)

    def test_plain_db_argument_still_works(self, qapp, iface, db):
        # Backward compatibility: callers passing db= keep working.
        _store(db, 'Solo', 'Suspect, Known')
        dlg = _dialog(iface, db=db)
        assert dlg._prof1_combo.count() == 1
        assert dlg._get_calls_for_combo(dlg._prof1_combo)


class TestLaunchWithoutOpenFiles:
    # compare_profiles() used to `return` silently unless files were open, so
    # profiles saved in the database could never be compared on their own.

    @pytest.fixture
    def window(self, qapp, tmp_path, monkeypatch):
        import fragalyseqt.fragalyseqt as fq
        from fragalyseqt.comparisondialog import ComparisonDialog
        monkeypatch.setattr(fq, '_USER_DATA', str(tmp_path))
        monkeypatch.setattr(fq, '_REFPROFILE_DB_PATH',
                            str(tmp_path / 'refprofiles.db'))
        seen = []
        monkeypatch.setattr(fq, 'msgbox',
                            lambda title, text, kind=0: seen.append(text))
        opened = []
        monkeypatch.setattr(ComparisonDialog, 'exec',
                            lambda self: (opened.append(self), 0)[1])
        from fragalyseqt.main import FragalyseApp
        win = FragalyseApp()
        yield win, seen, opened
        win.close()

    def test_refuses_when_nothing_to_compare(self, window):
        win, seen, opened = window
        assert win.file_states == []
        win.compare_profiles()
        # No files and an empty database: explain, do not silently do nothing.
        assert opened == []
        assert seen and seen[0]

    def test_opens_with_two_saved_profiles_and_no_files(self, window):
        win, seen, opened = window
        db = win._get_refdb()
        _store(db, 'Suspect A', 'Suspect, Known')
        _store(db, 'Victim B', 'Victim, Known')
        win.compare_profiles()
        assert seen == []
        assert len(opened) == 1
        dlg = opened[0]
        first = _selected(dlg._prof1_combo)
        second = _selected(dlg._prof2_combo)
        assert first is not None and second is not None
        assert first != second


class TestSearchWithoutOpenFiles:
    # search_profile_in_db() used to `return` silently unless a file was open,
    # so material from previously analysed cases could never be looked up.

    @pytest.fixture
    def window(self, qapp, tmp_path, monkeypatch):
        import fragalyseqt.fragalyseqt as fq
        import fragalyseqt.boxes as boxes
        monkeypatch.setattr(fq, '_USER_DATA', str(tmp_path))
        monkeypatch.setattr(fq, '_CASEWORK_DB_PATH',
                            str(tmp_path / 'casework.db'))
        monkeypatch.setattr(fq, '_REFPROFILE_DB_PATH',
                            str(tmp_path / 'refprofiles.db'))
        seen = []
        # The handler imports msgbox from .boxes, so patch it at the source.
        monkeypatch.setattr(boxes, 'msgbox',
                            lambda title, text, kind=0: seen.append(text))
        from fragalyseqt.main import FragalyseApp
        win = FragalyseApp()
        yield win, seen, monkeypatch
        win.close()

    def _accept_picking(self, monkeypatch, index=0):
        import fragalyseqt.fragalyseqt as fq
        from pyqtgraph.Qt.QtWidgets import QComboBox

        def _exec(dlg):
            combo = dlg.findChild(QComboBox)
            if combo is not None:
                combo.setCurrentIndex(index)
            return 1
        monkeypatch.setattr(fq.QDialog, 'exec', _exec)

    def test_says_so_when_there_is_nothing_to_search_with(self, window):
        win, seen, _ = window
        assert win.file_states == []
        assert win._pick_query_profile(win._profile_sources()) is None
        assert seen, 'no files and empty databases must not fail silently'

    def test_query_profile_can_come_from_a_database(self, window):
        win, _seen, monkeypatch = window
        _store(win._get_db(), 'From an old case', 'Evidence')
        self._accept_picking(monkeypatch)
        picked = win._pick_query_profile(win._profile_sources())
        assert picked is not None
        calls, origin = picked
        assert len(calls) == len(_CALLS)
        assert origin == ('casework', 1)

    def test_cancelling_the_picker_returns_none(self, window):
        import fragalyseqt.fragalyseqt as fq
        win, _seen, monkeypatch = window
        _store(win._get_db(), 'From an old case', 'Evidence')
        monkeypatch.setattr(fq.QDialog, 'exec', lambda self: 0)
        assert win._pick_query_profile(win._profile_sources()) is None

    def test_search_finds_material_across_both_databases(self, window):
        win, _seen, monkeypatch = window
        _store(win._get_db(), 'Trace from case 12/2024', 'Evidence')
        _store(win._get_refdb(), 'Known suspect', 'Suspect, Known')
        from fragalyseqt.comparison import search_profiles_multi
        results = search_profiles_multi(win._profile_sources(), list(_CALLS))
        found = {(r['source'], r['name']) for r in results}
        assert ('casework', 'Trace from case 12/2024') in found
        assert ('refdb', 'Known suspect') in found

    def test_query_profile_is_not_reported_as_its_own_match(self, window):
        win, _seen, monkeypatch = window
        _store(win._get_db(), 'Trace from case 12/2024', 'Evidence')
        _store(win._get_refdb(), 'Known suspect', 'Suspect, Known')
        self._accept_picking(monkeypatch)
        calls, origin = win._pick_query_profile(win._profile_sources())
        from fragalyseqt.comparison import search_profiles_multi
        results = search_profiles_multi(win._profile_sources(), calls)
        kept = [r for r in results if (r['source'], r['id']) != origin]
        assert origin in {(r['source'], r['id']) for r in results}
        assert origin not in {(r['source'], r['id']) for r in kept}
        assert kept, 'the other database still has a genuine match'


class TestExpandedThetaAndEstimatorDialog:
    def test_theta_spinbox_supports_isolated_populations(self, qapp, iface):
        from fragalyseqt.forensicstats import THETA_SPINBOX_MAX
        dlg = _dialog(iface)
        assert THETA_SPINBOX_MAX >= 0.25
        assert dlg._theta_spin.maximum() == pytest.approx(THETA_SPINBOX_MAX)
        dlg._theta_spin.setValue(0.18)
        assert dlg._theta_spin.value() == pytest.approx(0.18)

    def test_theta_estimator_dialog_empirical_and_small_pop(self, qapp, iface):
        from fragalyseqt.comparisondialog import ThetaEstimatorDialog
        dlg = _dialog(iface)
        est_dlg = ThetaEstimatorDialog(list(dlg._tables.values()), iface)
        # Shipped tables include multiple subpopulations so empirical FST works
        assert est_dlg._emp_radio.isEnabled()
        assert est_dlg._emp_radio.isChecked()
        assert est_dlg.estimated_theta is not None
        assert 0.0 <= est_dlg.estimated_theta <= 0.15
        assert 'Weir' in est_dlg.estimated_source

        # Switch to isolated / small population mode (equilibrium island model)
        est_dlg._iso_radio.setChecked(True)
        est_dlg._ne_spin.setValue(50)
        est_dlg._mig_spin.setValue(0.01)
        est_dlg._gen_spin.setValue(0)
        assert est_dlg.estimated_theta == pytest.approx(1.0 / (1.0 + 4 * 50 * 0.01))
        assert 'island' in est_dlg.estimated_source

        # Switch to pure-drift isolation generations
        est_dlg._gen_spin.setValue(25)
        expected_drift = 1.0 - (1.0 - 1.0 / (2.0 * 50)) ** 25
        assert est_dlg.estimated_theta == pytest.approx(expected_drift)
        assert 'drift' in est_dlg.estimated_source

    def test_theta_spinbox_picks_up_selected_table_theta(
            self, qapp, iface, tmp_path):
        from fragalyseqt.comparisondialog import ComparisonDialog
        from fragalyseqt.freqdb import FrequencyTable, save_freq_table

        ft_dir = tmp_path / 'freqtables'
        t1 = FrequencyTable(
            name='Alpha Pop', panel='', population='Alpha',
            markers={'D3S1358': {'15': 0.5, '17': 0.5}},
            theta=0.035,
        )
        t2 = FrequencyTable(
            name='Beta Isolate', panel='', population='Beta',
            markers={'D3S1358': {'15': 0.5, '17': 0.5}},
            theta=0.12,
        )
        save_freq_table(t1, str(ft_dir / 'alpha.json'))
        save_freq_table(t2, str(ft_dir / 'beta.json'))

        dlg = ComparisonDialog([], [], str(ft_dir), iface)
        # Initial selection applies the selected table's theta
        assert dlg._table_combo.currentText() == 'Alpha Pop'
        assert dlg._theta_spin.value() == pytest.approx(0.035)

        # Simulate an estimator source, then switch table -> updates theta & clears source
        dlg._theta_source = 'manual estimate'
        beta_idx = dlg._table_combo.findText('Beta Isolate')
        assert beta_idx >= 0
        dlg._table_combo.setCurrentIndex(beta_idx)
        assert dlg._theta_spin.value() == pytest.approx(0.12)
        assert dlg._theta_source == ''

        # Switching back restores Alpha Pop's theta
        alpha_idx = dlg._table_combo.findText('Alpha Pop')
        dlg._table_combo.setCurrentIndex(alpha_idx)
        assert dlg._theta_spin.value() == pytest.approx(0.035)


class TestKinshipMutationsAndManagerDialog:
    def test_kinship_dialog_rescues_single_step_mutation_with_bundled_and_math(
            self, qapp, iface, db):
        parent_calls = [
            AlleleCall('D3S1358', '15', '17'),
            AlleleCall('vWA', '16', '18'),
            AlleleCall('FGA', '22', '24'),
        ]
        # Child carries 1-step mutation at FGA (23 instead of 22/24)
        child_calls = [
            AlleleCall('D3S1358', '15', '16'),
            AlleleCall('vWA', '18', '19'),
            AlleleCall('FGA', '23', '26'),
        ]
        store_profile(db, ReferenceProfile(
            name='Parent', role='Reference', notes=None, calls=parent_calls))
        store_profile(db, ReferenceProfile(
            name='Child', role='Reference', notes=None, calls=child_calls))

        dlg = _dialog(iface, db=db)
        dlg._mode_ki.setChecked(True)
        dlg._rel_combo.setCurrentText('Parent-Child')

        # Bundled mutation table is loaded by default and rescues the mutation
        assert dlg._mut_check.isChecked()
        assert dlg._mut_combo.count() >= 2
        dlg._calculate()
        res_tbl = dlg._last_result
        assert res_tbl is not None
        assert res_tbl.mutations_enabled is True
        assert res_tbl.n_mutated == 1
        assert res_tbl.combined_stat > 0.0

        # Switching to "None (mathematical SMM estimate only)" still rescues
        math_idx = next(
            i for i in range(dlg._mut_combo.count())
            if dlg._mut_combo.itemData(i) is None
        )
        dlg._mut_combo.setCurrentIndex(math_idx)
        dlg._calculate()
        res_math = dlg._last_result
        assert res_math.combined_stat > 0.0
        assert 'SMM' in res_math.mutation_source

        # Turning off mutations gives strict exclusion (KI = 0)
        dlg._mut_check.setChecked(False)
        dlg._calculate()
        assert dlg._last_result.combined_stat == 0.0

    def test_freq_table_manager_shows_tabs_and_bundled_mutations(
            self, qapp, iface, tmp_path):
        from fragalyseqt.freqtablemanager import FreqTableManagerDialog
        from fragalyseqt.freqdb import update_strider_offline, update_mutation_rates_offline

        ft_dir = tmp_path / 'freqtables'
        mr_dir = tmp_path / 'mutationrates'
        xml_file = tmp_path / 'strider.xml'
        xml_file.write_bytes(
            b'<?xml version="1.0" encoding="UTF-8"?>'
            b'<frequencies validity="2026-01-15">'
            b'<marker><name>FGA</name>'
            b'<origin name="Entire Database" n="1000">'
            b'<frequency allele="22">0.5</frequency>'
            b'<frequency allele="23">0.5</frequency>'
            b'</origin></marker></frequencies>'
        )
        update_strider_offline(str(xml_file), str(ft_dir))

        mut_csv = tmp_path / 'custom_mut.csv'
        mut_csv.write_text('Marker,Rate\nFGA,0.0028\n', encoding='utf-8')
        update_mutation_rates_offline(str(mut_csv), str(mr_dir), name='Lab Mut')

        mgr = FreqTableManagerDialog(
            str(ft_dir), iface, mutationrates_dir=str(mr_dir))
        assert mgr._tabs.count() == 2
        assert len(mgr._tables) == 1
        assert len(mgr._mut_tables) == 1
        assert mgr._mut_tables[0].name == 'Lab Mut'


class TestFlexibleKinshipHypothesesUI:
    def test_dialog_h1_vs_h2_controls_and_calculation(self, qapp, iface, db):
        _store(db, 'Person A', 'Reference')
        _store(db, 'Person B', 'Reference')
        dlg = _dialog(iface, db=db)

        # In identity mode both relationship combos are disabled and warning hidden
        assert dlg._mode_id.isChecked()
        assert not dlg._rel_combo.isEnabled()
        assert not dlg._alt_rel_combo.isEnabled()
        assert dlg._alt_rel_combo.currentText() == 'Unrelated'
        assert not dlg._same_hyp_label.isVisibleTo(dlg)

        # Switch to kinship mode: both combos enabled
        dlg._mode_ki.setChecked(True)
        assert dlg._rel_combo.isEnabled()
        assert dlg._alt_rel_combo.isEnabled()

        # Selecting identical H1 and H2 displays the warning and gives LR = 1
        dlg._rel_combo.setCurrentText('Unrelated')
        dlg._alt_rel_combo.setCurrentText('Unrelated')
        assert dlg._same_hyp_label.isVisibleTo(dlg)
        dlg._calculate()
        assert dlg._last_result.combined_stat == pytest.approx(1.0)
        assert dlg._last_result.verbal_scale == 'Inconclusive (H1 = H2)'

        # Unrelated vs Full Siblings hides warning and favors H2
        dlg._alt_rel_combo.setCurrentText('Full Siblings')
        assert not dlg._same_hyp_label.isVisibleTo(dlg)
        dlg._calculate()
        res = dlg._last_result
        assert res.relationship == 'Unrelated'
        assert res.alt_relationship == 'Full Siblings'
        assert res.combined_stat < 1.0
        assert 'for H2 (Full Siblings)' in res.verbal_scale
        assert 'H1: Unrelated vs H2: Full Siblings' in dlg._loci_val.text()

    def test_dialog_renders_both_excluded_and_inf_cleanly(self, qapp, iface, db):
        import math
        c1 = [AlleleCall('D3S1358', '15', '15'), AlleleCall('vWA', '18', '18')]
        c2 = [AlleleCall('D3S1358', '17', '17'), AlleleCall('vWA', '18', '18')]
        store_profile(db, ReferenceProfile(name='P1', role='Reference', notes=None, calls=c1))
        store_profile(db, ReferenceProfile(name='P2', role='Reference', notes=None, calls=c2))
        dlg = _dialog(iface, db=db)
        dlg._mode_ki.setChecked(True)
        dlg._mut_check.setChecked(False)

        # Both excluded (Parent-Child vs Identical twins)
        dlg._rel_combo.setCurrentText('Parent-Child')
        dlg._alt_rel_combo.setCurrentText('Identical twins')
        dlg._calculate()
        assert math.isnan(dlg._last_result.combined_stat)
        assert dlg._lr_val.text() == 'N/A'
        assert any(
            dlg._tbl.item(r, 5).text() == 'both excl.'
            for r in range(dlg._tbl.rowCount())
        )

        # H2 excluded only (Unrelated vs Parent-Child)
        dlg._rel_combo.setCurrentText('Unrelated')
        dlg._alt_rel_combo.setCurrentText('Parent-Child')
        dlg._calculate()
        assert math.isinf(dlg._last_result.combined_stat)
        assert dlg._lr_val.text() == '∞'
        assert any(
            dlg._tbl.item(r, 5).text() == '∞'
            for r in range(dlg._tbl.rowCount())
        )

