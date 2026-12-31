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

# Tests for the peak allele/size labels toggle across combined and
# split-channel modes, including per-mode memory and multi-tab sync.

import os

import pytest

pytest.importorskip('pyqtgraph')

os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')

from fragalyseqt import fragalyseqt as fq  # noqa: E402
from fragalyseqt.main import FragalyseApp  # noqa: E402

_KIT_DIR = os.path.join(
    os.path.dirname(__file__), '..', 'docs', 'TEST_FILES', 'NIST',
    'Single_Source', 'Promega PowerPlex Fusion 6C',
)
_SAMPLE_HID = os.path.join(_KIT_DIR, 'PPF6C_2800M.hid')
_SAMPLE_HID_2 = os.path.join(_KIT_DIR, 'PPF6C_NTD01.hid')
_SAMPLE_HID_3 = os.path.join(_KIT_DIR, 'PPF6C_NTD02.hid')


@pytest.fixture
def main_window(qapp):
    window = FragalyseApp()
    window.show()
    yield window
    if window._soap_server is not None:
        window._soap_server.stop()
        window._soap_server = None
    if window._db is not None:
        window._db.close()
    if window._refdb is not None:
        window._refdb.close()
    window.close()
    window.deleteLater()
    qapp.processEvents()


def _peak_label_texts(plot_widget):
    return [
        item.toPlainText()
        for item in plot_widget.plotItem.items
        if isinstance(item, fq.TextItem)
    ]


def _seed_peaks(state):
    # Deterministic sized peaks across channels 1, 2 and ILS (5):
    # - ch 1 peak with allele
    # - ch 1 peak without allele (falls back to size when toggle is ON)
    # - ch 2 peak with allele (also used to verify channel hiding)
    # - ch 5 ILS peak and OL peak (OL is always skipped)
    state.should_sizecall = True
    state.size_std = [100, 200, 300]
    state.x_plot = list(range(len(state.ch[0])))
    state.peakchannels = fq.array([1, 1, 2, 5, 5])
    state.peakpositions = fq.array([100.0, 150.0, 200.0, 250.0, 260.0])
    state.peaksizes = fq.array([120.5, 155.25, 210.0, 100.0, 105.5])
    state.peakheights = fq.array([500.0, 400.0, 600.0, 300.0, 200.0])
    state.peakalleles = ['D3S1358:14', '', 'FGA:21', 'ILS', 'OL']


def test_allele_labels_toggle_defaults_and_per_mode_memory(main_window):
    idx = main_window._load_file(_SAMPLE_HID)
    s = main_window.file_states[idx]

    # Defaults: combined mode -> split OFF, allele labels OFF
    assert main_window._split_view is False
    assert s.split_view_btn.isChecked() is False
    assert s.allele_labels_btn.isChecked() is False

    _seed_peaks(s)
    main_window.replot(s)

    # Combined mode, toggle OFF -> peak sizes only (OL skipped)
    assert _peak_label_texts(s.plot_widget) == [
        '120.50', '155.25', '210.00', '100.00'
    ]

    # Combined mode, toggle ON -> allele if present, else size; ILS labelled
    s.allele_labels_btn.setChecked(True)
    assert _peak_label_texts(s.plot_widget) == [
        'D3S1358:14', '155.25', 'FGA:21', 'ILS 100'
    ]

    # Hiding channel 2 removes its peak label in combined mode
    s.hidech[1].setChecked(True)
    assert _peak_label_texts(s.plot_widget) == [
        'D3S1358:14', '155.25', 'ILS 100'
    ]
    s.hidech[1].setChecked(False)

    # Switching to split mode -> default for split mode is ON (alleles)
    s.split_view_btn.setChecked(True)
    assert main_window._split_view is True
    assert s.allele_labels_btn.isChecked() is True
    # Channel 1 is active by default (split_channel_idx == 0)
    assert _peak_label_texts(s.split_plot) == ['D3S1358:14', '155.25']

    # ILS channel (index 4 -> channel 5) in split mode, toggle ON
    s.split_channel_idx = 4
    main_window.replot(s)
    assert _peak_label_texts(s.split_plot) == ['ILS 100']

    # Turning allele labels OFF in split mode -> peak sizes instead of alleles
    s.allele_labels_btn.setChecked(False)
    assert _peak_label_texts(s.split_plot) == ['100.00']
    s.split_channel_idx = 0
    main_window.replot(s)
    assert _peak_label_texts(s.split_plot) == ['120.50', '155.25']

    # Switching back to combined mode restores combined mode's ON state
    s.split_view_btn.setChecked(False)
    assert s.allele_labels_btn.isChecked() is True
    assert _peak_label_texts(s.plot_widget) == [
        'D3S1358:14', '155.25', 'FGA:21', 'ILS 100'
    ]

    # Switching back to split mode restores split mode's OFF state
    s.split_view_btn.setChecked(True)
    assert s.allele_labels_btn.isChecked() is False
    assert _peak_label_texts(s.split_plot) == ['120.50', '155.25']


def test_allele_labels_toggle_syncs_across_tabs_and_new_tabs(main_window):
    idx1 = main_window._load_file(_SAMPLE_HID)
    idx2 = main_window._load_file(_SAMPLE_HID_2)
    tab1 = main_window.file_states[idx1]
    tab2 = main_window.file_states[idx2]

    # Default in combined mode is OFF on both tabs
    assert tab1.allele_labels_btn.isChecked() is False
    assert tab2.allele_labels_btn.isChecked() is False

    # Toggling split view switches allele labels to split default (ON)
    tab1.split_view_btn.setChecked(True)
    assert tab1.allele_labels_btn.isChecked() is True
    assert tab2.allele_labels_btn.isChecked() is True

    # Turning allele labels OFF in split mode syncs to tab2 and new tab3
    tab1.allele_labels_btn.setChecked(False)
    assert tab2.allele_labels_btn.isChecked() is False

    idx3 = main_window._load_file(_SAMPLE_HID_3)
    tab3 = main_window.file_states[idx3]
    assert tab3.split_view_btn.isChecked() is True
    assert tab3.allele_labels_btn.isChecked() is False

    # Switching back to combined restores combined mode's state (OFF)
    tab3.split_view_btn.setChecked(False)
    assert tab1.allele_labels_btn.isChecked() is False
    assert tab2.allele_labels_btn.isChecked() is False
    assert tab3.allele_labels_btn.isChecked() is False

    # Switching back to split remembers split mode's state (OFF) on all tabs
    tab2.split_view_btn.setChecked(True)
    assert tab1.allele_labels_btn.isChecked() is False
    assert tab2.allele_labels_btn.isChecked() is False
    assert tab3.allele_labels_btn.isChecked() is False


def test_allele_labels_unsized_and_readonly_modes(main_window):
    idx = main_window._load_file(_SAMPLE_HID)
    s = main_window.file_states[idx]

    # Unsized file (before SizeCall): no size labels in either toggle state
    assert s.should_sizecall is False
    assert len(s.peaksizes) == 0
    assert _peak_label_texts(s.plot_widget) == []
    s.allele_labels_btn.setChecked(True)
    assert _peak_label_texts(s.plot_widget) == []

    # Readonly combined tab respects the toggle too
    _seed_peaks(s)
    s.readonly = True
    s.allele_labels_btn.setChecked(False)
    assert _peak_label_texts(s.plot_widget) == [
        '120.50', '155.25', '210.00', '100.00'
    ]
    s.allele_labels_btn.setChecked(True)
    assert _peak_label_texts(s.plot_widget) == [
        'D3S1358:14', '155.25', 'FGA:21', 'ILS 100'
    ]


def test_allele_labels_toggle_updates_in_place_and_keeps_zoom(main_window):
    idx = main_window._load_file(_SAMPLE_HID)
    s = main_window.file_states[idx]
    _seed_peaks(s)
    main_window.replot(s)

    # Combined mode: toggling updates existing TextItems without clearing plot
    curves_before = list(s.plot_widget.plotItem.listDataItems())
    labels_before = [
        item for item in s.plot_widget.plotItem.items
        if isinstance(item, fq.TextItem)
    ]
    s.plot_widget.setXRange(110.0, 230.0, padding=0)
    xr_before = s.plot_widget.viewRange()[0]

    s.allele_labels_btn.setChecked(True)
    assert list(s.plot_widget.plotItem.listDataItems()) == curves_before
    labels_on = [
        item for item in s.plot_widget.plotItem.items
        if isinstance(item, fq.TextItem)
    ]
    assert labels_on == labels_before
    assert _peak_label_texts(s.plot_widget) == [
        'D3S1358:14', '155.25', 'FGA:21', 'ILS 100'
    ]
    assert s.plot_widget.viewRange()[0] == pytest.approx(xr_before)

    s.allele_labels_btn.setChecked(False)
    assert list(s.plot_widget.plotItem.listDataItems()) == curves_before
    assert _peak_label_texts(s.plot_widget) == [
        '120.50', '155.25', '210.00', '100.00'
    ]
    assert s.plot_widget.viewRange()[0] == pytest.approx(xr_before)

    # Split mode: toggling also updates existing TextItems in place
    s.split_view_btn.setChecked(True)
    split_curves_before = list(s.split_plot.plotItem.listDataItems())
    split_labels_before = [
        item for item in s.split_plot.plotItem.items
        if isinstance(item, fq.TextItem)
    ]
    s.allele_labels_btn.setChecked(False)
    assert list(s.split_plot.plotItem.listDataItems()) == split_curves_before
    split_labels_off = [
        item for item in s.split_plot.plotItem.items
        if isinstance(item, fq.TextItem)
    ]
    assert split_labels_off == split_labels_before
    assert _peak_label_texts(s.split_plot) == ['120.50', '155.25']


def test_allele_labels_toggle_fast_with_many_peaks(main_window):
    import time

    idx = main_window._load_file(_SAMPLE_HID)
    s = main_window.file_states[idx]
    n_peaks = 300
    s.should_sizecall = True
    s.size_std = [100, 200, 300, 400]
    s.x_plot = list(range(len(s.ch[0])))
    s.peakchannels = fq.array([(i % 5) + 1 for i in range(n_peaks)])
    s.peakpositions = fq.array([50.0 + i * 2.0 for i in range(n_peaks)])
    s.peaksizes = fq.array([80.0 + i * 1.25 for i in range(n_peaks)])
    s.peakheights = fq.array([500.0 + (i % 10) * 50.0 for i in range(n_peaks)])
    s.peakalleles = [f'M{i % 20}:{10 + i % 15}' for i in range(n_peaks)]
    main_window.replot(s)

    t0 = time.perf_counter()
    s.allele_labels_btn.setChecked(True)
    dt_on = time.perf_counter() - t0
    texts_on = _peak_label_texts(s.plot_widget)
    assert len(texts_on) == n_peaks
    assert texts_on[0] == 'M0:10'
    assert dt_on < 1.0

    t0 = time.perf_counter()
    s.allele_labels_btn.setChecked(False)
    dt_off = time.perf_counter() - t0
    texts_off = _peak_label_texts(s.plot_widget)
    assert len(texts_off) == n_peaks
    assert texts_off[0] == '80.00'
    assert dt_off < 1.0


def test_allele_labels_anchor_on_raw_height_and_keep_size_for_suppressed_spu(
        main_window):
    idx = main_window._load_file(_SAMPLE_HID)
    s = main_window.file_states[idx]
    s.should_sizecall = True
    s.size_std = [100, 200, 300]
    s.x_plot = list(range(len(s.ch[0])))
    s.peakchannels = fq.array([1, 1])
    s.peakpositions = fq.array([100.0, 150.0])
    s.peaksizes = fq.array([120.5, 155.25])
    # Peak 0: partial pull-up with A1 corrected height 1500 vs raw 1850
    # Peak 1: suppressed pure pull-up (empty allele, SPU=1)
    s.peakheights = fq.array([1500.0, 400.0])
    s.peakheights_raw = fq.array([1850.0, 400.0])
    s.peakspu = [1, 1]
    s.peakalleles = ['D3S1358:14', '']

    s.allele_labels_btn.setChecked(True)
    main_window.replot(s)
    items = [
        item for item in s.plot_widget.plotItem.items
        if isinstance(item, fq.TextItem)
    ]
    by_text = {item.toPlainText(): item for item in items}
    assert set(by_text.keys()) == {'D3S1358:14', '155.25'}
    assert by_text['D3S1358:14'].pos().y() == pytest.approx(1850.0)
    assert by_text['155.25'].pos().y() == pytest.approx(400.0)
