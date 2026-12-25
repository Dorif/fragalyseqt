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

"""Regression tests for tab/widget/label memory leak fixes."""

import gc
import os
import weakref

import pytest

pytest.importorskip('pyqtgraph')

os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')

from pyqtgraph import ViewBox  # noqa: E402
from pyqtgraph.Qt.QtCore import QCoreApplication, QEvent  # noqa: E402
from pyqtgraph.Qt import QtWidgets  # noqa: E402

from fragalyseqt import fragalyseqt as fq  # noqa: E402
from fragalyseqt.main import FragalyseApp  # noqa: E402

_KIT_DIR = os.path.join(
    os.path.dirname(__file__), '..', 'docs', 'TEST_FILES', 'NIST',
    'Single_Source', 'Promega PowerPlex Fusion 6C',
)
_SAMPLE_HID = os.path.join(_KIT_DIR, 'PPF6C_2800M.hid')
_SAMPLE_HID_2 = os.path.join(_KIT_DIR, 'PPF6C_NTD01.hid')

_IGNORES_TRANSFORMS = getattr(
    getattr(QtWidgets.QGraphicsItem, 'GraphicsItemFlag',
            QtWidgets.QGraphicsItem),
    'ItemIgnoresTransformations',
)


_DEFERRED_DELETE = getattr(QEvent, 'Type', QEvent).DeferredDelete


def _drain(qapp):
    for _ in range(3):
        QCoreApplication.sendPostedEvents(None, _DEFERRED_DELETE)
        qapp.processEvents()
        gc.collect()


def _seed_peaks(state):
    state.should_sizecall = True
    state.size_std = [100, 200, 300]
    state.x_plot = list(range(len(state.ch[0])))
    state.peakchannels = fq.array([1, 1, 2, 5])
    state.peakpositions = fq.array([100.0, 150.0, 200.0, 250.0])
    state.peaksizes = fq.array([120.5, 155.25, 210.0, 100.0])
    state.peakheights = fq.array([500.0, 400.0, 600.0, 300.0])
    state.peakalleles = ['D3S1358:14', '', 'FGA:21', 'ILS']


@pytest.fixture
def main_window(qapp):
    window = FragalyseApp()
    window.show()
    yield window
    window.close()
    window.deleteLater()
    _drain(qapp)


def test_close_tab_releases_state_widgets_and_views(main_window, qapp):
    _drain(qapp)
    views_before = len(ViewBox.AllViews)

    idx = main_window._load_file(_SAMPLE_HID)
    state = main_window.file_states[idx]
    tab_widget = main_window.file_tab.widget(idx)
    _seed_peaks(state)
    main_window.replot(state)
    qapp.processEvents()

    refs = {
        'state': weakref.ref(state),
        'tab': weakref.ref(tab_widget),
        'plot': weakref.ref(state.plot_widget),
        'split_plot': weakref.ref(state.split_plot),
        'table': weakref.ref(state.table_widget),
    }
    del state, tab_widget

    main_window._close_tab_action()
    _drain(qapp)

    assert len(main_window.file_states) == 0
    assert main_window.file_tab.count() == 0
    for name, ref in refs.items():
        assert ref() is None, f'{name} leaked after closing tab'
    assert len(ViewBox.AllViews) <= views_before


def test_close_window_releases_open_tabs(qapp):
    _drain(qapp)
    views_before = len(ViewBox.AllViews)

    window = FragalyseApp()
    window.show()
    refs = []
    for path in (_SAMPLE_HID, _SAMPLE_HID_2):
        idx = window._load_file(path)
        s = window.file_states[idx]
        _seed_peaks(s)
        window.replot(s)
        refs.append(weakref.ref(s))
        refs.append(weakref.ref(window.file_tab.widget(idx)))
        del s

    window.close()
    window.deleteLater()
    del window
    _drain(qapp)

    assert all(r() is None for r in refs)
    assert len(ViewBox.AllViews) <= views_before


def test_peak_labels_avoid_viewbox_and_scene_signal_leaks(main_window, qapp):
    idx = main_window._load_file(_SAMPLE_HID)
    state = main_window.file_states[idx]
    _seed_peaks(state)
    main_window.replot(state)
    state.plot_widget.grab()
    qapp.processEvents()

    labels = [
        item for item in state.plot_widget.plotItem.items
        if isinstance(item, fq.TextItem)
    ]
    assert len(labels) == 4
    label_refs = [weakref.ref(item) for item in labels]
    for item in labels:
        assert bool(item.flags() & _IGNORES_TRANSFORMS)
        assert getattr(item, '_connectedView', None) is None
        assert getattr(item, '_lastScene', None) is None
    del item, labels

    # Replot replaces peak labels; previous instances must be collectible.
    main_window.replot(state)
    _drain(qapp)
    assert all(r() is None for r in label_refs)


def test_repeated_open_analyse_and_close_releases_all_tabs(main_window, qapp):
    _drain(qapp)
    views_before = len(ViewBox.AllViews)
    state_refs = []
    tab_refs = []

    for i in range(4):
        path = _SAMPLE_HID if i % 2 == 0 else _SAMPLE_HID_2
        idx = main_window._load_file(path)
        s = main_window.file_states[idx]
        _seed_peaks(s)
        main_window.replot(s)
        s.split_view_btn.setChecked(i % 2 == 1)
        s.allele_labels_btn.setChecked(i % 2 == 0)
        qapp.processEvents()

        state_refs.append(weakref.ref(s))
        tab_refs.append(weakref.ref(main_window.file_tab.widget(idx)))
        del s

        main_window._close_tab_action()
        _drain(qapp)

    assert all(r() is None for r in state_refs)
    assert all(r() is None for r in tab_refs)
    assert len(ViewBox.AllViews) <= views_before
