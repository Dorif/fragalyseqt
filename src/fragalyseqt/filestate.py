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

"""Per-tab state container and small UI helper widgets for FragalyseQt."""

from os.path import abspath, dirname, isfile, join
from numpy import array
from pyqtgraph import PlotWidget
from pyqtgraph.Qt.QtWidgets import QPushButton


def icon_path():
    """Absolute path to the bundled application icon.

    Resolved from this module's own location, so the icon is found the same
    way from a git checkout, a pip install, a distro package or a frozen
    bundle -- a relative path only worked when the process happened to be
    started from the source tree.  The second candidate is the repository
    copy one level above the package, kept for source trees that predate
    the packaged icon.
    """
    here = dirname(abspath(__file__))
    candidates = (join(here, 'FragalyseQt.png'),
                  join(dirname(dirname(here)), 'FragalyseQt.png'))
    for candidate in candidates:
        if isfile(candidate):
            return candidate
    return candidates[0]


def app_icon():
    """The application icon as a QIcon.

    The Qt import is local so that importing this module does not require a
    Qt binding to be initialised first.
    """
    try:
        from pyqtgraph.Qt.QtGui import QIcon
    except ImportError:
        from pyqtgraph.Qt.QtWidgets import QIcon
    return QIcon(icon_path())


class _ToggleSwitch(QPushButton):
    # ON/OFF toggle. Inherits toggled/isChecked/setChecked/blockSignals from
    # QPushButton (setCheckable=True); only paintEvent is overridden so no
    # extra signals or module-level imports are needed.
    def __init__(self, parent=None):
        super().__init__(parent)
        self.setCheckable(True)
        self.setFixedSize(52, 26)
        self.setStyleSheet(
            'QPushButton { border: none; background: transparent; }')

    def paintEvent(self, _ev):
        from pyqtgraph.Qt.QtGui import QPainter, QColor, QPen, QBrush
        from pyqtgraph.Qt.QtCore import QRectF
        p = QPainter(self)
        try:
            p.setRenderHint(QPainter.RenderHint.Antialiasing)
        except AttributeError:
            p.setRenderHint(QPainter.Antialiasing)
        w, h = self.width(), self.height()
        p.setPen(QPen(QColor(0, 0, 0, 0)))
        p.setBrush(QBrush(
            QColor('#2196F3') if self.isChecked() else QColor('#bbbbbb')))
        p.drawRoundedRect(QRectF(0, 0, w, h), h / 2, h / 2)
        pad = 3
        d = h - 2 * pad
        x = float(w - pad - d) if self.isChecked() else float(pad)
        p.setBrush(QBrush(QColor('#ffffff')))
        p.drawEllipse(QRectF(x, pad, d, d))
        p.end()


class _SplitPlot(PlotWidget):
    # Single-channel plot for split view. Mouse wheel scrolls through channels
    # instead of zooming; zooming is still available via Ctrl+wheel (pyqtgraph
    # passes Ctrl+wheel to the ViewBox which does the usual zoom).
    def __init__(self, main_win, file_state, **kwargs):
        super().__init__(**kwargs)
        self._mw = main_win
        self._fs = file_state

    def wheelEvent(self, ev):
        s = self._fs
        if s is None or self._mw is None or not s.ch or not s.dyerange:
            return
        n = len(s.dyerange)
        try:
            delta = ev.angleDelta().y()
        except AttributeError:
            delta = ev.delta()
        s.split_channel_idx = (s.split_channel_idx + (-1 if delta > 0
                                                      else 1)) % n
        self._mw.replot(s)
        ev.accept()


class FileState:
    # Holds all per-file/per-tab analysis state and widget references.
    def __init__(self):
        # Analysis data
        self.abif_raw = None
        self.dyerange = range(0)
        self.Dye = []
        self.udatac = []
        self.ch = []
        self.x_plot = []
        self.show_channels = [1] * 8
        self.do_BCD = False
        self.should_sizecall = False
        self.issouthern = False
        self.lsq_order = 0
        self.farr = []
        self.ladder_peaks_dp = None
        self.size_std = []
        self.peakpositions = array([])
        self.peakheights = array([])
        # raw measured heights before pull-up A1 adjustment (used to anchor
        # peak labels on the raw electropherogram trace)
        self.peakheights_raw = array([], dtype=float)
        self.peakfwhms = array([])
        self.peakchannels = array([])
        self.peaksizes = array([])
        self.peakareas = array([])
        # per-peak boolean: True where the peak clipped at the ADC ceiling
        # (height/FWHM/area are then Gaussian-flank estimates, not measured)
        self.peaksaturated = array([], dtype=bool)
        # per-peak pull-up / pull-down internal status ('none', 'pure',
        # 'partial', 'partial_below_rfu', 'uncertain'), morphological veto
        # flag, unified binary SPU indicator (0 = none/uncertain, 1 = pure/
        # partial/partial_below_rfu), and internal corrected heights used
        # downstream by allele-threshold / stutter / homozygote filters
        self.peakpullup = []
        self.peakpullup_shape = []
        self.peakspu = []
        self.peakheights_corrected = array([], dtype=float)
        # allele labels from panel binning
        self.peakalleles = []
        # loaded panel for this tab
        self.panel_data = {}
        # Session / database state
        # absolute path of source file
        self.file_path = None
        # True when loaded from DB without source file
        self.readonly = False
        # analysis_run.id in DB (set after save/restore)
        self.db_run_id = None
        # Per-tab widget references (set by _create_tab_content)
        self.plot_widget = None
        self.table_widget = None
        self.profile_combo = None
        self.save_profile_btn = None
        self.getheight = None
        self.getwidth = None
        self.getprominence = None
        self.gethalfwin = None
        self.getpkwlen = None
        self.ILS = None
        self.SM = None
        self.sizecall = None
        self.bcd = None
        self.hidech = []
        self.panel_combo = None
        self.allele_min_height = None
        self.homo_min_height = None
        self.batch_btn = None
        self.sidebar_controls = None
        self.sidebar_toggle_btn = None
        self.plot_stack = None
        self.split_plot = None
        self.split_channel_idx = 0
        self.split_view_btn = None
        self.allele_labels_btn = None
        self.split_scrollbar = None
        # Cached peak TextItems per plot widget for fast in-place label toggle
        self._peak_label_cache = {}

    def cleanup(self, tab_widget=None):
        """Release Qt widgets, pyqtgraph views, signal closures, and data."""
        self._peak_label_cache.clear()

        for pw in (self.plot_widget, self.split_plot):
            if pw is None:
                continue
            if hasattr(pw, '_mw'):
                pw._mw = None
            if hasattr(pw, '_fs'):
                pw._fs = None
            try:
                pw.clear()
            except RuntimeError:
                pass
            try:
                pw.close()
            except RuntimeError:
                pass

        if self.table_widget is not None:
            try:
                self.table_widget.clear()
                self.table_widget.setRowCount(0)
                self.table_widget.setColumnCount(0)
            except RuntimeError:
                pass

        def _try_disconnect(obj, signal_name):
            if obj is None:
                return
            sig = getattr(obj, signal_name, None)
            if sig is None:
                return
            try:
                sig.disconnect()
            except (TypeError, RuntimeError, AttributeError):
                pass

        _try_disconnect(self.split_scrollbar, 'valueChanged')
        _try_disconnect(self.profile_combo, 'currentIndexChanged')
        _try_disconnect(self.save_profile_btn, 'clicked')
        _try_disconnect(self.split_view_btn, 'toggled')
        _try_disconnect(self.allele_labels_btn, 'toggled')
        _try_disconnect(self.sidebar_toggle_btn, 'toggled')
        _try_disconnect(self.getheight, 'valueChanged')
        _try_disconnect(self.getwidth, 'valueChanged')
        _try_disconnect(self.getprominence, 'valueChanged')
        _try_disconnect(self.gethalfwin, 'valueChanged')
        _try_disconnect(self.getpkwlen, 'valueChanged')
        _try_disconnect(self.bcd, 'toggled')
        _try_disconnect(self.sizecall, 'clicked')
        _try_disconnect(self.panel_combo, 'currentIndexChanged')
        _try_disconnect(self.allele_min_height, 'valueChanged')
        _try_disconnect(self.homo_min_height, 'valueChanged')
        _try_disconnect(self.batch_btn, 'clicked')
        for cb in self.hidech:
            _try_disconnect(cb, 'toggled')

        # Drop references to large analysis arrays and raw ABIF buffers
        self.abif_raw = None
        self.dyerange = range(0)
        self.Dye = []
        self.udatac = []
        self.ch = []
        self.x_plot = []
        self.farr = []
        self.ladder_peaks_dp = None
        self.size_std = []
        self.peakpositions = array([])
        self.peakheights = array([])
        self.peakheights_raw = array([], dtype=float)
        self.peakfwhms = array([])
        self.peakchannels = array([])
        self.peaksizes = array([])
        self.peakareas = array([])
        self.peaksaturated = array([], dtype=bool)
        self.peakpullup = []
        self.peakpullup_shape = []
        self.peakspu = []
        self.peakheights_corrected = array([], dtype=float)
        self.peakalleles = []
        self.panel_data = {}

        # Drop all per-tab widget references
        self.plot_widget = None
        self.table_widget = None
        self.profile_combo = None
        self.save_profile_btn = None
        self.getheight = None
        self.getwidth = None
        self.getprominence = None
        self.gethalfwin = None
        self.getpkwlen = None
        self.ILS = None
        self.SM = None
        self.sizecall = None
        self.bcd = None
        self.hidech = []
        self.panel_combo = None
        self.allele_min_height = None
        self.homo_min_height = None
        self.batch_btn = None
        self.sidebar_controls = None
        self.sidebar_toggle_btn = None
        self.plot_stack = None
        self.split_plot = None
        self.split_view_btn = None
        self.allele_labels_btn = None
        self.split_scrollbar = None

        if tab_widget is not None:
            _destroy_widget(tab_widget)


def _destroy_widget(widget):
    """Detach and immediately free a Qt widget subtree when supported."""
    try:
        widget.hide()
        widget.setParent(None)
    except RuntimeError:
        return
    try:
        from pyqtgraph.Qt import QtWidgets as _QtW  # noqa: F401
        from PyQt6 import sip as _sip
    except ImportError:
        try:
            from PyQt5 import sip as _sip
        except ImportError:
            try:
                import sip as _sip
            except ImportError:
                _sip = None
    if _sip is not None:
        try:
            if not _sip.isdeleted(widget):
                _sip.delete(widget)
            return
        except (TypeError, RuntimeError):
            pass
    for mod_name in ('shiboken6', 'shiboken2'):
        try:
            shib = __import__(mod_name)
            if shib.isValid(widget):
                shib.delete(widget)
            return
        except (ImportError, TypeError, RuntimeError):
            continue
    try:
        widget.deleteLater()
    except RuntimeError:
        pass
