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

"""Electropherogram plotting, split-channel view, and peak label caching."""

from os.path import basename
from numpy import array, isnan as npisnan
from pyqtgraph import TextItem
from pyqtgraph.Qt import QtCore, QtGui, QtWidgets

from .setvar import set_graph_name

_PEN_COLORS = ('b', 'g', 'y', 'r', 'orange', 'c', 'm', 'k')

_IGNORES_TRANSFORMS = getattr(
    getattr(QtWidgets.QGraphicsItem, 'GraphicsItemFlag',
            QtWidgets.QGraphicsItem),
    'ItemIgnoresTransformations',
)
_NO_PEN = getattr(getattr(QtCore.Qt, 'PenStyle', QtCore.Qt), 'NoPen')
_NO_BRUSH = getattr(getattr(QtCore.Qt, 'BrushStyle', QtCore.Qt), 'NoBrush')
_ANTIALIASING = getattr(
    getattr(QtGui.QPainter, 'RenderHint', QtGui.QPainter),
    'Antialiasing',
)


class _PeakLabelItem(TextItem):
    """TextItem variant that avoids PyQt6 signal-slot leaks on ViewBox/scene.

    Standard pyqtgraph.TextItem connects Python bound methods to ViewBox
    sigRangeChanged/sigTransformChanged (via GraphicsItem._updateView) and to
    GraphicsScene.sigPrepareForPaint (in paint).  In PyQt6 those connections
    leak native memory every time labels are recreated or plots are cleared.
    Using Qt's native ItemIgnoresTransformations keeps identical upright/angled
    screen-space rendering without any signal subscriptions.
    """

    def __init__(self, text='', color=(30, 30, 30), anchor=(0, 1), angle=0):
        super().__init__(text=text, color=color, anchor=anchor, angle=angle)
        self.setFlag(_IGNORES_TRANSFORMS, True)

    def _updateView(self):
        pass

    def updateTransform(self, force=False):
        if not force:
            return
        t = QtGui.QTransform()
        t.rotate(-self.angle)
        self.setTransform(t)
        self.updateTextPos()

    def paint(self, p, *args):
        if (self.border.style() != _NO_PEN
                or self.fill.style() != _NO_BRUSH):
            p.setPen(self.border)
            p.setBrush(self.fill)
            p.setRenderHint(_ANTIALIASING, True)
            p.drawPolygon(
                self.textItem.mapToParent(self.textItem.boundingRect()))


class PlotMixin:
    """Mixin for Ui_MainWindow handling combined/split plotting and labels."""

    @property
    def _show_alleles(self):
        return (self._show_alleles_split if self._split_view
                else self._show_alleles_combined)

    def _set_allele_labels(self, enabled, source_btn=None):
        if self._split_view:
            self._show_alleles_split = enabled
        else:
            self._show_alleles_combined = enabled
        for s in self.file_states:
            if (s.allele_labels_btn is not None
                    and s.allele_labels_btn is not source_btn):
                s.allele_labels_btn.blockSignals(True)
                s.allele_labels_btn.setChecked(enabled)
                s.allele_labels_btn.blockSignals(False)
            self._update_peak_labels(s)

    def _set_split_view(self, enabled, source_btn=None):
        self._split_view = enabled
        show_alleles = self._show_alleles
        for s in self.file_states:
            if s.plot_stack is not None:
                s.plot_stack.setCurrentIndex(1 if enabled else 0)
            if (s.split_view_btn is not None
                    and s.split_view_btn is not source_btn):
                s.split_view_btn.blockSignals(True)
                s.split_view_btn.setChecked(enabled)
                s.split_view_btn.blockSignals(False)
            if s.allele_labels_btn is not None:
                s.allele_labels_btn.blockSignals(True)
                s.allele_labels_btn.setChecked(show_alleles)
                s.allele_labels_btn.blockSignals(False)
            self.replot(s)

    def _get_peak_label_font(self):
        font = getattr(self, '_peak_label_font', None)
        if font is None:
            from pyqtgraph.Qt.QtGui import QFont as _QFont
            font = _QFont()
            font.setPointSize(8)
            self._peak_label_font = font
        return font

    @staticmethod
    def _peak_label_signature(s, sized, channels):
        return (
            id(s.peakchannels), len(s.peakchannels),
            id(s.peaksizes), len(s.peaksizes),
            tuple(s.peakalleles),
            bool(sized),
            frozenset(channels),
        )

    @staticmethod
    def _clear_peak_label_cache(s, pw):
        cache = getattr(s, '_peak_label_cache', None)
        if cache is not None:
            cache.pop(pw, None)

    def _add_peak_labels(self, pw, s, sized, channels):
        # Angled 45° upward-right labels anchored at each visible peak tip.
        # OFF -> peak size; ON -> allele if available, otherwise peak size.
        cache = getattr(s, '_peak_label_cache', None)
        if cache is None:
            cache = {}
            s._peak_label_cache = cache
        sig = self._peak_label_signature(s, sized, channels)
        entries = []
        if not channels or len(s.peakchannels) == 0:
            cache[pw] = {'signature': sig, 'entries': entries}
            return
        label_font = self._get_peak_label_font()
        show_alleles = self._show_alleles
        n_sizes = len(s.peaksizes)
        n_alleles = len(s.peakalleles)
        raw_heights = getattr(s, 'peakheights_raw', None)
        label_heights = (
            raw_heights
            if raw_heights is not None and len(raw_heights) == len(s.peakchannels)
            else s.peakheights
        )
        was_enabled = pw.updatesEnabled()
        pw.setUpdatesEnabled(False)
        try:
            for j in range(len(s.peakchannels)):
                if int(s.peakchannels[j]) not in channels:
                    continue
                allele = s.peakalleles[j] if j < n_alleles else ''
                if allele == 'OL':
                    continue
                has_sz = sized and j < n_sizes
                sz = float(s.peaksizes[j]) if has_sz else 0.0
                valid_sz = has_sz and not npisnan(sz) and sz > 0
                size_label = f'{sz:.2f}' if valid_sz else ''
                if allele == 'ILS':
                    allele_label = f'ILS {sz:.0f}' if valid_sz else 'ILS'
                elif allele:
                    allele_label = allele
                else:
                    # Keep peak size on uncalled peaks (including SPU=1 pure
                    # pull-ups) so size is visible on the trace for future
                    # manual peak editing.
                    allele_label = size_label
                if not size_label and not allele_label:
                    continue
                label = allele_label if show_alleles else size_label
                x_pos = sz if valid_sz else float(s.peakpositions[j])
                y_pos = float(label_heights[j])
                ti = None
                if label:
                    ti = _PeakLabelItem(text=label, color=(30, 30, 30),
                                        anchor=(0, 1))
                    ti.setAngle(45)
                    ti.setFont(label_font)
                    ti.setPos(x_pos, y_pos)
                    # ignoreBounds=True prevents O(N^2) ViewBox auto-range
                    # recalculations when adding or clearing many labels.
                    pw.addItem(ti, ignoreBounds=True)
                entries.append([
                    ti, x_pos, y_pos, size_label, allele_label, label,
                ])
        finally:
            pw.setUpdatesEnabled(was_enabled)
        cache[pw] = {'signature': sig, 'entries': entries}

    def _update_peak_labels(self, s):
        # Fast path for toggling "Show alleles": update existing TextItems in
        # place without clearing the plot or redrawing fluorescence curves.
        if self._split_view and s.split_plot is not None:
            pw = s.split_plot
            if not s.ch or not s.dyerange or len(s.x_plot) == 0:
                return
            i = s.split_channel_idx % len(s.dyerange)
            channels = (
                {i + 1} if (i < len(s.ch) and len(s.ch[i]) > 0) else set()
            )
            sized = s.should_sizecall or len(s.peaksizes) > 0
        else:
            pw = s.plot_widget
            if pw is None:
                return
            if s.readonly:
                if not s.ch or len(s.x_plot) == 0:
                    return
                channels = {
                    i + 1 for i in s.dyerange
                    if s.show_channels[i] and i < len(s.ch) and len(s.ch[i])
                }
                sized = s.should_sizecall or len(s.peaksizes) > 0
            else:
                channels = {
                    i + 1 for i in s.dyerange if s.show_channels[i]
                }
                sized = s.should_sizecall or len(s.peaksizes) > 0

        cache = getattr(s, '_peak_label_cache', None)
        cached = cache.get(pw) if cache is not None else None
        sig = self._peak_label_signature(s, sized, channels)
        if cached is None or cached['signature'] != sig:
            self.replot(s)
            return

        show_alleles = self._show_alleles
        entries = cached['entries']
        needs_rebuild = False
        for entry in entries:
            ti, _x, _y, size_label, allele_label, cur_label = entry
            new_label = allele_label if show_alleles else size_label
            if new_label == cur_label:
                continue
            if (ti is None) != (not new_label):
                needs_rebuild = True
                break

        if needs_rebuild:
            was_enabled = pw.updatesEnabled()
            pw.setUpdatesEnabled(False)
            try:
                for entry in entries:
                    if entry[0] is not None:
                        pw.removeItem(entry[0])
                self._add_peak_labels(pw, s, sized, channels)
            finally:
                pw.setUpdatesEnabled(was_enabled)
            return

        was_enabled = pw.updatesEnabled()
        pw.setUpdatesEnabled(False)
        try:
            for entry in entries:
                ti, _x, _y, size_label, allele_label, cur_label = entry
                new_label = allele_label if show_alleles else size_label
                if new_label != cur_label:
                    ti.setText(new_label)
                    entry[5] = new_label
        finally:
            pw.setUpdatesEnabled(was_enabled)

    def replot(self, state=None):
        from . import fragalyseqt as _fq
        ifacemsg = _fq.ifacemsg
        s = state if state is not None else self._state
        if s is None:
            return
        # --- Split-channel view ---
        if self._split_view and s.split_plot is not None:
            pw = s.split_plot
            self._clear_peak_label_cache(s, pw)
            pw.clear()
            pw.plotItem.setLimits(xMin=None, xMax=None, yMin=None, yMax=None)
            if not s.ch or not s.dyerange or len(s.x_plot) == 0:
                return
            n = len(s.dyerange)
            i = s.split_channel_idx % n
            if s.split_scrollbar is not None:
                sb = s.split_scrollbar
                sb.blockSignals(True)
                sb.setMaximum(n - 1)
                sb.setValue(i)
                sb.blockSignals(False)
            dye = s.Dye[i] if i < len(s.Dye) else str(i + 1)
            title = (set_graph_name(s.abif_raw) or '') + f'  —  {dye}'
            pw.setTitle(title, color='r' if s.readonly else 'k', size='10pt')
            sized = s.should_sizecall or len(s.peaksizes) > 0
            pw.setLabel('bottom',
                        'Size, bases' if sized else 'Size, data points',
                        color='k')
            if i < len(s.ch) and len(s.ch[i]) > 0:
                pw.plot(s.x_plot, s.ch[i], pen=_PEN_COLORS[i])
                ch_max = float(s.ch[i].max()) or 64000
                y_top = ch_max * 1.10
                max_x = s.x_plot[-1]
                if sized and s.size_std:
                    ml = max(s.size_std)
                    max_x = ml + 200 if ml + 200 < max_x else max_x
                pw.plotItem.setLimits(xMin=0, xMax=max_x,
                                      yMin=0, yMax=y_top)
                pw.setYRange(0, y_top, padding=0)
                self._add_peak_labels(pw, s, sized, {i + 1})
            return
        if s.readonly:
            self._clear_peak_label_cache(s, s.plot_widget)
            s.plot_widget.clear()
            s.plot_widget.plotItem.setLimits(xMin=None, xMax=None, yMin=None,
                                             yMax=None)
            for i in s.dyerange:
                s.hidech[i].setText(ifacemsg['hidechannel'] + s.Dye[i])
            ro_title = (basename(s.file_path) if s.file_path else 'Unknown') \
                + ' [RO]'
            s.plot_widget.setTitle(ro_title, color='r', size='10pt')
            x_label = 'Size, bases' if s.should_sizecall else 'Size, scans'
            if not s.ch or len(s.x_plot) == 0:
                s.plot_widget.setLabel('bottom', x_label, color='k')
                return
            s.plot_widget.setLabel('bottom', x_label, color='k')
            max_y = 0
            visible_chs = set()
            for i in s.dyerange:
                if s.show_channels[i] and i < len(s.ch) and len(s.ch[i]):
                    ch_max = s.ch[i].max()
                    if ch_max > max_y:
                        max_y = ch_max
                    s.plot_widget.plot(s.x_plot, s.ch[i], pen=_PEN_COLORS[i])
                    visible_chs.add(i + 1)
            if max_y == 0:
                max_y = 64000
            y_top = float(max_y) * 1.10
            s.plot_widget.plotItem.setLimits(xMin=0, xMax=s.x_plot[-1], yMin=0,
                                             yMax=y_top)
            ro_sized = s.should_sizecall or len(s.peaksizes) > 0
            self._add_peak_labels(s.plot_widget, s, ro_sized, visible_chs)
            return
        self._clear_peak_label_cache(s, s.plot_widget)
        s.plot_widget.clear()
        s.plot_widget.plotItem.setLimits(xMin=None, xMax=None, yMin=None,
                                         yMax=None)
        for i in s.dyerange:
            s.hidech[i].setText(ifacemsg['hidechannel'] + s.Dye[i])
        s.plot_widget.setTitle(set_graph_name(s.abif_raw), color="k",
                               size="10pt")
        max_x = len(s.x_plot)
        sized = s.should_sizecall or len(s.peaksizes) > 0
        if sized:
            # In the most normal case if you have good overall CE data quality,
            # the last member of x_plot array should have the biggest size.
            x_max = s.x_plot[len(s.x_plot)-1]
            s.plot_widget.setLabel('bottom', 'Size, bases', color='k')
            if s.size_std:
                max_ladder = max(s.size_std)
                if max_ladder+200 < x_max:
                    max_x = max_ladder+200
                # EXTREMELY weird situation, but it sometimes happens, e.g. for low
                # CE data quality with a lot of noise or poorly injected ladder.
                elif max_ladder > x_max:
                    max_x = max_ladder
                else:
                    max_x = x_max
            else:
                max_x = x_max
        else:
            s.plot_widget.setLabel('bottom', 'Size, data points', color='k')
        max_y = 0
        visible_chs = set()
        for i in s.dyerange:
            if s.show_channels[i]:
                if sized:
                    valid = array(s.x_plot) >= 0
                    ch_max = float(s.ch[i][valid].max()) if valid.any() else 0
                else:
                    ch_max = s.ch[i].max()
                if ch_max > max_y:
                    max_y = ch_max
                s.plot_widget.plot(s.x_plot, s.ch[i], pen=_PEN_COLORS[i])
                visible_chs.add(i + 1)
        if max_y == 0:
            max_y = 64000
        y_top = float(max_y) * 1.10
        s.plot_widget.plotItem.setLimits(xMin=0, xMax=max_x, yMin=0,
                                         yMax=y_top)
        self._add_peak_labels(s.plot_widget, s, sized, visible_chs)
