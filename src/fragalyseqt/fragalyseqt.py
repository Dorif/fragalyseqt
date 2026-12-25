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

from .boxes import msgbox
from .localize import localizefq
from .soapsettings import (  # noqa: F401
    load_soap_settings,
    save_soap_settings,
    SOAPSettingsDialog,
)
from .database import DEFAULT_PEAK_WINDOW
from .session_dialog import (  # noqa: F401
    SaveSessionDialog,
    OpenSessionDialog,
    VerificationDialog,
)
from .analysisprofiles import DEFAULT_PROFILE_NAME
from .analysisprofile_dialog import SaveAnalysisProfileDialog  # noqa: F401
from .codisexport import CODISExportDialog  # noqa: F401
from .comparisondialog import ComparisonDialog  # noqa: F401
from .freqtablemanager import FreqTableManagerDialog  # noqa: F401
from .refprofilemanager import RefProfileManagerDialog  # noqa: F401
from .filestate import (  # noqa: F401
    FileState,
    _SplitPlot,
    _ToggleSwitch,
    app_icon,
    icon_path,
)
from .jbcd import jbcd  # noqa: F401
from .plot_mixin import PlotMixin, _PEN_COLORS  # noqa: F401
from .session_mixin import SessionMixin
from .export_profiles_mixin import ExportProfilesMixin
from .analysis_mixin import (  # noqa: F401
    AnalysisMixin,
    _cross_channel_pullup_mask,
)
from .peakrefine import (  # noqa: F401
    refine_peak_positions as _refine_peak_positions,
    recover_saturated_peaks,
)
from os import makedirs, listdir, replace as os_replace, unlink
from os.path import expanduser, dirname, basename, join, isfile, isdir
from shutil import copy2
from tempfile import NamedTemporaryFile
from threading import RLock
from numpy import array  # noqa: F401
from Bio.SeqIO import read as fsaread
# Using FileDialog and SpinBox from pyqtgraph to prevent some possible problems
# for macOS users and to allow more fine variable setting.
from pyqtgraph import (  # noqa: F401
    PlotWidget,
    FileDialog,
    SpinBox,
    ComboBox,
    TableWidget,
    TextItem,
)
# Using pyqtgraph widgets to make program independent of Qt for Python binding.
from pyqtgraph.Qt.QtWidgets import (  # noqa: F401
    QCheckBox,
    QWidget,
    QPushButton,
    QLabel,
    QVBoxLayout,
    QHBoxLayout,
    QGridLayout,
    QSizePolicy,
    QStackedWidget,
    QScrollBar,
    QDialog,
    QComboBox,
    QFrame,
)
from . import fillhid
from xml.etree.ElementTree import SubElement
from .safexml import parse as xmlparse
from .sizestdeditor import SizeStandardEditor
from .setvar import set_dye_array
from .panelparser import (
    parse_genemapper,
    parse_genemarker,
    parse_osiris,
    _xml_root_tag,
    load_panel_library,
    save_panel_library,
)
from platformdirs import user_data_dir

ftype = "ABI fragment analysis files (*.fsa *.hid);;"
ftype += "Native Nanophore files (*.frf)"
ifacemsg = {}
localizefq(ifacemsg)
homedir = expanduser('~')
_USER_DATA = user_data_dir('fragalyseqt', appauthor=False)
_PANEL_LIBRARY = join(_USER_DATA, 'panels.json')
_FREQTABLES_DIR = join(_USER_DATA, 'freqtables')
_BUNDLED_FREQTABLES = join(dirname(__file__), 'freqtables')
_MUTATIONRATES_DIR = join(_USER_DATA, 'mutationrates')
_BUNDLED_MUTATIONRATES = join(dirname(__file__), 'mutationrates')
_SIZESTANDARDS = join(_USER_DATA, 'sizestandards.xml')
_SIZESTANDARDS_DEFAULT = join(dirname(__file__), 'sizestandards.xml')
_CASEWORK_DB_PATH = join(_USER_DATA, 'casework.db')
_REFPROFILE_DB_PATH = join(_USER_DATA, 'refprofiles.db')
if not isfile(_SIZESTANDARDS):
    makedirs(_USER_DATA, exist_ok=True)
    copy2(_SIZESTANDARDS_DEFAULT, _SIZESTANDARDS)
makedirs(_FREQTABLES_DIR, exist_ok=True)
if isdir(_BUNDLED_FREQTABLES):
    for _fname in listdir(_BUNDLED_FREQTABLES):
        if _fname.endswith('.json') and not isfile(join(_FREQTABLES_DIR,
                                                        _fname)):
            copy2(join(_BUNDLED_FREQTABLES, _fname), join(_FREQTABLES_DIR,
                                                          _fname))
makedirs(_MUTATIONRATES_DIR, exist_ok=True)
if isdir(_BUNDLED_MUTATIONRATES):
    for _fname in listdir(_BUNDLED_MUTATIONRATES):
        if _fname.endswith('.json') and not isfile(join(_MUTATIONRATES_DIR,
                                                        _fname)):
            copy2(join(_BUNDLED_MUTATIONRATES, _fname),
                  join(_MUTATIONRATES_DIR, _fname))
size_standards = {
    e.get('name'): {
        'channel': e.get('channel'),
        'sizes': [int(x) for x in e.find('Sizes').text.split()]
    }
    for e in xmlparse(_SIZESTANDARDS).getroot()
}


class Ui_MainWindow(AnalysisMixin, PlotMixin, SessionMixin,
                    ExportProfilesMixin):
    def setupUi(self, MainWindow):
        from pyqtgraph.Qt.QtWidgets import QTabWidget
        try:
            from pyqtgraph.Qt.QtGui import QAction
        except ImportError:
            from pyqtgraph.Qt.QtWidgets import QAction
        MainWindow.setWindowTitle("FragalyseQt")
        # The icon has to be found relative to this module, not to the working
        # directory: a relative path only resolved when the application
        # happened to be started from the source checkout, and after `pip
        # install` there is no such file next to the cwd at all.
        MainWindow.setWindowIcon(app_icon())
        MainWindow.resize(1024, 768)
        self.centralwidget = QWidget(MainWindow)
        MainWindow.setCentralWidget(self.centralwidget)

        self.file_states = []
        self._soap_server = None
        self._soap_bridge = None
        self._db = None
        self._refdb = None
        self._db_lock = RLock()
        self._split_view = False
        self._show_alleles_combined = False
        self._show_alleles_split = True
        # Eagerly create both databases so their files exist from the
        # first launch even if the user hasn't opened the relevant dialogs.
        makedirs(_USER_DATA, exist_ok=True)
        self._get_db()
        self._get_refdb()

        menubar = MainWindow.menuBar()

        file_menu = menubar.addMenu(ifacemsg['menu_file'])
        act_open = QAction(ifacemsg['openfragmentfile'], MainWindow)
        act_open.setShortcut("Ctrl+O")
        act_open.triggered.connect(self.open_and_plot)
        file_menu.addAction(act_open)
        act_close = QAction(ifacemsg['closetab'], MainWindow)
        act_close.setShortcut("Ctrl+W")
        act_close.triggered.connect(self._close_tab_action)
        file_menu.addAction(act_close)
        file_menu.addSeparator()
        act_save_ses = QAction(ifacemsg['savesession'], MainWindow)
        act_save_ses.setShortcut('Ctrl+Shift+S')
        act_save_ses.triggered.connect(self._save_session)
        file_menu.addAction(act_save_ses)
        act_open_ses = QAction(ifacemsg['opensession'], MainWindow)
        act_open_ses.setShortcut('Ctrl+Shift+O')
        act_open_ses.triggered.connect(self._open_session)
        file_menu.addAction(act_open_ses)
        file_menu.addSeparator()
        act_csv = QAction(ifacemsg['csvexport'], MainWindow)
        act_csv.setShortcut("Ctrl+E")
        act_csv.triggered.connect(self.export_csv)
        file_menu.addAction(act_csv)
        act_session = QAction(ifacemsg['exportwholesession'], MainWindow)
        act_session.setShortcut("Ctrl+Shift+E")
        act_session.triggered.connect(self.export_session)
        file_menu.addAction(act_session)
        act_internal = QAction(ifacemsg['exportinternal'], MainWindow)
        act_internal.setShortcut("Ctrl+I")
        act_internal.triggered.connect(self.export_internal)
        file_menu.addAction(act_internal)
        act_codis = QAction(ifacemsg['codisexport'], MainWindow)
        act_codis.setShortcut("Ctrl+Shift+C")
        act_codis.triggered.connect(self.export_codis)
        file_menu.addAction(act_codis)

        analysis_menu = menubar.addMenu(ifacemsg['menu_analysis'])
        act_compare = QAction(ifacemsg['compare_profiles'], MainWindow)
        act_compare.setShortcut('Ctrl+Shift+M')
        act_compare.triggered.connect(self.compare_profiles)
        analysis_menu.addAction(act_compare)
        act_save_profile = QAction(ifacemsg['save_profile'], MainWindow)
        act_save_profile.setShortcut('Ctrl+Shift+R')
        act_save_profile.triggered.connect(self.save_profile_to_db)
        analysis_menu.addAction(act_save_profile)
        act_ref_mgr = QAction(ifacemsg['ref_profiles_menu'], MainWindow)
        act_ref_mgr.triggered.connect(self.show_ref_profiles)
        analysis_menu.addAction(act_ref_mgr)
        act_search_profile = QAction(ifacemsg['search_profile'], MainWindow)
        act_search_profile.setShortcut('Ctrl+Shift+F')
        act_search_profile.triggered.connect(self.search_profile_in_db)
        analysis_menu.addAction(act_search_profile)

        settings_menu = menubar.addMenu(ifacemsg['menu_settings'])
        act_soap = QAction(ifacemsg['soapapimenu'], MainWindow)
        act_soap.triggered.connect(self._soap_settings)
        settings_menu.addAction(act_soap)
        settings_menu.addSeparator()
        act_freq_mgr = QAction(ifacemsg['freq_tables_menu'], MainWindow)
        act_freq_mgr.triggered.connect(self.show_freq_tables)
        settings_menu.addAction(act_freq_mgr)
        act_panel = QAction(ifacemsg['importpanel'], MainWindow)
        act_panel.setShortcut("Ctrl+Shift+P")
        act_panel.triggered.connect(self.import_panel_to_library)
        settings_menu.addAction(act_panel)
        act_size_std = QAction(ifacemsg['addsizestd'], MainWindow)
        act_size_std.setShortcut("Ctrl+Shift+A")
        act_size_std.triggered.connect(self.add_size_standard)
        settings_menu.addAction(act_size_std)

        help_menu = menubar.addMenu(ifacemsg['menu_help'])
        act_about = QAction(ifacemsg['aboutbtn'], MainWindow)
        act_about.setShortcut("F1")
        # On macOS Qt guesses a menu role from the action text: "About" is
        # detected as AboutRole and silently moved into the application menu,
        # which left the Help menu empty -- and macOS does not draw an empty
        # menu, so the entry vanished from the menu bar entirely.  The guess
        # only matches the English label, so Help stayed visible in the other
        # seven translations.  Pinning the role keeps the item where it was
        # put, identically in every language.  PyQt5 exposes NoRole directly
        # on QAction; PyQt6/PySide6 nest it in QAction.MenuRole.  Support both
        # forms because pyqtgraph abstracts all three.
        menu_role = getattr(QAction, 'MenuRole', QAction)
        act_about.setMenuRole(menu_role.NoRole)
        act_about.triggered.connect(self.about)
        help_menu.addAction(act_about)

        root_layout = QVBoxLayout(self.centralwidget)
        root_layout.setContentsMargins(8, 8, 8, 8)
        self.file_tab = QTabWidget(self.centralwidget)
        root_layout.addWidget(self.file_tab)

        self._apply_soap_settings(load_soap_settings())

    @property
    def _state(self):
        idx = self.file_tab.currentIndex()
        if 0 <= idx < len(self.file_states):
            return self.file_states[idx]
        return None

    def _create_tab_content(self, state):
        # Creates the per-tab widget (plot, table, controls) and stores widget
        # references in the given FileState.
        tab_widget = QWidget()
        tab_layout = QHBoxLayout(tab_widget)
        tab_layout.setContentsMargins(4, 4, 4, 4)
        tab_layout.setSpacing(6)

        # Left side: plot + table stacked vertically
        left_widget = QWidget()
        left_layout = QVBoxLayout(left_widget)
        left_layout.setContentsMargins(0, 0, 0, 0)
        left_layout.setSpacing(4)

        try:
            expanding_policy = QSizePolicy.Expanding
            preferred_policy = QSizePolicy.Preferred
            fixed_policy = QSizePolicy.Fixed
        except AttributeError:
            expanding_policy = QSizePolicy.Policy.Expanding
            preferred_policy = QSizePolicy.Policy.Preferred
            fixed_policy = QSizePolicy.Policy.Fixed

        plot = PlotWidget()
        plot.setBackground('#cacaca')
        plot.showGrid(x=True, y=True)
        plot.setLabel("left", "Signal intensity, RFU", color='k')
        plot.setSizePolicy(expanding_policy, expanding_policy)

        split_plot = _SplitPlot(self, state)
        split_plot.setBackground('#cacaca')
        split_plot.showGrid(x=True, y=True)
        split_plot.setLabel("left", "Signal intensity, RFU", color='k')
        split_plot.setSizePolicy(expanding_policy, expanding_policy)

        split_scrollbar = QScrollBar()  # vertical by default in all Qt versions
        split_scrollbar.setMinimum(0)
        split_scrollbar.setMaximum(0)
        split_scrollbar.setValue(0)
        split_scrollbar.setPageStep(1)
        split_scrollbar.setSingleStep(1)

        split_container = QWidget()
        split_container_layout = QHBoxLayout(split_container)
        split_container_layout.setContentsMargins(0, 0, 0, 0)
        split_container_layout.setSpacing(2)
        split_container_layout.addWidget(split_plot)
        split_container_layout.addWidget(split_scrollbar)

        def _on_scroll_channel(val, _s=state):
            if _s.split_channel_idx != val:
                _s.split_channel_idx = val
                self.replot(_s)

        split_scrollbar.valueChanged.connect(_on_scroll_channel)

        plot_stack = QStackedWidget()
        # index 0 — combined view
        plot_stack.addWidget(plot)
        # index 1 — split / single-channel
        plot_stack.addWidget(split_container)
        plot_stack.setSizePolicy(expanding_policy, expanding_policy)
        if self._split_view:
            plot_stack.setCurrentIndex(1)
        left_layout.addWidget(plot_stack, stretch=3)

        table = TableWidget(sortable=False)
        table.setSizePolicy(expanding_policy, expanding_policy)
        left_layout.addWidget(table, stretch=2)

        tab_layout.addWidget(left_widget, stretch=3)

        # Narrow toggle strip between left content and the controls panel.
        # Clicking it hides/shows the controls; the left widget then fills
        # the full width automatically because it holds all the stretch.
        toggle_btn = QPushButton('►')
        toggle_btn.setFixedWidth(16)
        toggle_btn.setCheckable(True)
        toggle_btn.setStyleSheet(
            'QPushButton { font-size: 8pt; padding: 0;'
            '  border: 1px solid #999; background: #cccccc; color: #333; }'
            'QPushButton:hover { background: #bbbbbb; }'
            'QPushButton:checked { background: #aaaaaa; }')
        tab_layout.addWidget(toggle_btn)

        # Right side: controls panel
        controls_widget = QWidget()
        controls_layout = QGridLayout(controls_widget)
        controls_layout.setContentsMargins(4, 2, 4, 4)
        controls_layout.setHorizontalSpacing(6)
        controls_layout.setVerticalSpacing(6)

        def _make_label(text):
            lbl = QLabel(text)
            lbl.setStyleSheet(''' font-size: 10pt; ''')
            lbl.setSizePolicy(preferred_policy, fixed_policy)
            return lbl

        def _make_separator():
            line = QFrame()
            try:
                line.setFrameShape(QFrame.HLine)
                line.setFrameShadow(QFrame.Sunken)
            except AttributeError:
                line.setFrameShape(QFrame.Shape.HLine)
                line.setFrameShadow(QFrame.Shadow.Sunken)
            line.setSizePolicy(expanding_policy, fixed_policy)
            return line

        row = 0
        profile_label = _make_label(
            ifacemsg.get('analysis_profile_label', 'Settings profile:'))
        controls_layout.addWidget(profile_label, row, 0, 1, 2)
        row += 1

        profile_combo = QComboBox()
        profile_combo.setStyleSheet(''' font-size: 10pt; ''')
        self._populate_profile_combo(
            profile_combo, selected_name=DEFAULT_PROFILE_NAME)

        def _on_profile_changed(_idx, _s=state):
            self._on_analysis_profile_selected(_s)

        profile_combo.currentIndexChanged.connect(_on_profile_changed)
        controls_layout.addWidget(profile_combo, row, 0)

        save_profile_btn = QPushButton(
            ifacemsg.get('analysis_profile_save', 'Save...'))
        save_profile_btn.setStyleSheet(''' font-size: 10pt; ''')

        def _on_save_profile(_checked=False, _s=state):
            self._save_analysis_profile(_s)

        save_profile_btn.clicked.connect(_on_save_profile)
        controls_layout.addWidget(save_profile_btn, row, 1)
        row += 1

        controls_layout.addWidget(_make_separator(), row, 0, 1, 2)
        row += 1

        getheightlabel = _make_label(ifacemsg["minph"])
        controls_layout.addWidget(getheightlabel, row, 0)

        getheight = SpinBox(minStep=1, dec=True)
        getheight.setRange(1, 64000)
        getheight.setValue(75)
        getheight.setMinimumHeight(20)
        getheight.setStyleSheet(''' font-size: 8pt; ''')
        getheight.valueChanged.connect(self.reanalyse)
        controls_layout.addWidget(getheight, row, 1)
        row += 1

        getwidthlabel = _make_label(ifacemsg["minpw"])
        controls_layout.addWidget(getwidthlabel, row, 0)

        getwidth = SpinBox(dec=True)
        getwidth.setRange(1, 16000)
        getwidth.setValue(4)
        getwidth.setMinimumHeight(20)
        getwidth.setStyleSheet(''' font-size: 8pt; ''')
        getwidth.valueChanged.connect(self.reanalyse)
        controls_layout.addWidget(getwidth, row, 1)
        row += 1

        getprominencelabel = _make_label(ifacemsg["minpp"])
        controls_layout.addWidget(getprominencelabel, row, 0)

        getprominence = SpinBox(minStep=1, dec=True)
        getprominence.setRange(1, 64000)
        getprominence.setValue(75)
        getprominence.setMinimumHeight(20)
        getprominence.setStyleSheet(''' font-size: 8pt; ''')
        getprominence.valueChanged.connect(self.reanalyse)
        controls_layout.addWidget(getprominence, row, 1)
        row += 1

        gethalfwinlabel = _make_label(ifacemsg["minww"])
        controls_layout.addWidget(gethalfwinlabel, row, 0)

        gethalfwin = SpinBox(minStep=1, dec=True)
        gethalfwin.setRange(1, 1000)
        gethalfwin.setValue(15)
        gethalfwin.setMinimumHeight(20)
        gethalfwin.setStyleSheet(''' font-size: 8pt; ''')
        gethalfwin.valueChanged.connect(self.reanalyse)
        controls_layout.addWidget(gethalfwin, row, 1)
        row += 1

        getpkwlenlabel = _make_label(ifacemsg["minpkwl"])
        controls_layout.addWidget(getpkwlenlabel, row, 0)

        getpkwlen = SpinBox(minStep=1, dec=True)
        getpkwlen.setRange(1, 4000)
        getpkwlen.setValue(DEFAULT_PEAK_WINDOW)
        getpkwlen.setMinimumHeight(20)
        getpkwlen.setStyleSheet(''' font-size: 8pt; ''')
        getpkwlen.valueChanged.connect(self.reanalyse)
        controls_layout.addWidget(getpkwlen, row, 1)
        row += 1

        controls_layout.addWidget(_make_separator(), row, 0, 1, 2)
        row += 1

        hidech = []
        i = 0
        while i < 8:
            cb = QCheckBox()
            cb.setText(ifacemsg['ch_inact_msg'])
            cb.setStyleSheet(''' font-size: 10pt; ''')
            cb.toggled.connect(self.hide_ch)
            cb.number = i
            controls_layout.addWidget(cb, row + (i // 2), i % 2)
            hidech.append(cb)
            i += 1
        row += 4

        bcd = QCheckBox()
        bcd.setText(ifacemsg["bcd"])
        bcd.toggled.connect(self.setbcd)
        bcd.setStyleSheet(''' font-size: 10pt; ''')
        controls_layout.addWidget(bcd, row, 0, 1, 2)
        row += 1

        controls_layout.addWidget(_make_separator(), row, 0, 1, 2)
        row += 1

        ILS_combo = ComboBox()
        ILS_combo.setItems(list(size_standards.keys()))
        ILS_combo.setStyleSheet(''' font-size: 10pt; ''')
        controls_layout.addWidget(ILS_combo, row, 0, 1, 2)
        row += 1

        SM_combo = ComboBox()
        SM_combo.setItems(["Local Southern", "Global Southern",
                           "Linear spline sizing", "Cubic spline sizing",
                           "5th degree spline sizing",
                           "LSQ weighted linear spline sizing",
                           "LSQ weighted cubic spline sizing",
                           "LSQ weighted 5th degree spline sizing",
                           "LSQ 2nd order", "LSQ 3rd order", "LSQ 5th order"])
        SM_combo.setStyleSheet(''' font-size: 10pt; ''')
        controls_layout.addWidget(SM_combo, row, 0)

        sizecall = QPushButton()
        sizecall.setCheckable(True)
        sizecall.setText("SizeCall")
        sizecall.setStyleSheet(''' font-size: 10pt; ''')
        sizecall.clicked.connect(self.reanalyse)
        controls_layout.addWidget(sizecall, row, 1)
        row += 1

        panel_combo = ComboBox()
        _library = load_panel_library(_PANEL_LIBRARY)
        panel_combo.setItems([ifacemsg["nopanel"]] + list(_library.keys()))
        panel_combo.setEnabled(True)
        state.panel_data = _library
        panel_combo.setStyleSheet(''' font-size: 10pt; ''')
        panel_combo.currentIndexChanged.connect(self.reanalyse)
        controls_layout.addWidget(panel_combo, row, 0, 1, 2)
        row += 1

        allele_min_height_label = _make_label(ifacemsg["minah"])
        controls_layout.addWidget(allele_min_height_label, row, 0)

        allele_min_height = SpinBox(minStep=1, dec=True)
        allele_min_height.setRange(1, 64000)
        allele_min_height.setValue(100)
        allele_min_height.setMinimumHeight(20)
        allele_min_height.setStyleSheet(''' font-size: 8pt; ''')
        allele_min_height.valueChanged.connect(self.reanalyse)
        controls_layout.addWidget(allele_min_height, row, 1)
        row += 1

        homo_min_height_label = _make_label(ifacemsg["minah_homo"])
        controls_layout.addWidget(homo_min_height_label, row, 0)

        homo_min_height = SpinBox(minStep=1, dec=True)
        homo_min_height.setRange(0, 64000)
        homo_min_height.setValue(200)
        homo_min_height.setMinimumHeight(20)
        homo_min_height.setStyleSheet(''' font-size: 8pt; ''')
        homo_min_height.valueChanged.connect(self.reanalyse)
        controls_layout.addWidget(homo_min_height, row, 1)
        row += 1

        controls_layout.addWidget(_make_separator(), row, 0, 1, 2)
        row += 1

        split_view_label = _make_label(
            ifacemsg.get('splitview', 'Split channels'))
        controls_layout.addWidget(split_view_label, row, 0)

        split_view_btn = _ToggleSwitch()
        split_view_btn.setChecked(self._split_view)

        def _on_split_toggle(checked, _self=self, _btn=split_view_btn):
            _self._set_split_view(checked, source_btn=_btn)

        split_view_btn.toggled.connect(_on_split_toggle)
        controls_layout.addWidget(split_view_btn, row, 1)
        row += 1

        allele_labels_label = _make_label(
            ifacemsg.get('allelelabels', 'Show alleles'))
        controls_layout.addWidget(allele_labels_label, row, 0)

        allele_labels_btn = _ToggleSwitch()
        allele_labels_btn.setChecked(self._show_alleles)

        def _on_allele_labels_toggle(
                checked, _self=self, _btn=allele_labels_btn):
            _self._set_allele_labels(checked, source_btn=_btn)

        allele_labels_btn.toggled.connect(_on_allele_labels_toggle)
        controls_layout.addWidget(allele_labels_btn, row, 1)
        row += 1

        controls_layout.addWidget(_make_separator(), row, 0, 1, 2)
        row += 1

        batch_btn = QPushButton(ifacemsg['processbatch'])
        batch_btn.setStyleSheet(''' font-size: 10pt; ''')
        batch_btn.clicked.connect(self.process_whole_batch)
        controls_layout.addWidget(batch_btn, row, 0, 1, 2)
        row += 1

        # Absorb leftover vertical space at the bottom so labels and controls
        # keep their natural height regardless of window height.
        controls_layout.setRowStretch(row, 1)

        state.batch_btn = batch_btn

        controls_layout.setColumnStretch(0, 1)
        controls_layout.setColumnStretch(1, 0)

        def _toggle_sidebar(collapsed, _self=self, _cw=controls_widget,
                            _btn=toggle_btn):
            _cw.setVisible(not collapsed)
            _btn.setText('◄' if collapsed else '►')
            for s in _self.file_states:
                if s.sidebar_controls is _cw:
                    continue
                if s.sidebar_controls is not None:
                    s.sidebar_controls.setVisible(not collapsed)
                if s.sidebar_toggle_btn is not None:
                    s.sidebar_toggle_btn.blockSignals(True)
                    s.sidebar_toggle_btn.setChecked(collapsed)
                    s.sidebar_toggle_btn.setText('◄' if collapsed else '►')
                    s.sidebar_toggle_btn.blockSignals(False)

        toggle_btn.toggled.connect(_toggle_sidebar)
        tab_layout.addWidget(controls_widget, stretch=1)

        # Store widget references in the state object
        state.plot_widget = plot
        state.table_widget = table
        state.profile_combo = profile_combo
        state.save_profile_btn = save_profile_btn
        state.getheight = getheight
        state.getwidth = getwidth
        state.getprominence = getprominence
        state.gethalfwin = gethalfwin
        state.getpkwlen = getpkwlen
        state.hidech = hidech
        state.bcd = bcd
        state.ILS = ILS_combo
        state.SM = SM_combo
        state.sizecall = sizecall
        state.panel_combo = panel_combo
        state.allele_min_height = allele_min_height
        state.homo_min_height = homo_min_height
        state.sidebar_controls = controls_widget
        state.sidebar_toggle_btn = toggle_btn
        state.plot_stack = plot_stack
        state.split_plot = split_plot
        state.split_scrollbar = split_scrollbar
        state.split_view_btn = split_view_btn
        state.allele_labels_btn = allele_labels_btn

        return tab_widget

    def _close_tab_action(self):
        idx = self.file_tab.currentIndex()
        if idx < 0:
            return
        tab_widget = self.file_tab.widget(idx)
        self.file_tab.removeTab(idx)
        state = self.file_states.pop(idx)
        state.cleanup(tab_widget)

    def _close_all_tabs(self):
        while self.file_states:
            idx = len(self.file_states) - 1
            tab_widget = self.file_tab.widget(idx)
            self.file_tab.removeTab(idx)
            state = self.file_states.pop(idx)
            state.cleanup(tab_widget)

    # Checkboxes w/o designations or with designations of nonexistent channels
    # would look weird, so let's inactivate them correctly.
    def inactivatechkboxes(self):
        s = self._state
        if s is None:
            return
        for cb in s.hidech:
            cb.setText(ifacemsg['ch_inact_msg'])

    def _parse_panel_files(self):
        # Open file dialog(s) and parse a panel file. Returns the parsed panel
        # dict, or None if the user cancelled or an error occurred.
        path, _ = FileDialog.getOpenFileName(
            self, ifacemsg['loadpaneldlg'], homedir,
            "Panel files (*.txt *.xml)")
        if not path:
            return None
        try:
            if path.lower().endswith('.xml'):
                if _xml_root_tag(path) == 'KitData':
                    data = parse_osiris(path)
                else:
                    data = parse_genemarker(path)
            else:
                data = parse_genemapper(path)
                bins_path, _ = FileDialog.getOpenFileName(
                    self, ifacemsg['loadbinsdlg'], dirname(path),
                    "Bins files (*.txt)")
                if bins_path:
                    data = parse_genemapper(path, bins_path)
                else:
                    msgbox("", ifacemsg['nobinsmsg'], 0)
                stutter_path, _ = FileDialog.getOpenFileName(
                    self, ifacemsg.get('loadstutterdlg'),
                    dirname(path), "Stutter files (*.txt)")
                if stutter_path:
                    data = parse_genemapper(path, bins_path, stutter_path,)
        except Exception as exc:
            msgbox("", str(exc), 2)
            return None
        if not data:
            msgbox("", ifacemsg['nodatamsg'], 1)
            return None
        return data

    def _do_import_panel(self, panels_path: str, bins_path: str = '',
                         stutter_path: str = '') -> list:
        # Parse panel files and save to library. Returns list of panel names.
        # Raises ValueError on parse failure. Must run on Qt main thread.
        if panels_path.lower().endswith('.xml'):
            if _xml_root_tag(panels_path) == 'KitData':
                data = parse_osiris(panels_path)
            else:
                data = parse_genemarker(panels_path)
        else:
            data = parse_genemapper(panels_path, bins_path, stutter_path,)
        if not data:
            raise ValueError('No panel data found in file')
        save_panel_library(data, _PANEL_LIBRARY)
        library = load_panel_library(_PANEL_LIBRARY)
        for s in self.file_states:
            current = s.panel_combo.currentText()
            s.panel_data = library
            s.panel_combo.setItems([ifacemsg["nopanel"]] + list(library.keys()))
            s.panel_combo.setEnabled(True)
            if current in library:
                s.panel_combo.setValue(current)
        return list(data.keys())

    def import_panel_to_library(self):
        # Parse a panel file and save it permanently to panels.json.
        data = self._parse_panel_files()
        if data is None:
            return
        try:
            # _parse_panel_files already parsed; save and refresh
            save_panel_library(data, _PANEL_LIBRARY)
            library = load_panel_library(_PANEL_LIBRARY)
            for s in self.file_states:
                current = s.panel_combo.currentText()
                s.panel_data = library
                panel_list = [ifacemsg["nopanel"]] + list(library.keys())
                s.panel_combo.setItems(panel_list)
                s.panel_combo.setEnabled(True)
                if current in library:
                    s.panel_combo.setValue(current)
        except Exception as exc:
            msgbox("", str(exc), 2)
            return
        msgbox("", ifacemsg.get('panelimported'), 0)

    def add_size_standard(self):
        # Add a new size standard to the library.
        dlg = SizeStandardEditor(
            self, ifacemsg, existing_names=size_standards.keys()
        )
        if dlg.exec():
            data = dlg.get_data()
            name = data['name'].strip()
            if not name or not data['sizes']:
                return
            if name in {k.strip() for k in size_standards}:
                msgbox(
                    ifacemsg.get('addsizestd', ''),
                    ifacemsg.get(
                        'stdexists',
                        'A size standard with this name already exists. '
                        'Please enter a different name.'),
                    1,
                )
                return
            try:
                sizes = [int(x) for x in data['sizes'].split()]
            except ValueError:
                return
            if not sizes:
                return
            # Update XML atomically
            tree = xmlparse(_SIZESTANDARDS)
            root = tree.getroot()
            ladder = SubElement(root, 'Ladder', {
                'name': name, 'channel': data['channel']
            })
            sizes_elem = SubElement(ladder, 'Sizes')
            sizes_elem.text = ' '.join(str(x) for x in sizes)
            parent_dir = dirname(_SIZESTANDARDS) or '.'
            makedirs(parent_dir, exist_ok=True)
            tmp_xml = None
            try:
                with NamedTemporaryFile(
                    mode='wb', dir=parent_dir,
                    prefix='.sizestd_', suffix='.tmp', delete=False,
                ) as fh:
                    tmp_xml = fh.name
                    tree.write(fh, encoding='UTF-8', xml_declaration=True)
                    fh.flush()
                os_replace(tmp_xml, _SIZESTANDARDS)
                tmp_xml = None
            finally:
                if tmp_xml is not None:
                    try:
                        unlink(tmp_xml)
                    except OSError:
                        pass
            # Refresh global dictionary
            size_standards[name] = {
                'channel': data['channel'],
                'sizes': sizes,
            }
            # Update open tabs
            for s in self.file_states:
                if s.ILS is None:
                    continue
                current = s.ILS.currentText()
                s.ILS.setItems(list(size_standards.keys()))
                if current in size_standards:
                    s.ILS.setValue(current)
            msgbox("", ifacemsg.get('stdadded'), 0)

    def _load_file(self, fname, tab_name=None):
        # Load a single file into a new tab. Returns new session_id or -1.
        global homedir
        udatac = fillhid.UDATAC
        label = tab_name or basename(fname)
        if fname.lower().endswith('.frf'):
            from . import fillfrf
            try:
                abif_result = fillfrf.parse_frf(fname)
            except Exception:
                msgbox(ifacemsg['dmgdfile'], ifacemsg['nodatamsg'], 2)
                return -1
            homedir = dirname(fname)
        else:
            with open(fname, "rb") as FAfile:
                try:
                    tmprecord = fsaread(FAfile, "abi")
                except AssertionError:
                    class record():
                        annotations = {"abif_raw": {
                            "DATA1": None, "DATA2": None, "DATA3": None,
                            "DATA4": None, "Dye#1": None, "DyeN1": None,
                            "DyeN2": None, "DyeN3": None, "DyeN4": None,
                            "DySN1": None, "MODL1": None}}
                    tmprecord = record()
# Preventing data corruption in a case if target file is corrupted.
            tmpabif = tmprecord.annotations["abif_raw"]
            if tmpabif["DATA1"] is None:
                try:
                    fillhid.parse_hid(fname, tmpabif, ifacemsg)
                except Exception:
                    msgbox(ifacemsg['dmgdfile'], ifacemsg['nodatamsg'], 2)
                    return -1
            abif_result = tmpabif
# We need raw ABIF data only, no need in whole data structure, created by
# BioPython's AbiIO. This way multiple brackets constructions are evaded.
            homedir = dirname(fname)
        state = FileState()
        state.abif_raw = abif_result
        state.file_path = fname
        state.udatac = udatac
        state.Dye = set_dye_array(abif_result)
        state.dyerange = range(abif_result["Dye#1"])
        tab_widget = self._create_tab_content(state)
        self.file_states.append(state)
        self.file_tab.addTab(tab_widget, label)
        self.file_tab.setCurrentIndex(len(self.file_states) - 1)
        self.reanalyse()
        return len(self.file_states) - 1

    def open_and_plot(self):
        fnames, _ = FileDialog.getOpenFileNames(self, 'Open files', homedir,
                                                ftype)
        if not fnames:
            return
        for fname in fnames:
            self._load_file(fname)

    def about(self):
        msgbox(ifacemsg['aboutbtn'], ifacemsg['infoboxtxt'], 0)
