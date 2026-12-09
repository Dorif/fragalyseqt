import importlib.util
import os
import sys

import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'src'))

_SESSION_QAPP = None


if importlib.util.find_spec('pytestqt') is None:
    @pytest.fixture(scope='session')
    def qapp():
        """Shared session-scoped QApplication for headless GUI tests.

        A single QApplication must live for the entire pytest process: in
        PyQt6, letting a module-scoped fixture drop the last reference destroys
        the underlying C++ instance between modules and recreating it over
        existing pyqtgraph/Qt global state can segfault (exit 139).
        """
        global _SESSION_QAPP
        pytest.importorskip('pyqtgraph')
        os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')
        from pyqtgraph.Qt.QtWidgets import QApplication

        app = QApplication.instance()
        if app is None:
            app = QApplication([])
        _SESSION_QAPP = app
        yield app
        app.closeAllWindows()
        app.processEvents()
