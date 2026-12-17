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

"""Regression tests for main-window menu shortcuts and README parity."""

import os
from pathlib import Path
import re

import pytest

pytest.importorskip('pyqtgraph')

os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')

from pyqtgraph.Qt.QtGui import QKeySequence  # noqa: E402

from fragalyseqt.fragalyseqt import ifacemsg  # noqa: E402
from fragalyseqt.main import FragalyseApp  # noqa: E402

_README_PATH = Path(__file__).resolve().parent.parent / 'README.md'


def _collect_menu_actions(window):
    """Return list of (menu_title, action) for all non-separator menu items."""
    items = []
    menubar = window.menuBar()
    for top_act in menubar.actions():
        menu = top_act.menu()
        if menu is None:
            continue
        for act in menu.actions():
            if not act.isSeparator():
                items.append((menu.title(), act))
    return items


def _canonical_key(shortcut_str: str) -> str:
    return QKeySequence(shortcut_str).toString()


def _parse_readme_hotkeys() -> list:
    text = _README_PATH.read_text(encoding='utf-8')
    m = re.search(
        r'^## FragalyseQt hotkeys\.?\s*\n(.*?)(?=^## |\Z)',
        text,
        flags=re.MULTILINE | re.DOTALL,
    )
    assert m is not None, 'Hotkeys section not found in README.md'
    section = m.group(1)
    return [
        _canonical_key(raw)
        for raw in re.findall(r'^`([^`]+)`\s*[—–-]', section, flags=re.MULTILINE)
    ]


@pytest.fixture
def main_window(qapp):
    window = FragalyseApp()
    yield window
    window.shutdown_resources()
    window.close()
    window.deleteLater()
    qapp.processEvents()


def test_menu_shortcuts_are_unique(main_window):
    seen = {}
    duplicates = []
    for menu_title, act in _collect_menu_actions(main_window):
        seq = act.shortcut().toString()
        if not seq:
            continue
        label = f'{menu_title} -> {act.text()}'
        if seq in seen:
            duplicates.append((seq, seen[seq], label))
        else:
            seen[seq] = label
    assert not duplicates, f'Duplicate menu shortcuts found: {duplicates}'


def test_freq_tables_has_no_shortcut_and_search_owns_ctrl_shift_f(main_window):
    actions_by_text = {
        act.text(): act for _, act in _collect_menu_actions(main_window)
    }
    freq_act = actions_by_text[ifacemsg['freq_tables_menu']]
    search_act = actions_by_text[ifacemsg['search_profile']]

    assert freq_act.shortcut().isEmpty(), (
        f'Frequency Tables should not have a shortcut, got {freq_act.shortcut().toString()!r}'
    )
    assert search_act.shortcut().toString() == _canonical_key('Ctrl+Shift+F')


def test_menu_shortcuts_match_readme(main_window):
    menu_keys = {
        act.shortcut().toString()
        for _, act in _collect_menu_actions(main_window)
        if not act.shortcut().isEmpty()
    }
    readme_list = _parse_readme_hotkeys()
    assert len(readme_list) == len(set(readme_list)), (
        f'Duplicate shortcuts documented in README.md: {readme_list}'
    )
    assert menu_keys == set(readme_list), (
        f'README hotkeys mismatch: '
        f'only_in_menu={sorted(menu_keys - set(readme_list))}, '
        f'only_in_readme={sorted(set(readme_list) - menu_keys)}'
    )
