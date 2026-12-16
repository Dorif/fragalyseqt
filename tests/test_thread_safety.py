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

"""Regression tests for thread safety across DB, SOAP, JSON stores and Qt."""

import os
import stat
import threading
import time
import urllib.error
import urllib.request
from concurrent.futures import ThreadPoolExecutor

import pytest

from fragalyseqt.database import (
    RefProfileBackend,
    SQLiteBackend,
    SavedSessionRecord,
)
from fragalyseqt.freqdb import (
    FrequencyTable,
    LocusMutationSpec,
    MutationRateTable,
    load_freq_table,
    load_mutation_rate_table,
    save_freq_table,
    save_mutation_rate_table,
)
from fragalyseqt.panelparser import load_panel_library, save_panel_library
from fragalyseqt import soapserver as ss
from fragalyseqt import soapsettings


# ---------------------------------------------------------------------------
# 1. SQLiteBackend & RefProfileBackend thread safety
# ---------------------------------------------------------------------------

def test_sqlite_concurrent_writes_and_reads(tmp_path):
    db = SQLiteBackend(str(tmp_path / 'concurrent.db'))
    errors = []

    def _worker(tid):
        try:
            for i in range(15):
                name = f'sess_{tid}_{i}'
                with db.transaction():
                    db.store_session(SavedSessionRecord(
                        created_by=f'user_{tid}', name=name))
                found = db.find_session_by_name(name)
                assert found is not None and found['name'] == name
                _ = db.get_session_list()
        except Exception as exc:
            errors.append(exc)

    threads = [threading.Thread(target=_worker, args=(t,)) for t in range(6)]
    for t in threads:
        t.start()
    for t in threads:
        t.join()

    assert not errors, f'Concurrent SQLite errors: {errors!r}'
    assert len(db.get_session_list()) == 6 * 15
    # close() must be idempotent
    db.close()
    db.close()


def test_sqlite_transaction_rollback_isolated_under_concurrency(tmp_path):
    db = SQLiteBackend(str(tmp_path / 'tx_iso.db'))
    errors = []

    def _failing_tx(tid):
        try:
            for i in range(10):
                with pytest.raises(RuntimeError):
                    with db.transaction():
                        db.store_session(SavedSessionRecord(
                            created_by='bad', name=f'rolled_back_{tid}_{i}'))
                        raise RuntimeError('boom')
        except Exception as exc:
            errors.append(exc)

    def _good_tx(tid):
        try:
            for i in range(10):
                with db.transaction():
                    db.store_session(SavedSessionRecord(
                        created_by='good', name=f'committed_{tid}_{i}'))
        except Exception as exc:
            errors.append(exc)

    threads = [
        threading.Thread(target=_failing_tx, args=(0,)),
        threading.Thread(target=_failing_tx, args=(1,)),
        threading.Thread(target=_good_tx, args=(0,)),
        threading.Thread(target=_good_tx, args=(1,)),
    ]
    for t in threads:
        t.start()
    for t in threads:
        t.join()

    assert not errors, f'Unexpected errors: {errors!r}'
    names = {r['name'] for r in db.get_session_list()}
    assert len(names) == 20
    assert all(n.startswith('committed_') for n in names)
    db.close()


def test_refprofile_backend_concurrent_access(tmp_path):
    refdb = RefProfileBackend(str(tmp_path / 'ref_concurrent.db'))
    errors = []

    def _worker(tid):
        try:
            for i in range(10):
                pid = refdb.store_reference_profile(
                    f'ref_{tid}_{i}', 'Suspect', None, None)
                refdb.store_reference_alleles(pid, [
                    {'marker': 'D3S1358', 'allele1': '15', 'allele2': '17'},
                    {'marker': 'vWA', 'allele1': '16', 'allele2': None},
                ])
                got = refdb.get_reference_profile(pid)
                assert got is not None and got['name'] == f'ref_{tid}_{i}'
                alleles = refdb.get_reference_alleles(pid)
                assert len(alleles) == 2
        except Exception as exc:
            errors.append(exc)

    threads = [threading.Thread(target=_worker, args=(t,)) for t in range(4)]
    for t in threads:
        t.start()
    for t in threads:
        t.join()

    assert not errors, f'RefProfileBackend errors: {errors!r}'
    assert len(refdb.list_reference_profiles()) == 40
    refdb.close()


# ---------------------------------------------------------------------------
# 2. SOAPServerThread isolation, concurrent requests, and start/stop lifecycle
# ---------------------------------------------------------------------------

class _StubBridge:
    def __init__(self, label, delay=0.0):
        self.label = label
        self.delay = delay
        self.in_flight = 0
        self.max_in_flight = 0
        self._lock = threading.Lock()

    def get_session_list(self):
        with self._lock:
            self.in_flight += 1
            self.max_in_flight = max(self.max_in_flight, self.in_flight)
        try:
            if self.delay:
                time.sleep(self.delay)
            return [{'session_id': 0, 'file_name': self.label}]
        finally:
            with self._lock:
                self.in_flight -= 1


def _soap_post(port, token=None):
    header = ''
    if token is not None:
        header = (
            f'<soap:Header><fq:Auth xmlns:fq="{ss.NS_FQ}">'
            f'<fq:token>{token}</fq:token></fq:Auth></soap:Header>'
        )
    body = (
        '<?xml version="1.0"?>'
        f'<soap:Envelope xmlns:soap="{ss.NS_SOAP}">{header}'
        f'<soap:Body><fq:GetSessionList xmlns:fq="{ss.NS_FQ}"/></soap:Body>'
        '</soap:Envelope>'
    ).encode('utf-8')
    req = urllib.request.Request(
        f'http://127.0.0.1:{port}/FragalyseQtService',
        data=body,
        headers={'Content-Type': 'text/xml; charset=utf-8'},
        method='POST',
    )
    try:
        with urllib.request.urlopen(req, timeout=10) as resp:
            return resp.status, resp.read().decode('utf-8')
    except urllib.error.HTTPError as exc:
        return exc.code, exc.read().decode('utf-8', errors='replace')


def test_two_soap_servers_are_isolated_per_instance():
    b1 = _StubBridge('server_one.hid')
    b2 = _StubBridge('server_two.hid')
    s1 = ss.SOAPServerThread(b1, host='127.0.0.1', port=0, token='tok-one')
    s2 = ss.SOAPServerThread(b2, host='127.0.0.1', port=0, token='tok-two')
    s1.start()
    s2.start()
    try:
        assert s1.wait_ready(5.0)
        assert s2.wait_ready(5.0)
        p1 = s1.server_address[1]
        p2 = s2.server_address[1]
        assert p1 != p2

        # Cross-tokens must fail 401; matching tokens must hit their own bridge
        assert _soap_post(p1, 'tok-two')[0] == 401
        assert _soap_post(p2, 'tok-one')[0] == 401
        st1, xml1 = _soap_post(p1, 'tok-one')
        st2, xml2 = _soap_post(p2, 'tok-two')
        assert st1 == 200 and 'server_one.hid' in xml1
        assert st2 == 200 and 'server_two.hid' in xml2
    finally:
        s1.stop()
        s2.stop()


def test_soap_server_handles_concurrent_requests():
    bridge = _StubBridge('parallel.hid', delay=0.15)
    srv = ss.SOAPServerThread(bridge, host='127.0.0.1', port=0, token=None)
    srv.start()
    try:
        assert srv.wait_ready(5.0)
        port = srv.server_address[1]
        with ThreadPoolExecutor(max_workers=4) as pool:
            futs = [pool.submit(_soap_post, port) for _ in range(4)]
            results = [f.result(timeout=10) for f in futs]
        assert all(st == 200 and 'parallel.hid' in body for st, body in results)
        # ThreadingHTTPServer must serve multiple requests concurrently
        assert bridge.max_in_flight >= 2
    finally:
        srv.stop()


def test_soap_server_immediate_stop_without_race():
    # Stopping before or immediately after start() must never raise.
    s_unstarted = ss.SOAPServerThread(_StubBridge('x'), host='127.0.0.1', port=0)
    s_unstarted.stop()

    s_quick = ss.SOAPServerThread(_StubBridge('y'), host='127.0.0.1', port=0)
    s_quick.start()
    s_quick.stop()
    assert not s_quick.is_alive()


# ---------------------------------------------------------------------------
# 3. Atomic JSON persistence under concurrent access
# ---------------------------------------------------------------------------

def test_panel_library_concurrent_save_and_load(tmp_path):
    lib_path = str(tmp_path / 'panels.json')
    errors = []

    def _writer(i):
        try:
            save_panel_library({f'Panel_{i}': {'M1': {'dye': 'blue'}}}, lib_path)
        except Exception as exc:
            errors.append(exc)

    def _reader():
        try:
            for _ in range(20):
                data = load_panel_library(lib_path)
                assert isinstance(data, dict)
        except Exception as exc:
            errors.append(exc)

    threads = (
        [threading.Thread(target=_writer, args=(i,)) for i in range(8)]
        + [threading.Thread(target=_reader) for _ in range(4)]
    )
    for t in threads:
        t.start()
    for t in threads:
        t.join()

    assert not errors, f'Panel library race errors: {errors!r}'
    final = load_panel_library(lib_path)
    assert set(final.keys()) == {f'Panel_{i}' for i in range(8)}


def test_freqdb_atomic_json_concurrent_read_write(tmp_path):
    ft_path = str(tmp_path / 'freq.json')
    mt_path = str(tmp_path / 'mut.json')
    ft = FrequencyTable(
        name='TestFreq', panel='P1', population='Pop',
        markers={'D3S1358': {'15': 0.5, '16': 0.5}},
    )
    mt = MutationRateTable(
        name='TestMut',
        markers={'D3S1358': LocusMutationSpec(rate=0.0012)},
    )
    save_freq_table(ft, ft_path)
    save_mutation_rate_table(mt, mt_path)
    errors = []

    def _rw_freq():
        try:
            for _ in range(15):
                save_freq_table(ft, ft_path)
                loaded = load_freq_table(ft_path)
                assert loaded.name == 'TestFreq'
        except Exception as exc:
            errors.append(exc)

    def _rw_mut():
        try:
            for _ in range(15):
                save_mutation_rate_table(mt, mt_path)
                loaded = load_mutation_rate_table(mt_path)
                assert loaded.name == 'TestMut'
        except Exception as exc:
            errors.append(exc)

    threads = [
        threading.Thread(target=_rw_freq),
        threading.Thread(target=_rw_freq),
        threading.Thread(target=_rw_mut),
        threading.Thread(target=_rw_mut),
    ]
    for t in threads:
        t.start()
    for t in threads:
        t.join()

    assert not errors, f'freqdb concurrent JSON errors: {errors!r}'


def test_soap_settings_concurrent_read_write_preserves_0600(tmp_path, monkeypatch):
    sfile = str(tmp_path / 'soap_settings.json')
    monkeypatch.setattr(soapsettings, '_USER_DATA', str(tmp_path))
    monkeypatch.setattr(soapsettings, '_SETTINGS_FILE', sfile)
    errors = []

    def _worker(i):
        try:
            for j in range(10):
                soapsettings.save_soap_settings({
                    'enabled': True,
                    'host': '127.0.0.1',
                    'port': 8742 + i,
                    'token': f'secret-{i}-{j}',
                    'timeout': 30,
                })
                loaded = soapsettings.load_soap_settings()
                assert loaded['host'] == '127.0.0.1'
                assert loaded['enabled'] is True
        except Exception as exc:
            errors.append(exc)

    threads = [threading.Thread(target=_worker, args=(i,)) for i in range(4)]
    for t in threads:
        t.start()
    for t in threads:
        t.join()

    assert not errors, f'soapsettings concurrent errors: {errors!r}'
    if os.name == 'posix':
        mode = stat.S_IMODE(os.stat(sfile).st_mode)
        assert mode == 0o600


# ---------------------------------------------------------------------------
# 4. SOAPBridge Qt-main-thread marshalling, shutdown & FragalyseApp closeEvent
# ---------------------------------------------------------------------------

def test_soapbridge_marshals_to_qt_main_thread_and_shutdown_unblocks(qapp, tmp_path):
    from pyqtgraph.Qt.QtCore import QThread
    from fragalyseqt.main import FragalyseApp
    from fragalyseqt.soapbridge import SOAPBridge

    window = FragalyseApp()
    old_db, old_refdb = window._db, window._refdb
    window._db = SQLiteBackend(str(tmp_path / 'cw.db'))
    window._refdb = RefProfileBackend(str(tmp_path / 'rf.db'))
    if old_db is not None:
        old_db.close()
    if old_refdb is not None:
        old_refdb.close()

    bridge = SOAPBridge(window, timeout=5)
    main_thread = qapp.thread()
    try:
        # 1. Calling from main thread runs inline without deadlocking
        ran_inline = bridge._run_in_main_thread(
            lambda: QThread.currentThread() == main_thread
        )
        assert ran_inline is True

        # 2. Calling from a worker thread marshals onto Qt main thread
        box = {}
        done = threading.Event()

        def _worker():
            try:
                box['on_main'] = bridge._run_in_main_thread(
                    lambda: QThread.currentThread() == main_thread
                )
            except Exception as exc:
                box['err'] = exc
            finally:
                done.set()

        t = threading.Thread(target=_worker, daemon=True)
        t.start()
        while not done.wait(0.01):
            qapp.processEvents()
        t.join(timeout=5)
        assert 'err' not in box
        assert box['on_main'] is True

        # 3. Calling shutdown() from main thread immediately wakes blocked worker
        err_box = {}
        started = threading.Event()

        def _blocked_worker():
            started.set()
            try:
                bridge._run_in_main_thread(lambda: 'never')
            except Exception as exc:
                err_box['exc'] = exc

        wt = threading.Thread(target=_blocked_worker, daemon=True)
        wt.start()
        assert started.wait(2.0)
        # Give worker a moment to enqueue and enter ev.wait() without pumping Qt events
        time.sleep(0.05)
        t0 = time.monotonic()
        bridge.shutdown()
        wt.join(timeout=2.0)
        elapsed = time.monotonic() - t0
        assert not wt.is_alive()
        assert elapsed < 1.5
        assert isinstance(err_box.get('exc'), RuntimeError)

        # 4. reopen() allows calls again
        bridge.reopen()
        assert bridge._run_in_main_thread(lambda: 42) == 42
    finally:
        bridge.shutdown()
        window.close()
        window.deleteLater()
        qapp.processEvents()
        assert window._db._closed is True
        assert window._refdb._closed is True
