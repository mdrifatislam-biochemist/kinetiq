"""Tests for the desktop launcher behind kinetiq.exe (kinetiq.desktop)."""

import sys

import pytest

from kinetiq import desktop


def test_server_command_from_python():
    cmd = desktop.server_command(8765)
    assert cmd == [sys.executable, "-m", "kinetiq.desktop", "--serve", "8765"]


def test_server_command_when_frozen(monkeypatch):
    monkeypatch.setattr(sys, "frozen", True, raising=False)
    assert desktop.server_command(8765) == [sys.executable, "--serve", "8765"]


def test_free_port_is_usable():
    port = desktop.free_port()
    assert 0 < port < 65536


def test_launcher_script_is_shipped():
    assert desktop.APP_SCRIPT.is_file()


def test_main_dispatches(monkeypatch):
    calls = []
    monkeypatch.setattr(desktop, "serve", lambda port: calls.append(("serve", port)) or 0)
    monkeypatch.setattr(desktop, "self_test", lambda out: calls.append(("self_test", out)) or 0)
    monkeypatch.setattr(desktop, "run", lambda: calls.append(("run",)) or 0)
    assert desktop.main(["--serve", "9000"]) == 0
    assert desktop.main(["--self-test", "out"]) == 0
    assert desktop.main([]) == 0
    assert calls == [("serve", 9000), ("self_test", "out"), ("run",)]


def test_wait_until_up_notices_a_dead_server():
    class Dead:
        def poll(self):
            return 1

    assert desktop.wait_until_up("http://127.0.0.1:9", Dead(), timeout=5) is False


def test_self_test_end_to_end(tmp_path):
    pytest.importorskip("streamlit")
    assert desktop.self_test(str(tmp_path)) == 0
    report = (tmp_path / "self-test.txt").read_text()
    assert "best model: competitive" in report and "server started: True" in report
    for name in ("report.html", "parameters.csv", "methods.txt", "figures/competitive.pdf",
                 "figures/competitive.svg", "figures/competitive_600dpi.png"):
        assert (tmp_path / name).is_file(), name
