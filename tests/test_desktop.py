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
    assert "excel: True" in report and "window library: True" in report
    for name in ("report.html", "parameters.csv", "methods.txt", "figures/competitive.pdf",
                 "figures/competitive.svg", "figures/competitive_600dpi.png"):
        assert (tmp_path / name).is_file(), name


def test_pages_render():
    assert "Starting" in desktop.LOADING_PAGE and "{" in desktop.LOADING_PAGE  # CSS kept
    page = desktop.ERROR_PAGE.replace("{logs}", r"C:\Users\x\AppData\Local\kinetiq\logs")
    assert r"kinetiq\logs" in page and "{logs}" not in page


def test_window_fits_small_screens():
    class Screen:
        width, height = 1280, 720

    class FakeWebview:
        screens = [Screen()]

    width, height = desktop._window_size(FakeWebview())
    assert width <= 1280 and height <= 720 * 0.9

    class NoScreens:
        @property
        def screens(self):
            raise RuntimeError("no display")

    assert desktop._window_size(NoScreens()) == (1360, 900)


def test_health_check_ignores_system_proxy(monkeypatch):
    """A campus proxy setting must not break the local connection (QA review 1.1)."""
    import http.server
    import threading

    class Health(http.server.BaseHTTPRequestHandler):
        def do_GET(self):  # noqa: N802
            self.send_response(200)
            self.end_headers()
            self.wfile.write(b"ok")

        def log_message(self, *args):
            pass

    httpd = http.server.HTTPServer(("127.0.0.1", 0), Health)
    threading.Thread(target=httpd.serve_forever, daemon=True).start()
    for var in ("http_proxy", "HTTP_PROXY", "all_proxy", "ALL_PROXY"):
        monkeypatch.setenv(var, "http://192.0.2.1:9")  # unreachable proxy
    for var in ("no_proxy", "NO_PROXY"):
        monkeypatch.delenv(var, raising=False)

    class Alive:
        def poll(self):
            return None

    try:
        assert desktop.wait_until_up(f"http://127.0.0.1:{httpd.server_port}", Alive(), timeout=10)
    finally:
        httpd.shutdown()


def test_second_log_file_when_first_is_taken(monkeypatch, tmp_path):
    monkeypatch.setenv("LOCALAPPDATA", str(tmp_path))
    first = desktop._open_log("kinetiq")
    first.write("x")
    second = desktop._open_log("kinetiq")
    second.write("y")
    first.close()
    second.close()
    text = (tmp_path / "kinetiq" / "logs" / "kinetiq.log").read_text(encoding="utf-8")
    assert "x" in text and "y" in text  # the second copy must not empty the first one's log
