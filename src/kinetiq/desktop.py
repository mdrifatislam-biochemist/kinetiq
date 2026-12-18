"""kinetiq as a desktop program: the app in its own window.

This is what ``kinetiq.exe`` runs (see ``packaging/windows``). It starts the
Streamlit app as a background server on a free local port and shows it in a
native window (pywebview, which uses the Edge WebView2 engine built into
Windows 10 and 11). Closing the window stops the server. Nothing leaves the
computer: the server only listens on 127.0.0.1.

If no native window can be created, the app opens in the default browser
instead and keeps running until the server stops.

Command-line use (mostly for testing)::

    python -m kinetiq.desktop                 # open the program
    python -m kinetiq.desktop --serve PORT    # internal: run only the server
    python -m kinetiq.desktop --self-test OUT # check the installation, write a report to OUT
"""

from __future__ import annotations

import os
import socket
import subprocess
import sys
import time
import urllib.request
from pathlib import Path

APP_SCRIPT = Path(__file__).with_name("_launcher") / "kinetiq_app.py"
STREAMLIT_FLAGS = [
    "--server.headless", "true", "--server.address", "127.0.0.1",
    "--global.developmentMode", "false", "--browser.gatherUsageStats", "false",
    "--client.toolbarMode", "minimal", "--theme.base", "light", "--theme.primaryColor", "#2563eb",
    "--server.fileWatcherType", "none", "--server.runOnSave", "false",
]


def _frozen() -> bool:
    return bool(getattr(sys, "frozen", False))


def log_dir() -> Path:
    base = os.environ.get("LOCALAPPDATA") or os.path.join(Path.home(), ".local", "state")
    path = Path(base) / "kinetiq" / "logs"
    path.mkdir(parents=True, exist_ok=True)
    return path


def _redirect_output(name: str) -> None:
    """A windowed .exe has no console: send output to a log file instead of nowhere."""
    if _frozen() or sys.stdout is None or sys.stderr is None:
        stream = open(log_dir() / f"{name}.log", "w", encoding="utf-8", buffering=1)  # noqa: SIM115
        sys.stdout = sys.stderr = stream


def free_port() -> int:
    with socket.socket(socket.AF_INET, socket.SOCK_STREAM) as s:
        s.bind(("127.0.0.1", 0))
        return s.getsockname()[1]


def server_command(port: int) -> list[str]:
    if _frozen():
        return [sys.executable, "--serve", str(port)]
    return [sys.executable, "-m", "kinetiq.desktop", "--serve", str(port)]


def serve(port: int) -> int:
    """Run the Streamlit server in this process (blocks until it stops)."""
    _redirect_output("server")
    from streamlit.web import cli as stcli

    sys.argv = ["streamlit", "run", str(APP_SCRIPT), "--server.port", str(port), *STREAMLIT_FLAGS]
    try:
        stcli.main()
    except SystemExit as exc:
        return int(exc.code or 0)
    return 0


def start_server(port: int) -> subprocess.Popen:
    flags = getattr(subprocess, "CREATE_NO_WINDOW", 0)  # no black console window on Windows
    return subprocess.Popen(server_command(port), creationflags=flags,
                            stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)


def wait_until_up(url: str, server: subprocess.Popen, timeout: float = 120.0) -> bool:
    deadline = time.monotonic() + timeout
    while time.monotonic() < deadline:
        if server.poll() is not None:
            return False
        try:
            with urllib.request.urlopen(url + "/_stcore/health", timeout=2) as response:  # noqa: S310
                if response.status == 200:
                    return True
        except OSError:
            pass
        time.sleep(0.3)
    return False


def _show_window(url: str) -> bool:
    """Show the app in a native window; False if that is not possible here."""
    try:
        import webview
    except ImportError:
        return False
    try:
        webview.settings["ALLOW_DOWNLOADS"] = True  # reports, figures and ZIP files
        webview.settings["OPEN_EXTERNAL_LINKS_IN_BROWSER"] = True  # DOI, GitHub links
        webview.create_window("kinetiq", url, width=1360, height=900, min_size=(1000, 680),
                              text_select=True)
        webview.start(private_mode=False)
        return True
    except Exception as exc:  # no WebView2 runtime, no GUI toolkit, ...
        print(f"Could not open a window ({exc}); using the web browser instead.", file=sys.stderr)
        return False


def _error_box(message: str) -> None:
    if sys.platform == "win32":
        import ctypes

        ctypes.windll.user32.MessageBoxW(None, message, "kinetiq", 0x10)
    else:
        print(message, file=sys.stderr)


def run() -> int:
    _redirect_output("kinetiq")
    port = free_port()
    url = f"http://127.0.0.1:{port}"
    server = start_server(port)
    try:
        if not wait_until_up(url, server):
            _error_box("kinetiq could not start. Please report this, attaching the files in\n"
                       f"{log_dir()}\nat https://github.com/mdrifatislam-biochemist/kinetiq/issues")
            return 1
        if not _show_window(url):
            import webbrowser

            webbrowser.open(url)
            server.wait()  # keep serving until the user stops it
        return 0
    finally:
        if server.poll() is None:
            server.terminate()
            try:
                server.wait(timeout=10)
            except subprocess.TimeoutExpired:
                server.kill()


def self_test(out_dir: str) -> int:
    """Check a (frozen) installation end to end; used by the Windows build."""
    _redirect_output("self-test")
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    try:
        import matplotlib.pyplot as plt

        from .app import EXAMPLES, build_downloads, example_path, run_analysis
        from .io import read_data
        from .models import MODEL_FAMILIES

        filename, folder, _ = next(v for k, v in EXAMPLES.items() if "Competitive" in k)
        df = read_data(example_path(filename, folder))
        cfg = dict(models=MODEL_FAMILIES["inhibition"], weights="none", ci="profile", bootstrap=0,
                   seed=None, confidence=0.95)
        results, comparison = run_analysis(df, cfg)
        files = build_downloads(results, comparison, df.attrs["units"], filename, "self-test")
        plt.close("all")
        for name, content in files.items():
            target = out / name
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_bytes(content)
        best = comparison.iloc[0]["model"]
        port = free_port()
        server = start_server(port)
        try:
            up = wait_until_up(f"http://127.0.0.1:{port}", server)
        finally:
            server.terminate()
        (out / "self-test.txt").write_text(f"best model: {best}\nserver started: {up}\n", encoding="utf-8")
        return 0 if (best == "competitive" and up) else 1
    except Exception as exc:  # report anything, never crash silently
        import traceback

        (out / "self-test.txt").write_text("FAILED\n" + "".join(traceback.format_exception(exc)), encoding="utf-8")
        return 1


def main(argv: list[str] | None = None) -> int:
    argv = sys.argv[1:] if argv is None else argv
    if argv[:1] == ["--serve"]:
        return serve(int(argv[1]))
    if argv[:1] == ["--self-test"]:
        return self_test(argv[1] if len(argv) > 1 else "kinetiq-self-test")
    return run()


if __name__ == "__main__":
    if _frozen():
        import multiprocessing

        multiprocessing.freeze_support()
    raise SystemExit(main())
