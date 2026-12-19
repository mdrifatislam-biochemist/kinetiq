"""kinetiq as a desktop program: the app in its own window.

This is what ``kinetiq.exe`` runs (see ``packaging/windows``). It starts the
Streamlit app as a background server on a free local port and shows it in a
native window (pywebview, which uses the Edge WebView2 engine built into
Windows 10 and 11). Closing the window stops the server. Nothing leaves the
computer: the server only listens on 127.0.0.1.

The window appears at once with a "Starting…" page and shows the app as soon
as the server is ready. On Windows only one copy runs at a time (a second
launch shows a message instead). If no native window can
be created, the app opens in the default browser instead, and a small message
box stays open as the way to close kinetiq.

Command-line use (mostly for testing)::

    python -m kinetiq.desktop                 # open the program
    python -m kinetiq.desktop --serve PORT    # internal: run only the server
    python -m kinetiq.desktop --self-test OUT # check the installation, write a report to OUT
"""

from __future__ import annotations

import html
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


def data_dir() -> Path:
    """Per-user folder for logs and the window's browser data (%LOCALAPPDATA%\\kinetiq)."""
    base = os.environ.get("LOCALAPPDATA") or os.path.join(Path.home(), ".local", "state")
    path = Path(base) / "kinetiq"
    path.mkdir(parents=True, exist_ok=True)
    return path


def log_dir() -> Path:
    path = data_dir() / "logs"
    path.mkdir(parents=True, exist_ok=True)
    return path


LOG_LIMIT = 2_000_000  # bytes; a larger log is moved to <name>.old.log when kinetiq starts


def _open_log(name: str):
    """A log file for this process.

    Logs are appended to, never emptied, so a second copy of kinetiq (or ``--self-test``) cannot
    wipe the log of one that is still running. Each run starts with a header line.
    """
    path = log_dir() / f"{name}.log"
    try:
        if path.exists() and path.stat().st_size > LOG_LIMIT:
            path.replace(path.with_name(f"{name}.old.log"))  # fails harmlessly if the file is in use
    except OSError:
        pass
    for target in (path, path.with_name(f"{name}-{os.getpid()}.log")):
        try:
            handle = open(target, "a", encoding="utf-8", buffering=1)  # noqa: SIM115
        except OSError:
            continue
        handle.write(f"===== {time.strftime('%Y-%m-%d %H:%M:%S')} (process {os.getpid()}) =====\n")
        return handle
    return open(os.devnull, "w")  # noqa: SIM115


def _redirect_output(name: str) -> None:
    """A windowed .exe has no console: send output to a log file instead of nowhere."""
    if _frozen() or sys.stdout is None or sys.stderr is None:
        sys.stdout = sys.stderr = _open_log(name)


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
    # Anything the server prints before it opens its own log (e.g. a missing DLL or an
    # antivirus block) lands here, so a bug report always has something to show.
    early = _open_log("server-start")
    try:
        return subprocess.Popen(server_command(port), creationflags=flags, stdout=early, stderr=subprocess.STDOUT)
    finally:
        early.close()  # the server has its own copy of the file handle


# Local connections must never go through a proxy: on campus networks the system proxy
# setting would otherwise send even 127.0.0.1 to the proxy, and the check would fail.
_LOCAL = urllib.request.build_opener(urllib.request.ProxyHandler({}))


def wait_until_up(url: str, server: subprocess.Popen, timeout: float = 120.0) -> bool:
    deadline = time.monotonic() + timeout
    while time.monotonic() < deadline:
        if server.poll() is not None:
            return False
        try:
            with _LOCAL.open(url + "/_stcore/health", timeout=2) as response:
                if response.status == 200:
                    return True
        except OSError:
            pass
        time.sleep(0.3)
    return False


def stop_server(server: subprocess.Popen) -> None:
    if server.poll() is None:
        server.terminate()
    try:
        server.wait(timeout=10)
    except subprocess.TimeoutExpired:
        server.kill()
        server.wait(timeout=10)


_PAGE = """<!DOCTYPE html><html><head><meta charset="utf-8"><style>
body{{margin:0;height:100vh;display:flex;align-items:center;justify-content:center;
font-family:'Segoe UI',system-ui,sans-serif;background:linear-gradient(135deg,#0ea5e9,#2563eb);color:#fff}}
.box{{text-align:center;max-width:34em;padding:2em}} h1{{font-size:3em;margin:0 0 .2em}}
p{{font-size:1.1em;line-height:1.5;opacity:.95}} .dot{{animation:b 1.2s infinite}}
@keyframes b{{50%{{opacity:.2}}}} code{{background:rgba(255,255,255,.2);padding:.1em .3em;border-radius:4px}}
</style></head><body><div class="box"><h1>kinetiq</h1>{body}</div></body></html>"""
LOADING_PAGE = _PAGE.format(body="<p>Starting<span class='dot'>…</span></p>"
                            "<p>The first start after installing can take up to half a minute.</p>")
ERROR_PAGE = _PAGE.format(body="<p>kinetiq could not start.</p><p>Please report this at "
                          "github.com/mdrifatislam-biochemist/kinetiq/issues and attach the files in "
                          "<code>{logs}</code> (press Windows+R, paste that path, press Enter).</p>")

_MUTEX_NAME = "kinetiq-desktop-app"  # also named in kinetiq.iss (AppMutex), so the installer waits for it
_mutex = None


def _first_instance() -> bool:
    """True unless another kinetiq window is already open (Windows only)."""
    global _mutex
    if sys.platform != "win32":
        return True
    import ctypes
    from ctypes import wintypes

    kernel32 = ctypes.WinDLL("kernel32", use_last_error=True)
    kernel32.CreateMutexW.argtypes = [ctypes.c_void_p, wintypes.BOOL, wintypes.LPCWSTR]
    kernel32.CreateMutexW.restype = wintypes.HANDLE  # a 64-bit handle, not a 32-bit int
    _mutex = kernel32.CreateMutexW(None, False, _MUTEX_NAME)
    return ctypes.get_last_error() != 183  # ERROR_ALREADY_EXISTS


def _message(text: str, error: bool = False) -> None:
    if sys.platform == "win32":
        import ctypes

        ctypes.windll.user32.MessageBoxW(None, text, "kinetiq", 0x10 if error else 0x40)
    else:
        print(text, file=sys.stderr)


def _window_size(webview) -> tuple[int, int]:
    """Fit the window on small laptop screens (and at 125-150% display scaling)."""
    width, height = 1360, 900
    try:
        screen = webview.screens[0]
        width = min(width, int(screen.width * 0.92))
        height = min(height, int(screen.height * 0.88))
    except Exception:  # screen size unknown: keep the default
        pass
    return width, height


def _load_when_ready(window, url: str, server: subprocess.Popen) -> None:
    up = wait_until_up(url, server)
    try:
        if up:
            window.load_url(url)
        else:
            window.load_html(ERROR_PAGE.replace("{logs}", html.escape(str(log_dir()))))
    except Exception as exc:  # the window was closed while kinetiq was starting
        print(f"Window closed before kinetiq was ready ({exc}).", file=sys.stderr)


def _show_window(url: str, server: subprocess.Popen) -> bool:
    """Show the app in a native window; False if that is not possible here."""
    try:
        import webview
    except ImportError:
        return False
    try:
        webview.settings["ALLOW_DOWNLOADS"] = True  # reports, figures and ZIP files
        webview.settings["OPEN_EXTERNAL_LINKS_IN_BROWSER"] = True  # DOI, GitHub links
        width, height = _window_size(webview)
        # The window opens at once with a "Starting…" page, then shows the app when it is ready.
        window = webview.create_window("kinetiq", html=LOADING_PAGE, width=width, height=height,
                                       min_size=(720, 480), text_select=True)
        webview.start(_load_when_ready, (window, url, server), private_mode=False,
                      storage_path=str(data_dir() / "window"))
        return True
    except Exception as exc:  # no WebView2 runtime, no GUI toolkit, ...
        print(f"Could not open a window ({exc}); using the web browser instead.", file=sys.stderr)
        return False


def run() -> int:
    # Ask first, so a second copy never opens (and empties) the running copy's log file.
    if not _first_instance():
        _message("kinetiq is already open. Look for its window in the taskbar (the first start can take "
                 "up to half a minute).")
        return 0
    _redirect_output("kinetiq")
    port = free_port()
    url = f"http://127.0.0.1:{port}"
    server = start_server(port)
    try:
        if _show_window(url, server):
            return 0
        # No native window: use the web browser, and keep a small message open as the "off switch".
        if not wait_until_up(url, server):
            _message("kinetiq could not start. Please report this at "
                     "https://github.com/mdrifatislam-biochemist/kinetiq/issues and attach the files in\n"
                     f"{log_dir()}", error=True)
            return 1
        import webbrowser

        webbrowser.open(url)
        if sys.platform == "win32":
            _message("kinetiq is open in your web browser.\n\nKeep this message open while you work. "
                     "Click OK when you have finished, to close kinetiq.")
        else:
            server.wait()
        return 0
    finally:
        stop_server(server)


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
            stop_server(server)
        # Excel files: write the example as .xlsx and read it back.
        df.to_excel(out / "example.xlsx", index=False)
        excel_ok = len(read_data(out / "example.xlsx")) == len(df)
        import importlib.util

        excel_ok = excel_ok and importlib.util.find_spec("xlrd") is not None  # old .xls files
        try:
            import webview  # noqa: F401

            window_ok = True
        except ImportError:
            window_ok = not _frozen()  # the installed program must include the window library
        (out / "self-test.txt").write_text(
            f"best model: {best}\nserver started: {up}\nexcel: {excel_ok}\nwindow library: {window_ok}\n",
            encoding="utf-8")
        return 0 if (best == "competitive" and up and excel_ok and window_ok) else 1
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
