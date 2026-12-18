# PyInstaller recipe for kinetiq.exe. Build with:  python packaging/windows/build.py
# Produces dist/kinetiq/ (a folder with kinetiq.exe and everything it needs).
import kinetiq
from pathlib import Path
from PyInstaller.utils.hooks import collect_all, copy_metadata

datas, binaries, hiddenimports = [], [], []
for package in ("streamlit", "kinetiq", "webview"):
    d, b, h = collect_all(package)
    datas += d
    binaries += b
    hiddenimports += h
# Streamlit runs this small script from disk, so it must be shipped as a file.
launcher = Path(kinetiq.__file__).parent / "_launcher" / "kinetiq_app.py"
datas.append((str(launcher), "kinetiq/_launcher"))
for distribution in ("streamlit", "kinetiq", "pywebview"):
    datas += copy_metadata(distribution)

a = Analysis(
    ["kinetiq_main.py"],
    binaries=binaries,
    datas=datas,
    hiddenimports=hiddenimports + ["kinetiq.desktop", "kinetiq.app", "matplotlib.backends.backend_agg",
                                   "matplotlib.backends.backend_pdf", "matplotlib.backends.backend_svg",
                                   "openpyxl", "xlrd"],
    excludes=["tkinter", "IPython", "pytest", "PyQt5", "PyQt6", "PySide2", "PySide6"],
    noarchive=False,
)
pyz = PYZ(a.pure)
exe = EXE(
    pyz,
    a.scripts,
    [],
    exclude_binaries=True,
    name="kinetiq",
    icon="kinetiq.ico",
    version="version_info.txt",
    console=False,  # a window program, no black console box
    upx=False,
)
coll = COLLECT(exe, a.binaries, a.datas, name="kinetiq", upx=False)
