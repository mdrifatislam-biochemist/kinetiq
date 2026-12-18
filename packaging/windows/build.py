"""Build kinetiq.exe and its Windows installer.

Run on Windows from the repository root, in an environment where kinetiq is
installed (not in editable mode, i.e. without -e) together with the build tools:

    pip install ".[desktop]" pyinstaller
    python packaging/windows/build.py

Results: dist/kinetiq/kinetiq.exe (the program folder) and
dist/kinetiq-<version>-windows-setup.exe (the installer; needs Inno Setup 6).
"""

from __future__ import annotations

import re
import shutil
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]


def version() -> str:
    import kinetiq

    return kinetiq.__version__


def numeric_version(v: str) -> str:
    """'0.3.0rc1' -> '0.3.0': Windows version fields take numbers only."""
    parts = re.findall(r"\d+", re.match(r"[\d.]+", v).group(0))[:3]
    return ".".join((parts + ["0", "0", "0"])[:3])


def check_installation() -> None:
    """The bundle needs a normal (not editable) install, which contains the example data."""
    import kinetiq

    if not (Path(kinetiq.__file__).parent / "example_data").is_dir():
        sys.exit("kinetiq is installed in editable mode (pip install -e), so the example data are missing. "
                 'Run: pip install ".[desktop]" (without -e), then build again.')


def write_version_info(v: str) -> None:
    """Windows 'Details' tab of kinetiq.exe: name, version, publisher."""
    numbers = tuple(int(x) for x in (numeric_version(v).split(".") + ["0"]))
    (HERE / "version_info.txt").write_text(f"""VSVersionInfo(
  ffi=FixedFileInfo(filevers={numbers}, prodvers={numbers}),
  kids=[
    StringFileInfo([StringTable('040904B0', [
      StringStruct('CompanyName', 'Md Rifat Islam'),
      StringStruct('FileDescription', 'kinetiq - enzyme kinetics and dose-response fitting'),
      StringStruct('FileVersion', '{v}'),
      StringStruct('InternalName', 'kinetiq'),
      StringStruct('LegalCopyright', 'Copyright (c) Md Rifat Islam. MIT License.'),
      StringStruct('OriginalFilename', 'kinetiq.exe'),
      StringStruct('ProductName', 'kinetiq'),
      StringStruct('ProductVersion', '{v}')])]),
    VarFileInfo([VarStruct('Translation', [1033, 1200])])
  ]
)
""", encoding="utf-8")


def find_iscc() -> str | None:
    for candidate in (shutil.which("iscc"), r"C:\Program Files (x86)\Inno Setup 6\ISCC.exe",
                      r"C:\Program Files\Inno Setup 6\ISCC.exe"):
        if candidate and Path(candidate).exists():
            return candidate
    return None


def main() -> int:
    check_installation()
    v = version()
    print(f"Building kinetiq {v}")
    write_version_info(v)
    subprocess.run([sys.executable, "-m", "PyInstaller", "--noconfirm", "--clean",
                    "--distpath", str(ROOT / "dist"), "--workpath", str(ROOT / "build" / "pyinstaller"),
                    str(HERE / "kinetiq.spec")], cwd=HERE, check=True)
    iscc = find_iscc()
    if iscc is None:
        print("Inno Setup not found: built dist/kinetiq/ only (install Inno Setup 6 for the installer).")
        return 0
    subprocess.run([iscc, f"/DAppVersion={v}", f"/DNumericVersion={numeric_version(v)}", str(HERE / "kinetiq.iss")],
                   cwd=HERE, check=True)
    print(f"Installer: dist/kinetiq-{v}-windows-setup.exe")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
