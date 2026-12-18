# kinetiq for Windows (kinetiq.exe)

kinetiq has a Windows installer for people who do not use Python. It installs a normal program with
a Start-menu entry and (optionally) a desktop icon. The program opens kinetiq in its own window; the
analysis runs on the computer itself, and nothing is uploaded anywhere.

## For users

1. Download `kinetiq-<version>-windows-setup.exe` from the
   [Releases page](https://github.com/mdrifatislam-biochemist/kinetiq/releases) (under *Assets*).
2. Double-click it. No administrator password is needed: kinetiq is installed for your Windows
   account only (in `%LOCALAPPDATA%\Programs\kinetiq`).
3. Start **kinetiq** from the Start menu or the desktop icon. The first start takes up to half a minute.
4. Upload your CSV or Excel file (or download a template from *How should my file look?*), press
   **Analyse**, and download the report, the 600-dpi/PDF/SVG figures and the Methods paragraph.

Uninstall it like any other program (Settings → Apps → kinetiq).

### "Windows protected your PC"

Until the installer is code-signed and has been downloaded often enough, Windows SmartScreen may
show a blue "Windows protected your PC" box. Click **More info**, check that the publisher or file
name says *kinetiq*, then click **Run anyway**. The installer is built automatically and publicly from
this repository's source code by GitHub Actions (see `.github/workflows/windows.yml`); every build is
tested before it is published.

If kinetiq does not start, please [open an issue](https://github.com/mdrifatislam-biochemist/kinetiq/issues)
and attach the files in `%LOCALAPPDATA%\kinetiq\logs`.

The window uses Microsoft Edge WebView2, which is part of Windows 10 and 11. If it is missing,
kinetiq opens in your web browser instead.

## How it is built

| File | Role |
|---|---|
| `src/kinetiq/desktop.py` | Starts the kinetiq app server in the background and shows it in a window (pywebview). `--self-test` checks an installation end to end. |
| `packaging/windows/kinetiq_main.py` | Entry point of `kinetiq.exe`. |
| `packaging/windows/kinetiq.spec` | PyInstaller recipe: bundles Python, kinetiq and its dependencies into `dist/kinetiq/`. |
| `packaging/windows/kinetiq.iss` | Inno Setup script for the installer. |
| `packaging/windows/build.py` | Runs both steps. |
| `packaging/windows/make_icon.py` | Draws `kinetiq.ico` and `kinetiq.png`. |
| `.github/workflows/windows.yml` | Builds on a Windows runner, runs the self-test on the built program, tests a silent install and uninstall, and attaches the installer to each GitHub release. |

To build it yourself on Windows (Python 3.12 and [Inno Setup 6](https://jrsoftware.org/isinfo.php)):

```bash
pip install ".[desktop]" pyinstaller
python packaging/windows/build.py
```

## Code signing (plan)

Signing proves who published the installer and that it was not changed afterwards. It needs a
certificate issued to a verified person or organisation, so it cannot be set up by the code alone.
The options for an open-source project, cheapest first:

1. **SignPath Foundation** (free for open-source projects, https://signpath.org). Apply with the
   repository; after approval the installer is signed inside GitHub Actions, and the certificate is
   held by SignPath, so no secret key is stored in this repository. The requirements (OSI licence,
   public builds, a code-signing policy page) already fit kinetiq.
2. **Certum "Open Source Code Signing"** certificate (low yearly fee; identity check with an ID card;
   the key lives on a smart card or in Certum's cloud signing service).
3. **Azure Trusted Signing** (monthly fee; individual developers in some countries only).

Even a signed installer can show the SmartScreen box for its first weeks: Windows builds
"reputation" from the number of downloads. The box goes away as people use kinetiq.

When a certificate is available, signing slots in after the PyInstaller step (sign `kinetiq.exe`)
and after the Inno Setup step (sign the installer), for example with SignPath's GitHub action or
`signtool sign /fd sha256 /tr http://timestamp.digicert.com /td sha256 ...`.
