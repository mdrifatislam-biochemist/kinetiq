# kinetiq for Windows (kinetiq.exe)

kinetiq has a Windows installer for people who do not use Python. It installs a normal program with
a Start-menu entry and (optionally) a desktop icon. The program opens kinetiq in its own window; the
analysis runs on the computer itself, and nothing is uploaded anywhere. It works offline: no internet
connection is needed after installing (only the links to the DOI and GitHub need one).

**Requirements:** 64-bit Windows 10 or 11, about 400 MB of disk space. No administrator rights.

## For users

> **Code signing:** the installer is not code-signed yet. kinetiq will apply again for free code
> signing by [SignPath Foundation](https://signpath.org/) once the project is more widely used
> (their programme is for established projects). See the [code signing policy](CODE_SIGNING_POLICY.md).

1. Download `kinetiq-<version>-windows-setup.exe` from the
   [latest release](https://github.com/mdrifatislam-biochemist/kinetiq/releases/latest) (under *Assets*).
2. Double-click it. No administrator password is needed: kinetiq is installed for your Windows
   account only (in `%LOCALAPPDATA%\Programs\kinetiq`).
3. Start **kinetiq** from the Start menu or the desktop icon. The first start takes up to half a minute.
4. Upload your CSV or Excel file (or download a template from *How should my file look?*), press
   **Analyse**, and download the report, the 600-dpi/PDF/SVG figures and the Methods paragraph.

**Updating:** run the installer of the new version; there is no need to uninstall the old one first.
If kinetiq is open, the installer asks you to close it. Uninstall it like any other program
(Settings → Apps → kinetiq).

### "Windows protected your PC"

The installer is not yet code-signed, so Windows SmartScreen may show a blue "Windows protected your
PC" box. Click **More info**: it shows the app name `kinetiq-<version>-windows-setup.exe` and
**Publisher: Unknown publisher** (this is what every unsigned program shows). If the file name is right
and you downloaded it from kinetiq's GitHub Releases page, click **Run anyway**. The installer is built automatically and publicly from
this repository's source code by GitHub Actions (see `.github/workflows/windows.yml`); every build is
tested before it is published.

If your antivirus program blocks or quarantines kinetiq, that is usually because the program is new
and unsigned. Check that you downloaded it from the Releases page, then allow it in the antivirus
program (on a university computer, ask IT).

If kinetiq does not start, please [open an issue](https://github.com/mdrifatislam-biochemist/kinetiq/issues)
and attach the files in `%LOCALAPPDATA%\kinetiq\logs`. To open that folder: press **Windows key + R**,
paste `%LOCALAPPDATA%\kinetiq\logs`, and press **Enter**.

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

To build it yourself on Windows (Python 3.12 and [Inno Setup 6](https://jrsoftware.org/isinfo.php)), from
the repository's top folder. Install kinetiq normally, **not** in editable mode (`pip install -e`), or the
example data are missing from the program (`build.py` checks this):

```bash
pip install ".[desktop]" pyinstaller
python packaging/windows/build.py
```

## Code signing (plan)

See also the [code signing policy](CODE_SIGNING_POLICY.md).

Signing proves who published the installer and that it was not changed afterwards. It needs a
certificate issued to a verified person or organisation, so it cannot be set up by the code alone.
The options for an open-source project, cheapest first:

1. **SignPath Foundation** (free for open-source projects, https://signpath.org). After approval the
   installer is signed inside GitHub Actions, and the certificate is held by SignPath, so no secret
   key is stored in this repository. kinetiq meets the formal requirements (OSI licence, public
   builds, the code signing policy page), but the first application (December 2026) was declined
   because the project was not yet widely known; reapply once it has more users and outside mentions.
   **Microsoft Store** (also free): individual developer accounts cost nothing, and the Store signs
   MSIX packages itself, so the Store version would install without a warning. This needs an MSIX
   build in addition to the installer.
2. **Certum "Open Source Code Signing"** certificate (low yearly fee; identity check with an ID card;
   the key lives on a smart card or in Certum's cloud signing service).
3. **Azure Trusted Signing** (monthly fee; individual developers in some countries only).

Even a signed installer can show the SmartScreen box for its first weeks: Windows builds
"reputation" from the number of downloads. The box goes away as people use kinetiq.

When a certificate is available, signing slots in after the PyInstaller step (sign `kinetiq.exe`)
and after the Inno Setup step (sign the installer), for example with SignPath's GitHub action or
`signtool sign /fd sha256 /tr http://timestamp.digicert.com /td sha256 ...`.
