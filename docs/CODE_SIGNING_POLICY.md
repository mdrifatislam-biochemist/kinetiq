# Code signing policy

> **Status:** the Windows installer is not code-signed yet. SignPath Foundation's free programme is for
> projects with an established user base; kinetiq will apply again once it is more widely used. Until
> then the installer is unsigned (see [WINDOWS.md](WINDOWS.md) for what that means and how to check your download).
> This page describes the policy that applies once signing starts.

Free code signing provided by [SignPath.io](https://about.signpath.io/), certificate by
[SignPath Foundation](https://signpath.org/).

## What is signed

Only files built from this repository's source code by GitHub Actions
(`.github/workflows/windows.yml`), from a tagged release:

- `kinetiq.exe` (the program), and
- `kinetiq-<version>-windows-setup.exe` (the installer).

Third-party open-source components bundled in the installer (Python, NumPy, SciPy, pandas,
Matplotlib, Streamlit and their dependencies) are included as published by their authors and are not
signed with kinetiq's certificate.

## Team roles

kinetiq currently has one maintainer, who holds all roles:

| Role | Members |
|---|---|
| Committers and reviewers | [Md Rifat Islam](https://github.com/mdrifatislam-biochemist) |
| Approvers | [Md Rifat Islam](https://github.com/mdrifatislam-biochemist) |

- **Committers** may change the source code without further review.
- **Reviewers**: every pull request from anyone else is reviewed by a committer before it is merged.
- **Approvers**: every release is approved by hand before it is signed.

All team members use multi-factor authentication for GitHub and SignPath.

## Privacy policy

This program will not transfer any information to other networked systems unless specifically
requested by the user or the person installing or operating it.

kinetiq runs entirely on your computer: your data files are read locally, and the results are
written locally. The app's usage statistics (a Streamlit feature) are switched off. Links in the
app and the reports (documentation, DOI, issue tracker) open in your web browser only when you
click them.

## Uninstalling

kinetiq is removed with Windows' **Settings → Apps → Installed apps → kinetiq → Uninstall**
(on Windows 10: **Settings → Apps → Apps & features**).

## Reporting a problem

If you think a signed kinetiq file is not what it claims to be, please
[open an issue](https://github.com/mdrifatislam-biochemist/kinetiq/issues) or write to
support@signpath.io.
