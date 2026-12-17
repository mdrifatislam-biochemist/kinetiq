"""How to cite kinetiq: one place for the text used by ``kinetiq cite``,
``kinetiq --version`` and the HTML report.

Keep in step with CITATION.cff (GitHub's "Cite this repository" and Zenodo use that file).
"""

from __future__ import annotations

from . import __version__

AUTHOR = "Md Rifat Islam"
AUTHOR_CITED = "Islam, M. R."
AUTHOR_BIBTEX = "Islam, Md Rifat"
ORCID = "https://orcid.org/0009-0006-3266-4938"
TITLE = "kinetiq: reproducible enzyme kinetics and dose-response analysis"
YEAR = 2026
URL = "https://github.com/mdrifatislam-biochemist/kinetiq"
#: Zenodo concept DOI (always resolves to the latest version); set once the archive exists.
DOI: str | None = "10.5281/zenodo.25337053"

__all__ = ["AUTHOR", "citation", "bibtex"]


def citation(version: str = __version__) -> str:
    """The recommended citation as plain text (APA style)."""
    where = f"https://doi.org/{DOI}" if DOI else URL
    return f"{AUTHOR_CITED} ({YEAR}). {TITLE} (Version {version}) [Computer software]. {where}"


def bibtex(version: str = __version__) -> str:
    """The recommended citation as a BibTeX entry."""
    lines = [
        "@software{kinetiq,",
        f"  author  = {{{AUTHOR_BIBTEX}}},",
        f"  title   = {{{TITLE}}},",
        f"  year    = {{{YEAR}}},",
        f"  version = {{{version}}},",
        f"  url     = {{{URL}}},",
    ]
    if DOI:
        lines.append(f"  doi     = {{{DOI}}},")
    lines.append("}")
    return "\n".join(lines)
