"""Script that ``kinetiq app`` hands to ``streamlit run``.

Streamlit runs its target as a stand-alone script, so the app itself
(``kinetiq/app.py``, which uses package-relative imports) is imported here
instead of being run directly.
"""

from kinetiq.app import main

main()
