"""Entry point of kinetiq.exe (bundled by PyInstaller, see kinetiq.spec)."""

import multiprocessing

from kinetiq.desktop import main

if __name__ == "__main__":
    multiprocessing.freeze_support()
    raise SystemExit(main())
