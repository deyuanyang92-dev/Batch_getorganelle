#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
batch_getorganelle.py — compatibility shim for single-file invocation.

For full functionality, install the package:
  pip install batch-getorganelle          # from PyPI (when published)
  pip install -e .                        # from local clone

Then use any of:
  batch_getorganelle [args]               # console script (after pip install)
  python -m batch_getorganelle [args]    # module invocation
  python batch_getorganelle.py [args]    # this file (requires pip install -e .)

GitHub: https://github.com/<your-org>/batch_getorganelle
Wiki  : https://github.com/Kinggerm/GetOrganelle/wiki
"""

import os
import sys

# ── Resolve the naming conflict ───────────────────────────────────────────────
# When Python runs this script, it inserts the script's directory into
# sys.path[0], causing "import batch_getorganelle" to find *this file*
# instead of the installed package.
# Solution: remove entries that contain this file from sys.path before
# importing the package.
_this_file = os.path.abspath(__file__)
_this_dir  = os.path.dirname(_this_file)
sys.path = [p for p in sys.path if os.path.abspath(p) != _this_dir]

try:
    from batch_getorganelle.cli import main
except ImportError:
    raise SystemExit(
        "batch_getorganelle package not found.\n"
        "Install with:\n"
        "  pip install -e .                 (development / local clone)\n"
        "  pip install batch-getorganelle   (release)\n"
    )

if __name__ == "__main__":
    raise SystemExit(main())
