"""
Snakemake version detection.

Public API:
  detect_snakemake() -> tuple[int, int, int] | None
  snakemake_major() -> int | None
"""

import re
import subprocess


def detect_snakemake() -> "tuple[int, int, int] | None":
    """
    Return (major, minor, patch) of the installed snakemake, or None.

    Handles:
      - snakemake not on PATH                    → None
      - version strings with leading 'v'         → stripped
      - non-numeric suffixes (e.g. '7.32.4.dev') → best-effort parse
      - subprocess timeout                        → None
    """
    try:
        result = subprocess.run(
            ["snakemake", "--version"],
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            timeout=10,
        )
        raw = (result.stdout.strip() or result.stderr.strip()).lstrip("v")
        parts = re.split(r"[.\-]", raw)
        nums = []
        for p in parts[:3]:
            try:
                nums.append(int(p))
            except ValueError:
                break
        if not nums:
            return None
        while len(nums) < 3:
            nums.append(0)
        return (nums[0], nums[1], nums[2])
    except (FileNotFoundError, subprocess.TimeoutExpired, Exception):
        return None


def snakemake_major() -> "int | None":
    """Return the major version integer of snakemake, or None if not installed."""
    v = detect_snakemake()
    return v[0] if v else None
