"""
Assembly completion status checks.

Public API:
  is_sample_done(run_out: Path) -> bool
  is_sample_incomplete(run_out: Path) -> bool
"""

from pathlib import Path

_SUCCESS_KEYWORDS = (
    "Finished getting organelle",   # standard completion line
    "Result status",                # result status line (circular / linear)
    "Writing output finished",      # output write complete
    "Total cost",                   # total time (printed on every success)
    "total cost",
    "succeeded",
    "Organelle assembly finished",
)


def _log_has_success(log_file: Path) -> bool:
    """Return True if the GetOrganelle log contains a known success keyword."""
    try:
        text = log_file.read_text(encoding="utf-8", errors="ignore")
        return any(kw in text for kw in _SUCCESS_KEYWORDS)
    except Exception:
        return False


def is_sample_done(run_out: Path) -> bool:
    """
    Return True if the sample has a valid assembly result.

    Completion criteria (in priority order):
      1. *.path_sequence.fasta exists and non-empty  — most reliable;
         GetOrganelle only writes this after successful disentangle
      2. *.fastg non-empty + log has success keyword — graph-only success
         (disentangle not reached, but assembly graph produced normally)
      3. log has success keyword only               — fallback
    """
    if not run_out.exists():
        return False

    # criterion 1
    for fa in run_out.glob("*.path_sequence.fasta"):
        if fa.stat().st_size > 0:
            return True

    log_file = run_out / "get_org.log.txt"

    # criterion 2
    for fg in run_out.glob("*.fastg"):
        if fg.stat().st_size > 0 and log_file.exists() and _log_has_success(log_file):
            return True

    # criterion 3
    if log_file.exists() and _log_has_success(log_file):
        return True

    return False


def is_sample_incomplete(run_out: Path) -> bool:
    """
    Return True if run_out exists but assembly is not yet finished.
    A True result means GetOrganelle should be called with --continue.

    IMPORTANT: call this before the script itself creates run_out.
    An empty directory created by the script would be mistaken for a
    partial run and incorrectly trigger --continue (Bug Fix 3).
    """
    if not run_out.exists():
        return False
    return not is_sample_done(run_out)
