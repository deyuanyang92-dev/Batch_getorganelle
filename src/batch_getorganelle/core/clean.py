"""
Intermediate file cleanup and result directory discovery.

Public API:
  clean_intermediates(run_out: Path) -> None
  find_result_dirs(root: Path) -> list[Path]
  do_clean(args, output_dir: Path) -> int
"""

import logging
import shutil
from pathlib import Path

_INTER_DIRNAMES = {"seed", "filtered_spades", "extended_spades"}
_INTER_FILES = [
    "extended_1_paired.fq",
    "extended_1_unpaired.fq",
    "extended_2_paired.fq",
    "extended_2_unpaired.fq",
]
_INTER_DIRS = ["filtered_spades", "extended_spades", "seed"]


def _is_intermediate(path: Path) -> bool:
    """Return True if any path component is an intermediate directory name."""
    return any(part in _INTER_DIRNAMES for part in path.parts)


def clean_intermediates(run_out: Path) -> None:
    """Remove intermediate files and directories from a single result directory."""
    for fn in _INTER_FILES:
        fp = run_out / fn
        if fp.is_file():
            try:
                fp.unlink()
                logging.info(f"[CLEAN] 删除: {fp.name}")
            except Exception as e:
                logging.warning(f"[CLEAN] 无法删除 {fp}: {e}")
    for dn in _INTER_DIRS:
        dp = run_out / dn
        if dp.is_dir():
            try:
                shutil.rmtree(dp, ignore_errors=True)
                logging.info(f"[CLEAN] 删除: {dn}/")
            except Exception as e:
                logging.warning(f"[CLEAN] 无法删除 {dp}: {e}")


def find_result_dirs(root: Path) -> list:
    """
    Recursively find all GetOrganelle result directories under root.

    A directory is a result dir if it contains get_org.log.txt (primary)
    or *.path_sequence.fasta (fallback). Intermediate directories
    (seed/, filtered_spades/, extended_spades/) are excluded.
    """
    found, seen = [], set()

    def _add(d: Path):
        key = str(d.resolve())
        if key not in seen and not _is_intermediate(d):
            seen.add(key)
            found.append(d)

    for p in root.rglob("get_org.log.txt"):
        if p.is_file():
            _add(p.parent)
    if not found:
        for p in root.rglob("*.path_sequence.fasta"):
            if p.is_file() and not _is_intermediate(p.parent):
                _add(p.parent)
    return sorted(found, key=lambda x: str(x))


def do_clean(args, output_dir: Path) -> int:
    """Clean subcommand: remove all intermediates under output_dir."""
    if not getattr(args, "clean_intermediates", True):
        logging.info("[CLEAN] --no_clean，跳过。")
        return 0
    result_dirs = find_result_dirs(output_dir)
    logging.info(f"[CLEAN] 找到 {len(result_dirs)} 个结果目录")
    for d in result_dirs:
        clean_intermediates(d)
    return 0
