"""
Sample and path detection utilities.

Public API:
  detect_samples(flat_dir, r1_suffix, r2_suffix) -> dict[str, tuple[Path, Path]]
  parse_sample_list(txt, r1_suffix, r2_suffix, input_dir) -> tuple[dict, list]
  parse_finished_samples(txt) -> set[str]
  parse_subdir_list(raw_vals, input_dir) -> list[str] | None
"""

import logging
from pathlib import Path


# ── internal ──────────────────────────────────────────────────────────────────

def _read_subdirs_txt(txt: Path) -> list:
    lines = []
    with txt.open(encoding="utf-8", errors="ignore") as f:
        for line in f:
            s = line.strip()
            if s and not s.startswith("#"):
                lines.append(s)
    seen, out = set(), []
    for x in lines:
        if x not in seen:
            seen.add(x)
            out.append(x)
    return out


# ── public ────────────────────────────────────────────────────────────────────

def parse_subdir_list(raw_vals, input_dir: Path):
    """Parse --sudir_list: returns deduplicated list of subdir names, or None."""
    if not raw_vals:
        return None
    if len(raw_vals) == 1:
        for candidate in (Path(raw_vals[0]), input_dir / raw_vals[0]):
            if candidate.is_file():
                return _read_subdirs_txt(candidate)
    items = []
    for v in raw_vals:
        for x in v.split(","):
            x = x.strip()
            if x:
                items.append(x)
    seen, out = set(), []
    for x in items:
        if x not in seen:
            seen.add(x)
            out.append(x)
    return out or None


def parse_sample_list(
    txt: Path,
    r1_suffix: str,
    r2_suffix: str,
    input_dir: Path,
) -> "tuple[dict, list]":
    """
    Parse --sample_list file. Supports three entry styles (may be mixed):

      Style 1 — plain sample name:
        SampleA          → resolved under input_dir as SampleA{r1_suffix}
      Style 2 — absolute R1 path:
        /data/SampleB_1.fq.gz  → R2 inferred; sample name stripped of r1_suffix
      Style 3 — mixed

    Lines starting with # or blank are ignored.

    Returns:
      resolved : dict  {sample_name: (fq1_Path, fq2_Path)}  (style 2 entries)
      names    : list  [sample_name, ...]                    (style 1 entries)
    """
    resolved: dict = {}
    names: list = []
    seen: set = set()

    with txt.open(encoding="utf-8", errors="ignore") as f:
        for lineno, raw_line in enumerate(f, 1):
            s = raw_line.strip()
            if not s or s.startswith("#"):
                continue

            p = Path(s)
            is_path = p.is_absolute() or ("/" in s) or ("\\" in s)

            if is_path:
                fq1 = p.resolve()
                fname = fq1.name
                if not fname.endswith(r1_suffix):
                    logging.warning(
                        f"[SAMPLE_LIST] 行 {lineno}: 文件名不以 R1 后缀 "
                        f"'{r1_suffix}' 结尾，跳过: {fq1}\n"
                        f"              ✎ 请确认 --suffix_fq 参数与文件实际后缀一致"
                    )
                    continue
                sample = fname[: -len(r1_suffix)]
                if not sample:
                    logging.warning(
                        f"[SAMPLE_LIST] 行 {lineno}: 去掉后缀后样本名为空，跳过: {fq1}"
                    )
                    continue
                if sample in seen:
                    logging.warning(
                        f"[SAMPLE_LIST] 行 {lineno}: 重复样本名 '{sample}'，跳过。"
                    )
                    continue
                if not fq1.exists():
                    logging.warning(
                        f"[SAMPLE_LIST] 行 {lineno}: R1 文件不存在，跳过: {fq1}"
                    )
                    continue
                fq2 = fq1.parent / f"{sample}{r2_suffix}"
                if not fq2.exists():
                    logging.warning(
                        f"[SAMPLE_LIST] 行 {lineno}: R2 文件不存在，跳过: {fq2}"
                    )
                    continue
                seen.add(sample)
                resolved[sample] = (fq1, fq2)
                logging.info(
                    f"[SAMPLE_LIST] 绝对路径 → {sample}: R1={fq1}  R2={fq2}"
                )
            else:
                sample = s
                if sample in seen:
                    logging.warning(
                        f"[SAMPLE_LIST] 行 {lineno}: 重复样本名 '{sample}'，跳过。"
                    )
                    continue
                seen.add(sample)
                names.append(sample)

    return resolved, names


def parse_finished_samples(txt: Path) -> set:
    """
    Return set of sample names that must not be re-run (even with --force).
    Lines starting with # or blank are ignored.
    """
    finished: set = set()
    with txt.open(encoding="utf-8", errors="ignore") as f:
        for line in f:
            s = line.strip()
            if s and not s.startswith("#"):
                finished.add(s)
    return finished


def detect_samples(flat_dir: Path, r1_suffix: str, r2_suffix: str) -> dict:
    """
    Scan flat_dir for paired-end FASTQ files matching r1_suffix/r2_suffix.
    Returns {sample_name: (fq1_absolute_Path, fq2_absolute_Path)}.
    Warns and skips samples missing an R2 partner.
    """
    samples = {}
    for fq1 in sorted(flat_dir.glob(f"*{r1_suffix}")):
        if len(fq1.name) <= len(r1_suffix):
            continue
        sample = fq1.name[: -len(r1_suffix)]
        fq2 = flat_dir / f"{sample}{r2_suffix}"
        if fq2.exists():
            samples[sample] = (fq1.resolve(), fq2.resolve())
        else:
            logging.warning(
                f"[SKIP] {flat_dir.name}/{sample}: 未找到 R2 ({fq2.name})"
            )
    return samples
