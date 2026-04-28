"""
Sample and path detection utilities.

Public API:
  detect_samples(flat_dir, suffix_pairs) -> dict[str, tuple[Path, Path]]
  parse_sample_list(txt, suffix_pairs, input_dir) -> tuple[dict, list]
  parse_finished_samples(txt) -> set[str]
  parse_subdir_list(raw_vals, input_dir) -> list[str] | None
  parse_suffix_pairs(raw_vals) -> list[tuple[str, str]]
  DEFAULT_SUFFIX_PAIRS : list[tuple[str, str]]  (5 common patterns, priority order)
"""

import logging
from pathlib import Path

DEFAULT_SUFFIX_PAIRS: list = [
    ("_1.clean.fq.gz", "_2.clean.fq.gz"),
    ("_1.fq.gz",       "_2.fq.gz"),
    ("_R1.fastq.gz",   "_R2.fastq.gz"),
    ("_R1.fq.gz",      "_R2.fq.gz"),
    ("_1.fastq.gz",    "_2.fastq.gz"),
]


def parse_suffix_pairs(raw_vals) -> list:
    """
    Parse `--suffix_fq` into an ordered, deduplicated list of (r1, r2) tuples.

    Accepted forms (each arg of `raw_vals` may use any):
      - "R1,R2"                          single pair
      - "R1,R2;R1,R2"                    semicolon-joined pairs
      - legacy: exactly 2 plain args     → treated as one pair (r1, r2)

    Examples:
      ["_1.fq.gz", "_2.fq.gz"]
        → [("_1.fq.gz", "_2.fq.gz")]

      ["_1.fq.gz,_2.fq.gz", "_R1.fastq,_R2.fastq"]
        → [("_1.fq.gz", "_2.fq.gz"), ("_R1.fastq", "_R2.fastq")]

      ["_1.fq.gz,_2.fq.gz;_R1.fastq,_R2.fastq"]
        → [("_1.fq.gz", "_2.fq.gz"), ("_R1.fastq", "_R2.fastq")]
    """
    if not raw_vals:
        return list(DEFAULT_SUFFIX_PAIRS)

    has_delim = any((",") in v or (";") in v for v in raw_vals)
    if not has_delim and len(raw_vals) == 2:
        return [(raw_vals[0], raw_vals[1])]

    pairs, seen = [], set()
    for v in raw_vals:
        for chunk in v.replace(";", " ").split():
            chunk = chunk.strip().strip(",")
            if not chunk:
                continue
            if "," not in chunk:
                raise ValueError(
                    f"[--suffix_fq] 无效的 pair 规范: {chunk!r}\n"
                    f"    期望 'R1,R2'，例如 '_1.fq.gz,_2.fq.gz'"
                )
            r1, _, r2 = chunk.partition(",")
            r1, r2 = r1.strip(), r2.strip()
            if not r1 or not r2:
                raise ValueError(f"[--suffix_fq] R1 或 R2 后缀为空: {chunk!r}")
            key = (r1, r2)
            if key not in seen:
                seen.add(key)
                pairs.append(key)
    if not pairs:
        raise ValueError("[--suffix_fq] 未解析到任何有效 pair。")
    return pairs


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
    suffix_pairs,
    input_dir: Path,
) -> "tuple[dict, list]":
    """
    Parse --sample_list file. Supports three entry styles (may be mixed):

      Style 1 — plain sample name:
        SampleA          → resolved under input_dir as SampleA{r1_suffix}
      Style 2 — absolute R1 path:
        /data/SampleB_1.fq.gz  → R2 inferred; sample name stripped of r1_suffix
      Style 3 — mixed

    suffix_pairs: list of (r1, r2) tuples, tried in priority order for style-2
        entries (tuple also accepted for backward compatibility).

    Returns:
      resolved : dict  {sample_name: (fq1_Path, fq2_Path)}  (style 2 entries)
      names    : list  [sample_name, ...]                    (style 1 entries)
    """
    if isinstance(suffix_pairs, tuple) and len(suffix_pairs) == 2 \
            and all(isinstance(x, str) for x in suffix_pairs):
        suffix_pairs = [suffix_pairs]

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
                matched = next(
                    ((r1, r2) for r1, r2 in suffix_pairs if fname.endswith(r1)),
                    None,
                )
                if matched is None:
                    logging.warning(
                        f"[SAMPLE_LIST] 行 {lineno}: 文件名不匹配任何 R1 后缀 "
                        f"{[r1 for r1, _ in suffix_pairs]}，跳过: {fq1}\n"
                        f"              ✎ 请确认 --suffix_fq 参数与文件实际后缀一致"
                    )
                    continue
                r1_suffix, r2_suffix = matched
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


def detect_samples(flat_dir: Path, suffix_pairs) -> dict:
    """
    Scan flat_dir for paired-end FASTQ files matching any of suffix_pairs.

    suffix_pairs: list of (r1_suffix, r2_suffix) tuples, tried in priority order.
        Accepts a single tuple for backward compatibility.

    For each R1 candidate, the first suffix pair that yields an existing
    R2 partner wins — so higher-priority patterns mask lower-priority ones.

    Returns {sample_name: (fq1_absolute_Path, fq2_absolute_Path)}.
    """
    if isinstance(suffix_pairs, tuple) and len(suffix_pairs) == 2 \
            and all(isinstance(x, str) for x in suffix_pairs):
        suffix_pairs = [suffix_pairs]

    samples = {}
    claimed: set = set()

    for r1_suffix, r2_suffix in suffix_pairs:
        for fq1 in sorted(flat_dir.glob(f"*{r1_suffix}")):
            if fq1 in claimed:
                continue
            if len(fq1.name) <= len(r1_suffix):
                continue
            sample = fq1.name[: -len(r1_suffix)]
            if sample in samples:
                continue
            fq2 = flat_dir / f"{sample}{r2_suffix}"
            if fq2.exists():
                samples[sample] = (fq1.resolve(), fq2.resolve())
                claimed.add(fq1)
            else:
                logging.debug(
                    f"[DETECT] {flat_dir.name}/{sample}: R1 匹配 {r1_suffix} "
                    f"但无对应 R2 ({fq2.name})，尝试下一 pair"
                )

    for r1_suffix, _ in suffix_pairs:
        for fq1 in flat_dir.glob(f"*{r1_suffix}"):
            if fq1 in claimed:
                continue
            if len(fq1.name) <= len(r1_suffix):
                continue
            sample = fq1.name[: -len(r1_suffix)]
            if sample in samples:
                continue
            logging.warning(
                f"[SKIP] {flat_dir.name}/{sample}: 未找到匹配 R2"
                f"（已尝试 {len(suffix_pairs)} 个后缀 pair）"
            )
            break
    return samples
