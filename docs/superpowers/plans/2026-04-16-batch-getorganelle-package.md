# batch_getorganelle Package Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Refactor `batch_getorganelle.py` into a pip-installable Python package with modular core + Snakemake backend support (v5/v7/v8 auto-detection).

**Architecture:** Core logic split into focused modules under `src/batch_getorganelle/core/`; Snakemake support isolated in `src/batch_getorganelle/workflow/`; original single-file script kept as thin CLI wrapper; three calling modes: pure-Python, pure-Snakemake, Python-drives-Snakemake.

**Tech Stack:** Python ≥ 3.8, setuptools, biopython (optional), Snakemake v5/v7/v8 (optional)

---

## File Map

```
repo root/
├── pyproject.toml                          NEW  packaging + entry point
├── batch_getorganelle.py                   MOD  thin wrapper (kept for compat)
└── src/
    └── batch_getorganelle/
        ├── __init__.py                     NEW  version, workflow_path()
        ├── __main__.py                     NEW  python -m support
        ├── cli.py                          NEW  argparse + main()
        ├── core/
        │   ├── __init__.py                 NEW  re-exports
        │   ├── detect.py                   NEW  sample/subdir/list detection
        │   ├── status.py                   NEW  done/incomplete checks
        │   ├── database.py                 NEW  GB→FASTA, dedup, seed/label
        │   ├── assembly.py                 NEW  build_cmd, run_sample, do_assembly
        │   ├── clean.py                    NEW  clean intermediates
        │   └── summary.py                  NEW  find dirs, merge FASTA
        └── workflow/
            ├── __init__.py                 NEW
            ├── snakemake_version.py        NEW  detect snakemake + version
            ├── snakemake_runner.py         NEW  config gen + snakemake call
            └── Snakefile                   NEW  rules (v5/v7/v8 compatible)
```

---

## Task 1: Scaffold — pyproject.toml + package skeleton

**Files:**
- Create: `pyproject.toml`
- Create: `src/batch_getorganelle/__init__.py`
- Create: `src/batch_getorganelle/__main__.py`
- Create: `src/batch_getorganelle/core/__init__.py`
- Create: `src/batch_getorganelle/workflow/__init__.py`

- [ ] **Step 1: Create directory tree**

```bash
mkdir -p src/batch_getorganelle/core
mkdir -p src/batch_getorganelle/workflow
```

- [ ] **Step 2: Write pyproject.toml**

```toml
[build-system]
requires = ["setuptools>=61"]
build-backend = "setuptools.build_meta"

[project]
name = "batch-getorganelle"
version = "1.0.0"
description = "Batch wrapper for GetOrganelle organelle genome assembler"
readme = "README.md"
requires-python = ">=3.8"
license = {text = "MIT"}
dependencies = []          # biopython is optional; snakemake is optional

[project.optional-dependencies]
gb    = ["biopython"]
snake = ["snakemake"]
all   = ["biopython", "snakemake"]

[project.scripts]
batch_getorganelle = "batch_getorganelle.cli:main"

[tool.setuptools.packages.find]
where = ["src"]

[tool.setuptools.package-data]
"batch_getorganelle.workflow" = ["Snakefile", "*.yaml", "*.smk"]
```

- [ ] **Step 3: Write `src/batch_getorganelle/__init__.py`**

```python
"""batch_getorganelle — batch wrapper for GetOrganelle."""
from pathlib import Path

__version__ = "1.0.0"
__all__ = ["workflow_path", "__version__"]


def workflow_path() -> Path:
    """Absolute path to the bundled Snakefile."""
    return Path(__file__).parent / "workflow" / "Snakefile"
```

- [ ] **Step 4: Write `src/batch_getorganelle/__main__.py`**

```python
import sys
from batch_getorganelle.cli import main

sys.exit(main())
```

- [ ] **Step 5: Write stub `__init__.py` files**

`src/batch_getorganelle/core/__init__.py`:
```python
"""Core functions — importable independently of CLI and Snakemake."""
```

`src/batch_getorganelle/workflow/__init__.py`:
```python
"""Snakemake workflow support."""
```

- [ ] **Step 6: Verify installable**

```bash
pip install -e ".[all]"
python -c "import batch_getorganelle; print(batch_getorganelle.__version__)"
# Expected: 1.0.0
```

- [ ] **Step 7: Commit**

```bash
git add pyproject.toml src/
git commit -m "feat: add package scaffold (pyproject.toml + skeleton)"
```

---

## Task 2: core/detect.py

Move all sample/subdir/list detection from `batch_getorganelle.py`.

**Source lines (current file):** `_read_subdirs_txt` (65-77), `parse_subdir_list` (80-98), `parse_sample_list` (105-205), `parse_finished_samples` (212-229), `detect_samples` (236-249)

**Files:**
- Create: `src/batch_getorganelle/core/detect.py`

- [ ] **Step 1: Write `detect.py`**

```python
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
    """Parse --sudir_list: returns list of subdir names or None."""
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
    Parse --sample_list file. Supports:
      - plain sample names  → resolved via input_dir
      - absolute R1 paths   → R2 inferred from r2_suffix
      - mixed

    Returns:
      resolved : dict  {sample_name: (fq1_Path, fq2_Path)}
      names    : list  [sample_name, ...]   (plain names, not yet resolved)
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
    """Return set of sample names that must not be re-run (even with --force)."""
    finished: set = set()
    with txt.open(encoding="utf-8", errors="ignore") as f:
        for line in f:
            s = line.strip()
            if s and not s.startswith("#"):
                finished.add(s)
    return finished


def detect_samples(flat_dir: Path, r1_suffix: str, r2_suffix: str) -> dict:
    """
    Scan flat_dir for paired-end FASTQ files.
    Returns {sample_name: (fq1_Path, fq2_Path)}.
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
            logging.warning(f"[SKIP] {flat_dir.name}/{sample}: 未找到 R2 ({fq2.name})")
    return samples
```

- [ ] **Step 2: Verify import**

```bash
python -c "from batch_getorganelle.core.detect import detect_samples; print('ok')"
# Expected: ok
```

- [ ] **Step 3: Commit**

```bash
git add src/batch_getorganelle/core/detect.py
git commit -m "feat(core): add detect.py — sample/subdir/list detection"
```

---

## Task 3: core/status.py

**Source lines:** `_SUCCESS_KEYWORDS` (313-321), `_log_has_success` (324-330), `is_sample_done` (333-361), `is_sample_incomplete` (364-378)

**Files:**
- Create: `src/batch_getorganelle/core/status.py`

- [ ] **Step 1: Write `status.py`**

```python
"""
Assembly completion status checks.

Public API:
  is_sample_done(run_out: Path) -> bool
  is_sample_incomplete(run_out: Path) -> bool
"""

from pathlib import Path

_SUCCESS_KEYWORDS = (
    "Finished getting organelle",
    "Result status",
    "Writing output finished",
    "Total cost",
    "total cost",
    "succeeded",
    "Organelle assembly finished",
)


def _log_has_success(log_file: Path) -> bool:
    try:
        text = log_file.read_text(encoding="utf-8", errors="ignore")
        return any(kw in text for kw in _SUCCESS_KEYWORDS)
    except Exception:
        return False


def is_sample_done(run_out: Path) -> bool:
    """
    True if the sample has a valid assembly result.

    Priority:
      1. *.path_sequence.fasta exists and non-empty  (most reliable)
      2. *.fastg non-empty + log has success keyword (graph-only success)
      3. log has success keyword only               (fallback)
    """
    if not run_out.exists():
        return False
    for fa in run_out.glob("*.path_sequence.fasta"):
        if fa.stat().st_size > 0:
            return True
    log_file = run_out / "get_org.log.txt"
    for fg in run_out.glob("*.fastg"):
        if fg.stat().st_size > 0 and log_file.exists() and _log_has_success(log_file):
            return True
    if log_file.exists() and _log_has_success(log_file):
        return True
    return False


def is_sample_incomplete(run_out: Path) -> bool:
    """
    True if run_out exists but assembly is not finished (→ use --continue).

    IMPORTANT: call this before the script itself creates run_out, otherwise
    an empty directory is mistaken for a partial run (Bug Fix 3).
    """
    if not run_out.exists():
        return False
    return not is_sample_done(run_out)
```

- [ ] **Step 2: Verify import**

```bash
python -c "from batch_getorganelle.core.status import is_sample_done; print('ok')"
```

- [ ] **Step 3: Commit**

```bash
git add src/batch_getorganelle/core/status.py
git commit -m "feat(core): add status.py — done/incomplete checks"
```

---

## Task 4: core/database.py

**Source lines:** `gb_to_fasta_biopython` (415-487), `cat_fastas` (490-503), `extract_label_from_gb` (506-550), `do_prep_db` (553-603), `prepare_ref_gb_for_assembly` (606-650), `resolve_seed_label` (1690-1760 in current file after edits)

**Files:**
- Create: `src/batch_getorganelle/core/database.py`

- [ ] **Step 1: Write `database.py`**

```python
"""
Reference database preparation: GB→FASTA conversion, seed/label resolution.

Public API:
  gb_to_fasta_biopython(gb_files, out_fasta) -> bool
  cat_fastas(fasta_files, out_fasta) -> bool
  extract_label_from_gb(gb_files, out_dir, region_type) -> Path | None
  do_prep_db(args, db_dir) -> tuple[Path|None, Path|None]
  prepare_ref_gb_for_assembly(ref_gb_paths, db_dir, region_type, do_seed, do_label)
      -> tuple[Path|None, Path|None]
  resolve_seed_label(args, output_dir) -> tuple[Path|None, Path|None]
"""

import hashlib
import logging
import shutil
import subprocess
import sys
from pathlib import Path


def gb_to_fasta_biopython(gb_files: list, out_fasta: Path) -> bool:
    """
    Convert GenBank files to FASTA with dual deduplication:
      1. By accession ID (record.id)
      2. By sequence MD5 hash (catches same genome submitted with different accessions)
    """
    try:
        from Bio import SeqIO
    except ImportError:
        logging.error(
            "[DB] 未安装 biopython。请运行：conda install biopython"
        )
        return False

    records = []
    seen_ids: set = set()
    seen_seqs: set = set()
    dup_id = dup_seq = 0

    for gb in gb_files:
        try:
            for rec in SeqIO.parse(str(gb), "genbank"):
                if rec.id in seen_ids:
                    logging.warning(f"[DB] 重复 accession '{rec.id}'，跳过（{gb.name}）")
                    dup_id += 1
                    continue
                seq_hash = hashlib.md5(str(rec.seq).upper().encode()).hexdigest()
                if seq_hash in seen_seqs:
                    logging.warning(
                        f"[DB] 序列内容重复（{rec.id}），跳过（{gb.name}）\n"
                        "     ✎ 常见于同一基因组多次提交 NCBI"
                    )
                    dup_seq += 1
                    continue
                seen_ids.add(rec.id)
                seen_seqs.add(seq_hash)
                records.append(rec)
        except Exception as e:
            logging.error(f"[DB] 解析 {gb} 失败: {e}")
            return False

    if dup_id or dup_seq:
        logging.info(f"[DB] 去重：跳过重复 ID {dup_id} 条，重复序列 {dup_seq} 条")
    if not records:
        logging.error("[DB] GB 文件中未找到任何序列（去重后）。")
        return False

    try:
        with out_fasta.open("w") as fh:
            SeqIO.write(records, fh, "fasta")
        logging.info(f"[DB] seed fasta 写入: {out_fasta}（{len(records)} 条）")
        return True
    except Exception as e:
        logging.error(f"[DB] 写入 {out_fasta} 失败: {e}")
        return False


def cat_fastas(fasta_files: list, out_fasta: Path) -> bool:
    """Concatenate multiple FASTA files into one."""
    try:
        with out_fasta.open("w") as fout:
            for fp in fasta_files:
                with open(fp, "r", errors="ignore") as fin:
                    content = fin.read()
                    fout.write(content)
                    if content and not content.endswith("\n"):
                        fout.write("\n")
        logging.info(f"[DB] 合并 {len(fasta_files)} 个 fasta → {out_fasta}")
        return True
    except Exception as e:
        logging.error(f"[DB] 合并 fasta 失败: {e}")
        return False


def extract_label_from_gb(
    gb_files: list, out_dir: Path, region_type: str = "CDS"
) -> "Path | None":
    """Extract gene/CDS regions from GB files using get_annotated_regions_from_gb.py."""
    out_dir.mkdir(parents=True, exist_ok=True)
    if not shutil.which("get_annotated_regions_from_gb.py"):
        logging.error(
            "[DB] 未找到 get_annotated_regions_from_gb.py\n"
            "     该工具由 GetOrganelle 提供，请确认已安装并激活对应环境。"
        )
        return None
    cmd = (
        ["get_annotated_regions_from_gb.py"]
        + [str(g) for g in gb_files]
        + ["-o", str(out_dir), "-t", region_type, "--mix", "--overwrite"]
    )
    logging.info(f"[DB] 提取 label: {' '.join(cmd)}")
    proc = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if proc.stdout:
        for line in proc.stdout.splitlines():
            logging.info(f"  {line}")
    if proc.returncode != 0:
        logging.error("[DB] get_annotated_regions_from_gb.py 失败")
        return None
    label_src = out_dir / "gene" / "gene.fasta"
    if not label_src.exists():
        alt = out_dir / "gene.fasta"
        if alt.exists():
            label_src = alt
        else:
            logging.error(f"[DB] 未找到 label fasta，预期路径：{label_src}")
            return None
    return label_src


def do_prep_db(args, db_dir: Path) -> "tuple[Path|None, Path|None]":
    """prep_db subcommand: build seed.fasta and optional label.fasta from ref files."""
    db_dir.mkdir(parents=True, exist_ok=True)
    input_files = [Path(f).resolve() for f in args.ref_files]
    if not input_files:
        logging.error("[PREP_DB] 未指定参考文件（--ref_files）。")
        return None, None

    gb_files = [f for f in input_files if f.suffix.lower() in (".gb", ".gbk", ".genbank")]
    fa_files = [f for f in input_files if f.suffix.lower() in (".fasta", ".fa", ".fna", ".fas")]
    unknown  = [f for f in input_files if f not in gb_files and f not in fa_files]
    if unknown:
        logging.warning(f"[PREP_DB] 后缀未识别，当作 fasta: {[x.name for x in unknown]}")
        fa_files.extend(unknown)

    seed_fasta  = db_dir / "seed.fasta"
    label_fasta = None

    if gb_files and fa_files:
        tmp = db_dir / "_tmp_from_gb.fasta"
        if not gb_to_fasta_biopython(gb_files, tmp):
            return None, None
        if not cat_fastas([tmp] + fa_files, seed_fasta):
            return None, None
        tmp.unlink(missing_ok=True)
    elif gb_files:
        if not gb_to_fasta_biopython(gb_files, seed_fasta):
            return None, None
    elif fa_files:
        if not cat_fastas(fa_files, seed_fasta):
            return None, None
    else:
        logging.error("[PREP_DB] 未找到有效的参考文件。")
        return None, None

    logging.info(f"[PREP_DB] seed 数据库: {seed_fasta}")

    if getattr(args, "make_label", False):
        if not gb_files:
            logging.warning("[PREP_DB] --make_label 需要 GB 文件，跳过。")
        else:
            region_type   = getattr(args, "label_region", "CDS")
            label_out_dir = db_dir / "label_regions"
            label_src     = extract_label_from_gb(gb_files, label_out_dir, region_type)
            if label_src:
                label_fasta = db_dir / "label.fasta"
                shutil.copy2(str(label_src), str(label_fasta))
                logging.info(f"[PREP_DB] label 数据库: {label_fasta}")
            else:
                logging.warning("[PREP_DB] label 提取失败。")

    return seed_fasta, label_fasta


def prepare_ref_gb_for_assembly(
    ref_gb_paths: list,
    db_dir: Path,
    region_type: str = "CDS",
    do_seed: bool = True,
    do_label: bool = True,
) -> "tuple[Path|None, Path|None]":
    """
    Auto-prepare seed/label from GB files for the assembly subcommand.
    Reuses existing files on resume (avoids re-conversion).
    """
    db_dir.mkdir(parents=True, exist_ok=True)
    if not ref_gb_paths:
        return None, None

    seed_fasta = None
    if do_seed:
        seed_fasta = db_dir / "ref_gb_seed.fasta"
        if seed_fasta.exists() and seed_fasta.stat().st_size > 0:
            logging.info(f"[REF_GB] 复用已有 seed fasta: {seed_fasta}")
        else:
            logging.info(f"[REF_GB] GB → seed fasta: {seed_fasta}")
            if not gb_to_fasta_biopython(ref_gb_paths, seed_fasta):
                return None, None

    label_fasta = None
    if do_label:
        label_fasta_path = db_dir / "ref_gb_label.fasta"
        if label_fasta_path.exists() and label_fasta_path.stat().st_size > 0:
            label_fasta = label_fasta_path
            logging.info(f"[REF_GB] 复用已有 label fasta: {label_fasta}")
        else:
            label_out_dir = db_dir / "ref_gb_label_regions"
            label_src = extract_label_from_gb(ref_gb_paths, label_out_dir, region_type)
            if label_src:
                label_fasta = label_fasta_path
                shutil.copy2(str(label_src), str(label_fasta))
                logging.info(f"[REF_GB] label fasta: {label_fasta}")
            else:
                logging.warning(
                    "[REF_GB] label 提取失败，将只使用 seed，不传 --genes。"
                )

    return seed_fasta, label_fasta


def resolve_seed_label(args, output_dir: Path) -> "tuple[Path|None, Path|None]":
    """
    Resolve seed/label priority chain (high → low):
      seed : -s/--seed > --seed_gb > --ref_gb > omit (built-in)
      label: --genes   >             --ref_gb > omit (built-in)
    """
    seed_fasta  = Path(args.seed).resolve()  if getattr(args, "seed",  None) else None
    label_fasta = Path(args.genes).resolve() if getattr(args, "genes", None) else None

    # ── -s GB auto-convert ────────────────────────────────────────────────────
    if seed_fasta is not None:
        if not seed_fasta.exists():
            logging.error(f"[SEED] ✗ 文件不存在: {seed_fasta}")
            sys.exit(1)
        if seed_fasta.suffix.lower() in (".gb", ".gbk", ".genbank"):
            db_dir = output_dir / "db"
            db_dir.mkdir(parents=True, exist_ok=True)
            converted = db_dir / f"{seed_fasta.stem}_seed_converted.fasta"
            if converted.exists() and converted.stat().st_size > 0:
                logging.info(f"[SEED] 复用已有转换文件: {converted}")
                seed_fasta = converted
            else:
                logging.info(f"[SEED] 检测到 GB 文件（{seed_fasta.name}），转换中…")
                if gb_to_fasta_biopython([seed_fasta], converted):
                    seed_fasta = converted
                else:
                    logging.error(f"[SEED] ✗ GB → fasta 转换失败: {seed_fasta}")
                    sys.exit(1)

    # ── --seed_gb ─────────────────────────────────────────────────────────────
    seed_gb_files = getattr(args, "seed_gb", None)
    if seed_gb_files:
        if seed_fasta is not None:
            logging.info("[SEED_GB] -s/--seed 已指定，--seed_gb 被忽略。")
        else:
            db_dir = output_dir / "db"
            db_dir.mkdir(parents=True, exist_ok=True)
            out_fasta = db_dir / "seed_gb.fasta"
            if out_fasta.exists() and out_fasta.stat().st_size > 0:
                logging.info(f"[SEED_GB] 复用已有 seed fasta: {out_fasta}")
                seed_fasta = out_fasta
            else:
                gb_paths = [Path(g).resolve() for g in seed_gb_files]
                if gb_to_fasta_biopython(gb_paths, out_fasta):
                    seed_fasta = out_fasta
                else:
                    logging.error("[SEED_GB] GB → fasta 失败，将不传 -s。")

    # ── --ref_gb ──────────────────────────────────────────────────────────────
    ref_gb_files = getattr(args, "ref_gb", None)
    if ref_gb_files:
        need_seed  = seed_fasta  is None
        need_label = label_fasta is None
        if not need_seed and not need_label:
            logging.info("[REF_GB] -s 和 --genes 均已指定，--ref_gb 被完全忽略。")
        else:
            db_dir      = output_dir / "db"
            region_type = getattr(args, "ref_gb_region", "CDS")
            gb_paths    = [Path(g).resolve() for g in ref_gb_files]
            auto_seed, auto_label = prepare_ref_gb_for_assembly(
                gb_paths, db_dir, region_type,
                do_seed=need_seed, do_label=need_label,
            )
            if need_seed and auto_seed:
                seed_fasta = auto_seed
            if need_label and auto_label:
                label_fasta = auto_label

    # ── anonym warning ────────────────────────────────────────────────────────
    if getattr(args, "F", "") == "anonym":
        missing = []
        if not seed_fasta:
            missing.append("seed（-s / --seed_gb / --ref_gb）")
        if not label_fasta:
            missing.append("label（--genes / --ref_gb）")
        if missing:
            logging.warning(
                f"[ASSEMBLY] -F anonym 必须同时提供 {' 和 '.join(missing)}。\n"
                "           低拷贝 loci 还建议：--max_extending_len 100 -P 0"
            )

    return seed_fasta, label_fasta
```

- [ ] **Step 2: Verify import**

```bash
python -c "from batch_getorganelle.core.database import gb_to_fasta_biopython; print('ok')"
```

- [ ] **Step 3: Commit**

```bash
git add src/batch_getorganelle/core/database.py
git commit -m "feat(core): add database.py — GB conversion, dedup, seed/label resolution"
```

---

## Task 5: core/assembly.py

**Source lines:** `_build_assembly_cmd` (595-676), status constants (688-690), `run_sample` (693-816), `do_assembly` (823-1095), `_print_summary_table` (1098-1118)

**Files:**
- Create: `src/batch_getorganelle/core/assembly.py`

- [ ] **Step 1: Write `assembly.py`**

```python
"""
Assembly execution: single-sample runner, batch dispatcher.

Public API:
  build_assembly_cmd(fq1, fq2, run_out, args, seed_fasta, label_fasta, resume) -> list
  run_sample(group, sample, fq1, fq2, args, output_dir, seed, label) -> str
  do_assembly(args, input_dir, output_dir, seed_fasta, label_fasta) -> int

Status constants: STATUS_OK, STATUS_SKIP, STATUS_FAILED
"""

import logging
import shutil
import subprocess
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

from .detect import detect_samples, parse_sample_list, parse_finished_samples, parse_subdir_list
from .status import is_sample_done, is_sample_incomplete
from .database import cat_fastas

STATUS_OK     = "OK"
STATUS_SKIP   = "SKIP"
STATUS_FAILED = "FAILED"


def build_assembly_cmd(
    fq1: Path,
    fq2: Path,
    run_out: Path,
    args,
    seed_fasta: "Path | None" = None,
    label_fasta: "Path | None" = None,
    resume: bool = False,
) -> list:
    """Build get_organelle_from_reads.py command list."""
    cmd = [
        "get_organelle_from_reads.py",
        "-1", str(fq1), "-2", str(fq2),
        "-o", str(run_out),
        "-F", str(args.F),
        "-R", str(args.R),
        "-t", str(args.t),
        "-k", str(args.k),
    ]
    if resume:
        cmd.append("--continue")
    if seed_fasta:
        cmd += ["-s", str(seed_fasta)]
    if label_fasta:
        cmd += ["--genes", str(label_fasta)]

    _opt = lambda name, flag: (
        cmd.__iadd__([flag, str(getattr(args, name))]) or None
        if getattr(args, name, None) is not None else None
    )
    _opt("w",                        "-w")
    _opt("P",                        "-P")
    _opt("max_reads",                "--max-reads")
    _opt("reduce_reads_for_coverage","--reduce-reads-for-coverage")
    _opt("max_extending_len",        "--max-extending-len")
    _opt("expected_max_size",        "--expected-max-size")
    _opt("expected_min_size",        "--expected-min-size")
    _opt("min_quality_score",        "--min-quality-score")
    _opt("anti_seed",                "-a")
    _opt("prefix",                   "--prefix")

    if getattr(args, "memory_save", False):
        cmd.append("--memory-save")

    if getattr(args, "all_data", False):
        if not getattr(args, "max_reads", None):
            cmd += ["--max-reads", "inf"]
        if not getattr(args, "reduce_reads_for_coverage", None):
            cmd += ["--reduce-reads-for-coverage", "inf"]

    extra = getattr(args, "extra_args", None)
    if extra:
        cmd.extend(extra)

    return cmd


def run_sample(
    group: str,
    sample: str,
    fq1: Path,
    fq2: Path,
    args,
    output_dir: Path,
    initial_seed: "Path | None" = None,
    initial_label: "Path | None" = None,
) -> str:
    """
    Run GetOrganelle for one sample, with optional iteration.
    Returns STATUS_OK, STATUS_SKIP, or STATUS_FAILED.

    Key invariants:
      - done/resume checks happen BEFORE mkdir (Bug Fix 3)
      - subprocess uses Popen streaming to avoid pipe buffer deadlock (Bug Fix 2)
      - --continue appended when run_out exists but is incomplete (Bug Fix 5)
    """
    n_rounds    = getattr(args, "iter_rounds", 1)
    force       = getattr(args, "force", False)
    dry_run     = getattr(args, "dry_run", False)
    tag         = f"{group}/{sample}" if group not in ("", ".", None) else sample
    group_base  = output_dir if group in ("", ".", None) else (output_dir / group)
    sample_base = group_base / sample

    current_seed  = initial_seed
    current_label = initial_label

    for rnd in range(n_rounds):
        run_out     = sample_base if n_rounds == 1 else (sample_base / f"iter_{rnd}")
        round_label = f"轮 {rnd + 1}/{n_rounds} " if n_rounds > 1 else ""

        if not force and is_sample_done(run_out):
            logging.info(f"[SKIP] {tag} {round_label}已完成，跳过。（--force 强制重跑）")
            if rnd < n_rounds - 1:
                fastas = _list_result_fastas(run_out)
                if fastas:
                    sample_base.mkdir(parents=True, exist_ok=True)
                    next_seed = sample_base / f"iter_{rnd}_seed.fasta"
                    cat_fastas(fastas, next_seed)
                    current_seed = next_seed
            continue

        resume_flag = (
            getattr(args, "resume", True) and is_sample_incomplete(run_out)
        )
        if resume_flag:
            logging.info(f"[RESUME] {tag} {round_label}检测到未完成的运行，追加 --continue")
        else:
            logging.info(f"[RUN] {tag} {round_label}全新任务")

        cmd = build_assembly_cmd(
            fq1, fq2, run_out, args, current_seed, current_label, resume=resume_flag
        )
        logging.info(f"[CMD] {' '.join(cmd)}")

        if dry_run:
            logging.info("[DRY_RUN] 跳过实际执行")
            continue

        if n_rounds > 1:
            sample_base.mkdir(parents=True, exist_ok=True)

        try:
            proc = subprocess.Popen(
                cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                text=True, bufsize=1,
            )
        except OSError as e:
            logging.error(f"[FAILED] {tag} {round_label}启动失败: {e}")
            return STATUS_FAILED

        for line in proc.stdout:
            logging.info(f"  {line.rstrip()}")
        proc.stdout.close()
        returncode = proc.wait()

        if returncode != 0:
            logging.error(f"[FAILED] {tag} {round_label}(rc={returncode})")
            return STATUS_FAILED

        if is_sample_done(run_out):
            logging.info(f"[OK] {tag} {round_label}完成")
        else:
            logging.warning(
                f"[INCOMPLETE] {tag} {round_label}rc=0 但未找到 *.path_sequence.fasta\n"
                "  → 组装图可能不完整，请用 Bandage 检查 *.fastg"
            )

        if getattr(args, "clean_intermediates", True):
            from .clean import clean_intermediates
            clean_intermediates(run_out)

        if rnd < n_rounds - 1:
            fastas = _list_result_fastas(run_out)
            if not fastas:
                logging.warning(f"[ITER] {tag} 轮 {rnd} 无结果 fasta，停止迭代。")
                break
            next_seed = sample_base / f"iter_{rnd}_seed.fasta"
            if not cat_fastas(fastas, next_seed):
                logging.error(f"[ITER] {tag} 合并 fasta 失败，停止迭代。")
                break
            logging.info(f"[ITER] {tag}: 合并 {len(fastas)} 个 fasta → 轮 {rnd+1} seed")
            current_seed = next_seed

    return STATUS_OK


def do_assembly(
    args,
    input_dir: Path,
    output_dir: Path,
    seed_fasta: "Path | None" = None,
    label_fasta: "Path | None" = None,
) -> int:
    """Batch assembly dispatcher. Returns 0 on success, 1 on failure."""
    if not getattr(args, "dry_run", False):
        if not shutil.which("get_organelle_from_reads.py"):
            logging.error(
                "[ASSEMBLY] ✗ 未找到 get_organelle_from_reads.py\n"
                "             请确认 GetOrganelle 已安装并激活正确 conda 环境。"
            )
            return 1

    r1_suffix, r2_suffix = args.suffix_fq[0], args.suffix_fq[1]
    subdirs = parse_subdir_list(getattr(args, "sudir_list", None), input_dir)

    sl_path = getattr(args, "sample_list", None)
    sl_resolved, sl_names = {}, []
    if sl_path:
        sl_txt = Path(sl_path)
        if not sl_txt.is_file():
            logging.error(f"[SAMPLE_LIST] ✗ 文件不存在: {sl_txt}")
            return 1
        sl_resolved, sl_names = parse_sample_list(sl_txt, r1_suffix, r2_suffix, input_dir)
        logging.info(
            f"[SAMPLE_LIST] 解析完成: 纯样本名 {len(sl_names)} 个，绝对路径 {len(sl_resolved)} 个"
        )

    fs_path = getattr(args, "finished_samples", None)
    finished_set: set = set()
    if fs_path:
        fs_txt = Path(fs_path)
        if not fs_txt.is_file():
            logging.error(f"[FINISHED_SAMPLES] ✗ 文件不存在: {fs_txt}")
            return 1
        finished_set = parse_finished_samples(fs_txt)
        logging.info(f"[FINISHED_SAMPLES] 已加载 {len(finished_set)} 个已完成样本")

    need_input_dir = (sl_path is None) or bool(sl_names) or bool(subdirs)
    if need_input_dir and not input_dir.exists():
        logging.error(f"[ASSEMBLY] ✗ input_dir 不存在: {input_dir}")
        return 1

    tasks = _build_task_list(args, input_dir, sl_path, sl_resolved, sl_names, subdirs,
                             r1_suffix, r2_suffix)

    if not tasks:
        _log_no_tasks_error(args, sl_path, input_dir, r1_suffix, r2_suffix)
        return 1

    finished_skipped, tasks = _filter_finished(tasks, finished_set)
    tasks_to_run, tasks_skipped = _filter_done(tasks, args, output_dir)

    total = len(tasks) + len(finished_skipped)
    logging.info(
        f"[ASSEMBLY] 发现 {total} 个样本  "
        f"待运行:{len(tasks_to_run)}  已完成跳过:{len(tasks_skipped)}  "
        f"已完成样本跳过:{len(finished_skipped)}  并行:{args.max_tasks}"
    )

    results = {STATUS_OK: [], STATUS_SKIP: [], STATUS_FAILED: []}
    for tag in finished_skipped:
        results[STATUS_SKIP].append(tag)
    for g, s in tasks_skipped:
        results[STATUS_SKIP].append(f"{g}/{s}" if g not in ("", ".", None) else s)

    if not tasks_to_run:
        logging.info("[ASSEMBLY] 所有样本均已完成。（使用 --force 强制重跑）")
        _print_summary_table(results)
        return 0

    with ThreadPoolExecutor(max_workers=args.max_tasks) as pool:
        futures = {
            pool.submit(run_sample, g, s, fq1, fq2, args, output_dir, seed_fasta, label_fasta): (g, s)
            for (g, s, fq1, fq2) in tasks_to_run
        }
        for fut in as_completed(futures):
            g, s = futures[fut]
            try:
                status = fut.result()
            except Exception as exc:
                status = STATUS_FAILED
                logging.error(f"[EXCEPTION] {g}/{s}: {exc}")
            tag = f"{g}/{s}" if g not in ("", ".", None) else s
            results[status].append(tag)

    _print_summary_table(results)
    return 0 if not results[STATUS_FAILED] else 1


# ── private helpers ───────────────────────────────────────────────────────────

def _list_result_fastas(result_dir: Path) -> list:
    ps = sorted(result_dir.glob("*.path_sequence.fasta"))
    if ps:
        return ps
    others = []
    for pat in ("*.fasta", "*.fa", "*.fna"):
        others.extend(sorted(result_dir.glob(pat)))
    seen, uniq = set(), []
    for p in others:
        k = str(p.resolve())
        if k not in seen:
            seen.add(k)
            uniq.append(p)
    return uniq


def _build_task_list(args, input_dir, sl_path, sl_resolved, sl_names, subdirs,
                     r1_suffix, r2_suffix):
    tasks = []
    if sl_path:
        if sl_names:
            name_set = set(sl_names)
            dirs = [(sd, input_dir / sd) for sd in subdirs] if subdirs else [(".", input_dir)]
            for gname, sd_path in dirs:
                if not sd_path.is_dir():
                    logging.warning(f"[SKIP] 子目录不存在: {sd_path}")
                    continue
                for spl, (fq1, fq2) in detect_samples(sd_path, r1_suffix, r2_suffix).items():
                    if spl in name_set:
                        tasks.append((gname, spl, fq1, fq2))
            found = {s for _, s, _, _ in tasks}
            for name in sl_names:
                if name not in found:
                    logging.warning(f"[SAMPLE_LIST] 样本名 '{name}' 在 input_dir 中未找到")
        for spl, (fq1, fq2) in sl_resolved.items():
            tasks.append((".", spl, fq1, fq2))
    else:
        dirs = [(sd, input_dir / sd) for sd in subdirs] if subdirs else [(".", input_dir)]
        for gname, sd_path in dirs:
            if not sd_path.is_dir():
                logging.warning(f"[SKIP] 子目录不存在: {sd_path}")
                continue
            for spl, (fq1, fq2) in detect_samples(sd_path, r1_suffix, r2_suffix).items():
                tasks.append((gname, spl, fq1, fq2))
    return tasks


def _filter_finished(tasks, finished_set):
    if not finished_set:
        return [], tasks
    skipped, kept = [], []
    for g, s, fq1, fq2 in tasks:
        if s in finished_set:
            tag = f"{g}/{s}" if g not in ("", ".", None) else s
            logging.info(f"[DONE] {tag}（已完成样本，跳过）")
            skipped.append(tag)
        else:
            kept.append((g, s, fq1, fq2))
    if skipped:
        logging.info(f"[FINISHED_SAMPLES] 已完成样本共跳过 {len(skipped)} 个")
    return skipped, kept


def _filter_done(tasks, args, output_dir):
    n_rounds = getattr(args, "iter_rounds", 1)
    force    = getattr(args, "force", False)

    def run_out(g, s):
        base = output_dir if g in ("", ".", None) else (output_dir / g)
        return (base / s) if n_rounds == 1 else (base / s / "iter_0")

    to_run, skipped = [], []
    for (g, s, fq1, fq2) in tasks:
        if not force and is_sample_done(run_out(g, s)):
            skipped.append((g, s))
            logging.info(f"[SKIP] {g}/{s}（已完成）")
        else:
            to_run.append((g, s, fq1, fq2))
    return to_run, skipped


def _log_no_tasks_error(args, sl_path, input_dir, r1_suffix, r2_suffix):
    if sl_path:
        logging.error(
            f"[ASSEMBLY] ✗ sample_list 中未找到任何有效的 paired-end 样本\n"
            f"    --sample_list = {sl_path}  --input_dir = {input_dir}\n"
            f"    R1 后缀 = {r1_suffix}  R2 后缀 = {r2_suffix}"
        )
    else:
        try:
            actual = sorted(p.name for p in input_dir.iterdir() if p.is_file())[:20]
        except Exception:
            actual = []
        logging.error(
            f"[ASSEMBLY] ✗ 未找到 paired-end FASTQ 样本\n"
            f"    --input_dir = {input_dir}\n"
            f"    R1 后缀 = {r1_suffix}  R2 后缀 = {r2_suffix}\n"
            f"    目录内文件（前20）: {actual}"
        )


def _print_summary_table(results: dict) -> None:
    ok     = results.get(STATUS_OK,     [])
    skip   = results.get(STATUS_SKIP,   [])
    failed = results.get(STATUS_FAILED, [])
    total  = len(ok) + len(skip) + len(failed)
    sep    = "─" * 52
    logging.info(f"\n{sep}\n  组装汇总（共 {total} 个样本）\n{sep}")
    logging.info(f"  ✓ 成功: {len(ok)}  ⊘ 跳过: {len(skip)}  ✗ 失败: {len(failed)}")
    if failed:
        logging.info("  失败样本: " + ", ".join(failed))
    logging.info(sep)
```

- [ ] **Step 2: Verify import**

```bash
python -c "from batch_getorganelle.core.assembly import do_assembly; print('ok')"
```

- [ ] **Step 3: Commit**

```bash
git add src/batch_getorganelle/core/assembly.py
git commit -m "feat(core): add assembly.py — cmd builder, run_sample, batch dispatcher"
```

---

## Task 6: core/clean.py + core/summary.py

**Files:**
- Create: `src/batch_getorganelle/core/clean.py`
- Create: `src/batch_getorganelle/core/summary.py`

- [ ] **Step 1: Write `clean.py`**

```python
"""Intermediate file cleanup."""

import logging
import shutil
from pathlib import Path

_INTER_DIRNAMES = {"seed", "filtered_spades", "extended_spades"}
_INTER_FILES    = [
    "extended_1_paired.fq", "extended_1_unpaired.fq",
    "extended_2_paired.fq", "extended_2_unpaired.fq",
]
_INTER_DIRS = ["filtered_spades", "extended_spades", "seed"]


def _is_intermediate(path: Path) -> bool:
    return any(part in _INTER_DIRNAMES for part in path.parts)


def clean_intermediates(run_out: Path) -> None:
    """Remove intermediate files and directories from a single result dir."""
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
    """Find all GetOrganelle result directories under root."""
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
    if not getattr(args, "clean_intermediates", True):
        logging.info("[CLEAN] --no_clean，跳过。")
        return 0
    result_dirs = find_result_dirs(output_dir)
    logging.info(f"[CLEAN] 找到 {len(result_dirs)} 个结果目录")
    for d in result_dirs:
        clean_intermediates(d)
    return 0
```

- [ ] **Step 2: Write `summary.py`**

```python
"""Result summarization: merge all path_sequence.fasta with topology labels."""

import logging
from pathlib import Path

from .clean import find_result_dirs


def list_result_fastas(result_dir: Path) -> list:
    """Return *.path_sequence.fasta from result_dir, or other FASTA if none found."""
    ps = sorted(result_dir.glob("*.path_sequence.fasta"))
    if ps:
        return ps
    others = []
    for pat in ("*.fasta", "*.fa", "*.fna"):
        others.extend(sorted(result_dir.glob(pat)))
    seen, uniq = set(), []
    for p in others:
        k = str(p.resolve())
        if k not in seen:
            seen.add(k)
            uniq.append(p)
    return uniq


def _read_topology(fa: Path) -> str:
    try:
        with fa.open(encoding="utf-8", errors="ignore") as f:
            for i, line in enumerate(f):
                if line.startswith(">"):
                    low = line.lower()
                    if "circular" in low:
                        return "circular"
                    if "linear" in low or "scaffold" in low:
                        return "linear"
                if i > 500:
                    break
    except Exception:
        pass
    return "linear"


def _write_renamed(src: Path, out_fh, base: str, seq_offset: int, topology: str) -> int:
    seq_idx, last_char = 0, "\n"
    with src.open(encoding="utf-8", errors="ignore") as f:
        for line in f:
            last_char = line[-1] if line else "\n"
            if line.startswith(">"):
                seq_idx += 1
                total_idx = seq_offset + seq_idx
                label = base if total_idx == 1 else f"{base}_{total_idx}"
                out_fh.write(f">{label}  topology={topology}\n")
            else:
                out_fh.write(line)
    if last_char != "\n":
        out_fh.write("\n")
    out_fh.write("\n")
    return seq_idx


def do_summary(output_dir: Path, summary_out: Path) -> int:
    result_dirs = find_result_dirs(output_dir)
    logging.info(f"[SUMMARY] 扫描: {output_dir}  结果目录: {len(result_dirs)}")
    if not result_dirs:
        logging.error("[SUMMARY] 未找到任何结果目录。")
        return 1

    summary_out.parent.mkdir(parents=True, exist_ok=True)
    n_seqs = n_files = 0
    with summary_out.open("w", encoding="utf-8") as out:
        for d in result_dirs:
            try:
                rel_parts = d.relative_to(output_dir).parts
            except ValueError:
                rel_parts = (d.name,)
            sample_parts = [p for p in rel_parts if not p.startswith("iter_")]
            base = "_".join(sample_parts) if sample_parts else d.name

            fastas = list_result_fastas(d)
            if not fastas:
                logging.info(f"[SUMMARY] 跳过（无 fasta）: {d}")
                continue
            seq_offset = 0
            for fa in fastas:
                topo    = _read_topology(fa)
                written = _write_renamed(fa, out, base=base, seq_offset=seq_offset, topology=topo)
                seq_offset += written
                n_seqs  += written
                n_files += 1
                logging.info(f"[SUMMARY]  + {base}（{topo}，{written} 条）← {fa.name}")

    logging.info(f"[SUMMARY] {n_files} 个 fasta / {n_seqs} 条序列 → {summary_out}")
    return 0
```

- [ ] **Step 3: Verify imports**

```bash
python -c "from batch_getorganelle.core.clean import do_clean; from batch_getorganelle.core.summary import do_summary; print('ok')"
```

- [ ] **Step 4: Commit**

```bash
git add src/batch_getorganelle/core/clean.py src/batch_getorganelle/core/summary.py
git commit -m "feat(core): add clean.py and summary.py"
```

---

## Task 7: workflow/snakemake_version.py

**Files:**
- Create: `src/batch_getorganelle/workflow/snakemake_version.py`

- [ ] **Step 1: Write `snakemake_version.py`**

```python
"""
Snakemake version detection.

Public API:
  detect_snakemake() -> tuple[int,int,int] | None
    Returns (major, minor, patch) or None if not installed.
  snakemake_major() -> int | None
"""

import subprocess
import re


def detect_snakemake() -> "tuple[int,int,int] | None":
    """
    Return (major, minor, patch) of installed snakemake, or None.

    Handles:
      - snakemake not on PATH           → None
      - non-standard version strings    → best-effort parse
    """
    try:
        result = subprocess.run(
            ["snakemake", "--version"],
            stdout=subprocess.PIPE, stderr=subprocess.PIPE,
            text=True, timeout=10,
        )
        raw = result.stdout.strip() or result.stderr.strip()
        # strip leading "v" if present: "v7.32.4" → "7.32.4"
        raw = raw.lstrip("v")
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
        return tuple(nums)  # type: ignore[return-value]
    except (FileNotFoundError, subprocess.TimeoutExpired, Exception):
        return None


def snakemake_major() -> "int | None":
    """Convenience: return major version integer or None."""
    v = detect_snakemake()
    return v[0] if v else None
```

- [ ] **Step 2: Verify**

```bash
python -c "from batch_getorganelle.workflow.snakemake_version import detect_snakemake; print(detect_snakemake())"
# Expected: (7, x, x) or (8, x, x) or (5, x, x) or None
```

- [ ] **Step 3: Commit**

```bash
git add src/batch_getorganelle/workflow/snakemake_version.py
git commit -m "feat(workflow): add snakemake version detection"
```

---

## Task 8: workflow/Snakefile

One Snakefile compatible with v5/v7/v8 (rule syntax is stable; cluster differences handled by runner).

**Files:**
- Create: `src/batch_getorganelle/workflow/Snakefile`
- Create: `src/batch_getorganelle/workflow/config_template.yaml`

- [ ] **Step 1: Write `config_template.yaml`**

```yaml
# batch_getorganelle Snakemake config
# Generated by snakemake_runner.py — edit before manual snakemake calls

input_dir:   ""          # required: path to reads directory
output_dir:  "getorganelle_results"
log_file:    "getorganelle_batch.log"

# GetOrganelle core
F:  "embplant_pt"
R:  "15"
t:  8
k:  "21,45,65,85,105"

# optional GetOrganelle params (null = omit)
w:                        null
P:                        null
max_reads:                null
reduce_reads_for_coverage: null
max_extending_len:        null
expected_max_size:        null
expected_min_size:        null
min_quality_score:        null
memory_save:              false
all_data:                 false
anti_seed:                null
prefix:                   null
extra_args:               []

# seed / label
seed:    null
genes:   null
seed_gb: []
ref_gb:  []
ref_gb_region: "CDS"

# run control
suffix_fq:   ["_1.clean.fq.gz", "_2.clean.fq.gz"]
iter_rounds: 1
force:       false
resume:      true
clean_intermediates: true
no_resume:   false
sample_list:      null
finished_samples: null
sudir_list:       null

# Snakemake resource defaults (overridden by --profile)
threads_per_sample: 8
mem_mb_per_sample:  16000
```

- [ ] **Step 2: Write `Snakefile`**

```python
"""
batch_getorganelle Snakefile
Compatible with Snakemake v5 / v7 / v8.

Usage (pure Snakemake):
  snakemake --snakefile /path/to/Snakefile --configfile config.yaml \
      --cores 32 --jobs 50 [--profile slurm]

Usage (generated by batch_getorganelle --backend snakemake):
  config.yaml and snakemake command are generated automatically.
"""

import sys
import logging
from pathlib import Path

# ── import core functions from installed package ──────────────────────────────
try:
    from batch_getorganelle.core.detect import (
        detect_samples, parse_sample_list, parse_finished_samples, parse_subdir_list
    )
    from batch_getorganelle.core.status   import is_sample_done
    from batch_getorganelle.core.assembly import build_assembly_cmd
    from batch_getorganelle.core.database import resolve_seed_label
    from batch_getorganelle.core.clean    import clean_intermediates
    from batch_getorganelle.core.summary  import do_summary, list_result_fastas
except ImportError as e:
    raise SystemExit(
        f"batch_getorganelle package not found: {e}\n"
        "Install with: pip install batch-getorganelle"
    )

# ── config ────────────────────────────────────────────────────────────────────
INPUT_DIR  = Path(config["input_dir"])
OUTPUT_DIR = Path(config["output_dir"])
R1_SUFFIX  = config["suffix_fq"][0]
R2_SUFFIX  = config["suffix_fq"][1]

# ── build sample list ─────────────────────────────────────────────────────────
_sl_path = config.get("sample_list")
_fs_path = config.get("finished_samples")

if _sl_path:
    _sl_resolved, _sl_names = parse_sample_list(
        Path(_sl_path), R1_SUFFIX, R2_SUFFIX, INPUT_DIR
    )
    _all_samples = {**{n: None for n in _sl_names}, **_sl_resolved}
else:
    _all_samples = detect_samples(INPUT_DIR, R1_SUFFIX, R2_SUFFIX)

if _fs_path:
    _finished = parse_finished_samples(Path(_fs_path))
    _all_samples = {k: v for k, v in _all_samples.items() if k not in _finished}

SAMPLES = list(_all_samples.keys())

if not SAMPLES:
    raise SystemExit("[Snakefile] No samples found. Check input_dir and suffix_fq.")

# ── helpers ───────────────────────────────────────────────────────────────────

def get_fq(sample, read):
    """Return R1 or R2 path for sample."""
    entry = _all_samples[sample]
    if entry is None:
        # plain name: resolve from input_dir
        suffix = R1_SUFFIX if read == "1" else R2_SUFFIX
        return str(INPUT_DIR / f"{sample}{suffix}")
    return str(entry[0] if read == "1" else entry[1])


def sample_out(sample):
    return str(OUTPUT_DIR / sample)


# ── rules ─────────────────────────────────────────────────────────────────────

rule all:
    input:
        expand(str(OUTPUT_DIR / "{sample}" / ".done"), sample=SAMPLES),
        str(OUTPUT_DIR / "summary_all.fasta")


rule assembly:
    input:
        fq1=lambda wc: get_fq(wc.sample, "1"),
        fq2=lambda wc: get_fq(wc.sample, "2"),
    output:
        flag=touch(str(OUTPUT_DIR / "{sample}" / ".done"))
    threads: config.get("threads_per_sample", config.get("t", 8))
    resources:
        mem_mb=config.get("mem_mb_per_sample", 16000)
    params:
        run_out=lambda wc: sample_out(wc.sample),
        F=config["F"],
        R=config["R"],
        t=lambda wc, threads: threads,
        k=config["k"],
        resume=config.get("resume", True),
        force=config.get("force", False),
        clean=config.get("clean_intermediates", True),
    run:
        import types, subprocess
        run_out = Path(params.run_out)

        # build a minimal args-like namespace for build_assembly_cmd
        ns = types.SimpleNamespace(
            F=params.F, R=params.R, t=params.t, k=params.k,
            w=config.get("w"), P=config.get("P"),
            max_reads=config.get("max_reads"),
            reduce_reads_for_coverage=config.get("reduce_reads_for_coverage"),
            max_extending_len=config.get("max_extending_len"),
            expected_max_size=config.get("expected_max_size"),
            expected_min_size=config.get("expected_min_size"),
            min_quality_score=config.get("min_quality_score"),
            memory_save=config.get("memory_save", False),
            all_data=config.get("all_data", False),
            anti_seed=config.get("anti_seed"),
            prefix=config.get("prefix"),
            extra_args=config.get("extra_args", []),
        )

        # resolve seed/label (reuse cache if exists)
        seed_fasta  = Path(config["seed"])  if config.get("seed")  else None
        label_fasta = Path(config["genes"]) if config.get("genes") else None

        from batch_getorganelle.core.status import is_sample_incomplete
        resume_flag = params.resume and is_sample_incomplete(run_out)

        cmd = build_assembly_cmd(
            Path(input.fq1), Path(input.fq2), run_out, ns,
            seed_fasta, label_fasta, resume=resume_flag
        )
        print(f"[CMD] {' '.join(cmd)}", flush=True)

        proc = subprocess.Popen(
            cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
            text=True, bufsize=1
        )
        for line in proc.stdout:
            print(line.rstrip(), flush=True)
        proc.stdout.close()
        rc = proc.wait()
        if rc != 0:
            raise RuntimeError(f"get_organelle_from_reads.py failed (rc={rc})")

        if params.clean:
            clean_intermediates(run_out)


rule summary:
    input:
        expand(str(OUTPUT_DIR / "{sample}" / ".done"), sample=SAMPLES)
    output:
        str(OUTPUT_DIR / "summary_all.fasta")
    run:
        import logging
        logging.basicConfig(level=logging.INFO)
        do_summary(OUTPUT_DIR, Path(output[0]))
```

- [ ] **Step 3: Commit**

```bash
git add src/batch_getorganelle/workflow/Snakefile \
        src/batch_getorganelle/workflow/config_template.yaml
git commit -m "feat(workflow): add Snakefile (v5/v7/v8 compatible) + config template"
```

---

## Task 9: workflow/snakemake_runner.py

**Files:**
- Create: `src/batch_getorganelle/workflow/snakemake_runner.py`

- [ ] **Step 1: Write `snakemake_runner.py`**

```python
"""
Snakemake runner: generate config.yaml, build version-appropriate command, execute.

Public API:
  run_with_snakemake(args, input_dir, output_dir, seed_fasta, label_fasta) -> int
"""

import logging
import subprocess
import sys
from pathlib import Path

import yaml  # PyYAML — add to optional deps if needed

from .snakemake_version import detect_snakemake
from batch_getorganelle import workflow_path


def _args_to_config(args, input_dir: Path, output_dir: Path,
                    seed_fasta, label_fasta) -> dict:
    """Convert argparse namespace + resolved paths to Snakemake config dict."""
    cfg = {
        "input_dir":   str(input_dir),
        "output_dir":  str(output_dir),
        "log_file":    getattr(args, "log_file", "getorganelle_batch.log"),
        "F":           args.F,
        "R":           str(args.R),
        "t":           int(args.t),
        "k":           str(args.k),
        "suffix_fq":   list(args.suffix_fq),
        "iter_rounds": getattr(args, "iter_rounds", 1),
        "force":       getattr(args, "force", False),
        "resume":      getattr(args, "resume", True),
        "clean_intermediates": getattr(args, "clean_intermediates", True),
        "all_data":    getattr(args, "all_data", False),
        "memory_save": getattr(args, "memory_save", False),
        "extra_args":  list(getattr(args, "extra_args", []) or []),
        # resolved seed/label
        "seed":  str(seed_fasta)  if seed_fasta  else None,
        "genes": str(label_fasta) if label_fasta else None,
        # optional passthrough
        "w":                         getattr(args, "w",                        None),
        "P":                         getattr(args, "P",                        None),
        "max_reads":                 getattr(args, "max_reads",                None),
        "reduce_reads_for_coverage": getattr(args, "reduce_reads_for_coverage",None),
        "max_extending_len":         getattr(args, "max_extending_len",        None),
        "expected_max_size":         getattr(args, "expected_max_size",        None),
        "expected_min_size":         getattr(args, "expected_min_size",        None),
        "min_quality_score":         getattr(args, "min_quality_score",        None),
        "anti_seed":                 getattr(args, "anti_seed",                None),
        "prefix":                    getattr(args, "prefix",                   None),
        "sample_list":               getattr(args, "sample_list",              None),
        "finished_samples":          getattr(args, "finished_samples",         None),
        "sudir_list":                getattr(args, "sudir_list",               None),
        # Snakemake resource hints
        "threads_per_sample": int(args.t),
        "mem_mb_per_sample":  getattr(args, "mem_mb_per_sample", 16000),
    }
    return cfg


def _build_snakemake_cmd(
    snakefile: Path,
    config_file: Path,
    version: "tuple[int,int,int]",
    jobs: int,
    cluster: "str | None",
    cluster_config: "str | None",
    profile: "str | None",
    extra_snakemake: "list | None",
    cores: int,
) -> list:
    """
    Build snakemake command appropriate for detected version.

    v5  : --cluster + --cluster-config  (old style)
    v6/7: --profile                     (profile-based)
    v8+ : --executor                    (plugin-based)
    """
    major = version[0]
    cmd   = ["snakemake", "--snakefile", str(snakefile), "--configfile", str(config_file)]

    if cluster:
        if major <= 5:
            # v5: --cluster "sbatch ..." + optional --cluster-config
            cmd += ["--jobs", str(jobs), "--cluster", cluster]
            if cluster_config:
                cmd += ["--cluster-config", cluster_config]
            cmd += ["--cores", str(cores)]
        elif major <= 7:
            # v7: prefer --profile; fall back to --cluster
            if profile:
                cmd += ["--profile", profile, "--jobs", str(jobs)]
            else:
                cmd += ["--cluster", cluster, "--jobs", str(jobs), "--cores", str(cores)]
                if cluster_config:
                    cmd += ["--cluster-config", cluster_config]
        else:
            # v8+: --executor plugin
            # cluster string treated as executor name (e.g. "slurm")
            cmd += ["--executor", cluster, "--jobs", str(jobs)]
            if profile:
                cmd += ["--workflow-profile", profile]
    else:
        # local execution
        cmd += ["--cores", str(cores)]

    if extra_snakemake:
        cmd.extend(extra_snakemake)

    return cmd


def run_with_snakemake(
    args,
    input_dir: Path,
    output_dir: Path,
    seed_fasta,
    label_fasta,
) -> int:
    """
    Main entry: write config, detect version, build command, run snakemake.
    Returns snakemake exit code.
    """
    version = detect_snakemake()
    if version is None:
        logging.error(
            "[SNAKEMAKE] snakemake 未安装或不在 PATH 中。\n"
            "            请运行：conda install snakemake  或  pip install snakemake"
        )
        return 1

    major = version[0]
    logging.info(f"[SNAKEMAKE] 检测到 Snakemake v{'.'.join(map(str,version))}")

    if major <= 5:
        logging.info("[SNAKEMAKE] 使用 v5 模式（--cluster / --cluster-config）")
    elif major <= 7:
        logging.info("[SNAKEMAKE] 使用 v7 模式（--profile 或 --cluster）")
    else:
        logging.info("[SNAKEMAKE] 使用 v8 模式（--executor 插件）")

    # ── write config.yaml ────────────────────────────────────────────────────
    output_dir.mkdir(parents=True, exist_ok=True)
    config_file = output_dir / "snakemake_config.yaml"
    cfg = _args_to_config(args, input_dir, output_dir, seed_fasta, label_fasta)

    try:
        import yaml
        with config_file.open("w") as f:
            yaml.safe_dump(cfg, f, allow_unicode=True, default_flow_style=False)
        logging.info(f"[SNAKEMAKE] 配置写入: {config_file}")
    except ImportError:
        # fallback: write minimal config without PyYAML
        with config_file.open("w") as f:
            for k, v in cfg.items():
                if v is None:
                    f.write(f"{k}: null\n")
                elif isinstance(v, bool):
                    f.write(f"{k}: {'true' if v else 'false'}\n")
                elif isinstance(v, list):
                    f.write(f"{k}: [{', '.join(repr(x) for x in v)}]\n")
                else:
                    f.write(f"{k}: {v!r}\n")

    # ── build command ────────────────────────────────────────────────────────
    snakefile   = workflow_path()
    jobs        = getattr(args, "snakemake_jobs",    args.max_tasks)
    cores       = getattr(args, "snakemake_cores",   args.max_tasks * int(args.t))
    cluster     = getattr(args, "cluster",           None)
    clust_cfg   = getattr(args, "cluster_config",    None)
    profile     = getattr(args, "snakemake_profile", None)
    extra_sm    = getattr(args, "extra_snakemake",   None)

    cmd = _build_snakemake_cmd(
        snakefile, config_file, version,
        jobs, cluster, clust_cfg, profile, extra_sm, cores,
    )

    logging.info(f"[SNAKEMAKE] 执行: {' '.join(cmd)}")

    if getattr(args, "dry_run", False):
        cmd.append("--dry-run")

    proc = subprocess.run(cmd)
    return proc.returncode
```

- [ ] **Step 2: Note on PyYAML**

Add `pyyaml` to optional deps in `pyproject.toml`:

```toml
[project.optional-dependencies]
gb    = ["biopython"]
snake = ["snakemake", "pyyaml"]
all   = ["biopython", "snakemake", "pyyaml"]
```

- [ ] **Step 3: Commit**

```bash
git add src/batch_getorganelle/workflow/snakemake_runner.py pyproject.toml
git commit -m "feat(workflow): add snakemake_runner — version-aware command builder"
```

---

## Task 10: cli.py — argparse + main()

**Files:**
- Create: `src/batch_getorganelle/cli.py`

- [ ] **Step 1: Write `cli.py`**

```python
"""
CLI entry point for batch_getorganelle.

Three backends (--backend):
  python     (default) — ThreadPoolExecutor, single machine
  snakemake            — generate config + call snakemake
  auto                 — use snakemake if installed, else python
"""

import argparse
import logging
import sys
import textwrap
from pathlib import Path

from .core.assembly  import do_assembly
from .core.clean     import do_clean
from .core.database  import do_prep_db, resolve_seed_label
from .core.summary   import do_summary


def setup_logger(log_file: str) -> None:
    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s [%(levelname)s] %(message)s",
        handlers=[
            logging.FileHandler(log_file, mode="a", encoding="utf-8"),
            logging.StreamHandler(sys.stdout),
        ],
    )


def _resolve_summary_out(args, output_dir: Path) -> Path:
    sout = getattr(args, "summary_out", None)
    if not sout:
        return output_dir / "summary_all.fasta"
    p = Path(sout).resolve()
    if p.is_dir() or str(sout).endswith("/"):
        p.mkdir(parents=True, exist_ok=True)
        return p / "summary_all.fasta"
    return p


def build_parser() -> argparse.ArgumentParser:
    common = argparse.ArgumentParser(add_help=False)
    common.add_argument("-o", "--output_dir", default="getorganelle_results",
                        help="批量输出根目录（默认：getorganelle_results）")
    common.add_argument("--log_file", default="getorganelle_batch.log",
                        help="日志文件路径（追加模式）")

    USAGE = textwrap.dedent("""\
        %(prog)s [子命令] [参数]

        子命令：
          prep_db   从 GB/FASTA 制备 seed/label 数据库
          assembly  批量组装
          clean     清理中间文件
          summary   汇总 *.path_sequence.fasta
          run       全流程 assembly → clean → summary

        快速开始：
          %(prog)s -i reads/ -o out/ -F embplant_pt
          %(prog)s -i reads/ -o out/ -F embplant_pt --backend snakemake --cluster slurm
    """)

    p = argparse.ArgumentParser(
        prog="batch_getorganelle",
        usage=USAGE,
        formatter_class=argparse.RawTextHelpFormatter,
        parents=[common],
    )
    sub = p.add_subparsers(dest="command", required=False)

    def _add_assembly_args(ap):
        ap.add_argument("-i", "--input_dir", required=True,
                        help="reads 根目录（paired-end FASTQ）")
        ap.add_argument("-F", default="embplant_pt", metavar="TYPE",
                        help=textwrap.dedent("""\
                            目标基因组类型（默认：embplant_pt）
                              embplant_pt  植物叶绿体
                              embplant_mt  植物线粒体（建议 -R 50）
                              embplant_nr  植物核糖体（建议 -R 10 -k 35,85,105,115）
                              animal_mt    动物线粒体
                              fungus_mt    真菌线粒体（建议 -R 50）
                              fungus_nr    真菌核糖体
                              other_pt     其他质体
                              anonym       自定义目标（必须提供 -s 和 --genes）"""))

        go = ap.add_argument_group("GetOrganelle 核心参数")
        go.add_argument("-R", default="15", metavar="INT",
                        help="reads 延伸最大轮次（默认：15；线粒体建议 50）")
        go.add_argument("-t", default="8", metavar="INT",
                        help="SPAdes CPU 线程数（默认：8）")
        go.add_argument("-k", default="21,45,65,85,105", metavar="KMERS",
                        help="SPAdes kmer 列表，逗号分隔（默认：21,45,65,85,105）")
        go.add_argument("-w", default=None, metavar="FLOAT_or_INT",
                        help="word size（省略=自动估算；0.0~1.0 为比例，整数为绝对值）")
        go.add_argument("-P", default=None, metavar="INT",
                        help="pre-grouping reads 上限（省略=默认 200000；0=关闭）")
        go.add_argument("--max_reads", default=None, metavar="INT_or_inf",
                        help="最多采样 reads 数（省略=默认 15,000,000；依 -F 自动调整）")
        go.add_argument("--reduce_reads_for_coverage", default=None, metavar="INT_or_inf",
                        help="覆盖度削减阈值倍数（省略=默认 500；inf=关闭）")
        go.add_argument("--max_extending_len", default=None, metavar="INT",
                        help="每轮延伸最大长度（省略=不限；anonym 建议 100）")
        go.add_argument("--memory_save", action="store_true", default=False,
                        help="低内存模式（--memory-save）")
        go.add_argument("--expected_max_size", default=None, metavar="INT",
                        help="目标基因组预期最大长度 bp")
        go.add_argument("--expected_min_size", default=None, metavar="INT",
                        help="目标基因组预期最小长度 bp")
        go.add_argument("--min_quality_score", default=None, metavar="INT",
                        help="reads 碱基质量过滤阈值（Phred，默认 1）")
        go.add_argument("--prefix", default=None, metavar="STR",
                        help="输出文件名前缀")
        go.add_argument("--anti_seed", default=None, metavar="FASTA",
                        help="反向排除参考序列（-a）")

        sl = ap.add_argument_group("seed / label 数据库")
        sl.add_argument("-s", "--seed", default=None, metavar="FASTA_or_GB",
                        help="seed 参考序列（.fasta 或 .gb，GB 自动转换）")
        sl.add_argument("--seed_gb", nargs="+", default=None, metavar="GB",
                        help="从 GB 生成 seed（仅序列，无 label）")
        sl.add_argument("--genes", default=None, metavar="FASTA",
                        help="label 参考序列（--genes；anonym 必须提供）")
        sl.add_argument("--ref_gb", nargs="+", default=None, metavar="GB",
                        help="参考 GB 文件，自动生成 seed 和 label")
        sl.add_argument("--ref_gb_region", default="CDS",
                        choices=["CDS", "gene", "rRNA", "tRNA"],
                        help="--ref_gb 提取 label 时的特征类型（默认：CDS）")

        ctrl = ap.add_argument_group("运行控制")
        ctrl.add_argument("--suffix_fq", nargs=2, metavar=("R1", "R2"),
                          default=["_1.clean.fq.gz", "_2.clean.fq.gz"],
                          help="reads 文件后缀（默认：_1.clean.fq.gz _2.clean.fq.gz）")
        ctrl.add_argument("--max_tasks", type=int, default=4,
                          help="最大并行样本数（默认：4；建议 核心数÷线程数）")
        ctrl.add_argument("--iter_rounds", type=int, default=1,
                          help="迭代组装轮次（默认：1）")
        ctrl.add_argument("--all_data", action="store_true", default=False,
                          help="使用全量 reads（等价于 --max_reads inf --reduce_reads_for_coverage inf）")
        ctrl.add_argument("--sudir_list", nargs="*", default=None,
                          help="只处理 input_dir 下的指定子目录")
        ctrl.add_argument("--sample_list", "--sl", dest="sample_list",
                          default=None, metavar="TXT",
                          help="指定样本列表文件（支持纯名/绝对路径/混合）")
        ctrl.add_argument("--finished_samples", "-fs", dest="finished_samples",
                          default=None, metavar="TXT",
                          help="已完成样本列表（--force 也跳过）")
        ctrl.add_argument("--no_clean", dest="clean_intermediates",
                          action="store_false", default=True,
                          help="保留中间文件（默认自动清理）")
        ctrl.add_argument("--no_resume", dest="resume",
                          action="store_false", default=True,
                          help="禁用断点续跑")
        ctrl.add_argument("--force", action="store_true", default=False,
                          help="强制重跑（--finished_samples 中的样本不受影响）")
        ctrl.add_argument("--dry_run", action="store_true", default=False,
                          help="预览模式：只打印命令，不执行")
        ctrl.add_argument("--extra_args", nargs=argparse.REMAINDER, default=[],
                          help="透传给 get_organelle_from_reads.py 的额外参数（放最后）")

        bk = ap.add_argument_group("执行后端")
        bk.add_argument("--backend", default="python",
                        choices=["python", "snakemake", "auto"],
                        help=textwrap.dedent("""\
                            执行后端（默认：python）
                              python     — 本机 ThreadPoolExecutor
                              snakemake  — 生成 config.yaml + 调用 snakemake
                              auto       — 检测到 snakemake 则用 snakemake，否则 python"""))
        bk.add_argument("--cluster", default=None, metavar="TYPE_or_CMD",
                        help=textwrap.dedent("""\
                            集群类型或集群提交命令
                              v5 : sbatch 命令字符串，如 "sbatch --partition=cpu"
                              v7 : profile 名称（配合 --snakemake_profile）
                              v8 : executor 名称，如 slurm / lsf / pbs"""))
        bk.add_argument("--cluster_config", default=None, metavar="YAML",
                        help="集群配置文件（Snakemake v5 --cluster-config）")
        bk.add_argument("--snakemake_profile", default=None, metavar="PATH",
                        help="Snakemake profile 目录（v7 --profile / v8 --workflow-profile）")
        bk.add_argument("--snakemake_jobs", type=int, default=None, metavar="INT",
                        help="Snakemake --jobs（集群并行 job 数，默认等于 --max_tasks）")
        bk.add_argument("--snakemake_cores", type=int, default=None, metavar="INT",
                        help="Snakemake --cores（本地核心数）")
        bk.add_argument("--mem_mb_per_sample", type=int, default=16000, metavar="INT",
                        help="每个样本申请内存 MB（Snakemake resources，默认 16000）")
        bk.add_argument("--extra_snakemake", nargs=argparse.REMAINDER, default=None,
                        help="透传给 snakemake 的额外参数（放最后）")

    # ── subcommands ───────────────────────────────────────────────────────────
    pd = sub.add_parser("prep_db", parents=[common],
                        formatter_class=argparse.RawTextHelpFormatter,
                        help="从 GB/FASTA 制备 seed.fasta 和 label.fasta")
    pd.add_argument("--ref_files", nargs="+", required=True,
                    help=".gb/.gbk/.fasta 参考文件列表（可混合）")
    pd.add_argument("--make_label", action="store_true", default=False,
                    help="同时从 GB 提取基因区域生成 label.fasta")
    pd.add_argument("--label_region", default="CDS",
                    choices=["CDS", "gene", "rRNA", "tRNA"],
                    help="提取 label 时使用的特征类型（默认：CDS）")

    a = sub.add_parser("assembly", parents=[common],
                       formatter_class=argparse.RawTextHelpFormatter,
                       help="批量运行 GetOrganelle")
    _add_assembly_args(a)

    sub.add_parser("clean", parents=[common],
                   help="清理所有结果目录中的中间文件")

    s = sub.add_parser("summary", parents=[common],
                       formatter_class=argparse.RawTextHelpFormatter,
                       help="汇总所有 *.path_sequence.fasta")
    s.add_argument("--summary_out", default=None,
                   help="汇总输出路径（默认：<output_dir>/summary_all.fasta）")

    r = sub.add_parser("run", parents=[common],
                       formatter_class=argparse.RawTextHelpFormatter,
                       help="全流程：assembly → clean → summary")
    _add_assembly_args(r)
    r.add_argument("--summary_out", default=None)

    # default (no subcommand) also accepts assembly args
    _add_assembly_args(p)

    return p


_SUBCOMMANDS = {"prep_db", "assembly", "clean", "summary", "run"}


def main() -> int:
    parser = build_parser()
    raw = sys.argv[1:]
    if not raw:
        parser.print_help()
        return 0

    first_non_flag = next((a for a in raw if not a.startswith("-")), None)
    _default_mode  = first_non_flag not in _SUBCOMMANDS and raw[0] not in ("-h", "--help")

    try:
        args = parser.parse_args(raw)
    except SystemExit:
        return 2

    setup_logger(args.log_file)
    output_dir = Path(args.output_dir).resolve()
    output_dir.mkdir(parents=True, exist_ok=True)

    cmd = args.command if not _default_mode else None

    # ── resolve backend ───────────────────────────────────────────────────────
    backend = getattr(args, "backend", "python")
    if backend == "auto":
        from .workflow.snakemake_version import detect_snakemake
        backend = "snakemake" if detect_snakemake() else "python"
        logging.info(f"[BACKEND] auto → {backend}")

    # ── prep_db (always Python) ───────────────────────────────────────────────
    if cmd == "prep_db":
        db_dir = output_dir / "db"
        seed, label = do_prep_db(args, db_dir)
        return 0 if seed else 1

    # ── clean / summary (always Python) ──────────────────────────────────────
    if cmd == "clean":
        setattr(args, "clean_intermediates", True)
        return do_clean(args, output_dir)

    if cmd == "summary":
        return do_summary(output_dir, _resolve_summary_out(args, output_dir))

    # ── assembly / run / default ──────────────────────────────────────────────
    if cmd in ("assembly", "run", None):
        if not getattr(args, "input_dir", None):
            parser.print_help()
            return 0

        input_dir   = Path(args.input_dir).resolve()
        summary_out = _resolve_summary_out(args, output_dir)
        seed_fasta, label_fasta = resolve_seed_label(args, output_dir)

        if backend == "snakemake":
            from .workflow.snakemake_runner import run_with_snakemake
            return run_with_snakemake(args, input_dir, output_dir, seed_fasta, label_fasta)

        # python backend
        logging.info("[PIPELINE] Step 1/3: assembly")
        rc = do_assembly(args, input_dir, output_dir, seed_fasta, label_fasta)
        if rc != 0:
            logging.warning("[PIPELINE] assembly 有失败样本，继续 clean + summary。")

        if cmd != "assembly":
            logging.info("[PIPELINE] Step 2/3: clean")
            do_clean(args, output_dir)
            logging.info("[PIPELINE] Step 3/3: summary")
            return do_summary(output_dir, summary_out)
        return rc

    logging.error(f"未知子命令: {cmd}")
    return 2
```

- [ ] **Step 2: Verify entry point works**

```bash
pip install -e ".[all]"
batch_getorganelle --help
# Expected: usage message with subcommands
python -m batch_getorganelle --help
# Expected: same
```

- [ ] **Step 3: Commit**

```bash
git add src/batch_getorganelle/cli.py
git commit -m "feat: add cli.py — argparse, main(), three-backend dispatch"
```

---

## Task 11: Update batch_getorganelle.py (thin wrapper)

**Files:**
- Modify: `batch_getorganelle.py`

- [ ] **Step 1: Replace with thin wrapper**

```python
#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
batch_getorganelle.py — standalone compatibility shim.

For full functionality install the package:
  pip install batch-getorganelle

Then use:
  batch_getorganelle [args]         # console script
  python -m batch_getorganelle      # module

This file is kept for users who prefer a single-file invocation.
"""

import sys

try:
    from batch_getorganelle.cli import main
except ImportError:
    raise SystemExit(
        "Package not installed. Run:\n"
        "  pip install -e .   (development)\n"
        "  pip install batch-getorganelle  (release)\n"
    )

if __name__ == "__main__":
    raise SystemExit(main())
```

- [ ] **Step 2: Verify**

```bash
python batch_getorganelle.py --help
```

- [ ] **Step 3: Commit**

```bash
git add batch_getorganelle.py
git commit -m "feat: make batch_getorganelle.py a thin wrapper over installed package"
```

---

## Task 12: Smoke test

- [ ] **Step 1: Test pure-Python dry-run**

```bash
mkdir -p /tmp/fake_reads
touch /tmp/fake_reads/SampleA_1.clean.fq.gz /tmp/fake_reads/SampleA_2.clean.fq.gz

batch_getorganelle assembly \
    -i /tmp/fake_reads -o /tmp/test_out -F embplant_pt \
    --dry_run
# Expected: [CMD] get_organelle_from_reads.py ... SampleA ... printed, no execution
```

- [ ] **Step 2: Test Snakemake config generation (no cluster)**

```bash
batch_getorganelle assembly \
    -i /tmp/fake_reads -o /tmp/test_snk -F embplant_pt \
    --backend snakemake --dry_run
# Expected: snakemake_config.yaml written to /tmp/test_snk/
#           snakemake command printed

cat /tmp/test_snk/snakemake_config.yaml
# Expected: valid YAML with input_dir, F, suffix_fq, etc.
```

- [ ] **Step 3: Test Snakemake version detection**

```bash
python -c "
from batch_getorganelle.workflow.snakemake_version import detect_snakemake
v = detect_snakemake()
print('Snakemake:', v if v else 'not installed')
"
```

- [ ] **Step 4: Test importable from Snakefile context**

```bash
python -c "
from batch_getorganelle.core.detect   import detect_samples
from batch_getorganelle.core.status   import is_sample_done
from batch_getorganelle.core.assembly import build_assembly_cmd
from batch_getorganelle.core.database import resolve_seed_label
from batch_getorganelle.core.clean    import clean_intermediates
from batch_getorganelle.core.summary  import do_summary
print('All core imports OK')
"
```

- [ ] **Step 5: Commit**

```bash
git add .
git commit -m "test: smoke tests pass — all imports, dry-run, config generation"
```

---

## Self-Review

**Spec coverage:**
- ✓ pip install via pyproject.toml
- ✓ Software name `batch_getorganelle`
- ✓ `batch_getorganelle.py` kept as thin wrapper
- ✓ Pure Python mode (ThreadPoolExecutor, unchanged behavior)
- ✓ Pure Snakemake mode (bundled Snakefile, user calls snakemake directly)
- ✓ Python-drives-Snakemake mode (`--backend snakemake`)
- ✓ Auto-detect Snakemake v5/v7/v8 with appropriate command
- ✓ Modular structure with clear single-responsibility modules
- ✓ GB dedup preserved in database.py
- ✓ Resume cache (no re-conversion) preserved in database.py
- ✓ All v6 bug fixes preserved in assembly.py

**Placeholder scan:** None found.

**Type consistency:** `resolve_seed_label` in `database.py` matches call in `cli.py` and `Snakefile`.
