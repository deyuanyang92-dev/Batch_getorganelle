"""
Result summarization: merge all *.path_sequence.fasta with topology labels,
and generate per-sample QC table from GetOrganelle log files.

Public API:
  list_result_fastas(result_dir: Path) -> list[Path]
  do_summary(output_dir: Path, summary_out: Path) -> int
  do_qc_summary(output_dir: Path, qc_out: Path) -> int
"""

import csv
import logging
import os
import shutil
import subprocess
from pathlib import Path

from .clean import find_result_dirs


def list_result_fastas(result_dir: Path) -> list:
    """
    Return *.path_sequence.fasta files from result_dir.
    Falls back to *.fasta / *.fa / *.fna if none found.
    Deduplicates by resolved path.
    """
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
    """
    Infer sequence topology from FASTA header keywords.
    Returns 'circular' or 'linear' (default).
    """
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


def _write_renamed(
    src: Path, out_fh, base: str, seq_offset: int, topology: str
) -> int:
    """
    Copy src FASTA into out_fh, renaming each sequence header to
    '{base}' (first seq) or '{base}_{n}' (subsequent), appending
    'topology={topology}'.
    Returns the number of sequences written.
    """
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
    """
    Summary subcommand: scan output_dir for all result directories,
    merge their FASTA files into summary_out with renamed headers and
    topology annotations.
    """
    result_dirs = find_result_dirs(output_dir)
    logging.info(
        f"[SUMMARY] 扫描: {output_dir}  结果目录: {len(result_dirs)}"
    )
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
            # strip iter_N path components for the sample label
            sample_parts = [p for p in rel_parts if not p.startswith("iter_")]
            base = "_".join(sample_parts) if sample_parts else d.name

            fastas = list_result_fastas(d)
            if not fastas:
                logging.info(f"[SUMMARY] 跳过（无 fasta）: {d}")
                continue
            seq_offset = 0
            for fa in fastas:
                topo    = _read_topology(fa)
                written = _write_renamed(
                    fa, out, base=base,
                    seq_offset=seq_offset, topology=topo,
                )
                seq_offset += written
                n_seqs     += written
                n_files    += 1
                logging.info(
                    f"[SUMMARY]  + {base}（{topo}，{written} 条）← {fa.name}"
                )

    logging.info(
        f"[SUMMARY] {n_files} 个 fasta / {n_seqs} 条序列 → {summary_out}"
    )
    return 0


# ── QC summary ────────────────────────────────────────────────────────────────

def _find_go_dirs(output_dir: Path) -> list:
    """
    Walk output_dir and collect every directory that contains at least one
    *get_org.log.txt file (i.e. a completed GetOrganelle run lives there).

    Layout handled:
      single-round : output_dir/sample/              → [output_dir/sample]
      multi-round  : output_dir/sample/iter_0/       → [iter_0, iter_1, …]
                     output_dir/sample/iter_1/
    """
    seen, dirs = set(), []
    for log_file in sorted(output_dir.rglob("*get_org.log.txt")):
        d = log_file.parent
        key = str(d.resolve())
        if key not in seen:
            seen.add(key)
            dirs.append(d)
    return dirs


def _round_label(go_dir: Path, output_dir: Path) -> str:
    """
    Return a human-readable round label for go_dir.
      single-round  → "single"
      multi-round   → "iter_0", "iter_1", …
    """
    try:
        parts = go_dir.relative_to(output_dir).parts
    except ValueError:
        parts = (go_dir.name,)
    iter_parts = [p for p in parts if p.startswith("iter_")]
    return iter_parts[-1] if iter_parts else "single"


def _qc_via_loginfo(go_dirs: list, output_dir: Path, qc_out: Path) -> int:
    """
    Generate QC TSV using GetOrganelleLib.LogInfo directly.
    Adds a leading 'round' column to distinguish iteration rounds.
    """
    from GetOrganelleLib.pipe_control_func import LogInfo  # type: ignore

    # (dir, prefix) pairs — one row per prefix per dir
    pairs = []
    for d in go_dirs:
        try:
            entries = os.listdir(d)
        except OSError:
            continue
        for fname in entries:
            if fname.endswith("get_org.log.txt"):
                prefix = fname[: -len("get_org.log.txt")]
                pairs.append((d, prefix))

    if not pairs:
        logging.warning("[QC] 未找到有效 get_org.log.txt，跳过")
        return 0

    first_info = LogInfo(sample_out_dir=str(pairs[0][0]), prefix=pairs[0][1])
    header = ["round"] + list(first_info.header)

    qc_out.parent.mkdir(parents=True, exist_ok=True)
    with qc_out.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(
            fh, fieldnames=header, delimiter="\t", extrasaction="ignore"
        )
        writer.writeheader()
        for d, pfx in pairs:
            row = LogInfo(sample_out_dir=str(d), prefix=pfx).__dict__.copy()
            row["round"] = _round_label(d, output_dir)
            writer.writerow(row)

    logging.info(f"[QC] QC 表格 → {qc_out}（{len(pairs)} 条记录）")
    return 0


def _qc_via_subprocess(go_dirs: list, qc_out: Path) -> int:
    """
    Fallback: call summary_get_organelle_output.py as a subprocess.
    Note: the external script does not add a 'round' column.
    """
    script = shutil.which("summary_get_organelle_output.py")
    if not script:
        logging.warning(
            "[QC] 未找到 summary_get_organelle_output.py，跳过 QC 汇总\n"
            "     请确认 GetOrganelle 已安装并激活对应 conda 环境"
        )
        return 0

    cmd = [script] + [str(d) for d in go_dirs] + ["-o", str(qc_out)]
    logging.info(f"[QC] 调用外部脚本: {' '.join(cmd)}")
    proc = subprocess.run(
        cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True
    )
    if proc.stdout:
        for line in proc.stdout.splitlines():
            logging.info(f"  {line}")
    if proc.returncode != 0:
        logging.error("[QC] summary_get_organelle_output.py 执行失败")
        return 1

    logging.info(f"[QC] QC 表格 → {qc_out}（外部脚本）")
    return 0


def do_qc_summary(output_dir: Path, qc_out: Path) -> int:
    """
    Generate a per-sample QC TSV by parsing *get_org.log.txt files.

    Strategy (automatic fallback):
      1. Import GetOrganelleLib.LogInfo directly → full 45-field table + 'round'
      2. Call summary_get_organelle_output.py subprocess → standard table
      3. Neither available → log warning and return 0 (non-fatal)

    Multi-round iteration is handled automatically: each iter_N directory
    produces its own row, identified by the 'round' column.

    Returns 0 on success or soft-skip; 1 only on hard subprocess failure.
    """
    go_dirs = _find_go_dirs(output_dir)
    if not go_dirs:
        logging.warning(
            "[QC] 未找到任何 get_org.log.txt，跳过 QC 汇总\n"
            "     （需先完成组装，或检查 output_dir 是否正确）"
        )
        return 0

    logging.info(
        f"[QC] 发现 {len(go_dirs)} 个 GetOrganelle 结果目录，生成 QC 表格…"
    )

    # ── strategy 1: direct LogInfo import ────────────────────────────────────
    try:
        return _qc_via_loginfo(go_dirs, output_dir, qc_out)
    except ImportError:
        logging.warning(
            "[QC] GetOrganelleLib 不可导入（非 GetOrganelle conda 环境？）\n"
            "     尝试调用外部脚本 summary_get_organelle_output.py…"
        )

    # ── strategy 2: subprocess fallback ──────────────────────────────────────
    return _qc_via_subprocess(go_dirs, qc_out)
