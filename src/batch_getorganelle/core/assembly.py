"""
Assembly execution: single-sample runner and batch dispatcher.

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

from .database import cat_fastas
from .detect import (
    detect_samples,
    parse_finished_samples,
    parse_sample_list,
    parse_subdir_list,
)
from .status import is_sample_done, is_sample_incomplete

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
    """
    Build the get_organelle_from_reads.py command list.
    Only appends optional flags when they are explicitly set (not None/False).
    """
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

    # optional single-value flags
    _OPT = [
        ("w",                         "-w"),
        ("P",                         "-P"),
        ("max_reads",                 "--max-reads"),
        ("reduce_reads_for_coverage", "--reduce-reads-for-coverage"),
        ("max_extending_len",         "--max-extending-len"),
        ("expected_max_size",         "--expected-max-size"),
        ("expected_min_size",         "--expected-min-size"),
        ("min_quality_score",         "--min-quality-score"),
        ("anti_seed",                 "-a"),
        ("prefix",                    "--prefix"),
    ]
    for attr, flag in _OPT:
        val = getattr(args, attr, None)
        if val is not None:
            cmd += [flag, str(val)]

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
    Run GetOrganelle for one sample (with optional multi-round iteration).
    Returns STATUS_OK, STATUS_SKIP, or STATUS_FAILED.

    Design invariants:
      - done/resume checks happen BEFORE mkdir         (Bug Fix 3)
      - Popen streaming avoids pipe-buffer deadlock    (Bug Fix 2)
      - --continue appended when run_out is incomplete (Bug Fix 5)
      - rc=0 with no path_sequence.fasta logged as INCOMPLETE, not FAILED
    """
    n_rounds         = getattr(args, "iter_rounds", 1)
    force            = getattr(args, "force", False)
    dry_run          = getattr(args, "dry_run", False)
    stop_at_circular = getattr(args, "stop_at_circular", True)
    tag         = f"{group}/{sample}" if group not in ("", ".", None) else sample
    group_base  = output_dir if group in ("", ".", None) else (output_dir / group)
    sample_base = group_base / sample

    current_seed  = initial_seed
    current_label = initial_label

    for rnd in range(n_rounds):
        run_out     = sample_base if n_rounds == 1 else (sample_base / f"iter_{rnd}")
        round_label = f"轮 {rnd + 1}/{n_rounds} " if n_rounds > 1 else ""

        # ── done check (before mkdir) ─────────────────────────────────────────
        if not force and is_sample_done(run_out):
            logging.info(
                f"[SKIP] {tag} {round_label}已完成，跳过。（--force 强制重跑）"
            )
            if rnd < n_rounds - 1:
                fastas = _list_result_fastas(run_out)
                if fastas:
                    sample_base.mkdir(parents=True, exist_ok=True)
                    next_seed = sample_base / f"iter_{rnd}_seed.fasta"
                    cat_fastas(fastas, next_seed)
                    current_seed = next_seed
            continue

        # ── resume check (before mkdir) ───────────────────────────────────────
        resume_flag = (
            getattr(args, "resume", True) and is_sample_incomplete(run_out)
        )
        if resume_flag:
            logging.info(
                f"[RESUME] {tag} {round_label}检测到未完成的运行，追加 --continue"
            )
        else:
            logging.info(f"[RUN] {tag} {round_label}全新任务，直接启动")

        cmd = build_assembly_cmd(
            fq1, fq2, run_out, args,
            current_seed, current_label, resume=resume_flag,
        )
        logging.info(f"[CMD] {' '.join(cmd)}")

        if dry_run:
            logging.info("[DRY_RUN] 跳过实际执行（--dry_run 模式）")
            continue

        # iter mode: pre-create parent dir (GetOrganelle creates run_out itself)
        if n_rounds > 1:
            sample_base.mkdir(parents=True, exist_ok=True)

        # ── Popen streaming (avoids pipe-buffer deadlock) ─────────────────────
        try:
            proc = subprocess.Popen(
                cmd,
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                text=True,
                bufsize=1,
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
            # rc=0 but no path_sequence.fasta → incomplete graph, not a failure
            logging.warning(
                f"[INCOMPLETE] {tag} {round_label}"
                "rc=0 但未找到 *.path_sequence.fasta\n"
                "  → 组装图可能不完整（incomplete/broken graph），"
                "请用 Bandage 检查 *.fastg"
            )

        if getattr(args, "clean_intermediates", True):
            from .clean import clean_intermediates
            clean_intermediates(run_out)

        # ── circular early-stop ───────────────────────────────────────────────
        if stop_at_circular and rnd < n_rounds - 1 and _is_result_circular(run_out):
            logging.info(
                f"[ITER] {tag} 轮 {rnd + 1} 获得环形结果，停止后续迭代。"
                "（--no_stop_at_circular 可强制继续）"
            )
            break

        if rnd < n_rounds - 1:
            fastas = _list_result_fastas(run_out)
            if not fastas:
                logging.warning(f"[ITER] {tag} 轮 {rnd} 无结果 fasta，停止迭代。")
                break
            next_seed = sample_base / f"iter_{rnd}_seed.fasta"
            if not cat_fastas(fastas, next_seed):
                logging.error(f"[ITER] {tag} 合并 fasta 失败，停止迭代。")
                break
            logging.info(
                f"[ITER] {tag}: 合并 {len(fastas)} 个 fasta → 轮 {rnd+1} seed"
            )
            current_seed = next_seed

    return STATUS_OK


def do_assembly(
    args,
    input_dir: Path,
    output_dir: Path,
    seed_fasta: "Path | None" = None,
    label_fasta: "Path | None" = None,
) -> int:
    """
    Batch assembly dispatcher.
    Returns 0 on success (or all-skipped), 1 if any sample failed.
    """
    if not getattr(args, "dry_run", False):
        if not shutil.which("get_organelle_from_reads.py"):
            logging.error(
                "[ASSEMBLY] ✗ 未找到 get_organelle_from_reads.py\n"
                "             请确认 GetOrganelle 已安装并激活正确 conda 环境。"
            )
            return 1

    try:
        suffix_pairs = parse_suffix_pairs(getattr(args, "suffix_fq", None))
    except ValueError as e:
        logging.error(str(e))
        return 1
    logging.info(
        f"[SUFFIX] 使用 {len(suffix_pairs)} 个 pair: "
        + " | ".join(f"{r1}+{r2}" for r1, r2 in suffix_pairs)
    )
    subdirs  = parse_subdir_list(getattr(args, "sudir_list", None), input_dir)
    sl_path  = getattr(args, "sample_list", None)
    fs_path  = getattr(args, "finished_samples", None)

    # ── parse sample_list ─────────────────────────────────────────────────────
    sl_resolved, sl_names = {}, []
    if sl_path:
        sl_txt = Path(sl_path)
        if not sl_txt.is_file():
            logging.error(f"[SAMPLE_LIST] ✗ 文件不存在: {sl_txt}")
            return 1
        sl_resolved, sl_names = parse_sample_list(
            sl_txt, suffix_pairs, input_dir
        )
        logging.info(
            f"[SAMPLE_LIST] 解析完成: "
            f"纯样本名 {len(sl_names)} 个，绝对路径 {len(sl_resolved)} 个"
        )

    # ── parse finished_samples ────────────────────────────────────────────────
    finished_set: set = set()
    if fs_path:
        fs_txt = Path(fs_path)
        if not fs_txt.is_file():
            logging.error(f"[FINISHED_SAMPLES] ✗ 文件不存在: {fs_txt}")
            return 1
        finished_set = parse_finished_samples(fs_txt)
        logging.info(
            f"[FINISHED_SAMPLES] 已加载 {len(finished_set)} 个已完成样本"
            "（即使 --force 也跳过）"
        )

    # ── validate input_dir ────────────────────────────────────────────────────
    need_input_dir = (sl_path is None) or bool(sl_names) or bool(subdirs)
    if need_input_dir and not input_dir.exists():
        logging.error(f"[ASSEMBLY] ✗ input_dir 不存在: {input_dir}")
        return 1

    # ── build task list ───────────────────────────────────────────────────────
    tasks = _build_task_list(
        args, input_dir, sl_path, sl_resolved, sl_names,
        subdirs, r1_suffix, r2_suffix,
    )

    # [Bug Fix 6] check empty BEFORE filtering finished_samples
    if not tasks:
        _log_no_tasks_error(args, sl_path, input_dir, r1_suffix, r2_suffix)
        return 1

    # ── filter finished_samples (highest priority, beats --force) ────────────
    finished_skipped, tasks = _filter_finished(tasks, finished_set)

    # ── pre-check done status ─────────────────────────────────────────────────
    tasks_to_run, tasks_skipped = _filter_done(tasks, args, output_dir)

    total = len(tasks) + len(finished_skipped)
    logging.info(
        f"[ASSEMBLY] 发现 {total} 个样本"
        f"（R1={r1_suffix}  R2={r2_suffix}）\n"
        f"           待运行: {len(tasks_to_run)}  "
        f"已完成跳过: {len(tasks_skipped)}  "
        f"已完成样本跳过: {len(finished_skipped)}  "
        f"并行: {args.max_tasks}  迭代: {getattr(args,'iter_rounds',1)}"
        + ("  [DRY_RUN]" if getattr(args, "dry_run", False) else "")
        + ("  [FORCE]"   if getattr(args, "force",   False) else "")
    )

    # pre-populate results with skipped entries
    results = {STATUS_OK: [], STATUS_SKIP: [], STATUS_FAILED: []}
    for tag in finished_skipped:
        results[STATUS_SKIP].append(tag)
    for g, s in tasks_skipped:
        results[STATUS_SKIP].append(f"{g}/{s}" if g not in ("", ".", None) else s)

    if not tasks_to_run:
        logging.info("[ASSEMBLY] 所有样本均已完成。（使用 --force 强制重跑）")
        _print_summary_table(results)
        return 0

    # ── parallel execution ────────────────────────────────────────────────────
    with ThreadPoolExecutor(max_workers=args.max_tasks) as pool:
        futures = {
            pool.submit(
                run_sample, g, s, fq1, fq2, args,
                output_dir, seed_fasta, label_fasta,
            ): (g, s)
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

def _is_result_circular(result_dir: Path) -> bool:
    """
    Return True if any *.path_sequence.fasta in result_dir contains a
    sequence header with the word "circular" (case-insensitive).
    GetOrganelle writes headers like:
      >... topology:circular ...
    """
    for fasta in result_dir.glob("*.path_sequence.fasta"):
        try:
            with fasta.open("r", errors="ignore") as fh:
                for line in fh:
                    if line.startswith(">") and "circular" in line.lower():
                        return True
        except OSError:
            pass
    return False


def _list_result_fastas(result_dir: Path) -> list:
    """Return *.path_sequence.fasta from result_dir, or other FASTA if none."""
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


def _build_task_list(
    args, input_dir, sl_path, sl_resolved, sl_names, subdirs, r1_suffix, r2_suffix
):
    tasks = []
    if sl_path:
        if sl_names:
            name_set = set(sl_names)
            scan_dirs = (
                [(sd, input_dir / sd) for sd in subdirs]
                if subdirs
                else [(".", input_dir)]
            )
            for gname, sd_path in scan_dirs:
                if not sd_path.is_dir():
                    logging.warning(f"[SKIP] 子目录不存在: {sd_path}")
                    continue
                for spl, (fq1, fq2) in detect_samples(
                    sd_path, r1_suffix, r2_suffix
                ).items():
                    if spl in name_set:
                        tasks.append((gname, spl, fq1, fq2))
            found = {s for _, s, _, _ in tasks}
            for name in sl_names:
                if name not in found:
                    logging.warning(
                        f"[SAMPLE_LIST] 样本名 '{name}' 在 input_dir 中未找到 reads"
                    )
        for spl, (fq1, fq2) in sl_resolved.items():
            tasks.append((".", spl, fq1, fq2))
    else:
        scan_dirs = (
            [(sd, input_dir / sd) for sd in subdirs]
            if subdirs
            else [(".", input_dir)]
        )
        for gname, sd_path in scan_dirs:
            if not sd_path.is_dir():
                logging.warning(f"[SKIP] 子目录不存在: {sd_path}")
                continue
            for spl, (fq1, fq2) in detect_samples(
                sd_path, r1_suffix, r2_suffix
            ).items():
                tasks.append((gname, spl, fq1, fq2))
    return tasks


def _filter_finished(tasks, finished_set):
    """Remove finished_samples entries; return (skipped_tags, remaining_tasks)."""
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
        logging.info(
            f"[FINISHED_SAMPLES] 已完成样本共跳过 {len(skipped)} 个"
        )
    return skipped, kept


def _filter_done(tasks, args, output_dir):
    """Split tasks into (to_run, already_done) based on is_sample_done check."""
    n_rounds = getattr(args, "iter_rounds", 1)
    force    = getattr(args, "force", False)

    def _run_out(g, s):
        base = output_dir if g in ("", ".", None) else (output_dir / g)
        return (base / s) if n_rounds == 1 else (base / s / "iter_0")

    to_run, skipped = [], []
    for (g, s, fq1, fq2) in tasks:
        if not force and is_sample_done(_run_out(g, s)):
            tag = f"{g}/{s}" if g not in ("", ".", None) else s
            logging.info(f"[SKIP] {tag}（已完成）")
            skipped.append((g, s))
        else:
            to_run.append((g, s, fq1, fq2))
    return to_run, skipped


def _log_no_tasks_error(args, sl_path, input_dir, r1_suffix, r2_suffix):
    if sl_path:
        logging.error(
            f"[ASSEMBLY] ✗ sample_list 中未找到任何有效的 paired-end 样本\n"
            f"    --sample_list = {sl_path}\n"
            f"    --input_dir   = {input_dir}\n"
            f"    R1 后缀       = {r1_suffix}  R2 后缀 = {r2_suffix}"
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
            f"    目录内文件（前20）: {actual}\n"
            "    ✎ 请检查 --suffix_fq 是否与实际文件名一致"
        )


def _print_summary_table(results: dict) -> None:
    ok     = results.get(STATUS_OK,     [])
    skip   = results.get(STATUS_SKIP,   [])
    failed = results.get(STATUS_FAILED, [])
    total  = len(ok) + len(skip) + len(failed)
    sep    = "─" * 52
    logging.info(f"\n{sep}\n  组装汇总（共 {total} 个样本）\n{sep}")
    logging.info(
        f"  ✓ 成功   : {len(ok)}\n"
        f"  ⊘ 跳过   : {len(skip)}\n"
        f"  ✗ 失败   : {len(failed)}"
    )
    if failed:
        logging.info("  失败样本: " + ", ".join(failed))
    logging.info(sep)
