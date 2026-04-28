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
    Convert a list of GenBank files to a single FASTA file.

    Dual deduplication:
      1. By accession ID (record.id) — skips exact duplicate submissions
      2. By sequence MD5 hash — skips same genome submitted under different
         accession numbers (common with NCBI re-uploads)
    """
    try:
        from Bio import SeqIO
    except ImportError:
        logging.error(
            "[DB] 未安装 biopython。请运行：conda install biopython"
        )
        return False

    records: list = []
    seen_ids: set = set()
    seen_seqs: set = set()
    dup_id = dup_seq = 0

    for gb in gb_files:
        try:
            for rec in SeqIO.parse(str(gb), "genbank"):
                # dedup 1: by accession ID
                if rec.id in seen_ids:
                    logging.warning(
                        f"[DB] 重复 accession '{rec.id}'，跳过（来自 {gb.name}）"
                    )
                    dup_id += 1
                    continue
                # dedup 2: by sequence MD5
                seq_hash = hashlib.md5(
                    str(rec.seq).upper().encode()
                ).hexdigest()
                if seq_hash in seen_seqs:
                    logging.warning(
                        f"[DB] 序列内容重复（accession: {rec.id}），跳过（来自 {gb.name}）\n"
                        "     ✎ 常见于同一基因组多次提交 NCBI（不同号但相同序列）"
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
        logging.info(
            f"[DB] 去重完成：跳过重复 ID {dup_id} 条，重复序列 {dup_seq} 条"
        )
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
    """Concatenate multiple FASTA files into one, ensuring trailing newlines."""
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
    """
    Extract gene/CDS/rRNA/tRNA regions from GB files using
    get_annotated_regions_from_gb.py (bundled with GetOrganelle).
    Returns path to the produced gene.fasta, or None on failure.
    """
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
    proc = subprocess.run(
        cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True
    )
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
    """
    prep_db subcommand: build seed.fasta and optional label.fasta
    from a mix of GB and FASTA reference files.
    """
    db_dir.mkdir(parents=True, exist_ok=True)
    input_files = [Path(f).resolve() for f in args.ref_files]
    if not input_files:
        logging.error("[PREP_DB] 未指定参考文件（--ref_files）。")
        return None, None

    gb_files = [f for f in input_files if f.suffix.lower() in (".gb", ".gbk", ".genbank")]
    fa_files = [f for f in input_files if f.suffix.lower() in (".fasta", ".fa", ".fna", ".fas")]
    unknown  = [f for f in input_files if f not in gb_files and f not in fa_files]
    if unknown:
        logging.warning(
            f"[PREP_DB] 后缀未识别，当作 fasta: {[x.name for x in unknown]}"
        )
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
    Auto-prepare seed/label FASTA files from GB references for the assembly
    subcommand. Reuses existing files on resume to avoid re-conversion.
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
            label_src = extract_label_from_gb(
                ref_gb_paths, label_out_dir, region_type
            )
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
    Resolve seed/label paths following the priority chain (high → low):
      seed : -s/--seed  >  --ref_gb  >  omit (built-in DB)
      label: --genes    >  --ref_gb  >  omit (built-in DB)

    -s/--seed accepts one or more FASTA / GB files (mixed):
      • Single FASTA  → used directly
      • Single GB     → auto-converted to FASTA (cached)
      • Multiple files (any mix of FASTA + GB) → merged into one seed FASTA
    All conversions and merges are cached: re-running reuses existing files.
    """
    seed_raw    = getattr(args, "seed", None)   # list[str] or None
    label_fasta = Path(args.genes).resolve() if getattr(args, "genes", None) else None

    # ── -s / --seed: one or more FASTA / GB files ─────────────────────────────
    seed_fasta = None
    if seed_raw:
        seed_files = [Path(f).resolve() for f in seed_raw]
        for f in seed_files:
            if not f.exists():
                logging.error(f"[SEED] ✗ 文件不存在: {f}")
                sys.exit(1)

        gb_files = [f for f in seed_files
                    if f.suffix.lower() in (".gb", ".gbk", ".genbank")]
        fa_files = [f for f in seed_files if f not in gb_files]

        db_dir = output_dir / "db"
        db_dir.mkdir(parents=True, exist_ok=True)

        if gb_files:
            # convert GB files → FASTA (with dedup), cached
            gb_converted = db_dir / "seed_s_from_gb.fasta"
            if gb_converted.exists() and gb_converted.stat().st_size > 0:
                logging.info(f"[SEED] 复用已有 GB 转换文件: {gb_converted}")
            else:
                logging.info(
                    f"[SEED] 检测到 {len(gb_files)} 个 GB 文件，转换为 fasta…"
                )
                if not gb_to_fasta_biopython(gb_files, gb_converted):
                    logging.error("[SEED] ✗ GB → fasta 失败")
                    sys.exit(1)
            fa_files = [gb_converted] + fa_files

        if len(fa_files) == 1:
            seed_fasta = fa_files[0]
        else:
            # merge multiple FASTA files → one seed (cached)
            merged = db_dir / "seed_s_merged.fasta"
            if merged.exists() and merged.stat().st_size > 0:
                logging.info(f"[SEED] 复用已有合并 seed: {merged}")
            else:
                logging.info(f"[SEED] 合并 {len(fa_files)} 个文件 → {merged}")
                if not cat_fastas(fa_files, merged):
                    logging.error("[SEED] ✗ 合并 seed 失败")
                    sys.exit(1)
            seed_fasta = merged

        logging.info(f"[SEED] 使用 seed: {seed_fasta}")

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

    # ── anonym mode warning ───────────────────────────────────────────────────
    if getattr(args, "F", "") == "anonym":
        missing = []
        if not seed_fasta:
            missing.append("seed（-s / --ref_gb）")
        if not label_fasta:
            missing.append("label（--genes / --ref_gb）")
        if missing:
            logging.warning(
                f"[ASSEMBLY] -F anonym 必须同时提供 {' 和 '.join(missing)}。\n"
                "           低拷贝 loci 还建议：--max_extending_len 100 -P 0"
            )

    return seed_fasta, label_fasta
