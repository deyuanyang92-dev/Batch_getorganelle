"""
CLI entry point for batch_getorganelle.

Three execution backends (--backend):
  python     (default) — ThreadPoolExecutor, single machine
  snakemake            — generate config.yaml + call snakemake (auto version-aware)
  auto                 — use snakemake if installed, else python

Subcommands:
  prep_db    build seed/label database from GB/FASTA reference files
  assembly   batch organelle assembly
  clean      remove intermediate files
  summary    merge all *.path_sequence.fasta
  run        full pipeline: assembly → clean → summary
"""

import argparse
import logging
import sys
import textwrap
from pathlib import Path

from .core.assembly import do_assembly
from .core.clean    import do_clean
from .core.database import do_prep_db, resolve_seed_label
from .core.summary  import do_qc_summary, do_summary


# ── logging ───────────────────────────────────────────────────────────────────

def setup_logger(log_file: str) -> None:
    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s [%(levelname)s] %(message)s",
        handlers=[
            logging.FileHandler(log_file, mode="a", encoding="utf-8"),
            logging.StreamHandler(sys.stdout),
        ],
    )


# ── helpers ───────────────────────────────────────────────────────────────────

def _resolve_summary_out(args, output_dir: Path) -> Path:
    sout = getattr(args, "summary_out", None)
    if not sout:
        return output_dir / "summary_all.fasta"
    p = Path(sout).resolve()
    if p.is_dir() or str(sout).endswith("/"):
        p.mkdir(parents=True, exist_ok=True)
        return p / "summary_all.fasta"
    return p


# ── argument parser ───────────────────────────────────────────────────────────

def build_parser() -> argparse.ArgumentParser:
    common = argparse.ArgumentParser(add_help=False)
    common.add_argument(
        "-o", "--output_dir", default="getorganelle_results",
        help="批量输出根目录（默认：getorganelle_results）",
    )
    common.add_argument(
        "--log_file", default="getorganelle_batch.log",
        help="日志文件路径（追加模式，默认：getorganelle_batch.log）",
    )

    USAGE = textwrap.dedent("""\
        %(prog)s [子命令] [参数]

        子命令（省略时自动执行全流程）：
          prep_db   从 GB/FASTA 制备 seed.fasta / label.fasta
          assembly  批量组装（支持迭代、并行、续跑）
          clean     清理中间文件
          summary   汇总 *.path_sequence.fasta
          run       全流程 assembly → clean → summary

        快速开始（Python 后端）：
          %(prog)s -i reads/ -o out/ -F embplant_pt

        Snakemake 后端（自动版本检测）：
          %(prog)s -i reads/ -o out/ -F embplant_pt \\
              --backend snakemake --cluster slurm --snakemake_jobs 200

        Wiki：https://github.com/Kinggerm/GetOrganelle/wiki
    """)

    p = argparse.ArgumentParser(
        prog="batch_getorganelle",
        usage=USAGE,
        formatter_class=argparse.RawTextHelpFormatter,
        parents=[common],
    )
    sub = p.add_subparsers(dest="command", required=False)

    # ── shared assembly argument block ────────────────────────────────────────
    def _add_assembly_args(ap, require_input=True):
        # require_input=False on the main parser: subcommands handle their own -i
        ap.add_argument(
            "-i", "--input_dir", required=require_input,
            help="reads 根目录（包含 paired-end FASTQ 文件）",
        )
        ap.add_argument(
            "-F", default="embplant_pt", metavar="TYPE",
            help=textwrap.dedent("""\
                目标基因组类型（默认：embplant_pt）
                  embplant_pt  植物叶绿体（内置种子库）
                  embplant_mt  植物线粒体（建议 -R 50）
                  embplant_nr  植物核糖体（建议 -R 10 -k 35,85,105,115）
                  animal_mt    动物线粒体
                  fungus_mt    真菌线粒体（建议 -R 50）
                  fungus_nr    真菌核糖体
                  other_pt     其他质体
                  anonym       自定义目标（必须提供 -s 和 --genes）"""),
        )

        # GetOrganelle core params
        go = ap.add_argument_group(
            "GetOrganelle 核心参数",
            "对应 get_organelle_from_reads.py 的同名参数，详见官方 Wiki",
        )
        go.add_argument("-R", default="15", metavar="INT",
                        help="reads 延伸最大轮次（默认：15；线粒体建议 50）")
        go.add_argument("-t", default="8", metavar="INT",
                        help="SPAdes 线程数（默认：8）")
        go.add_argument("-k", default="21,45,65,85,105", metavar="KMERS",
                        help="SPAdes kmer 列表，逗号分隔（默认：21,45,65,85,105）")
        go.add_argument("-w", default=None, metavar="FLOAT_or_INT",
                        help="word size（省略=自动；0.0~1.0=比例；整数=绝对值）")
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
                        help="目标基因组预期最大长度 bp（--expected-max-size）")
        go.add_argument("--expected_min_size", default=None, metavar="INT",
                        help="目标基因组预期最小长度 bp（--expected-min-size）")
        go.add_argument("--min_quality_score", default=None, metavar="INT",
                        help="reads 碱基质量过滤阈值（Phred，默认 1）")
        go.add_argument("--prefix", default=None, metavar="STR",
                        help="输出文件名前缀（GetOrganelle --prefix）")
        go.add_argument("--anti_seed", default=None, metavar="FASTA",
                        help="反向排除参考序列（-a / --anti-seed）")

        # seed / label
        sl = ap.add_argument_group(
            "seed / label 数据库",
            textwrap.dedent("""\
              优先级（高 → 低）：
                seed ：-s/--seed  >  --ref_gb  >  省略（内置库）
                label：--genes   >  --ref_gb  >  省略（内置库）"""),
        )
        sl.add_argument("-s", "--seed", nargs="+", default=None, metavar="FILE",
                        help=textwrap.dedent("""\
                            seed 参考序列（一个或多个 .fasta/.gb 文件）
                            · 单个 FASTA → 直接使用
                            · 单个 GB    → 自动转换为 FASTA（缓存，重跑复用）
                            · 多文件混合 → 转换 GB 后合并为一个 seed FASTA"""))
        sl.add_argument("--genes", default=None, metavar="FASTA",
                        help="label 参考序列（--genes；anonym 模式必须提供）")
        sl.add_argument("--ref_gb", nargs="+", default=None, metavar="GB",
                        help="参考 GB 文件，自动生成 seed 和 label（重跑复用缓存）")
        sl.add_argument("--ref_gb_region", default="CDS",
                        choices=["CDS", "gene", "rRNA", "tRNA"],
                        help="--ref_gb 提取 label 时的特征类型（默认：CDS）")

        # run control
        ctrl = ap.add_argument_group("运行控制")
        ctrl.add_argument(
            "--suffix_fq", nargs="+", metavar="R1,R2",
            default=None,
            help=textwrap.dedent("""\
                reads 文件后缀 pair（按优先级顺序；第一个匹配的 pair 胜出）。

                支持格式（可混合）：
                  1) 多个 'R1,R2' 参数：
                     --suffix_fq _1.fq.gz,_2.fq.gz _R1.fastq,_R2.fastq
                  2) 分号连接：
                     --suffix_fq "_1.fq.gz,_2.fq.gz;_R1.fastq,_R2.fastq"
                  3) 兼容旧格式（两个独立位置参数 = 单 pair）：
                     --suffix_fq _1.fq.gz _2.fq.gz

                默认内置 5 种常见组合（按优先级）：
                  _1.clean.fq.gz,_2.clean.fq.gz
                  _1.fq.gz,_2.fq.gz
                  _R1.fastq.gz,_R2.fastq.gz
                  _R1.fq.gz,_R2.fq.gz
                  _1.fastq.gz,_2.fastq.gz"""),
        )
        ctrl.add_argument("--max_tasks", type=int, default=4,
                          help="最大并行样本数（默认：4；建议 核心数÷线程数）")
        ctrl.add_argument("--iter_rounds", type=int, default=1,
                          help="迭代组装轮次（默认：1）")
        ctrl.add_argument("--no_stop_at_circular", dest="stop_at_circular",
                          action="store_false", default=True,
                          help=textwrap.dedent("""\
                              强制执行所有 --iter_rounds 轮次，即使已获得环形结果
                              （默认行为：检测到环形即停止后续迭代）"""))
        ctrl.add_argument("--all_data", action="store_true", default=False,
                          help="使用全量 reads（= --max_reads inf + --reduce_reads_for_coverage inf）")
        ctrl.add_argument("--sudir_list", nargs="*", default=None,
                          help="只处理 input_dir 下的指定子目录（空格/逗号分隔或 txt 文件）")
        ctrl.add_argument("--sample_list", "--sl", dest="sample_list",
                          default=None, metavar="TXT",
                          help="样本列表文件（纯名 / 绝对路径 / 混合；# 注释；空行忽略）")
        ctrl.add_argument("--finished_samples", "-fs", dest="finished_samples",
                          default=None, metavar="TXT",
                          help="已完成样本列表（即使 --force 也跳过）")
        ctrl.add_argument("--no_clean", dest="clean_intermediates",
                          action="store_false", default=True,
                          help="保留中间文件（默认自动清理）")
        ctrl.add_argument("--no_resume", dest="resume",
                          action="store_false", default=True,
                          help="禁用断点续跑（默认对未完成样本追加 --continue）")
        ctrl.add_argument("--force", action="store_true", default=False,
                          help="强制重跑所有样本（--finished_samples 中的样本不受影响）")
        ctrl.add_argument("--dry_run", action="store_true", default=False,
                          help="预览模式：只打印将要执行的命令，不实际运行")
        ctrl.add_argument("--no_qc", dest="do_qc",
                          action="store_false", default=True,
                          help="跳过组装后的 QC 汇总表格（默认自动生成 qc_summary.tsv）")
        ctrl.add_argument("--extra_args", nargs=argparse.REMAINDER, default=[],
                          help="透传给 get_organelle_from_reads.py 的额外参数（放最后）")

        # backend
        bk = ap.add_argument_group("执行后端（Snakemake 支持）")
        bk.add_argument(
            "--backend", default="python",
            choices=["python", "snakemake", "auto"],
            help=textwrap.dedent("""\
                执行后端（默认：python）
                  python     — 本机 ThreadPoolExecutor（当前行为）
                  snakemake  — 自动检测 v5/v7/v8，生成 config.yaml 并调用 snakemake
                  auto       — 检测到 snakemake 则用 snakemake，否则退回 python"""),
        )
        bk.add_argument(
            "--cluster", default=None, metavar="TYPE_or_CMD",
            help=textwrap.dedent("""\
                集群提交方式（仅 --backend snakemake）
                  v5 ：sbatch 命令字符串，如 "sbatch --partition=cpu"
                  v7 ：配合 --snakemake_profile 使用 profile 名
                  v8+：executor 插件名，如 slurm / lsf / pbs"""),
        )
        bk.add_argument("--cluster_config", default=None, metavar="YAML",
                        help="集群配置文件（Snakemake v5 --cluster-config）")
        bk.add_argument("--snakemake_profile", default=None, metavar="PATH",
                        help="Snakemake profile 目录（v7 --profile / v8 --workflow-profile）")
        bk.add_argument("--snakemake_jobs", type=int, default=None, metavar="INT",
                        help="Snakemake --jobs（集群并行 job 数，默认等于 --max_tasks）")
        bk.add_argument("--snakemake_cores", type=int, default=None, metavar="INT",
                        help="Snakemake --cores（本地核心数，默认 max_tasks × t）")
        bk.add_argument("--mem_mb_per_sample", type=int, default=16000, metavar="INT",
                        help="每样本申请内存 MB（Snakemake resources，默认 16000）")
        bk.add_argument("--extra_snakemake", nargs=argparse.REMAINDER, default=None,
                        help="透传给 snakemake 的额外参数（放最后）")

    # ── subcommand: prep_db ───────────────────────────────────────────────────
    pd = sub.add_parser(
        "prep_db", parents=[common],
        formatter_class=argparse.RawTextHelpFormatter,
        help="从 GB/FASTA 制备 seed.fasta 和（可选）label.fasta",
    )
    pd.add_argument("--ref_files", nargs="+", required=True,
                    help=".gb/.gbk/.fasta 参考文件列表（可混合；GB 自动去重转换）")
    pd.add_argument("--make_label", action="store_true", default=False,
                    help="同时从 GB 提取基因区域生成 label.fasta（需要 GB 输入）")
    pd.add_argument("--label_region", default="CDS",
                    choices=["CDS", "gene", "rRNA", "tRNA"],
                    help="提取 label 时使用的特征类型（默认：CDS）")

    # ── subcommand: assembly ──────────────────────────────────────────────────
    a = sub.add_parser(
        "assembly", parents=[common],
        formatter_class=argparse.RawTextHelpFormatter,
        help="批量运行 GetOrganelle（支持断点续跑、自动跳过已完成样本）",
    )
    _add_assembly_args(a)

    # ── subcommand: clean ─────────────────────────────────────────────────────
    sub.add_parser(
        "clean", parents=[common],
        help="清理所有结果目录中的中间文件",
    )

    # ── subcommand: summary ───────────────────────────────────────────────────
    s = sub.add_parser(
        "summary", parents=[common],
        formatter_class=argparse.RawTextHelpFormatter,
        help="汇总所有 *.path_sequence.fasta 到单个文件",
    )
    s.add_argument("--summary_out", default=None,
                   help="汇总输出路径（默认：<output_dir>/summary_all.fasta）")

    # ── subcommand: run ───────────────────────────────────────────────────────
    r = sub.add_parser(
        "run", parents=[common],
        formatter_class=argparse.RawTextHelpFormatter,
        help="全流程：assembly → clean → summary",
    )
    _add_assembly_args(r)
    r.add_argument("--summary_out", default=None,
                   help="汇总输出路径（默认：<output_dir>/summary_all.fasta）")

    # ── default (no subcommand): registers assembly args on main parser ───────
    # require_input=False: subcommands handle their own required -i;
    # main() checks for input_dir presence before proceeding
    _add_assembly_args(p, require_input=False)

    return p


# ── main ──────────────────────────────────────────────────────────────────────

_SUBCOMMANDS = {"prep_db", "assembly", "clean", "summary", "run"}


def main() -> int:
    parser = build_parser()
    raw = sys.argv[1:]

    if not raw:
        parser.print_help()
        return 0

    first_non_flag = next((a for a in raw if not a.startswith("-")), None)
    _default_mode  = (
        first_non_flag not in _SUBCOMMANDS
        and raw[0] not in ("-h", "--help")
    )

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
        seed, _ = do_prep_db(args, db_dir)
        return 0 if seed else 1

    # ── clean (always Python) ─────────────────────────────────────────────────
    if cmd == "clean":
        setattr(args, "clean_intermediates", True)
        return do_clean(args, output_dir)

    # ── summary (always Python) ───────────────────────────────────────────────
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

        # snakemake backend
        if backend == "snakemake":
            from .workflow.snakemake_runner import run_with_snakemake
            return run_with_snakemake(
                args, input_dir, output_dir, seed_fasta, label_fasta
            )

        # python backend
        n_steps = 4 if cmd != "assembly" else 2
        logging.info(f"[PIPELINE] Step 1/{n_steps}: assembly")
        rc = do_assembly(args, input_dir, output_dir, seed_fasta, label_fasta)
        if rc != 0:
            logging.warning("[PIPELINE] assembly 有失败样本，继续后续步骤。")

        # QC summary (after assembly, before clean — log files still present)
        if getattr(args, "do_qc", True):
            logging.info(f"[PIPELINE] Step 2/{n_steps}: QC summary")
            qc_out = output_dir / "qc_summary.tsv"
            do_qc_summary(output_dir, qc_out)
        else:
            logging.info("[PIPELINE] 跳过 QC 汇总（--no_qc）")

        if cmd != "assembly":
            logging.info(f"[PIPELINE] Step 3/{n_steps}: clean")
            do_clean(args, output_dir)
            logging.info(f"[PIPELINE] Step 4/{n_steps}: summary")
            return do_summary(output_dir, summary_out)
        return rc

    logging.error(f"未知子命令: {cmd}")
    return 2
