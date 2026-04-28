"""
Snakemake runner: write config.yaml, detect Snakemake version,
build the appropriate command, and execute.

Public API:
  run_with_snakemake(args, input_dir, output_dir, seed_fasta, label_fasta) -> int
"""

import logging
import subprocess
from pathlib import Path

from .snakemake_version import detect_snakemake
from genome_skimming_suite import workflow_path


# ── config generation ─────────────────────────────────────────────────────────

def _args_to_config(
    args,
    input_dir: Path,
    output_dir: Path,
    seed_fasta,
    label_fasta,
) -> dict:
    """Convert argparse namespace + resolved paths to a Snakemake config dict."""
    return {
        "input_dir":   str(input_dir),
        "output_dir":  str(output_dir),
        "log_file":    getattr(args, "log_file", "getorganelle_batch.log"),
        # GetOrganelle core
        "F": args.F,
        "R": str(args.R),
        "t": int(args.t),
        "k": str(args.k),
        # optional single-value flags (None → omitted in Snakefile)
        "w":                         getattr(args, "w",                        None),
        "P":                         getattr(args, "P",                        None),
        "max_reads":                 getattr(args, "max_reads",                None),
        "reduce_reads_for_coverage": getattr(args, "reduce_reads_for_coverage",None),
        "max_extending_len":         getattr(args, "max_extending_len",        None),
        "expected_max_size":         getattr(args, "expected_max_size",        None),
        "expected_min_size":         getattr(args, "expected_min_size",        None),
        "min_quality_score":         getattr(args, "min_quality_score",        None),
        "memory_save":               getattr(args, "memory_save",              False),
        "all_data":                  getattr(args, "all_data",                 False),
        "anti_seed":                 getattr(args, "anti_seed",                None),
        "prefix":                    getattr(args, "prefix",                   None),
        "extra_args":                list(getattr(args, "extra_args", []) or []),
        # resolved seed/label paths
        "seed":  str(seed_fasta)  if seed_fasta  else None,
        "genes": str(label_fasta) if label_fasta else None,
        # run control
        "suffix_fq":           list(args.suffix_fq),
        "iter_rounds":         getattr(args, "iter_rounds",        1),
        "stop_at_circular":    getattr(args, "stop_at_circular",   True),
        "force":               getattr(args, "force",              False),
        "resume":              getattr(args, "resume",             True),
        "clean_intermediates": getattr(args, "clean_intermediates",True),
        "sample_list":         getattr(args, "sample_list",        None),
        "finished_samples":    getattr(args, "finished_samples",   None),
        "sudir_list":          getattr(args, "sudir_list",         None),
        # Snakemake resource hints
        "threads_per_sample":  int(args.t),
        "mem_mb_per_sample":   getattr(args, "mem_mb_per_sample",  16000),
    }


def _write_config(cfg: dict, config_file: Path) -> None:
    """Write config dict to YAML, with PyYAML if available, else plain text."""
    try:
        import yaml
        with config_file.open("w", encoding="utf-8") as f:
            yaml.safe_dump(cfg, f, allow_unicode=True, default_flow_style=False)
    except ImportError:
        # minimal fallback — handles the types we actually put in cfg
        with config_file.open("w", encoding="utf-8") as f:
            for k, v in cfg.items():
                if v is None:
                    f.write(f"{k}: null\n")
                elif isinstance(v, bool):
                    f.write(f"{k}: {'true' if v else 'false'}\n")
                elif isinstance(v, list):
                    items = ", ".join(repr(x) for x in v)
                    f.write(f"{k}: [{items}]\n")
                elif isinstance(v, str):
                    # quote strings that contain special YAML characters
                    escaped = v.replace('"', '\\"')
                    f.write(f'{k}: "{escaped}"\n')
                else:
                    f.write(f"{k}: {v}\n")


# ── command building (version-aware) ─────────────────────────────────────────

def _build_snakemake_cmd(
    snakefile: Path,
    config_file: Path,
    version: "tuple[int, int, int]",
    jobs: int,
    cores: int,
    cluster: "str | None",
    cluster_config: "str | None",
    profile: "str | None",
    extra_snakemake: "list | None",
    dry_run: bool,
) -> list:
    """
    Build the snakemake command appropriate for the detected version.

    Version strategy:
      v5  — --cluster "sbatch …" + optional --cluster-config <yaml>
      v6/7 — --profile <name>  or  --cluster "sbatch …" (profile preferred)
      v8+  — --executor <plugin>  (e.g. slurm, lsf, pbs)
               optional --workflow-profile for resource overrides
    """
    major = version[0]
    cmd   = [
        "snakemake",
        "--snakefile",  str(snakefile),
        "--configfile", str(config_file),
    ]

    if dry_run:
        cmd.append("--dry-run")

    if cluster:
        if major <= 5:
            cmd += ["--cores", str(cores), "--jobs", str(jobs),
                    "--cluster", cluster]
            if cluster_config:
                cmd += ["--cluster-config", cluster_config]

        elif major <= 7:
            if profile:
                cmd += ["--profile", profile, "--jobs", str(jobs)]
            else:
                cmd += ["--cores", str(cores), "--jobs", str(jobs),
                        "--cluster", cluster]
                if cluster_config:
                    cmd += ["--cluster-config", cluster_config]

        else:  # v8+
            # cluster string is treated as executor plugin name (e.g. "slurm")
            cmd += ["--executor", cluster, "--jobs", str(jobs)]
            if profile:
                cmd += ["--workflow-profile", profile]

    else:
        # local execution
        cmd += ["--cores", str(cores)]

    if extra_snakemake:
        cmd.extend(extra_snakemake)

    return cmd


# ── public entry point ────────────────────────────────────────────────────────

def run_with_snakemake(
    args,
    input_dir: Path,
    output_dir: Path,
    seed_fasta,
    label_fasta,
) -> int:
    """
    Main entry: detect Snakemake version, write config.yaml, build and
    run the version-appropriate snakemake command.
    Returns the snakemake process exit code.
    """
    version = detect_snakemake()
    if version is None:
        logging.error(
            "[SNAKEMAKE] snakemake 未安装或不在 PATH 中。\n"
            "            请运行：conda install snakemake  或  pip install snakemake"
        )
        return 1

    major = version[0]
    ver_str = ".".join(map(str, version))
    logging.info(f"[SNAKEMAKE] 检测到 Snakemake v{ver_str}")

    if major <= 5:
        logging.info("[SNAKEMAKE] 使用 v5 模式（--cluster / --cluster-config）")
    elif major <= 7:
        logging.info("[SNAKEMAKE] 使用 v6/v7 模式（--profile 或 --cluster）")
    else:
        logging.info("[SNAKEMAKE] 使用 v8 模式（--executor 插件）")

    # write config.yaml
    output_dir.mkdir(parents=True, exist_ok=True)
    config_file = output_dir / "snakemake_config.yaml"
    cfg = _args_to_config(args, input_dir, output_dir, seed_fasta, label_fasta)
    _write_config(cfg, config_file)
    logging.info(f"[SNAKEMAKE] 配置写入: {config_file}")

    # resolve execution parameters
    jobs    = getattr(args, "snakemake_jobs",    None) or args.max_tasks
    cores   = getattr(args, "snakemake_cores",   None) or (args.max_tasks * int(args.t))
    cluster = getattr(args, "cluster",           None)
    clust_cfg = getattr(args, "cluster_config",  None)
    profile   = getattr(args, "snakemake_profile", None)
    extra_sm  = getattr(args, "extra_snakemake", None)
    dry_run   = getattr(args, "dry_run",         False)

    cmd = _build_snakemake_cmd(
        workflow_path(), config_file, version,
        jobs, cores, cluster, clust_cfg, profile, extra_sm, dry_run,
    )

    logging.info(f"[SNAKEMAKE] 执行: {' '.join(cmd)}")
    proc = subprocess.run(cmd)
    return proc.returncode
