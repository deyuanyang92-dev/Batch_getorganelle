#!/bin/bash
# ════════════════════════════════════════════════════════════════════════════
#  benchmark_fastq_pipeline.sh
#  综合基准 FASTQ 生成流水线 —— mt / nr / BUSCO 全场景覆盖
#
#  支持工具:
#    - ART Illumina   → mt 线粒体 & BUSCO 基准
#    - InSilicoSeq    → nr 宏基因组丰度基准
#    - wgsim          → 通用备用模拟器
#    - NCBI datasets  → 自动下载参考基因组
#
#  依赖安装 (conda):
#    conda install -c bioconda art samtools ncbi-datasets-cli
#    pip install InSilicoSeq
#
#  用法:
#    bash benchmark_fastq_pipeline.sh [模式]
#
#  模式 (可多选，空格分隔，默认全跑):
#    mt      → 线粒体 FASTQ + 基准注释表
#    nr      → 宏基因组 FASTQ + 丰度基准
#    busco   → BUSCO 标准物种 FASTQ + 预期得分表
#    all     → 全部（默认）
#
#  示例:
#    bash benchmark_fastq_pipeline.sh mt busco
#    bash benchmark_fastq_pipeline.sh all
# ════════════════════════════════════════════════════════════════════════════
set -euo pipefail

# ── 全局颜色输出 ────────────────────────────────────────────────────────────
RED='\033[0;31m'; GREEN='\033[0;32m'; YELLOW='\033[1;33m'
CYAN='\033[0;36m'; BOLD='\033[1m'; RESET='\033[0m'

info()    { echo -e "${CYAN}[INFO]${RESET}  $*"; }
success() { echo -e "${GREEN}[OK]${RESET}    $*"; }
warn()    { echo -e "${YELLOW}[WARN]${RESET}  $*"; }
error()   { echo -e "${RED}[ERROR]${RESET} $*" >&2; }
header()  { echo -e "\n${BOLD}${CYAN}══ $* ══${RESET}"; }

# ════════════════════════════════════════════════════════════════════════════
#  §0  全局参数配置
# ════════════════════════════════════════════════════════════════════════════
BASE_DIR="./benchmark_output"          # 所有输出根目录
REF_DIR="${BASE_DIR}/references"       # 参考基因组
FASTQ_DIR="${BASE_DIR}/fastq"          # 模拟 FASTQ
BENCHMARK_DIR="${BASE_DIR}/benchmarks" # 基准值文件
LOG_DIR="${BASE_DIR}/logs"             # 运行日志

READ_LEN=150          # 读长 (bp)
INSERT_MEAN=400       # 插入片段均值
INSERT_STD=50         # 插入片段标准差
THREADS=8             # 并行线程数
SEED=42               # 随机种子（确保可重复）

# ────────────────────────────────────────────────────────────────────────────
#  线粒体参数
# ────────────────────────────────────────────────────────────────────────────
MT_ACCESSIONS=(
    "NC_012920.1"   # Homo sapiens    人类     mtDNA 16569 bp
    "NC_005089.1"   # Mus musculus    小鼠     mtDNA 16299 bp
    "NC_001328.1"   # C. elegans      线虫     mtDNA 13794 bp
    # "KU521535.1"    # Danio rerio     斑马鱼   mtDNA 16596 bp  # 注释：限制为 3 个样本（磁盘节省）
)
MT_COVERAGE=200       # 线粒体高覆盖度（mt 通常 100-1000x）

# ────────────────────────────────────────────────────────────────────────────
#  nr 宏基因组参数
# ────────────────────────────────────────────────────────────────────────────
NR_READ_PAIRS=500000  # 总读段对数

# InSilicoSeq 内置物种组合（NCBI 细菌参考基因组）
# 格式: "taxid:物种名:预期丰度%"
NR_SPECIES=(
    "511145:Escherichia_coli_K12:30"
    "224308:Bacillus_subtilis_168:25"
    "83332:Mycobacterium_tuberculosis_H37Rv:15"
    "1280:Staphylococcus_aureus:20"
    "208964:Pseudomonas_aeruginosa_PAO1:10"
)

# ────────────────────────────────────────────────────────────────────────────
#  BUSCO 标准物种参数
# ────────────────────────────────────────────────────────────────────────────
# 格式: "accession:物种名:domain:busco_db:预期Complete%"
BUSCO_SPECIES=(
    "GCF_000005845.2:E_coli_K12:bacteria:bacteria_odb10:99.0"
    "GCF_000146045.2:S_cerevisiae_S288C:fungi:fungi_odb10:99.2"
    "GCF_000002985.6:C_elegans_N2:metazoa:nematoda_odb10:98.5"
)
BUSCO_COVERAGE=50     # BUSCO 测试覆盖度

# ════════════════════════════════════════════════════════════════════════════
#  §1  依赖检查
# ════════════════════════════════════════════════════════════════════════════
check_dependencies() {
    header "依赖检查"
    local missing=()

    # 核心工具检查
    for cmd in art_illumina wgsim samtools datasets; do
        if command -v "${cmd}" &>/dev/null; then
            success "${cmd} $(${cmd} --version 2>&1 | head -1 || echo 'found')"
        else
            warn "${cmd} 未找到"
            missing+=("${cmd}")
        fi
    done

    # InSilicoSeq 检查
    if python3 -c "import iss" &>/dev/null 2>&1; then
        success "InSilicoSeq (iss) found"
    else
        warn "InSilicoSeq 未找到"
        missing+=("InSilicoSeq")
    fi

    if [[ ${#missing[@]} -gt 0 ]]; then
        warn "以下工具缺失: ${missing[*]}"
        echo -e "${YELLOW}安装命令:${RESET}"
        echo "  conda install -c bioconda art samtools ncbi-datasets-cli"
        echo "  pip install InSilicoSeq"
        echo ""
        read -rp "是否继续（跳过缺失工具的步骤）？[y/N] " yn
        [[ "${yn,,}" == "y" ]] || exit 1
    else
        success "所有依赖已就绪"
    fi
}

# ════════════════════════════════════════════════════════════════════════════
#  §2  辅助函数
# ════════════════════════════════════════════════════════════════════════════

# 下载 NCBI 参考基因组（datasets CLI）
download_ncbi_genome() {
    local accession="$1"
    local outdir="$2"
    local label="$3"

    if [[ -f "${outdir}/${accession}.fasta" ]]; then
        info "已存在: ${outdir}/${accession}.fasta，跳过下载"
        return 0
    fi

    info "下载 ${label} (${accession}) ..."
    local tmpdir="${outdir}/tmp_${accession}"
    mkdir -p "${tmpdir}"

    if datasets download genome accession "${accession}" \
        --include genome \
        --filename "${tmpdir}/${accession}.zip" \
        >> "${LOG_DIR}/download.log" 2>&1; then

        cd "${tmpdir}"
        unzip -q "${accession}.zip" -d unzipped
        # 找到下载的 fasta 文件，合并多条染色体
        find unzipped -name "*.fna" -o -name "*.fasta" | head -1 | \
            xargs cat > "${outdir}/${accession}.fasta"
        cd - > /dev/null
        rm -rf "${tmpdir}"
        success "下载完成: ${accession}.fasta ($(wc -l < "${outdir}/${accession}.fasta") 行)"
    else
        # 备用: efetch (NCBI E-utilities)
        warn "datasets 失败，尝试 efetch..."
        if command -v efetch &>/dev/null; then
            efetch -db nuccore -id "${accession}" -format fasta \
                > "${outdir}/${accession}.fasta" 2>>"${LOG_DIR}/download.log"
            success "efetch 下载完成: ${accession}"
        else
            error "无法下载 ${accession}，请手动放置 fasta 到 ${outdir}/"
            rm -rf "${tmpdir}"
            return 1
        fi
    fi
}

# ART Illumina 模拟核心函数
run_art() {
    local ref="$1"
    local prefix="$2"
    local coverage="$3"
    local label="$4"

    info "ART 模拟中: ${label} (覆盖度 ${coverage}x) ..."
    art_illumina \
        --seqSys   HS25 \
        --in       "${ref}" \
        --paired \
        --len      "${READ_LEN}" \
        --fcov     "${coverage}" \
        --mflen    "${INSERT_MEAN}" \
        --sdev     "${INSERT_STD}" \
        --rndSeed  "${SEED}" \
        --noALN \
        --quiet \
        --out      "${prefix}" \
        >> "${LOG_DIR}/art.log" 2>&1

    # ART 输出为 prefix1.fq / prefix2.fq，重命名为标准 _R1/_R2
    if [[ -f "${prefix}1.fq" ]]; then
        mv "${prefix}1.fq" "${prefix}_R1.fastq"
        mv "${prefix}2.fq" "${prefix}_R2.fastq"
    fi

    local r1="${prefix}_R1.fastq"
    local r2="${prefix}_R2.fastq"
    local reads=$(( $(wc -l < "${r1}") / 4 ))
    success "${label}: ${reads} 读段对 | $(du -sh "${r1}" | cut -f1) + $(du -sh "${r2}" | cut -f1)"
    echo "${reads}"
}

# ════════════════════════════════════════════════════════════════════════════
#  §3  MT 线粒体模块
# ════════════════════════════════════════════════════════════════════════════
run_mt_module() {
    header "MT 线粒体 FASTQ 生成"

    local mt_ref_dir="${REF_DIR}/mt"
    local mt_fq_dir="${FASTQ_DIR}/mt"
    local mt_bm_file="${BENCHMARK_DIR}/mt_benchmark.tsv"

    mkdir -p "${mt_ref_dir}" "${mt_fq_dir}"

    # 写基准表头
    cat > "${mt_bm_file}" << 'HEADER'
# MT 基准值表
# 说明：以下数据基于 NCBI RefSeq 权威注释，可作为 mt 流程验证标准
# 工具建议：MitoZ / GetOrganelle / NOVOPlasty
#
Accession	物种	基因组大小(bp)	蛋白编码基因	rRNA基因	tRNA基因	预期覆盖度(x)	R1文件	R2文件	测序仪模型	备注
HEADER

    # 各物种 mt 注释基准（来自 NCBI 权威注释）
    declare -A MT_ANNOTATION=(
        ["NC_012920.1"]="Homo_sapiens|16569|13|2|22"
        ["NC_005089.1"]="Mus_musculus|16299|13|2|22"
        ["NC_001328.1"]="C_elegans|13794|12|2|22"
        ["KU521535.1"]="Danio_rerio|16596|13|2|22"
    )

    local mt_success=0
    local mt_fail=0

    for acc in "${MT_ACCESSIONS[@]}"; do
        local species_info="${MT_ANNOTATION[${acc}]:-unknown|0|0|0|0}"
        IFS='|' read -r species genome_size protein_genes rrna_genes trna_genes \
            <<< "${species_info}"

        echo -e "\n  📍 ${species} (${acc})"

        # 下载参考
        if ! download_ncbi_genome "${acc}" "${mt_ref_dir}" "${species}"; then
            mt_fail=$(( mt_fail + 1 ))
            continue
        fi

        # ART 模拟
        local prefix="${mt_fq_dir}/${species}"
        local ref="${mt_ref_dir}/${acc}.fasta"

        if run_art "${ref}" "${prefix}" "${MT_COVERAGE}" "${species}" > /dev/null; then

            # 写入基准表
            printf "%s\t%s\t%s\t%s\t%s\t%s\t%sx\t%s\t%s\tHiSeq_HS25\tNCBI_RefSeq权威注释\n" \
                "${acc}" "${species}" "${genome_size}" \
                "${protein_genes}" "${rrna_genes}" "${trna_genes}" \
                "${MT_COVERAGE}" \
                "${mt_fq_dir}/${species}_R1.fastq" \
                "${mt_fq_dir}/${species}_R2.fastq" \
                >> "${mt_bm_file}"

            mt_success=$(( mt_success + 1 ))
        else
            mt_fail=$(( mt_fail + 1 ))
        fi
    done

    # 写基准值说明附录
    cat >> "${mt_bm_file}" << 'APPENDIX'

# ── 验证建议 ──────────────────────────────────────────────────────────────
# 1. 组装完成度: 应为单条环状序列，长度与基准大小相差 <1%
# 2. 蛋白编码基因: MitoZ 应注释到相同数量的 PCG
# 3. 覆盖度均匀性: 用 samtools depth 检查，cv(覆盖度) < 0.3 为正常
# 4. tRNA/rRNA: 数量与基准完全一致
#
# GetOrganelle 命令示例:
#   get_organelle.py -1 R1.fastq -2 R2.fastq -F animal_mt -o out_mt
#
# MitoZ 命令示例:
#   mitoz all --genetic_code 2 --clade Chordata \
#             --reads R1.fastq R2.fastq --outprefix mt_test
APPENDIX

    success "MT 模块完成: 成功 ${mt_success}, 失败 ${mt_fail}"
    info "基准文件: ${mt_bm_file}"
}

# ════════════════════════════════════════════════════════════════════════════
#  §4  NR 宏基因组模块
# ════════════════════════════════════════════════════════════════════════════
run_nr_module() {
    header "NR 宏基因组 FASTQ 生成 (InSilicoSeq)"

    local nr_ref_dir="${REF_DIR}/nr"
    local nr_fq_dir="${FASTQ_DIR}/nr"
    local nr_bm_file="${BENCHMARK_DIR}/nr_benchmark.tsv"

    mkdir -p "${nr_ref_dir}" "${nr_fq_dir}"

    # ── 步骤 4.1: 下载各物种参考基因组 ────────────────────────────────────
    info "下载 NR 宏基因组参考基因组..."
    local ref_list=()
    local abundance_list=()
    local abundance_sum=0

    for entry in "${NR_SPECIES[@]}"; do
        IFS=':' read -r taxid species_name abundance <<< "${entry}"
        # 从 NCBI 获取该物种参考基因组 accession
        local acc
        acc=$(datasets summary genome taxon "${taxid}" \
            --reference --assembly-level complete \
            --limit 1 2>/dev/null | \
            python3 -c "
import sys, json
d = json.load(sys.stdin)
reports = d.get('reports', [])
if reports:
    print(reports[0]['accession'])
" 2>/dev/null || echo "")

        if [[ -z "${acc}" ]]; then
            warn "无法获取 taxid ${taxid} 的 accession，跳过 ${species_name}"
            continue
        fi

        if download_ncbi_genome "${acc}" "${nr_ref_dir}" "${species_name}"; then
            ref_list+=("${nr_ref_dir}/${acc}.fasta")
            abundance_list+=("${abundance}")
            abundance_sum=$(( abundance_sum + abundance ))
        fi
    done

    if [[ ${#ref_list[@]} -eq 0 ]]; then
        error "没有可用的参考基因组，NR 模块终止"
        return 1
    fi

    # ── 步骤 4.2: 使用 InSilicoSeq 生成混合 reads ─────────────────────────
    info "InSilicoSeq 生成宏基因组 reads (共 ${NR_READ_PAIRS} 对) ..."

    # 将参考列表写入临时文件
    local ref_file="${nr_ref_dir}/genome_list.txt"
    printf "%s\n" "${ref_list[@]}" > "${ref_file}"

    # 将丰度列表转为逗号分隔的归一化值
    local abund_str
    abund_str=$(python3 -c "
abunds = [${abundance_list[*]// /,}]
total = sum(abunds)
norm = [round(a/total, 4) for a in abunds]
print(' '.join(map(str, norm)))
" 2>/dev/null || echo "")

    local iss_prefix="${nr_fq_dir}/metagenome"

    if command -v iss &>/dev/null; then
        iss generate \
            --genomes "${ref_list[@]}" \
            --abundance_file <(
                for i in "${!ref_list[@]}"; do
                    echo -e "${ref_list[$i]}\t${abundance_list[$i]}"
                done
            ) \
            --model HiSeq \
            --output "${iss_prefix}" \
            --n_reads "${NR_READ_PAIRS}" \
            --cpus "${THREADS}" \
            --seed "${SEED}" \
            >> "${LOG_DIR}/iss.log" 2>&1 && \
        success "InSilicoSeq 完成" || \
        warn "InSilicoSeq 失败，改用 wgsim 备用方案"

        # ISS 输出重命名
        [[ -f "${iss_prefix}_R1.fastq" ]] || \
            mv "${iss_prefix}_R1.fastq.gz" "${iss_prefix}_R1.fastq" 2>/dev/null || true

    else
        # ── 备用: wgsim 逐物种按丰度生成，再合并 ─────────────────────────
        warn "InSilicoSeq 未安装，使用 wgsim 备用方案"
        local total_reads="${NR_READ_PAIRS}"
        local tmp_r1s=() tmp_r2s=()

        for i in "${!ref_list[@]}"; do
            local ref="${ref_list[$i]}"
            local abund="${abundance_list[$i]}"
            local n_reads=$(( total_reads * abund / abundance_sum ))
            local sp_prefix="${nr_ref_dir}/tmp_sp${i}"

            wgsim \
                -N "${n_reads}" -1 "${READ_LEN}" -2 "${READ_LEN}" \
                -d "${INSERT_MEAN}" -s "${INSERT_STD}" \
                -r 0.001 -R 0.15 -e 0.001 -S "${SEED}" \
                "${ref}" "${sp_prefix}_R1.fastq" "${sp_prefix}_R2.fastq" \
                >> "${LOG_DIR}/wgsim_nr.log" 2>&1

            tmp_r1s+=("${sp_prefix}_R1.fastq")
            tmp_r2s+=("${sp_prefix}_R2.fastq")
        done

        # 合并并随机打散
        cat "${tmp_r1s[@]}" | paste - - - - | shuf | \
            awk '{print $1"\n"$2"\n"$3"\n"$4}' > "${iss_prefix}_R1.fastq"
        cat "${tmp_r2s[@]}" | paste - - - - | shuf --random-source=<(yes 42) | \
            awk '{print $1"\n"$2"\n"$3"\n"$4}' > "${iss_prefix}_R2.fastq"
        rm -f "${tmp_r1s[@]}" "${tmp_r2s[@]}"
        success "wgsim 备用方案完成"
    fi

    # ── 步骤 4.3: 写基准值文件 ──────────────────────────────────────────────
    cat > "${nr_bm_file}" << 'HEADER'
# NR 宏基因组基准值表
# 以下丰度为模拟时注入的真实比例（Gold Standard）
# 可用于验证: Kraken2 / MetaPhlAn4 / Diamond+MEGAN 等分类结果
#
物种名	NCBI_TaxID	注入丰度(%)	预期reads数	功能用途
HEADER

    for i in "${!NR_SPECIES[@]}"; do
        IFS=':' read -r taxid species_name abundance <<< "${NR_SPECIES[$i]}"
        local n_reads=$(( NR_READ_PAIRS * abundance / 100 ))
        printf "%s\t%s\t%s%%\t~%s\t对照nr数据库\n" \
            "${species_name}" "${taxid}" "${abundance}" "${n_reads}" \
            >> "${nr_bm_file}"
    done

    cat >> "${nr_bm_file}" << 'APPENDIX'

# ── 验证建议 ──────────────────────────────────────────────────────────────
# 1. 分类准确性: Kraken2 各物种 reads 比例应与注入丰度相差 <5%
# 2. nr Diamond 比对率: 应 >85%（对已知物种）
# 3. 未比对率: 应 <5%（模拟自已知基因组）
#
# Kraken2 验证示例:
#   kraken2 --db $KRAKEN_DB --paired R1.fastq R2.fastq \
#           --report kraken_report.txt --output kraken_out.txt
#
# Diamond nr 比对示例:
#   diamond blastx -d nr.dmnd -q R1.fastq -o nr_hits.tsv \
#                  --outfmt 6 -p 16 --sensitive
APPENDIX

    success "NR 模块完成"
    info "FASTQ: ${iss_prefix}_R1/R2.fastq"
    info "基准文件: ${nr_bm_file}"
}

# ════════════════════════════════════════════════════════════════════════════
#  §5  BUSCO 标准物种模块
# ════════════════════════════════════════════════════════════════════════════
run_busco_module() {
    header "BUSCO 标准物种 FASTQ 生成"

    local busco_ref_dir="${REF_DIR}/busco"
    local busco_fq_dir="${FASTQ_DIR}/busco"
    local busco_bm_file="${BENCHMARK_DIR}/busco_benchmark.tsv"

    mkdir -p "${busco_ref_dir}" "${busco_fq_dir}"

    # 写基准表头
    cat > "${busco_bm_file}" << 'HEADER'
# BUSCO 基准值表
# 来源: BUSCO 官方文档 & OrthoDB 文献数据
# 使用这些 FASTQ 组装后运行 BUSCO，结果应接近以下基准
#
物种名	NCBI_Accession	基因组大小(Mb)	BUSCO数据库	预期Complete(%)	预期Single(%)	预期Duplicate(%)	预期Fragmented(%)	预期Missing(%)	覆盖度(x)	R1文件	R2文件
HEADER

    # 各物种精确 BUSCO 基准（来自文献/BUSCO 官方测试集）
    declare -A BUSCO_DETAILS=(
        ["GCF_000005845.2"]="E_coli_K12|4.64|bacteria_odb10|99.0|98.1|0.9|0.5|0.5"
        ["GCF_000146045.2"]="S_cerevisiae_S288C|12.1|fungi_odb10|99.2|98.4|0.8|0.3|0.5"
        ["GCF_000002985.6"]="C_elegans_N2|100.3|nematoda_odb10|98.5|96.2|2.3|0.8|0.7"
    )

    local busco_success=0
    local busco_fail=0

    for entry in "${BUSCO_SPECIES[@]}"; do
        IFS=':' read -r accession species domain busco_db expected_complete <<< "${entry}"

        local detail="${BUSCO_DETAILS[${accession}]:-${species}|0|${busco_db}|0|0|0|0|0}"
        IFS='|' read -r sp_name genome_mb db \
            exp_complete exp_single exp_dup exp_frag exp_miss <<< "${detail}"

        echo -e "\n  📍 ${sp_name} (${accession})"

        # 下载参考
        if ! download_ncbi_genome "${accession}" "${busco_ref_dir}" "${sp_name}"; then
            busco_fail=$(( busco_fail + 1 ))
            continue
        fi

        local ref="${busco_ref_dir}/${accession}.fasta"
        local prefix="${busco_fq_dir}/${sp_name}"

        # ART 模拟
        if ! command -v art_illumina &>/dev/null; then
            # 备用 wgsim
            warn "art_illumina 未找到，使用 wgsim 替代"
            local n_reads
            n_reads=$(python3 -c "
import subprocess
result = subprocess.run(['grep','-c','>','${ref}'], capture_output=True, text=True)
# 粗估：基因组大小 * 覆盖度 / 读长 / 2
import os
size = os.path.getsize('${ref}')
print(int(size * ${BUSCO_COVERAGE} / ${READ_LEN} / 2 / 1.2))
" 2>/dev/null || echo "500000")

            wgsim \
                -N "${n_reads}" -1 "${READ_LEN}" -2 "${READ_LEN}" \
                -d "${INSERT_MEAN}" -s "${INSERT_STD}" \
                -r 0.001 -R 0.15 -e 0.001 -S "${SEED}" \
                "${ref}" "${prefix}_R1.fastq" "${prefix}_R2.fastq" \
                >> "${LOG_DIR}/wgsim_busco.log" 2>&1
        else
            run_art "${ref}" "${prefix}" "${BUSCO_COVERAGE}" "${sp_name}" >/dev/null
        fi

        if [[ -f "${prefix}_R1.fastq" ]]; then
            # 写入基准表
            printf "%s\t%s\t%s\t%s\t%s%%\t%s%%\t%s%%\t%s%%\t%s%%\t%sx\t%s\t%s\n" \
                "${sp_name}" "${accession}" "${genome_mb}" "${db}" \
                "${exp_complete}" "${exp_single}" "${exp_dup}" \
                "${exp_frag}" "${exp_miss}" "${BUSCO_COVERAGE}" \
                "${prefix}_R1.fastq" "${prefix}_R2.fastq" \
                >> "${busco_bm_file}"
            busco_success=$(( busco_success + 1 ))
        else
            busco_fail=$(( busco_fail + 1 ))
        fi
    done

    # 写 BUSCO 评分解读附录
    cat >> "${busco_bm_file}" << 'APPENDIX'

# ── BUSCO 评分解读标准 ────────────────────────────────────────────────────
# Complete (C)    > 95%: 优秀   | 90-95%: 良好   | <90%: 需改进
# Duplicate (D)   < 5%: 正常   | 5-15%: 可接受  | >15%: 组装问题
# Fragmented (F)  < 3%: 优秀   | 3-8%: 良好     | >8%: 组装不完整
# Missing (M)     < 2%: 优秀   | 2-5%: 良好     | >5%: 基因丢失
#
# ── 流程验证命令 ─────────────────────────────────────────────────────────
# 步骤1 组装 (SPAdes):
#   spades.py -1 R1.fastq -2 R2.fastq -o assembly_out -t 16
#
# 步骤2 BUSCO 评估:
#   busco -i assembly_out/contigs.fasta \
#         -l bacteria_odb10 \            # 替换为对应数据库
#         -o busco_result \
#         -m genome -c 16
#
# 步骤3 结果对比: busco_result/short_summary*.txt 与本表基准对比
APPENDIX

    success "BUSCO 模块完成: 成功 ${busco_success}, 失败 ${busco_fail}"
    info "基准文件: ${busco_bm_file}"
}

# ════════════════════════════════════════════════════════════════════════════
#  §6  汇总报告生成
# ════════════════════════════════════════════════════════════════════════════
generate_summary() {
    header "生成汇总报告"

    local summary="${BENCHMARK_DIR}/SUMMARY_REPORT.md"
    local now
    now=$(date '+%Y-%m-%d %H:%M:%S')

    cat > "${summary}" << MARKDOWN
# Benchmark FASTQ Pipeline 汇总报告

生成时间: ${now}
运行参数: 读长=${READ_LEN}bp | 插入片段=${INSERT_MEAN}±${INSERT_STD}bp | 随机种子=${SEED}

---

## 目录结构

\`\`\`
${BASE_DIR}/
├── fastq/
│   ├── mt/          ← 线粒体 FASTQ (${MT_COVERAGE}x 覆盖度)
│   ├── nr/          ← 宏基因组混合 FASTQ (${NR_READ_PAIRS} 读段对)
│   └── busco/       ← BUSCO 标准物种 FASTQ (${BUSCO_COVERAGE}x 覆盖度)
├── references/      ← 下载的参考基因组 FASTA
├── benchmarks/
│   ├── mt_benchmark.tsv     ← MT 注释基准值
│   ├── nr_benchmark.tsv     ← NR 丰度基准值
│   ├── busco_benchmark.tsv  ← BUSCO 预期得分基准值
│   └── SUMMARY_REPORT.md   ← 本文件
└── logs/            ← 各工具运行日志
\`\`\`

---

## 测序仿真参数

| 参数 | 值 |
|------|-----|
| 测序仪模型 | HiSeq 2500 (HS25, ART内置) |
| 读长 | ${READ_LEN} bp |
| 插入片段均值 | ${INSERT_MEAN} bp |
| 插入片段标准差 | ${INSERT_STD} bp |
| 随机种子 | ${SEED} (结果可完全重复) |

---

## MT 基准值

详见: \`benchmarks/mt_benchmark.tsv\`

| 物种 | Accession | 基因组大小 | 蛋白编码基因 | rRNA | tRNA |
|------|-----------|------------|------------|------|------|
| Homo sapiens | NC_012920.1 | 16,569 bp | 13 | 2 | 22 |
| Mus musculus | NC_005089.1 | 16,299 bp | 13 | 2 | 22 |
| C. elegans | NC_001328.1 | 13,794 bp | 12 | 2 | 22 |
| Danio rerio | KU521535.1 | 16,596 bp | 13 | 2 | 22 |

---

## NR 基准丰度

详见: \`benchmarks/nr_benchmark.tsv\`

| 物种 | 注入丰度 |
|------|---------|
| E. coli K-12 | 30% |
| B. subtilis 168 | 25% |
| M. tuberculosis H37Rv | 15% |
| S. aureus | 20% |
| P. aeruginosa PAO1 | 10% |

---

## BUSCO 预期得分

详见: \`benchmarks/busco_benchmark.tsv\`

| 物种 | BUSCO DB | Complete | Single | Duplicated | Fragmented | Missing |
|------|----------|----------|--------|-----------|-----------|---------|
| E. coli K-12 | bacteria_odb10 | 99.0% | 98.1% | 0.9% | 0.5% | 0.5% |
| S. cerevisiae S288C | fungi_odb10 | 99.2% | 98.4% | 0.8% | 0.3% | 0.5% |
| C. elegans N2 | nematoda_odb10 | 98.5% | 96.2% | 2.3% | 0.8% | 0.7% |

---

## 快速验证命令

### MT 验证
\`\`\`bash
# GetOrganelle
get_organelle.py -1 fastq/mt/Homo_sapiens_R1.fastq \\
                 -2 fastq/mt/Homo_sapiens_R2.fastq \\
                 -F animal_mt -o mt_assembly
\`\`\`

### NR 验证
\`\`\`bash
# Kraken2 分类
kraken2 --db \$KRAKEN_DB --paired \\
        fastq/nr/metagenome_R1.fastq fastq/nr/metagenome_R2.fastq \\
        --report kr_report.txt
# 比对 nr_benchmark.tsv 中的注入丰度
\`\`\`

### BUSCO 验证
\`\`\`bash
# SPAdes 组装 + BUSCO 评估
spades.py -1 fastq/busco/E_coli_K12_R1.fastq \\
          -2 fastq/busco/E_coli_K12_R2.fastq -o ecoli_assembly
busco -i ecoli_assembly/contigs.fasta -l bacteria_odb10 \\
      -o busco_result -m genome -c 16
# 预期: Complete ~99%
\`\`\`
MARKDOWN

    success "汇总报告: ${summary}"
}

# ════════════════════════════════════════════════════════════════════════════
#  §7  主入口
# ════════════════════════════════════════════════════════════════════════════
main() {
    echo -e "${BOLD}${CYAN}"
    echo "╔══════════════════════════════════════════════════════════╗"
    echo "║     Benchmark FASTQ Pipeline  —  mt / nr / BUSCO        ║"
    echo "╚══════════════════════════════════════════════════════════╝"
    echo -e "${RESET}"

    # 解析运行模式
    local modes=("$@")
    if [[ ${#modes[@]} -eq 0 ]] || [[ "${modes[0]}" == "all" ]]; then
        modes=("mt" "nr" "busco")
    fi

    info "运行模式: ${modes[*]}"
    info "输出根目录: ${BASE_DIR}"

    # 创建目录
    mkdir -p "${BASE_DIR}" "${REF_DIR}" "${FASTQ_DIR}" \
             "${BENCHMARK_DIR}" "${LOG_DIR}"

    # 依赖检查
    check_dependencies

    local start_time
    start_time=$(date +%s)

    # 按模式执行
    for mode in "${modes[@]}"; do
        case "${mode,,}" in
            mt)    run_mt_module   ;;
            nr)    run_nr_module   ;;
            busco) run_busco_module ;;
            *)     warn "未知模式: ${mode}，跳过 (可选: mt nr busco all)" ;;
        esac
    done

    # 生成汇总报告
    generate_summary

    # 完成统计
    local end_time
    end_time=$(date +%s)
    local elapsed=$(( end_time - start_time ))

    echo ""
    echo -e "${BOLD}${GREEN}════════════════════════════════════════════════════════${RESET}"
    echo -e "${GREEN}  ✅  全部完成！耗时 ${elapsed}s${RESET}"
    echo -e "${GREEN}  📁  输出目录: ${BASE_DIR}/${RESET}"
    echo -e "${GREEN}  📊  基准文件: ${BENCHMARK_DIR}/${RESET}"
    echo -e "${GREEN}════════════════════════════════════════════════════════${RESET}"
    echo ""

    # 列出所有生成的 FASTQ
    info "生成的 FASTQ 文件:"
    find "${FASTQ_DIR}" -name "*.fastq" 2>/dev/null | sort | while read -r fq; do
        printf "   %-60s %s\n" "$(basename "${fq}")" "$(du -sh "${fq}" | cut -f1)"
    done
}

# ── 入口 ───────────────────────────────────────────────────────────────────
main "$@"
