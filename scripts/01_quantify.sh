#!/bin/bash
# =============================================
# 01_quantify.sh
# 功能: 构建Salmon索引 + 对两个样本进行转录本定量
# 内存: 峰值 < 2 GB，安全适配内存小于3GB
# 用法: bash scripts/01_quantify.sh
# =============================================

set -e  # 遇到错误立即停止

# 进入项目根目录（脚本在 scripts/ 下，回到上一级）
cd "$(dirname "$0")/.."

# ---------- 1. 构建Salmon索引（如果尚未构建） ----------
if [ ! -d "references/athal_index" ]; then
    echo "===== 正在构建Salmon索引 ====="
    salmon index \
        -t references/Arabidopsis_thaliana.TAIR10.cdna.all.fa \
        -i references/athal_index
    echo "===== 索引构建完成 ====="
else
    echo "===== 索引已存在，跳过构建 ====="
fi

# ---------- 2. 创建定量结果输出目录 ----------
mkdir -p results/salmon

# ---------- 3. 定量对照组 SRR11359743 (截取前200万Spot) ----------
echo "===== 正在定量对照组 SRR11359743 (截取前200万Spot) ====="
salmon quant \
    -i references/athal_index \
    -l A \
    -1 <(zcat data/raw_fastq/SRR11359743_1.fastq.gz | head -n 8000000) \
    -2 <(zcat data/raw_fastq/SRR11359743_2.fastq.gz | head -n 8000000) \
    -p 2 \
    --validateMappings \
    --gcBias \
    -o results/salmon/SRR11359743

# ---------- 4. 定量处理组 SRR11359746 ----------
echo "===== 正在定量处理组 SRR11359746 (截取前200万Spot) ====="
salmon quant \
    -i references/athal_index \
    -l A \
    -1 <(zcat data/raw_fastq/SRR11359746_1.fastq.gz | head -n 8000000) \
    -2 <(zcat data/raw_fastq/SRR11359746_2.fastq.gz | head -n 8000000) \
    -p 2 \
    --validateMappings \
    --gcBias \
    -o results/salmon/SRR11359746

echo "===== 定量全部完成! 输出位于 results/salmon/ 下 ====="
