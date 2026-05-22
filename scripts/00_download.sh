#!/bin/bash
# =============================================
# 00_download.sh
# 功能: 下载拟南芥 RNA-seq 原始数据（ENA 直接下载 FASTQ）
# 项目: DNRR 转录组分析
# 用法: bash scripts/00_download.sh
# =============================================

# 创建原始数据目录
mkdir -p data/raw_fastq && cd data/raw_fastq

echo "===== 开始下载对照组 SRR11359743 ====="
# 使用 aria2c 多线程下载，支持断点续传
aria2c -x 4 -s 4 -c http://ftp.sra.ebi.ac.uk/vol1/fastq/SRR113/043/SRR11359743/SRR11359743_1.fastq.gz
aria2c -x 4 -s 4 -c http://ftp.sra.ebi.ac.uk/vol1/fastq/SRR113/043/SRR11359743/SRR11359743_2.fastq.gz

echo "===== 开始下载处理组 SRR11359746 ====="
aria2c -x 4 -s 4 -c http://ftp.sra.ebi.ac.uk/vol1/fastq/SRR113/046/SRR11359746/SRR11359746_1.fastq.gz
aria2c -x 4 -s 4 -c http://ftp.sra.ebi.ac.uk/vol1/fastq/SRR113/046/SRR11359746/SRR11359746_2.fastq.gz

echo "===== 所有文件下载完成！====="
echo ""
echo "提示: 如果 aria2c 下载速度过慢，可在宿主机上用迅雷/IDM 下载以下链接，"
echo "      然后通过共享文件夹或 WinSCP 将 .fastq.gz 文件放入 data/raw_fastq/ 目录。"
echo "      下载链接:"
echo "      http://ftp.sra.ebi.ac.uk/vol1/fastq/SRR113/043/SRR11359743/SRR11359743_1.fastq.gz"
echo "      http://ftp.sra.ebi.ac.uk/vol1/fastq/SRR113/043/SRR11359743/SRR11359743_2.fastq.gz"
echo "      http://ftp.sra.ebi.ac.uk/vol1/fastq/SRR113/046/SRR11359746/SRR11359746_1.fastq.gz"
echo "      http://ftp.sra.ebi.ac.uk/vol1/fastq/SRR113/046/SRR11359746/SRR11359746_2.fastq.gz"
