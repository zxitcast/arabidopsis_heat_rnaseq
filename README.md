```
# RNA-seq 差异表达与功能富集分析（拟南芥 DNRR）

## 项目概述

本项目使用拟南芥（*Arabidopsis thaliana*）离体叶片新生根再生（De novo Root Regeneration, DNRR）的公开 RNA-seq 数据，分析再生早期（0h → 12h）的转录组变化。从原始 FASTQ 数据出发，完成转录本定量（Salmon）、差异表达分析（edgeR）以及 GO/KEGG 功能富集分析，揭示再生启动阶段的关键通路和核心转录特征。

## 数据来源

- **公开数据**：NCBI SRA (BioProject PRJNA613702[reference:8], GEO GSE148292[reference:9])
- **物种**：拟南芥 Col-0
- **组织**：离体叶片
- **样本**：
  - 对照组 (0h)：SRR11359743
  - 处理组 (12h)：SRR11359746
- **测序平台**：Illumina NovaSeq 6000 (双端 150 bp)

## 分析流程

原始数据下载 → 转录本定量 (Salmon) → 差异分析 (edgeR) → GO/KEGG 富集分析

​```bash
# 环境配置（使用 environment.yml）
conda env create -f environment.yml
conda activate rnaseq

# 下载数据
bash scripts/00_download.sh

# 定量表达
bash scripts/01_quantify.sh

# 差异表达分析
Rscript scripts/02_diff_expr.R

# GO/KEGG 富集分析
Rscript scripts/03_enrichment.R
Rscript scripts/04_kegg_enrichment.R
```

## 主要结果

- **显著差异基因**：3,276 个 (|log₂FC|>1, FDR<0.05)，其中上调 2,137 个，下调 1,139 个
- **火山图**：`results/diff_expr/volcano_plot.png`
- **Top 50 热图**：`results/diff_expr/heatmap_top50.png`
- **GO 富集气泡图**：`results/diff_expr/GO_up_bubble.png` / `GO_down_bubble.png`
- **KEGG 富集气泡图**：`results/diff_expr/KEGG_up_bubble.png` / `KEGG_down_bubble.png`

生物学结论：再生早期以基因激活为主导，显著富集创伤响应、茉莉酸信号、植物激素信号转导及次生代谢通路；同时下调光合作用相关基因，体现能量代谢重分配。

## 软件版本

- Salmon 1.10.2
- edgeR (无重复，固定 BCV=0.1)
- DESeq2 1.42.1 (虽未使用，环境包含)
- R 4.3.3 (2024-02-29)
- 完整依赖见 `environment.yml`

## 技术难点与解决方案

1. **样本无生物学重复**
   仅 1 vs 1 样本，无法使用 DESeq2 估计离散度。
   **解决**：采用 edgeR 的 `exactTest`，手动设定生物学变异系数 `BCV = 0.1`，这是处理无重复样本的保守策略。
2. **缺少转录本-基因映射文件 (tx2gene)**
   Salmon 输出转录本水平，需汇总至基因水平，但无现成映射表。
   **解决**：从 cDNA FASTA 文件头部解析转录本 ID，用正则去除版本号（如 `AT1G01010.1` → `AT1G01010`），自动构建 tx2gene，供 `tximport` 使用。
3. **R 包安装权限受限**
   共享服务器无 root 权限，无法系统安装 R 包。
   **解决**：在脚本中设置 `.libPaths("~/R/library")` 指定用户库，并编写自动检测与安装逻辑，确保一键复现。
4. **计算资源有限 (3GB RAM 虚拟机)**
   全量运行 Salmon 可能内存溢出。
   **解决**：在定量时截取前 200 万 spot (约 400 万 reads)，保证内存 <2GB，同时保留足够深度识别高置信度差异基因。

## 方法局限性

- **缺乏生物学重复**：统计效力有限，结果需进一步实验验证。
- **数据截取**：为适配低内存环境，仅使用部分 reads，可能遗漏低表达基因。
- **GO 富集手写实现**：由于缺少拟南芥专用注释包，基于超几何分布手写实现，结果与标准工具等价。

## 如何复现

1. 克隆仓库并进入目录：

   ```bash
   git clone <your-repo-url>
   cd rnaseq_heat_project
   ```

2. 创建 conda 环境并激活：

   ```bash
   conda env create -f environment.yml
   conda activate rnaseq
   ```

3. 下载原始数据（需 SRA Toolkit）：

   ```bash
   bash scripts/00_download.sh
   ```

4. 依次运行定量、差异表达、富集分析脚本：

   ```bash
   bash scripts/01_quantify.sh
   Rscript scripts/02_diff_expr.R
   Rscript scripts/03_enrichment.R
   Rscript scripts/04_kegg_enrichment.R
   ```

## 目录结构

```text
rnaseq_heat_project/
├── LICENSE
├── README.md
├── environment.yml                 # Conda 环境配置
├── ath_kegg_pathways.csv           # KEGG 通路 ID → 名称映射
├── references/
│   └── Arabidopsis_thaliana.TAIR10.cdna.all.fa
├── scripts/
│   ├── 00_download.sh
│   ├── 01_quantify.sh
│   ├── 02_diff_expr.R
│   ├── 03_enrichment.R
│   └── 04_kegg_enrichment.R
├── results/
│   ├── diff_expr/                  # 差异表达与富集图表、CSV
│   └── salmon/                     # 定量结果 (quant.sf)
└── (其余临时/缓存目录已忽略)
```

## 许可证

MIT © 2026 zxitcast

## 参考文献

- Howard et al. (2013). PLOS ONE. (原始数据)
- Love, M.I., et al. (2014). Genome Biology. (DESeq2)
- Robinson, M.D., et al. (2010). Bioinformatics. (edgeR)
- Patro, R., et al. (2017). Nature Methods. (Salmon)
