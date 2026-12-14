# 8 µm 空间转录组肿瘤区域识别

这套流程从 Visium HD 8 µm 表达矩阵和带细胞类型注释的单细胞参考开始，使用 RCTD 估计恶性和非恶性肝细胞权重，再识别肿瘤区域并在 H&E 图像上导出肿瘤外轮廓。每次运行处理一个样本。

## 从 Space Ranger 输出开始

- `--binned-root` 指向 Space Ranger 的 `square_008um` 目录，其中包含 `filtered_feature_bc_matrix.h5`、`spatial/tissue_positions.parquet`、`spatial/scalefactors_json.json` 和 `spatial/tissue_hires_image.png`。
- `--reference-h5` 指向 10x HDF5 格式的单细胞原始计数矩阵。使用与空间矩阵匹配的基因符号。
- `--reference-annotations` 指向 TSV 或 TSV.GZ，包含 `barcode`、`cell_type` 和 `nUMI` 三列。每个参考细胞一行，条码与参考矩阵一一对应，`nUMI` 为该细胞的总 UMI 数。肿瘤识别需要 `malignant_hepatocyte` 和 `nonmalignant_hepatocyte` 两类参考细胞。

RCTD 使用 R 4.5、Bioconductor 3.22 的 `spacexr` 1.2.0。所有样本数据和参考文件由运行者提供。在用于本流程的 R 环境中安装依赖。

```r
install.packages("BiocManager")
BiocManager::install(
    c("spacexr", "Matrix", "rhdf5", "SummarizedExperiment", "SpatialExperiment",
      "data.table", "R.utils", "jsonlite"),
    version = "3.22", ask = FALSE, update = FALSE
)
```

```bash
python -m pip install -r tumor_boundary_requirements.txt
python run_rctd_tumor_boundary.py \
  --sample sample01 \
  --binned-root /path/to/square_008um \
  --reference-h5 /path/to/reference_counts.h5 \
  --reference-annotations /path/to/reference_annotations.tsv.gz \
  --output-dir /path/to/output/sample01 \
  --cores 4
```

`prepare_positions.py` 导出全部 `in_tissue == 1` 的坐标，并核对坐标与矩阵的条码集合。随后 `run_rctd.R` 使用 `createRctd()` 默认参数及 `runRctd(rctd_mode = "doublet")`，将 `weights_full`、结果坐标、分类和运行参数写入 `rctd/results/`。接下来的肿瘤边界结果写入 `tumor_boundary/`。若没有种子连通区域达到下方阈值，流程会停止并保留已生成的 RCTD 输出。

## 从已有 RCTD 结果开始

在 `--rctd-root` 指定的目录中准备以下文件。文件名中的 `<sample>` 应与 `--sample` 一致。

| 文件 | 内容 |
| --- | --- |
| `results/<sample>_RCTD_weights_full.csv.gz` | `barcode`、`malignant_hepatocyte` 和 `nonmalignant_hepatocyte` |
| `results/<sample>_RCTD_result_coordinates.csv.gz` | RCTD 结果坐标及 `barcode` |
| `inputs/<sample>_tissue_positions.csv.gz` | 组织 bin 的 `barcode`、`array_row`、`array_col`。H&E 导出还需要 `pxl_row_in_fullres` 和 `pxl_col_in_fullres` |

将 `--spatial-dir` 指向 Space Ranger 的 8 µm `spatial` 目录，其中应包含 `tissue_hires_image.png` 和 `scalefactors_json.json`。

从仓库根目录执行以下命令可单独运行肿瘤边界阶段。

```bash
python -m pip install -r tumor_boundary_requirements.txt
python run_tumor_boundary.py \
  --sample sample01 \
  --rctd-root /path/to/rctd \
  --spatial-dir /path/to/spatial \
  --output-dir /path/to/output/sample01
```

## 肿瘤区域识别规则

1. **高置信肿瘤种子**。 `continuous_beta_mixture_tumor_map.py` 分别平滑恶性和非恶性肝细胞权重（高斯 σ 为 2 个 bin，即 16 µm），再计算平滑后的恶性占比。对原始肝细胞总权重 ≥0.10 的 bins 拟合三成分 Beta 混合模型。高恶性成分后验概率 ≥0.99 的候选种子经二值闭运算和 1,000-bin 最小连通成分筛选后写入 `seeds/`。
2. **Seeded-Otsu 肿瘤掩膜**。 `plot_seeded_otsu_tumor_regions.py` 在符合条件的 bins 上计算 Otsu 阈值，将候选区域与肿瘤种子合并，进行二值闭运算并保留与种子重叠的 8 邻域连通成分。结果将肿瘤种子与扩展区共同标记为肿瘤，并标记距离肿瘤掩膜 ≤50 µm 的外侧组织 bins。逐 bin 标签和样本汇总写入 `mask/`。
3. **H&E 边界导出**。 `plot_seeded_otsu_boundaries_on_he.py` 从最终肿瘤掩膜提取外轮廓，输出全分辨率与 hires 像素坐标，并叠加到 H&E。填孔仅用于轮廓提取。坐标和图像写入 `he_boundaries/`。

## Progenitor 热点识别

`call_progenitor_hotspots.py` 在已确定的肿瘤掩膜上运行。每次处理一个 8 µm 切片，不重新识别肿瘤，也不使用 HSC marker 或 HSC 富集结果选取热点。

输入文件可为 CSV 或 CSV.GZ。

| 参数 | 内容 |
| --- | --- |
| `--tumor-calls` | 肿瘤阶段的 `mask/<sample>_seeded_Otsu_tumor_calls.csv.gz`，包含所有组织 bins 的 `barcode`、`array_row`、`array_col` 和 `seeded_otsu_spatial_class` |
| `--weights` | 同一切片的 RCTD 权重。`--weight-format normalized`（默认）读取 `barcode` 和 `progenitor_weights_full_bin_normalized`；`--weight-format rctd-full` 读取 `barcode` 和 **全部**细胞类型的 `weights_full`，其中一列必须是 `Progenitor`（不区分大小写） |
| `--focus` | 明确指定要搜索的肿瘤连通区域，例如 `T1 T3`，或用 `all` 分别搜索全部 focus。复现已有分析时，请传入该分析预先指定的 focus |
| `--positions` 和 `--spatial-dir` | 可选，两项同时提供可输出 H&E 叠图。前者可用 RCTD 预处理生成的组织坐标文件，后者是 Space Ranger 的 8 µm `spatial` 目录 |

当前仓库的 RCTD 输出只有在参考细胞注释含有 `Progenitor` 且结果保留了该权重列时才可直接复用；否则，请使用含该类细胞的参考重新运行 RCTD，或提供已归一化的 Progenitor 权重。缺失条码表示未拟合，不能用零权重填补。

```bash
python -m pip install -r tumor_boundary_requirements.txt
python call_progenitor_hotspots.py \
  --tumor-calls /path/to/tumor_boundary/mask/sample01_seeded_Otsu_tumor_calls.csv.gz \
  --weights /path/to/rctd/results/sample01_RCTD_weights_full.csv.gz \
  --weight-format rctd-full \
  --focus T1 \
  --output-dir /path/to/output/sample01/progenitor_hotspots
```

1. **连续权重与空间平滑。** 原始 `weights_full` 模式下，每个 bin 的 Progenitor 权重除以该 bin 的全部细胞类型权重之和。计算每个组织 bin 周围半径 ≤48 µm（6 格）的算术平均，包含中心 bin。只有有权重的组织 bins 进入分子和分母；合法零值照常计入。平滑在搜索区域筛选之前进行，邻居可来自肿瘤内或外。
2. **固定肿瘤边界与搜索范围。** 将肿瘤种子和 Otsu 扩展区合并为肿瘤掩膜，按 8 邻域连通区域面积降序命名为 T1、T2 等。外部组织 bins 分配到最近的肿瘤连通区域。边界距离采用 8 µm 网格上的欧氏距离变换并减去半个 bin（4 µm），肿瘤内取负、外取正。每个指定 focus 只在所属的组织 bins 中搜索，覆盖肿瘤内部及边界外距离 **<50 µm** 的区域。
3. **逐 focus 调用热点。** 用搜索区域内所有有限的局部均值计算该 focus 的 Q95（线性插值），保留局部均值 ≥Q95 的候选 bins（含与 Q95 并列的 bins）。对候选 bins 使用 8 邻域连通分析，只保留 ≥100 bins（≥6,400 µm²）的连通区域。热点不填孔、不额外平滑。切片内按大小降序编号 H1、H2 等；面积相同时依次按 focus ID、中心行、中心列排序。

输出包含逐 bin 权重、focus、边界距离、候选和最终热点标签（`progenitor_hotspot_bin_calls.csv.gz`），各 focus 的阈值和筛选计数（`progenitor_hotspot_foci.csv`），热点面积和中心位置（`progenitor_hotspot_metadata.csv`），以及参数（`progenitor_hotspot_parameters.json`）。没有保留热点时仍导出表头和逐 bin 结果；没有可评分 bins 的 focus 不生成热点，阈值留空。可选 H&E 叠图同时输出 PNG 和 PDF。

## 固定热点的 stellate 信号富集

沿用已确定的 progenitor 热点和边界。`stellate_marker_panel.csv` 记录项目中优化后的两组 marker：**HSC identity = RBP1、RELN**；**HSC activation = LOX、CCL2**。以每个 8 µm bin 的原始 counts 分别计算两项 UCell（`maxRank = min(1500, 基因数)`），在样本内跳过缺失基因并输出覆盖表；一组全部缺失时该组不可评估。两项信号分别检验，不合并为一个分数。

### 输入和运行

每个切片提供一个 `SpatialExperiment` RDS。要求 `counts` assay 为基因 × bin 的原始计数，行名为基因符号，列名为 bin 条码。按条码把组织坐标、focus 和固定 hotspot 对齐到 `colData()`。下表列出必须字段以及与上游 `progenitor_hotspot_bin_calls.csv.gz` 的对应关系。

| `colData()` 字段 | 含义或来源 |
| --- | --- |
| `sample_id` | 每个输入一个唯一的切片 ID；可附 `patient_id`，仅用于报告 |
| `array_row`、`array_col` | 8 µm 整数格坐标；每个位置一行 |
| `nearest_tumor_focus` | 上游 `tumor_focus`，或原对象等价列 |
| `signed_tumor_distance_um` | 上游 `signed_distance_um`；肿瘤内为负，仅第一种背景需要 |
| `progenitor_hotspot_id`、`is_progenitor_hotspot` | 上游 `retained_hotspot_id`；固定热点 bins 为 H1、H2 等且布尔标记为真，其他 bins 的 ID 为空或 NA 且标记为假 |
| `progenitor_hotspot_tumor_focus` | 对固定热点 bins 填入所属的上游 `tumor_focus`，其他 bins 可留空 |

使用本页已有的 R 4.5 / Bioconductor 3.22 环境，并安装：

```r
BiocManager::install(c("SpatialExperiment", "SummarizedExperiment", "data.table", "UCell", "R.utils"),
                     ask = FALSE, update = FALSE)
```

```bash
Rscript run_stellate_pseudohotspots.R /path/to/output/background1 /path/to/slice1.rds /path/to/slice2.rds
Rscript run_stellate_periphery.R /path/to/output/background2 /path/to/slice1.rds /path/to/slice2.rds
Rscript test_stellate_workflow.R
```

可传入一个或多个切片；需要跨切片统一校正时，在同一次运行中传入全部切片。两种背景都不跨切片取 bins。设置 `STELLATE_NCORES` 可调整 UCell 的并行核数，默认 1。

### 两种背景与结果

1. **同 focus 严格匹配的 pseudo-hotspots。** 在真实热点所属 focus 内、距肿瘤边界的有符号距离 <50 µm 的非热点组织区域，随机抽种子并用 8 邻域扩展到与真实热点完全相同的 bin 数，不要求复制真实 footprint。真实和随机区域的距离中位数同在负侧或同在非负侧，中位数差 ≤8 µm，0%、10%…100% 距离分位数 RMSE ≤8 µm、最大差 ≤16 µm。不放宽标准，每个热点最多检查 10,000 个种子并接受 5,000 个不同区域。Δ 为真实热点均值减 null 中位数；单侧经验 P 为 `(1 + null ≥ observed 的次数) / (1 + 有效 null 区域数)`，无有效区域则为 NA，两个 signature 分别作 BH 校正。输出 `hotspot_mixed_niche_results_v2.csv` 以及匹配 QC、null 分布和缺失基因表。不同的 pseudo-hotspots 可能部分重叠，不能视为独立生物学重复。
2. **热点自身外围。** 取同一 focus 的实际组织 bins，并排除全部已定义的 hotspot bins。沿用归档距离近似 `max(0, 最近热点 bin 中心距 − 8 µm)`；Near 为 `[0, 50) µm`，Far 为 `[50, 100] µm`。比较 Hotspot vs Near、Hotspot vs Far、Near vs Far。Δ 为前组均值减后组均值；P 来自双侧 Wilcoxon 秩和检验，BH 校正在各 signature × comparison 内跨热点进行。输出 `hotspot_self_periphery_wide_results.csv`、三层描述统计、长格式检验结果、逐 bin 区域和缺失基因表。

原始 P 阳性要求两项 Δ 均 >0 且两项 P 均 <0.05，并另外输出 FDR 阳性标记。优化后的 panel 属于探索性结果；bin 级 Wilcoxon 没有校正空间自相关。两类信号在同一区域富集不能证明来自同一细胞。这套脚本不重新定义热点、不重跑 marker 搜索，也不应用早期版本的 pericyte/VSMC 排除。
