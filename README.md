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
