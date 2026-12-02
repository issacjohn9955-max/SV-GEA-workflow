# Figure 2 — Environment

Independent, unassembled panels for the frozen final panel: 1,505 chickens, 84 environmental groups and 34 spatial blocks. Each group has equal weight; the 1,505 chickens are not treated as independent climate observations. Group representative points are not actual sampling GPS coordinates. Climate maps depict climate variables, not ecological suitability.

## Panels and captions

- **A** (`A_bio3`, `A_bio15`, `A_bio18`, `A_wind`, `A_srad`): WorldClim 2.1, 1970–2000, 5 arc-minute climate surfaces and 84 representative points, on a common geographic longitude/latitude extent. Colour scales are clipped at the global 2nd and 98th percentiles for readability; the extended colourbar indicates values beyond the endpoints. Thin boundaries show Chinese provinces where available. BIO3 is isothermality (index); BIO15 precipitation seasonality (CV, %); BIO18 precipitation of the warmest quarter (mm); WIND annual mean wind speed (m/s); SRAD annual mean solar radiation (W/m²).
- **B** (`B_raincloud`): Group-level observations, half-density, box and whiskers for each variable on its original scale. Points are horizontally jittered for visibility; each point is one of 84 groups.
- **C** (`C_pearson`): Lower-triangular Pearson correlations across equally weighted groups. Spearman correlations are supplied as data only.
- **D** (`D_vif`): Variance inflation factors for the five climate variables only, from the frozen group summary. The dashed line marks VIF = 5.
- **E** (`E_extremes`): Three lowest and three highest environmental groups for each variable. This describes environmental gradients without selection-signal analysis or significance inference. No reliable group-to-breed or region names were available in the permitted input files.

Each output is provided as a 600 dpi PNG and a PDF. The map style and provincial boundary data are adapted from [Figures/fig2_environment](https://github.com/issacjohn9955-max/Figures/tree/main/fig2_environment); map colour and representative-point styling also draw on Yuan et al. (2026), DOI: 10.24272/j.issn.2095-8137.2025.592, Figure 2.

## Data and reproducibility

Input tables are `final_panel/groups.tsv`, `environment_dictionary.tsv`, `environment_group_summary.tsv`, `environment_correlations.tsv`, and `climate_validation.json`. Point sampling follows `tests/check_climate.py`; the existing `figures/shared/core.py` environment function was consulted. Raw rasters are external and are not included. WIND is the arithmetic mean of the 12 monthly rasters; SRAD is the arithmetic mean of the 12 monthly rasters divided by 86.4. NoData cells are masked; monthly means require all 12 months. `validation/raster_validation.json` records a fresh comparison of all five extracted values for all 84 groups, with an absolute tolerance of 1e-4. If input rasters are missing, their paths are written to `validation/missing_rasters.txt` and available maps and other panels still render; full five-variable raster validation requires all inputs.

From the repository root, with Python packages numpy, pandas, scipy, Pillow and matplotlib installed:

```bash
python3 figures/fig2/scripts/plot_fig2.py --rasters /path/to/worldclim-5m-tiffs --out runs/fig2
```

Derived group values, extremes and Pearson/Spearman matrices are in `data/`. The province GeoJSON comes from the reference figure library. The map uses longitude/latitude coordinates; its global extent includes all representative points and does not represent equal areas.

[Source and output checksums](validation/SHA256SUMS) · [Climate extraction validation](validation/raster_validation.json) · [All exports](../../figures_current/fig2/)

## v2 · Climate maps and group-level structure

[新版面板](../../figures_current/fig2/)包括使用同一范围、经纬度投影及代理点样式的五张 WorldClim 图。WorldClim 2.1 为 1970–2000 常年值、5 弧分。所有 84 个代理点通过独立重提。风速取十二个月平均。太阳辐射取十二个月平均后除以 86.4，以 W/m² 表示。缺失编码不参与色阶估计，月平均要求 12 个月均有效。各变量使用全球有效栅格的第 2 与第 98 百分位配色，超界像素保留端点颜色。精确阈值见[核验记录](validation/v2_worldclim_render.json)。底图边界待正式审图。

[环境 PCA](data/v2/)对 84 个环境组等权，五气候变量以组间样本标准差标准化后作精确 SVD。载荷为变量与得分的相关系数，biplot 中箭头放大 2.5 倍便于显示。类别以组内超过半数的审核分类确定。组内构成和按类别覆盖可查[得分表](data/v2/scores.tsv)。相关及分布使用环境组作为观察单位。VIF 图区分纯气候设计与显式 PC3、经纬度协变量的组层和个体层设计，后者的完整表含所有项与 PC 配置。极端组的登记名称、样本数与坐标代理来源见[极端组追踪表](data/v2/extremes.tsv)。极端组是气候分布的描述性统计。

Fig. 2G 等待完整的候选变量目录及筛选记录。已验证的五种气候指标用于当前分析，完整选优所需的候选输入及预先确定的标准仍有缺项。

```bash
python figures/fig2/scripts/plot_climate_maps.py --rasters "$SV_WORLDCLIM_RASTERS" --out runs/fig2-v2
python figures/fig2/scripts/plot_climate_structure.py --out runs/fig2-v2
```

**中文图注。** A，五气候变量的常年栅格及环境代理点。B，环境组的气候分布及按审核类别分层的雨云图。C，Pearson 与 Spearman 环境相关。D，纯气候与显式协变量设计的 VIF。E，每气候变量高低各三组，标明组号与样本量。F，84 组的气候主成分、变量载荷、解释率及类别覆盖。

**English caption.** A, Long-term climate surfaces and representative environment coordinates. B, Group-level climate distributions and raincloud plots stratified by audited population category. C, Pearson and Spearman climate correlations. D, Variance inflation factors for climate-only and explicit covariate designs. E, Three lowest and three highest groups per climate variable with group IDs and chicken counts. F, Climate principal components, loadings, explained variance and category coverage among the 84 groups.
