# Fig. 4B · Geographic distribution of ALT allele frequency

- [SV000001443_A1 × BIO18](output/pilot/SV000001443_A1__BIO18/)
- [SV000000026_A1 × BIO3](output/pilot/SV000000026_A1__BIO3/)
- [SV000000026_A1 × BIO15](output/pilot/SV000000026_A1__BIO15/)
- [SV000001444_A1 × BIO15](output/pilot/SV000001444_A1__BIO15/)
- [SV000001444_A1 × BIO18](output/pilot/SV000001444_A1__BIO18/)

每个组合提供 relief, worldclim 的论文 PNG/PDF/SVG 和 PPT PNG。组合间的来源、参数和候选级统计见[总说明](../README.md)及[候选清单](../shared/candidate_registry.tsv)。

## 图注 · Caption

**中文。** 分别用 Natural Earth 地形晕渲和对应 WorldClim 2.1 代表点气候栅格绘制世界、亚洲及中国和邻近地区。酒红扇区为目标 ALT，浅灰为 REF。程序在有其他 ALT 时以独立颜色显示。各视图内饼面积严格与有效分型个体数成比例，局部位移通过引线连接代表坐标。五个候选在全部 84 组均可估计。坐标是环境代表位置。气候底图颜色范围使用该栅格全陆域第 2–98 百分位。中国细图沿用历史地图素材，正式审图状态待核实。

**English.** The relief and climate versions each show world, Asia, and China with neighboring regions. Burgundy shows the focal ALT and light gray the REF allele. The plotting code assigns a separate color to other ALT alleles when present. Pie area is proportional to the number of called chickens within each view. Leaders connect shifted markers to representative environmental locations. All 84 groups have estimable frequencies for these candidates. Climate colors span the global raster's 2nd to 98th land percentiles. The historical China geometry awaits publication map review.

## 复现与验证

从 Fig. 4 目录运行 `python fig4B_geographic_frequency/scripts/plot.py`。若只重绘主候选，追加 `--locus SV000001443_A1 --environment BIO18`。

B 需要 WorldClim 的 5 arc-min BIO3、BIO15、BIO18 GeoTIFF，使用 `--rasters /path/to/tif`。

[派生表](data/) · [验证记录](validation/) · [输入检查点](validation/inputs.json) · [输出验证](validation/outputs.json)
