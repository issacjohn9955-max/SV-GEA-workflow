# 共用绘图库、素材与数据接口

- [地图资产](assets/)提供 Natural Earth 国界和 1:50m 晕渲，以及历史项目的省界与海域文件。
- [配色与字体](appearance.json)统一气候变量和群体分类配色。将共用字体设定由 R、Matplotlib 和 PPT 各自加载。保留各图所需字号和版式。
- [跨图接口](contract.py)固定队列分类和环境数据位置。Fig. 1 按冻结样本 ID 生成分类，Fig. 3D 使用其中 GEA 分类，Fig. 4D 使用相同审核品种字典。Fig. 2 的环境组表及 Fig. 3–4 的入模组均以冻结设计为基准。
- [统计输出读取与通用绘图](core.py)按同一运行的 ALT ID、物理坐标、环境变量和模型参数读取。[扩展绘图](extended.py)接收有明确来源标签的外部统计表。
- [主图清单接口](catalog.py)为成品索引和 PPT 提供图片的规范路径及范围。名称相同的 QC、GEA 与 pilot 文件通过路径和目录口径区分。

Fig. 1–2 的观察单位分别为个体和等权环境组。Fig. 3–4 关联统计以 ALT locus 或 ALT locus–environment 为键。RDA 使用多环境整体门控。候选区域沿用 GRCg7b Chr1 的 1-based 坐标，地图点位为环境代理位置。
