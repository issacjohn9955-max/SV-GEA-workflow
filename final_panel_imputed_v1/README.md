# 选择性 SV 自填充面板

版本 chicken_sv_gea_1505_sv_only_imputed_v1。包括原始冻结面板的 1,505 只鸡、79,200 条图记录和 79,173 个 ALT 特征。原始记录、等位序列、样本次序和 115,393,550 个完整原始 GT 经过逐字段回读核对。补充 54,344 个 GT，保留 3,748,106 个未解决或部分缺失 GT。

分块格式沿用原面板。运行 `python3 scripts/restore_panel_data.py final_panel_imputed_v1` 后，验证 genotypes.gt.bcf 的 SHA-256 为 `b14c4709878387ca275bb631e0889c66e01dc5eeb58e03b229167130d228efe7`。FORMAT/GS 为 1 表示原始观测，2 表示接纳填充，0 表示未解决或部分缺失。三类均按原记录和样本顺序索引。

- `pca_scores.tsv.gz` 保存 50 个主成分，PC5 和 PC10 来自同一分解。
- `pca_marker_index.tsv.gz` 保存 41,563 个 PCA 标记，marker 字段编码原始 BCF 一起始记录序号和 ALT 索引。
- `full_server_manifest.json` 记录服务器面板与逐染色体 GP、DS、接纳位置的校验和。逐个体概率文件保存在服务器的运行目录。
- [参数决策报告](../docs/parameter_freeze/README.md) 记录 LFMM2 校准状态与统计结果。正式模型配置须通过校准验收后启用。
