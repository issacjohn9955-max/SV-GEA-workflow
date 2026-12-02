# 最终1505只的第1号染色体10 Mb试跑

使用冻结最终面板全部1505只、84环境组、34空间区块；VCF POS范围1:1–10,000,000，1,452条实测图记录。
与历史1484只公开试跑保持相同模型设置：PC3/5/10，LEA LFMM2 K=5，199次区块内置换，种子20261201，相同嵌套空间机器学习参数。
逐位点可估性可能因样本变化而不同；本试跑不会更改1505最终名单。

```bash
bash start.sh final_panel_pilot/run.json runs/final1505_chr1_10mb
```

基因型、样本、环境及配置由manifest.json锁定；环境来源精度见environment_provenance.tsv，区域代理不等于采样GPS。
