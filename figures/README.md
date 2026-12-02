# 现行主图工作流

从[当前成品](../figures_current/)浏览正式论文图件。[补充图](supplement/)另列 QC、历史与试跑诊断。目录中的正式全基因组状态按实际数据验收记录更新。

| 图 | 数据范围 | 来源、代码、验收 |
| --- | --- | --- |
| Fig. 1 | 冻结 GEA 1,505 只、84 个环境代表点。QC 1,523 只版本独立存于 `fig1/output/qc/`。 | [Fig. 1](fig1/) |
| Fig. 2 | 同一冻结面板的 84 个环境组等权环境摘要。 | [Fig. 2](fig2/) |
| Fig. 3 | 冻结 1,505 只在 Chr1:1–10 Mb 的实验复现，提供 B–I。Fig. 3A 接口就绪，等待正式全基因组关联结果。 | [Fig. 3](fig3/) |
| Fig. 4 | 同一 pilot 的五个候选—环境组合，提供 A–G。正式全基因组精细分析待完成。 | [Fig. 4](fig4/) |
| Fig. 5 | 84 个环境组、34 个区块的 pilot 空间预测和诊断。 | [Fig. 5](fig5/) |

## 复现命令

主图使用 Python 3.11+ 和根目录 `requirements.txt`。Fig. 1 需要带 Cairo 的 R、jsonlite 与 Pillow。Fig. 2 和 Fig. 4B 需要本地 WorldClim 2.1 5 弧分 TIFF，Fig. 4 需要 bcftools 和 Poppler 的 `pdfinfo`。注释源提取命令和依赖见 Fig. 4。Markdown 链接验收需 Pandoc。当前发布交付论文图和图注，论文稿与汇报集中制作。

```bash
export SV_WORLDCLIM_RASTERS=/path/to/worldclim-5m-tiffs
python3 figures/render_main.py --figures 1 2 3 --out runs/current_plots
bash figures/fig4/scripts/render_background --out runs/fig4
bash figures/fig4/scripts/render_status
python3 figures/fig4/scripts/utils/validate.py --out runs/fig4
python3 figures/build_gallery.py --check
python3 tests/verify_figure_release.py
bash publication/build_documents.sh
python3 publication/verify.py
```

`figures/render_main.py --out DIR` 可完整生成 Fig. 1–5 的论文版。完成的每张图按输入和成品 SHA-256 复用。`SV_RENDER_FIGURES=main` 可从 `start.sh` 自动触发，并继承统计任务的后台运行、重试与进度。用 `--run` 指定试跑重放时，归档输入、配置和统计文件内容须与发布的 pilot 一致，压缩文件以解压后的字节校验。正式 1,505 只流程仅自动重绘 Fig. 1–2。历史、合成或自定义运行可用 `SV_RENDER_FIGURES=1` 或 [通用诊断入口](supplement/)从自身统计结果绘图。

[共享素材和契约](shared/) · [依赖审计、替代关系及验证记录](../docs/figure_integration/)

## v2 论文图重放

```bash
SV_PYTHON=python3 SV_WORLDCLIM_RASTERS=/path/to/worldclim-5m-tiffs \
  bash figures/replay_v2_background.sh runs/paper-v2
bash figures/replay_v2_status.sh runs/paper-v2
python3 figures/build_gallery.py --check
python3 tests/verify_figure_release.py
python3 tests/verify_scientific_figures_v2.py
```

工作目录可为各 Figure 按来源生成派生数据和验收记录。Fig. 5 的默认绘图输入是随图交付的已核验实测 OOF。训练折级重算及复现完整命令见 [Fig. 5](fig5/)。可用 `--figures 5` 只生成 Fig. 5。历史文档和图件继续保留供追溯。
