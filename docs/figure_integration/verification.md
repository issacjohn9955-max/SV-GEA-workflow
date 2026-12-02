# 图件整合验证

冻结数据及模型输出沿用原 Git blob。此处记录 2026-12-02 整合时的实跑核验。

| 核验 | 结果 |
| --- | --- |
| 冻结面板和存储 | `tests/verify_final_panel.py final_panel/run.json` 通过。1,505 个个体、84 个环境组、79,200 条图记录、样本顺序、映射、气候和分块均一致。受锁面板和拆分存储回归检查通过。 |
| 1,505 只 Chr1 pilot 复跑 | 在新目录从冻结 BCF 重跑，12/12 阶段完成。冻结输入和统计表内容一致，三份偏秩 gzip 文件仅封装字节不同。按归档预期表验证，模型摘要、空间预测、区块和三套 RDA 置换均通过。 |
| 自动绘图入口 | 同一 pilot 先经 `SV_RENDER_FIGURES=1` 生成 17 张诊断，再以 `SV_RENDER_FIGURES=main` 复用 12 个统计检查点并生成 Fig. 1–4。状态为 4/4，验收通过。替换压缩封装可接受，篡改统计内容和历史队列输入均被主图入口拒绝。 |
| Fig. 1 | 1,505 GEA 和 1,523 QC 各自重绘，20 PNG、20 SVG、20 TSV、2 JSON 均字节一致。验证组数、分类、只数、覆盖点和映射。 |
| Fig. 2 | 9 个面板重绘，9 PNG、4 TSV、1 JSON 均字节一致。84 个代理点的五项 WorldClim 值均通过，绝对误差最大约 4.94×10⁻⁷（容限 10⁻⁴）。 |
| Fig. 3 | B–G 共 10 个面板重绘，10 PNG 和 9 TSV 均字节一致。独立核对 BH、配对键、PC 交并集、可检验分母、RDA 约束轴和门控。PC3、5、10 的全局 P 为 0.160、0.085、0.105，合格轴及门控候选为零。 |
| Fig. 1–3 PDF | 共 39 个 PDF 与旧成品按 85 dpi 渲染逐像素一致。文件级比对因 PDF 导出元数据有差异。 |
| Fig. 4 | A–G 全部重绘。70 个设计、280 个导出和 114 份 TSV/JSON 与分支成品逐字节相同。经原验证器检查 DPI、PDF 页、SVG 可编辑位点标签、地理符号间距和面积、分型计数、LD、断点和注释邻域。 |
| 补充和历史 | 23 张 R 面板和 5 张地图实际重绘，全部 PNG 和 SVG 与原版一致。通用入口复现 17 张实测诊断、14 张模拟扩展。两个已发布 pilot 图册的 SHA 清单通过。历史统计文件通过核验，原整份 `pilot/SHA256SUMS` 仅 `README.md` 项在基线已失败。 |
| 静态依赖 | 核查 56 个 Python、94 个 JSON、37 个 R 文件及所有 Shell 入口的语法。迁移后源码、配置和 Markdown 中的原工作路径清理通过，历史清单保留原路径。 |
| 成品与链接 | `tests/verify_figure_release.py` 检查 805 个本地 Markdown 链接和锚点、12 份 SHA 文件，以及 94 个规范成品实例的 169 PNG、94 PDF、75 SVG。 |
| 论文与 PPT | Pandoc 和 python-pptx 实际构建。31 张 Word、48 张 PPT 内嵌 PNG 的 SHA 与源稿逐张一致。LibreOffice 转为 24 页 Word PDF、53 页 PPT PDF，检查样页、候选和补充图章节。 |
| 视觉核对 | 比较两个旧实测图册、23 张 R 旧图、5 张 QC 地图、14 张模拟模板与全部新版论文图的缩略面板。查阅 Fig. 4 主候选 PPT 版和汇报中 Fig. 1、2、4 及 QC 地图代表页。重点检查组别、轴、范围、图例与坐标。密集图使用单页 PDF 或原大 PNG 查看。 |

实跑环境为 Python 3.14.7、NumPy 2.5.3、pandas 3.0.5、SciPy 1.18.1、scikit-learn 1.9.1、Pillow 12.3.0、Matplotlib 3.11.1、R 4.5.3、LEA 3.19.8、vegan 2.7.6、permute 0.9.10、jsonlite 2.0.0、bcftools 1.24、Pandoc 2.9.2.1 和 python-pptx 1.0.2。工作区的统计 R 包使用 `SV_R_LIBRARY` 指定额外库。地图及出版状态的待办见[审计摘要](README.md)。
