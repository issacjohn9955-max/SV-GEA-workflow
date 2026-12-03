# Workflow development v2 · 阶段性科研交付

**正式全基因组 GEA 尚未启动，生产准入未通过。** 本目录为本次授权的一次性可编辑文稿与汇报样例。后续在正式结果获得后按明确授权集中更新。

| 内容 | 交付 |
|---|---|
| 英文 Word 范文 | [DOCX](manuscript/manuscript_en.docx) · [PDF](manuscript/manuscript_en.pdf) · [源稿](manuscript/manuscript_en.md) |
| 30 页中文科研汇报 | [PPTX](presentation/research_report_zh.pptx) · [PDF](presentation/research_report_zh.pdf) · [源稿](presentation/slides_source.json) · [中文讲解备注](presentation/speaker_notes_zh.md) |
| 溯源与替换 | [图件](figure_manifest.tsv) · [数字](statistic_provenance.tsv) · [正式结果替换](production_update_manifest.tsv) · [文稿视觉验收](validation/README.md) |

历史范文及 53 页汇报从备份仓库提交 `e2362333bd48cdcf9a23c939ebfd85860b3b4a6e` 读取。沿用先交代研究队列和证据性质、再进入方法和图件的叙述结构。历史 Figures 和 figures1123 的主分支参考版本分别为 `dddb1c581fd1169d1b3d2c691d017eca804da7a4` 和 `9604ee0658efd6074177d1655bb5f57c0719a009`。备份仅作只读参考。

论文和 PPT 的来源图件保持数据版本和用途标记。原始论文和演示图件分别保存在各 Figure 模块。论文正式结果占位符、作者和声明信息可按清单单独维护。幻灯片文本、表格和版式可直接编辑，科研图以原生绘图工程和单独的派生数据维护。

复现只需运行 `python build_office.py`（Python 依赖 Pillow、python-pptx，并需要 Pandoc），随后用 LibreOffice 打开并导出 PDF。此构建命令不属于日常工作流。完整科研记录见 [验证报告](../../../docs/workflow_development_v2/)。
