"""Assemble the editable manuscript, render math as vector paths, and export."""
from pathlib import Path
import re
import subprocess
import sys
import os

import matplotlib
matplotlib.use("Agg")
from matplotlib.mathtext import math_to_image
from matplotlib.font_manager import FontProperties
import pandas as pd
from weasyprint import HTML

ROOT=Path(__file__).resolve().parents[1]
REPORT=ROOT/"reports"
RESULTS=ROOT/"results"
BUILD=ROOT/"private/report-build"
NAME="ChickenSV_Transformer_Demo_Report_CN"


def load(file):
    return pd.read_csv(RESULTS/file,sep="\t")


def chapter(name,title=None):
    text=(REPORT/name).read_text().strip()
    if title:
        text=re.sub(r"^# [^\n]+", "# "+title,text,count=1)
    return text


def assemble():
    m=load("main_metrics.tsv").set_index("model")
    r=load("representation_diagnostics.tsv")
    r=r[r.PC==1].set_index("method")
    e=load("environment_oof_metrics.tsv")
    a=e.pivot(index="variable",columns="model",values="rmse")
    b=load("main_thresholds.tsv").query("target=='strict'").set_index("model")
    v=load("fold0_metrics.tsv").set_index("model")
    return f"""# 摘要与主要发现

ChickenSV-Transformer v0.1 在真实鸡结构变异上训练两层局部双向 Encoder。原观测冻结面板含 1,505 只鸡，模型使用四条染色体上的 3,965 个二倍体 SV。独立主测试为 227 只鸡，五种遮蔽情景共 {int(m.loc['T1','n']):,} 个人工遮蔽 GT。以亲缘连通分量约束训练、验证和测试切分，另进行了完整空间区块留出。

| 问题 | 实验答案 |
|---|---|
| 模型能否读取个体遗传信息 | T1 一致率 {m.loc['T1','accuracy']:.2%}、NRC {m.loc['T1','nrc']:.2%}。保留频率、破坏同鸡可见上下文后，一致率降至 {m.loc['T_context_shuffled','accuracy']:.2%}。 |
| 恢复性能与基线 | B0 众数 {m.loc['B0','accuracy']:.2%}，B2 CNN {m.loc['B2','accuracy']:.2%}，B1 局部供体 {m.loc['B1','accuracy']:.2%}。空间折一致率 T1 {v.loc['T1','accuracy']:.2%}、B1 {v.loc['B1','accuracy']:.2%}。主实验结果不支持替代供体方法。 |
| 能否提高可靠覆盖 | 在验证集选择 96.9% 一致率和 80% NRC 的工作点，测试接纳 T1 {b.loc['T1','test_coverage']:.2%}、B1 {b.loc['B1','test_coverage']:.2%}。T1 接纳一致率 {b.loc['T1','test_accuracy']:.2%}，低于目标。 |
| 预训练表征是否优于 PCA | 测试前五轴质心分类 macro-F1：GT PCA {r.loc['gt_pca','nearest_centroid_macro_f1']:.3f}，随机 {r.loc['random','nearest_centroid_macro_f1']:.3f}，预训练 {r.loc['pretrained','nearest_centroid_macro_f1']:.3f}。预训练第一轴与缺失率的 Spearman ρ 为 {r.loc['pretrained','rho_missing']:.3f}，表征受到技术与群体耦合的明显影响。 |
| 环境是否获得增量 | 84 个组的严格空间 OOF 中，地理加预训练将 BIO1 RMSE 从 {a.loc['bio1','Geography']:.3f} 降到 {a.loc['bio1','Geo+Pretrained']:.3f} °C，BIO3、BIO15、BIO18 的 RMSE 均上升。结果支持用更强地理基线进行验证。 |

首要结果是区分了三件事。模型能提取相邻剂量中可预测的信息，现有轻量模型仍未超过局部供体，表征增强也未转化为稳定的独立空间增益。后续最有价值的工作是排查缺失率主轴、检验局部供体与模型互补、再在盲法新队列上验证接纳覆盖率。
"""


def figure_chapters():
    gallery=chapter("FIGURE_GALLERY.md")
    pieces=re.split(r"^## ",gallery,flags=re.M)[1:]
    blocks=[]
    for i,piece in enumerate(pieces,1):
        heading, remainder=piece.split("\n",1)
        body=remainder.split("[PNG]",1)[0].strip()
        blocks.append(f'# {heading}\n\n'
                      f'<div class="plate">\n\n![{heading}](../figures/fig_t{i}/fig_t{i}.svg)\n\n{body}\n\n</div>')
    return blocks


def render(reuse_source=False):
    BUILD.mkdir(parents=True,exist_ok=True)
    output=REPORT/(NAME+".md")
    if not reuse_source:
        parts=re.split(r"(?m)(?=^# )",chapter("tutorial_notes.md"))
        notes={p.split("\n",1)[0]:p.strip() for p in parts if p.strip()}
        source=[assemble(), notes["# 研究背景与实验边界"],chapter("00_literature_review.md","相关原始研究"),
                chapter("01_data_processing.md","真实基因型数据、清洗与 Tokenization"),
                notes["# 数学工作坊：从一个批次算到一个概率"],
                chapter("02_model_architecture.md","实际 Transformer 网络与计算成本"),
                notes["# 统计工作坊：从一格的错误到一条可信结论"],
                chapter("03_self_supervised_training.md","真实自监督训练过程"),
                chapter("04_imputation_benchmark.md","SV 基因型填充与选择性接纳"),
                chapter("05_genomic_representation.md","表征、群体结构与 Attention–LD"),
                chapter("06_environment_prediction.md","严格空间环境预测迁移学习"),
                chapter("07_future_transformer_gea.md","未来 Transformer-GEA 与 REF/ALT 功能路径"),
                notes["# 实验局限与下一阶段"], *figure_chapters(), notes["# 复现与代码导读"]]
        index=chapter("00_literature_review.md").split("## 原始来源",1)[1]
        source.append("# 参考文献与代码索引\n"+index)
        output.write_text("\n\n".join(source)+"\n",encoding="utf-8")
    text=output.read_text()
    count=0

    def math(match):
        nonlocal count
        formula=" ".join(match[1].split())
        file=BUILD/f"formula_{count}.svg"
        math_to_image("$"+formula+"$",file,prop=FontProperties(size=14),format="svg",color="#21374b")
        count+=1
        return f'<img class="math" src="{file.as_uri()}" alt="Equation {count}">'
    text=re.sub(r"\$\$\s*(.*?)\s*\$\$",math,text,flags=re.S)
    command=["pandoc","--from=markdown+raw_html","--to=html5","--standalone","--toc","--toc-depth=1",
             "--metadata=pagetitle:ChickenSV-Transformer v0.1","--metadata=lang:zh-CN"]
    html=subprocess.run(command,input=text,text=True,capture_output=True,check=True).stdout
    cover="""<section class="cover">
<h1>ChickenSV-Transformer<br>v0.1</h1>
<p>真实鸡结构变异的自监督学习</p>
<p>科研技术与本科教学报告</p>
<hr>
<p>冻结队列 · 独立个体与空间留出 · 研发验证</p>
<p>2026 年 12 月</p>
</section>"""
    html=html.replace('<nav id="TOC"',cover+'\n<h2>目录</h2>\n<nav id="TOC"',1)
    html=html.replace("</nav>","</nav><main>",1).replace("</body>","</main></body>",1)
    html=html.replace("</head>",f'<link rel="stylesheet" href="{(REPORT/"report.css").as_uri()}"></head>',1)
    (BUILD/"report.html").write_text(html)
    pdf=ROOT/(NAME+".pdf")
    doc=HTML(string=html,base_url=str(REPORT)+"/").render()
    doc.write_pdf(pdf)
    print(f"Rendered {len(doc.pages)} pages, {count} vector equations, {pdf.stat().st_size:,} bytes")


if __name__=="__main__":
    render("--source" in sys.argv[1:])
