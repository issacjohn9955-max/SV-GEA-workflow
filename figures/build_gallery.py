#!/usr/bin/env python3
"""Generate a GitHub-browsable index without duplicating canonical image files."""
import argparse
import csv
from io import StringIO
from pathlib import Path

from shared.catalog import panels, relative_to_repo
from shared.contract import ROOT

ENTRY = ROOT / "figures_current"
TITLES = {
    1: ("冻结 GEA 队列的地理分布及组成", "1,505 只鸡、84 个代理点。"),
    2: ("冻结 GEA 队列的环境梯度", "84 个环境组等权。"),
    3: ("SV–环境关联", "1,505 只鸡的 Chr1:1–10 Mb pilot。Fig. 3A 和正式全基因组面板待完成。"),
    4: ("候选 SV 精细尺度证据", "1,505 只鸡的 Chr1:1–10 Mb pilot。五个候选—环境组合。正式全基因组面板待完成。"),
    5: ("空间预测与泛化", "1,505 只鸡的 Chr1:1–10 Mb pilot。84 个环境组，34 个外层留出区块。"),
}


def gallery():
    manifest = StringIO()
    writer = csv.writer(manifest, delimiter="\t", lineterminator="\n")
    writer.writerow(("figure", "panel", "scope", "paper_png", "paper_pdf", "paper_svg"))
    for number, (title, scope) in TITLES.items():
        folder = ENTRY / f"fig{number}"
        lines = [f"# Fig. {number} · {title}", "", scope, "",
                 f"[面板、数据及复现说明](../../figures/fig{number}/README.md) · [全部主图](../README.md)",
                 "", "| 面板 | 论文 PNG | 论文 PDF | 论文 SVG |",
                 "| --- | --- | --- | --- | --- |"]
        for panel in (panel for panel in panels() if panel.number == number):
            paths = [panel.png, panel.pdf, panel.svg if panel.vector else None]
            for path in filter(None, paths):
                if not path.is_file():
                    raise FileNotFoundError(path)
            names = ("PNG", "PDF", "SVG")
            links = [f"[{name}](../../{relative_to_repo(path)})" if path else "—"
                     for name, path in zip(names, paths)]
            lines.append("| " + " | ".join((panel.label, *links)) + " |")
            writer.writerow((number, panel.label, panel.scope,
                             *(relative_to_repo(path) if path else "" for path in paths)))
        if number == 5:
            lines += ["", "[MAE、RMSE、R² 与 Skill](../../figures/fig5/data/metrics.tsv)"
                      " · [ΔMAE 与 ΔRMSE](../../figures/fig5/data/paired_metrics.tsv)"
                      " · [Fig. 5G 结构化证据表](../../figures/fig5/derived/integrative_evidence.tsv)"]
        yield folder / "README.md", "\n".join(lines) + "\n"
    yield ENTRY / "manifest.tsv", manifest.getvalue()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    for path, content in gallery():
        if args.check:
            if not path.is_file() or path.read_text() != content:
                raise SystemExit(f"Regenerate the gallery with figures/build_gallery.py: {path}")
        else:
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(content)


if __name__ == "__main__":
    main()
