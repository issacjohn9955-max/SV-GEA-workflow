"""Verify current figure exports, file receipts and repository-local Markdown links."""
from collections import Counter
import csv
from functools import lru_cache
from pathlib import Path
import re
import subprocess
import sys
from urllib.parse import unquote, urlsplit
import xml.etree.ElementTree as ET
import json

from PIL import Image

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from figures.shared.catalog import panels, relative_to_repo


def verify_exports():
    types = Counter()
    for panel in panels():
        with Image.open(panel.png) as image:
            assert image.format == "PNG" and all(abs(n - 600) < .2 for n in image.info["dpi"]), panel.png
            image.verify()
        types["PNG"] += 1
        pdf = subprocess.check_output(["pdfinfo", panel.pdf], text=True)
        assert re.search(r"^Pages:\s+1$", pdf, re.MULTILINE), panel.pdf
        types["PDF"] += 1
        if panel.vector:
            svg = ET.parse(panel.svg).getroot()
            assert svg.tag == "{http://www.w3.org/2000/svg}svg", panel.svg
            if panel.revision:
                assert svg.find(".//{http://www.w3.org/2000/svg}text") is not None, panel.svg
            types["SVG"] += 1
    with (ROOT / "figures_current/manifest.tsv").open() as stream:
        gallery = list(csv.DictReader(stream, delimiter="\t"))
    scopes = Counter((row["figure"], row["scope"]) for row in gallery)
    assert scopes == {("1", "frozen_gea"): 10, ("2", "frozen_gea"): 20,
                      ("3", "pilot_chr1_10mb_1505"): 17, ("4", "pilot_chr1_10mb_1505"): 73,
                      ("5", "pilot_chr1_10mb_1505"): 8}, scopes
    assert len(gallery) == len({row["paper_png"] for row in gallery})
    subprocess.run([sys.executable, ROOT / "figures/build_gallery.py", "--check"], check=True)
    print(f"PASS: {len(gallery)} current panels; {dict(types)} and scope checks.")


def walk(node):
    if isinstance(node, dict):
        if "t" in node:
            yield node
        for value in node.values():
            yield from walk(value)
    elif isinstance(node, list):
        for value in node:
            yield from walk(value)


@lru_cache(maxsize=None)
def markdown(path):
    return list(walk(json.loads(subprocess.check_output(
        ["pandoc", "--from=gfm", "--to=json", path], text=True))))


def verify_links():
    paths = subprocess.check_output(["git", "ls-files", "-z", "*.md"], cwd=ROOT)
    count = 0
    errors = []
    for name in filter(None, paths.split(b"\0")):
        source = ROOT / name.decode()
        for node in markdown(source):
            if node["t"] not in {"Link", "Image"}:
                continue
            link = node["c"][-1][0]
            target = urlsplit(link)
            if target.scheme or target.netloc:
                continue
            count += 1
            file = (source.parent / unquote(target.path)).resolve() if target.path else source
            anchor = unquote(target.fragment)
            if not file.exists():
                errors.append(f"{relative_to_repo(source)} → {link}")
            elif anchor and file.suffix == ".md":
                ids = {elem["c"][1][0] for elem in markdown(file) if elem["t"] == "Header"}
                if anchor not in ids:
                    errors.append(f"{relative_to_repo(source)} → {link}")
    if errors:
        raise SystemExit("Broken local Markdown links:\n" + "\n".join(errors))
    print(f"PASS: {count} local Markdown links and heading targets.")


def verify_checksums():
    figures = ROOT / "figures"
    receipts = [*(figures / f"fig{n}/validation/SHA256SUMS" for n in (1, 2, 3)),
                *(figures / "fig4").glob("fig4?_*/validation/SHA256SUMS"),
                *(ROOT / name / "figures/SHA256SUMS" for name in ("pilot", "final_panel_pilot"))]
    receipts.extend(figures / f"fig{n}/validation/v2_SHA256SUMS" for n in range(1, 6))
    for path in receipts:
        folder = path.parent.parent if path.parent.name == "validation" else path.parent
        subprocess.run(["sha256sum", "--quiet", "-c", path], cwd=folder, check=True)
    print(f"PASS: {len(receipts)} figure hash manifests.")


if __name__ == "__main__":
    verify_links()
    verify_checksums()
    verify_exports()
