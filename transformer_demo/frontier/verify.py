"""Check the completed CPU report and list only explicitly public deliverables."""
import csv
import hashlib
import json
import re
import subprocess

from .settings import ROOT,SPEC

def records(name,key):
    with (ROOT/"results"/name).open() as f:
        return {row[key]:row for row in csv.DictReader(f,delimiter="\t")}


def checks(path):
    n=path.stat().st_size
    b=hashlib.sha1(f"blob {n}\0".encode())
    with path.open("rb") as stream:
        sha=hashlib.file_digest(stream,"sha256").hexdigest()
        stream.seek(0)
        for part in iter(lambda:stream.read(2**20),b""):
            b.update(part)
    return n,sha,b.hexdigest()


def main():
    main=records("test_metrics.tsv","model")
    spatial=records("spatial_fill_metrics.tsv","model")
    for item in main.values():
        assert float(item["n"])==691907
    for item in spatial.values():
        assert float(item["n"])==571656
    assert abs(float(main["Donor"]["accuracy"])-.7377393204578072)<1e-9
    assert abs(float(main["Prior_hybrid"]["accuracy"])-.753952482053224)<1e-9
    assert len((ROOT/"results/budget_grid.tsv").read_text().splitlines())==10
    assert len((ROOT/"results/architecture_summary.tsv").read_text().splitlines())==25
    for model in SPEC["sizes"]:
        for stop in (3,6,9):
            assert (ROOT/"checkpoints"/f"{model}_budget{stop}.pt").stat().st_size>0
    pdf=ROOT/"ChickenSV_Transformer_Feasibility_CN.pdf"
    txt=subprocess.check_output(["pdftotext","-layout",pdf,"-"],text=True)
    font=subprocess.check_output(["pdffonts",pdf],text=True)
    assert "691,907" in txt and "571,656" in txt and "神经网络架构导读" in txt and "\ufffd" not in txt
    assert re.search(r"Noto-[^\n]+\byes\s+yes\s+yes\b",font)
    for folder in ("capacity","spatial"):
        for ext in ("png","svg","pdf"):
            assert (ROOT/"figures"/folder/f"{folder}.{ext}").stat().st_size>0
    patterns=[".gitignore","*.py","*.sh","README.md","*.pdf","configs/*.json","reports/*.md","figures/*/*",
              "logs/*.log","logs/*.tsv","results/*.tsv","results/*.json","checkpoints/*_budget*.pt",
              "checkpoints/loco_*.pt","checkpoints/spatial_fold2_best.pt","checkpoints/arch_*.pt"]
    items=[]
    arch_private=sorted((ROOT/"results").glob("arch_f*_simulation_replicates.tsv"))
    local_index=ROOT/"results"/"architecture_replicate_manifest.tsv"
    local_index.write_text("server_relative_path\tbytes\tsha256\n"+"".join(
        f"{p.relative_to(ROOT)}\t{p.stat().st_size}\t{checks(p)[1]}\n" for p in arch_private),encoding="utf-8")
    for path in sorted({x for p in patterns for x in ROOT.glob(p) if x.is_file() and x.stat().st_size>0}-set(arch_private)):
        assert "private" not in path.relative_to(ROOT).parts
        if path.suffix not in (".pt",".pdf",".png"):
            text=path.read_text()
            assert not re.search(r"github_pat_[A-Za-z0-9_]{30,}|gh[pousr]_[A-Za-z0-9]{20,}|-----BEGIN [A-Z ]*PRIVATE KEY-----",text)
        n,sha,b=checks(path)
        items.append(dict(path=path.relative_to(ROOT).as_posix(),bytes=n,sha256=sha,blob=b))
    target=ROOT/"SHA256SUMS"
    target.write_text("".join(f"{r['sha256']}  {r['path']}\n" for r in items),encoding="utf-8")
    n,sha,b=checks(target)
    items.append(dict(path=target.name,bytes=n,sha256=sha,blob=b))
    (ROOT/"private/release.json").write_text(json.dumps(items,indent=2),encoding="utf-8")
    print(f"Verified both held-out evaluations, 9 budget points, report, and {len(items)} release paths.")


if __name__=="__main__":
    main()
