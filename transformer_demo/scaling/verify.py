"""Audit reproducibility inputs and emit the public release manifest."""
import csv
import hashlib
import json
from pathlib import Path
import re
import subprocess

ROOT=Path(__file__).resolve().parent


def digests(path):
    count=path.stat().st_size
    with path.open("rb") as stream:
        sha=hashlib.file_digest(stream,"sha256").hexdigest()
    blob=hashlib.sha1(f"blob {count}\0".encode())
    with path.open("rb") as stream:
        while chunk:=stream.read(1024*1024):
            blob.update(chunk)
    return count,sha,blob.hexdigest()


def main():
    audit=json.loads((ROOT/"results/evaluation_audit.json").read_text())
    assert audit["test_masks"]==691907 and audit["validation_masks"]==313955 and audit["test_birds"]==227
    with (ROOT/"results/metrics.tsv").open() as f:
        m={r["model"]:r for r in csv.DictReader(f,delimiter="\t")}
    assert len(m)==6 and all(int(r["test_masks"])==audit["test_masks"] for r in m.values())
    assert abs(float(m["T_v01"]["accuracy"])-.7266424533933029)<1e-9
    assert abs(float(m["B1_v01"]["accuracy"])-.7327559917734608)<1e-9
    for figure in ("joint","errors","training"):
        for suffix in ("png","pdf","svg"):
            assert (ROOT/"figures"/figure/f"{figure}.{suffix}").stat().st_size > 0
    pdf=ROOT/"ChickenSV_Transformer_Scaling_Report_CN.pdf"
    extracted=subprocess.check_output(["pdftotext","-layout",pdf,"-"],text=True)
    assert "\ufffd" not in extracted and "691,907" in extracted and "313,955" in extracted
    for key in ("T_v01","T_medium","T_large"):
        assert f'{float(m[key]["accuracy"]):.2%}' in extracted
        assert f'{float(m[key]["validation_ce"]):.5f}' in extracted
    fonts=subprocess.check_output(["pdffonts",pdf],text=True)
    assert re.search(r"Noto-[^\n]+\byes\s+yes\s+yes\b",fonts)
    pack=[]
    patterns=[".gitignore","README.md","*.pdf","*.py","*.sh","configs/*.json","reports/*.md",
              "results/*.tsv","results/*.json","figures/*/*","checkpoints/{medium,large}_best.pt",
              "logs/{medium,large}.log","logs/{medium,large}.tsv","logs/*_smoke.tsv","logs/run.log","logs/precompute.log"]
    expanded = [s.replace("{medium,large}",v) for s in patterns for v in ("medium","large")] 
    paths=sorted({p for s in expanded for p in ROOT.glob(s) if p.is_file()})
    assert all("private" not in p.parts[len(ROOT.parts):] and not p.name.endswith("_last.pt") for p in paths)
    for p in paths:
        size,sha,blob=digests(p)
        if p.suffix in {".py",".sh",".md",".tsv",".json",".log"}:
            assert not re.search(r"github_pat_[A-Za-z0-9_]{30,}|gh[pousr]_[A-Za-z0-9]{20,}|-----BEGIN [A-Z ]*PRIVATE KEY-----",
                                 p.read_text()),p
        pack.append(dict(path=p.relative_to(ROOT).as_posix(),bytes=size,sha256=sha,blob=blob))
    checksum = ROOT/"SHA256SUMS"
    checksum.write_text("".join(f"{r['sha256']}  {r['path']}\n" for r in pack),encoding="utf-8")
    size,sha,blob=digests(checksum)
    pack.append(dict(path=checksum.name,bytes=size,sha256=sha,blob=blob))
    (ROOT/"private/release.json").write_text(json.dumps(pack,indent=2),encoding="utf-8")
    print(f"Verified {len(m)} models on {audit['test_masks']:,} shared masks, checked PDF and {len(pack)} public paths.")


if __name__=="__main__":
    main()
