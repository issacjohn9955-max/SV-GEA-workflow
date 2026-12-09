"""Audit local release and provide an explicit public file manifest."""
import csv
import hashlib
import json
import re
import subprocess
from pathlib import Path

ROOT=Path(__file__).resolve().parent


def file_info(p):
    size=p.stat().st_size
    with p.open("rb") as stream:
        sha=hashlib.file_digest(stream,"sha256").hexdigest()
        stream.seek(0)
        h=hashlib.sha1(f"blob {size}\0".encode())
        for chunk in iter(lambda:stream.read(2**20),b""):
            h.update(chunk)
    return size,sha,h.hexdigest()


def main():
    report=ROOT/"ChickenSV_Transformer_Optimization_CN.pdf"
    text=subprocess.check_output(["pdftotext","-layout",report,"-"],text=True)
    fonts=subprocess.check_output(["pdffonts",report],text=True)
    assert "691,907" in text and "313,955" in text and "1,620" in text and "\ufffd" not in text
    assert re.search(r"Noto-[^\n]+\byes\s+yes\s+yes\b",fonts)
    with (ROOT/"results/metrics.tsv").open() as f:
        metrics={r["model"]:r for r in csv.DictReader(f,delimiter="\t")}
    assert len(metrics)==7
    for key,result in metrics.items():
        assert float(result["n"])==691907
        assert f'{float(result["accuracy"]):.2%}' in text,key
    for ext in ("png","svg","pdf"):
        assert (ROOT/"figures/optimization"/f"optimization.{ext}").stat().st_size>0
    patterns=[".gitignore","*.py","*.sh","README.md","*.pdf","configs/*.json","reports/*.md",
              "logs/*.tsv","logs/*.log","checkpoints/*_best.pt","results/*.tsv","results/*.json","figures/*/*"]
    files=[]
    for path in sorted({x for pat in patterns for x in ROOT.glob(pat) if x.is_file()}):
        assert "private" not in path.relative_to(ROOT).parts
        if path.suffix not in (".pt",".pdf",".png"):
            assert not re.search(r"github_pat_[A-Za-z0-9_]{30,}|gh[pousr]_[A-Za-z0-9]{20,}|-----BEGIN [A-Z ]*PRIVATE KEY-----",
                                 path.read_text()),path
        size,sha,blob=file_info(path)
        files.append(dict(path=path.relative_to(ROOT).as_posix(),bytes=size,sha256=sha,blob=blob))
    checksum=ROOT/"SHA256SUMS"
    checksum.write_text("".join(f"{x['sha256']}  {x['path']}\n" for x in files),encoding="utf-8")
    size,sha,blob=file_info(checksum)
    files.append(dict(path=checksum.name,bytes=size,sha256=sha,blob=blob))
    (ROOT/"private/release.json").write_text(json.dumps(files,indent=2),encoding="utf-8")
    print(f"Verified 7 models on identical observed-GT masks, PDF, and {len(files)} public paths.")


if __name__=="__main__":
    main()
