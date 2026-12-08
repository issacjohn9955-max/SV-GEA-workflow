"""Create an explicit release allowlist and data/checkpoint checksums."""
import csv
import hashlib
import json
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]


def hashes(p):
    with p.open("rb") as f:
        sha=hashlib.file_digest(f,"sha256").hexdigest()
    digest=hashlib.sha1(f"blob {p.stat().st_size}\0".encode())
    with p.open("rb") as f:
        while chunk:=f.read(2**20):
            digest.update(chunk)
    return p.stat().st_size,sha,digest.hexdigest()


def tsv(path, headers, rows):
    with path.open("w",encoding="utf-8",newline="") as f:
        out=csv.writer(f,delimiter="\t",lineterminator="\n")
        out.writerow(headers)
        out.writerows(rows)


def main():
    checkpoint=sorted((ROOT/"checkpoints").glob("*.pt"))
    if checkpoint:
        tsv(ROOT/"checkpoints/checkpoint_index.tsv",["file","bytes","sha256","availability"],
            [(p.name,*hashes(p)[:2],"GitHub" if p.name.endswith("_best.pt") else "Server checkpoint directory") for p in checkpoint])
    private=ROOT/"private"
    protected=["panel.npz","sample_splits.tsv","relatedness_screen.tsv","environment.tsv","variants.tsv.gz",
               "*_features.npz","*_predictions.npz","*_representations.npz","pretrained_sv_test_float16.npy",
               "representation_individual_scores.tsv","environment_oof.tsv"]
    files=sorted({p for pattern in protected for p in private.glob(pattern)})
    if files:
        tsv(ROOT/"data_manifests/local_artifact_index.tsv",["server_relative_path","bytes","sha256"],
            [(p.relative_to(ROOT),*hashes(p)[:2]) for p in files])
    patterns=[".gitignore","README.md","environment.yml","*.pdf","configs/*.json","src/**/*.py","tests/*.py",
              "scripts/*.py","scripts/*.sh","data_manifests/*.json","data_manifests/*.md",
              "data_manifests/*.tsv","checkpoints/*.tsv","checkpoints/*.md","checkpoints/*_best.pt",
              "reports/*.md","reports/*.css","references/*.md","results/*.tsv","results/*.json",
              "results/attention_matrices.npz","figures/style.py","figures/fig_t*/plot.py",
              "figures/fig_t*/*.png","figures/fig_t*/*.pdf","figures/fig_t*/*.svg","figures/fig_t*/data/*",
              "logs/*_T1.tsv","logs/*_T_no_bp.tsv","logs/*_B2.tsv","logs/*public*","logs/host_and_runtime.txt",
              "logs/evaluation_main.log","logs/evaluation_spatial.log","logs/report_build.log"]
    paths=sorted({p for pattern in patterns for p in ROOT.glob(pattern) if p.is_file()})
    entries=[]
    for p in paths:
        size,checksum,blob=hashes(p)
        entries.append(dict(path=p.relative_to(ROOT).as_posix(),bytes=size,sha256=checksum,blob=blob))
    (ROOT/"SHA256SUMS").write_text("".join(f"{e['sha256']}  {e['path']}\n" for e in entries),encoding="utf-8")
    size, checksum, blob = hashes(ROOT/"SHA256SUMS")
    entries.append(dict(path="SHA256SUMS",bytes=size,sha256=checksum,blob=blob))
    private.mkdir(mode=0o700,exist_ok=True)
    (private/"release_files.json").write_text(json.dumps(entries,indent=2)+"\n")


if __name__=="__main__":
    main()
