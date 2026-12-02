"""Show verified status for the cohort audit and scheduled validations."""
import csv
import re
import sys
from pathlib import Path


def main(root):
    audit = root / "audit"
    audit_finished = (audit / "audit.json").exists()
    audited = len(list(audit.glob("*.tsv")))
    progress = 100 if audit_finished else min(audited * 100 / 41, 99)
    label = "已完成" if audit_finished else "进行中" if (root / "audit.log").exists() else "未开始"
    print(f"输入核对  {label}  {progress:.0f}%  ({audited}/41 条染色体)")
    panel = root / "final_panel_imputed_v1"
    predictions = len(list((panel / "predictions").glob("*.npz")))
    ready = (panel / "manifest.json").is_file()
    if ready:
        print("派生 BCF  已完成  100%  (逐位点回读与校验通过)")
    elif (root / "freeze_panel.log").is_file():
        print(f"派生 BCF  进行中  {predictions}/41 条预测已完成，随后写入并校验 BCF")
    else:
        print("派生 BCF  未开始  0%")
    for sub, name in (("structure", "全基因组 PCA"), ("pc_lfmm", "PC 诊断"),
                      ("k_joint", "PC × K 联合复核"), ("k_climate_sensitivity", "气候相关性敏感性")):
        status = "已完成 100%" if (root / sub / "complete.json").is_file() else "等待完成"
        print(f"{name}  {status}")
    for jobs in sorted(root.glob("jobs_*.tsv")):
        label = jobs.stem.removeprefix("jobs_")
        with jobs.open() as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))
        finished = sum((root / label / row["job"] / "complete.json").exists() for row in rows)
        if finished == len(rows):
            print(f"{label}  {finished}/{len(rows)}  100%")
            continue
        finished = 0
        for record in rows:
            name = record["job"]
            task = root / label / name
            if (task / "complete.json").exists():
                state = "已完成 100%"
                finished += 1
            elif (task / "worker.log").exists():
                status = (task / "worker.log").read_text(errors="replace")
                attempt = re.findall(r"Attempt (\d+)/\d+", status)
                failed = re.findall(r"Attempt failed", status)
                state = "失败" if len(failed) == 3 else "进行中"
                beagle = task / "beagle.log"
                # The engine emits work units, not an accurate completion percentage.
                if beagle.exists():
                    lines = beagle.read_text(errors="replace").splitlines()
                    detail = next((line.strip() for line in reversed(lines) if line.strip()), "")
                    state += f" [{detail}]"
                if attempt:
                    state += f" (尝试 {attempt[-1]})"
            else:
                state = "未开始 0%"
            print(f"  {name:32} {state}")
        print(f"{label}  {finished}/{len(rows)}  {finished * 100 / max(1, len(rows)):.1f}%")


if __name__ == "__main__":
    main(Path(sys.argv[1]))
