"""Check deployment inputs and report the production gate without launching a job."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import tempfile

ROOT = Path(__file__).resolve().parents[1]
INPUTS = ("genotypes.gt.bcf", "genotypes.gt.bcf.csi", "samples.tsv", "groups.tsv",
          "pca_scores.tsv.gz", "pca_marker_index.tsv.gz")


def fingerprint(path):
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return {"bytes": path.stat().st_size, "sha256": digest.hexdigest()}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mode", choices=("development", "pilot", "validation", "production"),
                        default="validation")
    parser.add_argument("--data-root", type=Path, default=ROOT / "final_panel_imputed_v1")
    parser.add_argument("--output", type=Path, help="Optional JSON receipt")
    parser.add_argument("--temp-dir", type=Path, default=Path(tempfile.gettempdir()))
    parser.add_argument("--authorize-production", action="store_true")
    parser.add_argument("--execute", action="store_true")
    args = parser.parse_args()
    state = json.loads((ROOT / "deployment/acceptance.json").read_text())
    manifest = json.loads((ROOT / "deployment/panel_files.json").read_text())
    failures = []
    inputs = {}
    for name in INPUTS:
        path = args.data_root / name
        if path.is_file():
            inputs[name] = fingerprint(path)
            if inputs[name] != manifest[name]:
                failures.append(f"Integrity mismatch for {name}")
        else:
            failures.append(f"Missing {name}")
    tools = {name: shutil.which(os.getenv(env, name)) for name, env in
             (("bcftools", "SV_BCFTOOLS"), ("Rscript", "SV_RSCRIPT"))}
    failures.extend(f"Missing tool {name}" for name, path in tools.items() if not path)
    out = dict(mode=args.mode, dry_run=True, production_started=False, readiness=state["state"],
               blockers=state["blockers"], input_errors=failures, files=inputs, tools=tools,
               resources={"available_cpus":len(os.sched_getaffinity(0)),
                          "temp_free_bytes":shutil.disk_usage(args.temp_dir).free})
    if args.execute:
        out["execution_denied"] = ("Production requires explicit authorization" if
                                   args.mode == "production" and not args.authorize_production
                                   else "Preflight does not launch workflows. Production engine is blocked.")
    output = json.dumps(out, indent=2) + "\n"
    if args.output:
        args.output.write_text(output)
    print(output, end="")
    return 2 if failures or args.execute else 0


if __name__ == "__main__":
    raise SystemExit(main())
