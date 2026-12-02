#!/usr/bin/env python3
"""Rebuild the current main figures in an independent output directory."""
import argparse
import fcntl
import gzip
import hashlib
from importlib.metadata import version
import json
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

from shared.catalog import panels
from shared.contract import FIGURES, FROZEN_GROUPS, PILOT_RESULTS, ROOT

FROZEN_ID = "chicken_sv_gea_1505_20261202"
PILOT_ID = "chicken_sv_gea_1505_chr1_10mb_20261202"


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def compressed_payload(path):
    with gzip.open(path, "rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def verify_run(run):
    """Check that a replay supplies the same statistical files as the release."""
    progress = json.loads((run / "progress.json").read_text())
    if progress["status"] != "complete":
        raise ValueError("Complete the statistical run before rendering association figures.")
    reference = json.loads((PILOT_RESULTS / "run_fingerprint.json").read_text())
    actual = json.loads((run / "run_fingerprint.json").read_text())
    locked_inputs = {key: value["sha256"] for key, value in reference["files"].items()}
    if (reference["config_sha256"] != actual["config_sha256"]
            or {key: value["sha256"] for key, value in actual["files"].items()} != locked_inputs):
        raise ValueError("The run uses different inputs or parameters from the released Chr1 pilot.")
    for checkpoint in sorted(PILOT_RESULTS.glob("*/checkpoint.json")):
        suffix = checkpoint.parent.relative_to(PILOT_RESULTS)
        for name, record in json.loads(checkpoint.read_text())["files"].items():
            candidate = run / suffix / name
            if digest(candidate) == record["sha256"]:
                continue
            archived = checkpoint.parent / name
            if (candidate.suffix == ".gz" and digest(archived) == record["sha256"]
                    and compressed_payload(candidate) == compressed_payload(archived)):
                continue
            raise ValueError(f"Run differs from the pilot release at {suffix / name}. "
                             "Use figures/render.py to plot this run's diagnostics.")


def inputs(number, args):
    sources = [FIGURES / "render_main.py", ROOT / "CURRENT_PANEL.json",
               ROOT / "final_panel/manifest.json", ROOT / "final_panel_pilot/manifest.json", FROZEN_GROUPS,
               FIGURES / "fig1/data/breed_classification.tsv"]
    sources.extend(path for path in (FIGURES / "shared").rglob("*")
                   if path.is_file() and "__pycache__" not in path.parts)
    sources.extend(path for path in (FIGURES / f"fig{number}").rglob("*")
                   if path.is_file() and "scripts" in path.parts and "__pycache__" not in path.parts)
    if number == 1:
        sources.extend((FIGURES / "fig1/data/genome_pca").glob("*.tsv"))
        sources.extend((ROOT / "docs/parameter_review_20261202").glob("*eigenvalues.tsv"))
        sources.extend((FIGURES / "fig3/data/v2").glob("loco_chinese_indigenous_*.tsv"))
        sources.extend((FIGURES / "fig1/data").glob("*.tsv"))
        sources.append(ROOT / "final_panel_pilot/environment_audit/retained_sample_alignment.tsv")
    if number in (2, 4):
        if args.rasters is None:
            raise ValueError("Set SV_WORLDCLIM_RASTERS or supply --rasters for Fig. 2 and 4.")
        layers = ["bio_3", "bio_15", "bio_18"]
        if number == 2:
            layers += [f"{var}_{month:02d}" for var in ("wind", "srad") for month in range(1, 13)]
            sources.extend(ROOT / name for name in ("tests/check_climate.py",
                           "final_panel/environment_group_summary.tsv", "final_panel/environment_correlations.tsv"))
        sources.extend(args.rasters / f"wc2.1_5m_{layer}.tif" for layer in layers)
    if number in (3, 4):
        sources.extend((FIGURES / "fig3/data/v2").glob("*.tsv"))
    if number == 2:
        sources.append(PILOT_RESULTS / "prepared/environment_vif.tsv")
    if number == 3:
        sources.extend((FIGURES / "fig4/data").glob("*.tsv"))
        sources.append(FIGURES / "fig1/output/gea/data/individual_classification.tsv")
    if number == 4:
        sources.extend(path for path in (FIGURES / "fig4/data").rglob("*") if path.is_file())
    if number == 5:
        sources.extend(p for p in args.fig5_data.glob("*.tsv"))
        sources.extend((FIGURES / "fig5/data/archive").glob("*.*"))
        sources.extend((FIGURES / "fig4/data/v2").glob("*.tsv"))
        sources.extend((PILOT_RESULTS / "prepared").glob("checkpoint.json"))
        sources.extend((FIGURES / "fig4/data").glob("candidate_registry.tsv"))
        sources.extend([ROOT / "extended/run.py", ROOT / "scripts/ml_predict.py",
                        PILOT_RESULTS / "prepared/marker_catalog.tsv.gz"])
    software = {"python": sys.version}
    for name in ("numpy", "pandas", "scipy", "matplotlib", "Pillow"):
        software[name] = version(name)
    if number == 1:
        software["R"] = subprocess.check_output(
            [args.rscript, "-e", 'cat(R.version.string, " / jsonlite ", as.character(packageVersion("jsonlite")))'],
            text=True,
        )
    if number == 4:
        software["bcftools"] = subprocess.check_output([args.bcftools, "--version"], text=True)
    return {"files": {str(path): digest(path) for path in sorted(set(sources))}, "software": software}


def artifacts(folder):
    return {path.relative_to(folder).as_posix(): digest(path)
            for path in sorted(folder.rglob("*"))
            if path.is_file() and path.name != "render_receipt.json"}


def render(number, args):
    folder = args.out / f"fig{number}"
    sources = inputs(number, args)
    receipt = folder / "render_receipt.json"
    if folder.exists():
        if receipt.is_file() and json.loads(receipt.read_text()) == {
            "inputs": sources, "artifacts": artifacts(folder)
        }:
            print(f"Reused verified {folder}", flush=True)
            return
        raise ValueError(f"Choose a new output directory. Inputs or outputs changed for {folder}.")
    print(f"Rendering Fig. {number}", flush=True)
    with TemporaryDirectory(prefix=f".fig{number}-", dir=args.out) as temporary:
        staging = Path(temporary)
        dest = staging / folder.name
        script = FIGURES / folder.name / "scripts"
        py = sys.executable
        raster_args = ["--rasters", str(args.rasters)]
        env = os.environ | {"FIG1_PYTHON": py, "FIG4_PYTHON": py, "FIG4_SOURCE_ROOT": str(ROOT)}
        commands = {
            1: [[args.rscript, script / "render_fig1.R", dest / "output", "gea", "paper"],
                [py, script / "plot_structure.py", "--out", dest]],
            2: [[py, script / "plot_fig2.py", "--out", dest, *raster_args],
                [py, script / "plot_climate_maps.py", "--out", dest, *raster_args],
                [py, script / "plot_climate_structure.py", "--out", dest]],
            3: [[py, script / "plot_pilot.py", "--out", dest, "--run", args.run],
                [py, script / "plot_robustness.py", "--out", dest]],
            4: [["bash", script / "render_all", "--out", dest, *raster_args, "--bcftools", args.bcftools, "--profile", "paper"],
                [py, script / "utils/validate.py", "--out", dest, "--bcftools", args.bcftools, "--profile", "paper"],
                [py, script / "plot_support.py", "--out", dest]],
            5: [[py, script / "plot.py", "--out", dest, "--data", args.fig5_data],
                [py, script / "integrate.py", "--out", dest / "derived", "--data", args.fig5_data]],
        }
        for command in commands[number]:
            subprocess.run(command, env=env, check=True)
        for panel in (panel for panel in panels(staging) if panel.number == number):
            for export in (panel.png, panel.pdf, panel.svg if panel.vector else None):
                if export is not None and not export.is_file():
                    raise FileNotFoundError(export)
        (dest / receipt.name).write_text(json.dumps({"inputs": sources, "artifacts": artifacts(dest)}, indent=2) + "\n")
        dest.rename(folder)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--run", type=Path, default=PILOT_RESULTS)
    parser.add_argument("--figures", nargs="+", type=int, choices=(1, 2, 3, 4, 5))
    parser.add_argument("--fig5-data", type=Path, default=FIGURES / "fig5/data")
    parser.add_argument("--rasters", type=Path, default=os.getenv("SV_WORLDCLIM_RASTERS"))
    parser.add_argument("--rscript", default=os.getenv("SV_RSCRIPT", "Rscript"))
    parser.add_argument("--bcftools", default=os.getenv("SV_BCFTOOLS", "bcftools"))
    args = parser.parse_args()
    settings = json.loads((args.run / "prepared/settings.json").read_text())
    run_id = settings.get("panel_id")
    if settings["kind"] != "observed" or run_id not in (PILOT_ID, FROZEN_ID):
        parser.error("Use figures/render.py for synthetic, historical or other analysis runs.")
    numbers = sorted(set(args.figures or ([1, 2, 3, 4, 5] if run_id == PILOT_ID else [1, 2])))
    if {3, 4, 5}.intersection(numbers):
        if run_id != PILOT_ID:
            parser.error("Formal Fig. 3–4 are pending. Current Fig. 3–5 require the released Chr1 pilot.")
        verify_run(args.run)
    frozen = json.loads((ROOT / "final_panel/manifest.json").read_text())
    if digest(FROZEN_GROUPS) != frozen["files"]["groups.tsv"]["sha256"]:
        raise ValueError("Frozen environmental group table differs from its manifest.")
    args.out.mkdir(parents=True, exist_ok=True)
    with (args.out / ".render.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        for number in numbers:
            render(number, args)
    if run_id == FROZEN_ID:
        print("Fig. 1–2 describe the frozen inputs. Formal Fig. 3–4 are pending.", flush=True)


if __name__ == "__main__":
    main()
