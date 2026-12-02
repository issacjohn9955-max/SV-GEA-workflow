"""Schedule independent chromosome validations in a bounded worker pool."""
import argparse
import csv
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("jobs", "audit", "samples", "jar55", "jar41", "output"):
        parser.add_argument(f"--{key}", type=Path, required=True)
    parser.add_argument("--workers", type=int, required=True)
    parser.add_argument("--threads", type=int, required=True)
    args = parser.parse_args()
    directory = Path(__file__).resolve().parent
    args.output.mkdir(parents=True, exist_ok=True)
    with args.jobs.open() as handle:
        jobs = list(csv.DictReader(handle, delimiter="\t"))

    def run(job):
        folder = args.output / job["job"]
        folder.mkdir(exist_ok=True)
        jar = args.jar41 if job["model"] == "4.1" else args.jar55
        command = [directory / "retry_logged.sh", folder / "worker.log",
                   sys.executable, "-u", directory / "experiment.py",
                   "--output", folder, "--audit", args.audit, "--samples", args.samples,
                   "--jar", jar, "--threads", str(args.threads)]
        for parameter in ("chrom", "model", "rate", "seed", "map-rate"):
            command.extend([f"--{parameter}", job[parameter]])
        if job["structured"] == "1":
            command.append("--structured")
        if job.get("clusters"):
            command.extend(["--clusters", job["clusters"]])
        return job["job"], subprocess.run(command, check=False).returncode

    with ThreadPoolExecutor(max_workers=args.workers) as executor:
        results = list(executor.map(run, jobs))
    bad = [name for name, code in results if code != 0]
    if bad:
        raise SystemExit("Failed validations: " + ", ".join(bad))


if __name__ == "__main__":
    main()
