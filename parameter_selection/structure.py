"""Calculate two genome-wide PCA specifications from the verified selective GT panel."""
import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.linalg import eigh, subspace_angles

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "genotype_imputation"))
from experiment import stage
from audit import sha


def standardize(g):
    observed = g >= 0
    called = observed.sum(axis=1)
    mean = np.divide(np.maximum(g, 0).sum(axis=1), np.maximum(called, 1))
    centered = np.where(observed, g - mean[:, None], 0)
    norm = np.linalg.norm(centered, axis=1)
    normalized = centered / np.maximum(norm[:, None], 1e-15)
    return normalized, mean / 2, called, norm


def prune(z, positions, candidates, threshold, distance):
    """Greedy local pruning using squared correlations of centered calls."""
    positions = positions[candidates]
    z = z[candidates].astype(np.float32)
    kept = np.ones(len(positions), dtype=bool)
    for start in range(0, len(positions), 256):
        end = min(start + 256, len(positions))
        limit = np.searchsorted(positions, positions[end-1] + distance, side="right")
        r = z[start:end] @ z[start:limit].T
        for i in range(start, end):
            if kept[i]:
                stop = np.searchsorted(positions, positions[i] + distance, side="right")
                kept[i+1:stop] &= r[i-start,i-start+1:stop-start]**2 <= threshold
    return candidates[kept]


def pca(gram, z, n_pc):
    values, vectors = eigh(gram)
    values = np.clip(values[::-1], 0, None)
    vectors = vectors[:, ::-1][:, :n_pc]
    direction = np.sign(vectors[np.abs(vectors).argmax(axis=0), np.arange(n_pc)])
    vectors *= direction
    if not np.allclose(vectors.T @ vectors, np.eye(n_pc), atol=1e-9):
        raise ValueError("PCA scores are not orthonormal")
    if not np.allclose(gram @ vectors, vectors * values[:n_pc], rtol=1e-7, atol=1e-9):
        raise ValueError("PCA eigenproblem residual exceeds tolerance")
    return values, vectors, z @ vectors / np.sqrt(values[:n_pc])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("audit", "panel", "metadata", "output"):
        parser.add_argument(f"--{key}", type=Path, required=True)
    args = parser.parse_args()
    panel = json.loads((args.panel / "manifest.json").read_text())
    if panel["status"] != "VERIFIED_SELECTIVE_IMPUTATION":
        raise ValueError("A verified new genotype panel is required")
    audit = json.loads((args.audit / "audit.json").read_text())
    out = args.output
    out.mkdir(parents=True, exist_ok=True)
    if (out / "complete.json").exists():
        return
    if sha(args.panel / "genotypes.gt.bcf") != panel["files"]["genotypes.gt.bcf"]["sha256"]:
        raise ValueError("Imputed BCF hash differs")
    samples = pd.read_csv(args.metadata / "samples.tsv", sep="\t").set_index("sample")
    main, alt, before = [], [], []
    metadata = []
    indices = {}
    offset = 0
    names = ("main", "sensitivity", "before")
    grams = {k: np.zeros((len(samples),len(samples))) for k in names}
    for chrom, details in audit["chromosomes"].items():
        sites, pos, eligible, gt, _ = stage(args.audit, chrom)
        edits = np.load(args.panel / "predictions" / f"{chrom}.npz")
        fv, fs, fc = (edits[k] for k in ("selected_variant", "selected_sample", "selected_gt"))
        if (gt[fv,fs] >= 0).any():
            raise ValueError("Prediction sidecar overwrites observed calls")
        active = np.flatnonzero(eligible)
        if not len(active):
            offset += len(sites)
            continue
        g = gt[active]
        original_z, _, _, _ = standardize(g)
        gt[fv, fs] = fc
        g = gt[active]
        z, af, called, norm = standardize(g)
        # A variance-standardized genotype matrix uses zero only after centering.
        # For unresolved GT this is a PCA projection, separate from the frozen BCF.
        maf = np.minimum(af, 1-af)
        accepted_rate = np.bincount(fv, minlength=len(gt))[active] / len(samples)
        candidate = (maf >= .05) & (norm > 1e-12) & (called / len(samples) >= .97) & (accepted_rate <= .02)
        sensitivity = (maf >= .05) & (norm > 1e-12) & (called / len(samples) >= .95) & (accepted_rate <= .04)
        use = prune(z, pos[active], np.flatnonzero(candidate), threshold=.20, distance=200_000)
        alt_use = prune(z, pos[active], np.flatnonzero(sensitivity), threshold=.12, distance=500_000)
        if len(use):
            a, b, c = z[use], z[alt_use], original_z[use]
            main.append(a.astype(np.float32))
            alt.append(b.astype(np.float32))
            before.append(c.astype(np.float32))
            for k, m in zip(names, (a,b,c)):
                grams[k] += m.T @ m
        indices[chrom] = active[use].tolist()
        alt_set = set(alt_use)
        for ix in use:
            record = dict(sites[active[ix]])
            record.update(marker=f"SV{offset + active[ix] + 1:09d}_A1", af=af[ix],
                          call_rate=called[ix] / len(samples), imputed_fraction=accepted_rate[ix],
                          in_sensitivity=ix in alt_set)
            metadata.append(record)
        offset += len(sites)
        print(f"Chromosome {chrom}: {len(use)} PCA markers, {len(alt_use)} in sensitivity", flush=True)
    if offset != panel["records"]:
        raise ValueError("PCA marker catalog differs from frozen panel")
    markers = pd.DataFrame(metadata)
    if markers["marker"].duplicated().any():
        raise ValueError("PCA marker IDs are not unique")
    markers.to_csv(out / "pca_markers.tsv", sep="\t", index=False)
    score_list = {}
    pves = {}
    components = [f"PC{i}" for i in range(1, 51)]
    for name, blocks in zip(names, (main, alt, before)):
        matrix = np.concatenate(blocks)
        eigen, u, loading = pca(grams[name], matrix, len(components))
        scale = np.sqrt(eigen[:len(components)] * len(samples) / len(matrix))
        score_list[name] = u * scale
        frame = pd.DataFrame(score_list[name], index=samples.index, columns=components)
        frame.to_csv(out / f"pca_scores_{name}.tsv", sep="\t")
        pve = eigen / eigen.sum()
        pd.DataFrame(dict(component=np.arange(1,len(eigen)+1), eigenvalue=eigen,
                          fraction=pve, cumulative=np.cumsum(pve))).to_csv(
                              out / f"pca_eigenvalues_{name}.tsv", sep="\t", index=False)
        pves[name] = {"PC5": float(pve[:5].sum()), "PC10": float(pve[:10].sum()),
                      "markers": len(matrix), "PC50": float(pve[:50].sum())}
        if name == "main":
            pd.DataFrame(loading, index=pd.Index(markers["marker"], name="locus"), columns=components).to_csv(
                out / "pca_loadings.tsv.gz", sep="\t", compression="gzip")

    report = dict(n_samples=len(samples), genotype_panel=panel["panel_id"],
                  genotype_sha256=panel["files"]["genotypes.gt.bcf"]["sha256"],
                  pca=pves, marker_chromosomes={k:len(v) for k,v in indices.items()},
                  subspace_degrees={
                      f"{model}_pc{n}": np.degrees(subspace_angles(score_list["main"][:,:n],
                                                                  score_list[model][:,:n])).tolist()
                      for model in ("sensitivity","before") for n in (5,10)
                  })
    partial = out / "complete.json.partial"
    partial.write_text(json.dumps(report, indent=2) + "\n")
    partial.replace(out / "complete.json")
    print(report, flush=True)


if __name__ == "__main__":
    main()
