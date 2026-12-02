"""Verify that the shared Gram LFMM2 model matches independent LEA fits."""
import argparse
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.linalg import subspace_angles

from lfmm_diagnostics import gram_latent, ols, stratified_split


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--pc", nargs="+", type=int, required=True)
    parser.add_argument("--k", nargs="+", type=int, required=True)
    args = parser.parse_args()
    meta = pd.read_csv(args.inputs / "individual_design.tsv", sep="\t")
    catalog = pd.read_csv(args.inputs / "marker_catalog.tsv.gz", sep="\t")
    catalog = catalog[catalog.lfmm_eligible].reset_index(drop=True)
    selected = stratified_split(catalog, 480, 1411)
    y = np.load(args.inputs/"dosage_complete.npy")[:,selected].astype(float)
    y -= y.mean(axis=0)
    gram = y @ y.T
    rows = []
    labels = ["bio3","bio15","bio18","wind","srad"]
    for pc in args.pc:
        out = args.output/f"pc{pc}"
        out.mkdir(parents=True,exist_ok=True)
        x = meta[labels + [f"PC{i}" for i in range(1,pc+1)] + ["lon","lat"]].to_numpy()
        np.savetxt(out/"genotype.tsv",y,delimiter="\t")
        np.savetxt(out/"design.tsv",x,delimiter="\t")
        subprocess.run(["Rscript",str(Path(__file__).with_name("lea_reference.R")),
                        str(out),",".join(str(k) for k in args.k)],check=True)
        shared,_,_=gram_latent(gram,x,max(args.k))
        for k in args.k:
            lea=np.loadtxt(out/f"LEA_K{k}.tsv",ndmin=2)
            independent,_,_=gram_latent(gram,x,k)
            r = {
                "pc":pc,"k":k,"markers":len(selected),
                "lea_subspace_max_degrees":float(np.degrees(subspace_angles(shared[:,:k],lea)).max()),
                "recomputed_gram_subspace_max_degrees":float(np.degrees(subspace_angles(shared[:,:k],independent)).max()),
            }
            a = ols(y,np.column_stack((x,shared[:,:k])),5)
            b = ols(y,np.column_stack((x,lea)),5)
            r["beta_max_abs_diff"] = np.nanmax(abs(a[0]-b[0]))
            r["stat_max_abs_diff"] = np.nanmax(abs(a[1]-b[1]))
            r["p_max_abs_diff"] = np.nanmax(abs(a[2]-b[2]))
            rows.append(r)
    pd.DataFrame(rows).to_csv(args.output/"solver_equivalence.tsv",sep="\t",index=False)
    if any(r["lea_subspace_max_degrees"] > 1e-3 or r["stat_max_abs_diff"] > 1e-4 or
           r["recomputed_gram_subspace_max_degrees"] > 1e-3 for r in rows):
        raise ValueError("LEA comparison exceeds numerical tolerance")


if __name__ == "__main__":
    main()
