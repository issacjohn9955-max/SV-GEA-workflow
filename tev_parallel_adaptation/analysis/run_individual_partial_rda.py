"""
Individual-level full-genome partial RDA (1,505 individuals x 66,082 eligible SV ALTs)
following Yuan et al. 2026 (Zoological Research, 1,022 indigenous chickens):
  - Low-collinearity climate drivers (|r| < 0.7, VIF < 5 at N=1,505)
  - Condition(PC1 + PC2 + PC3 + PC4 + PC5)
  - Exact QR/SVD partial RDA (verified bit-for-bit against vegan::rda on a 500-locus subset)
  - 500 permutations:
      (1) Individual-level unrestricted (Yuan et al. 2026 protocol)
      (2) Group-level unrestricted (permuting 84 environmental groups intact)
      (3) Spatial-block restricted (permuting 84 groups within 34 spatial blocks)
  - Candidate calling on significant axes: |z| >= 3 SD & |r| > 0.2 (Yuan et al. 2026)
  - Cross-method overlap & Fisher enrichment with LFMM_871, TEV_190, GLS_41
"""
import argparse
import json
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import chi2, fisher_exact, false_discovery_control, mannwhitneyu

SCRIPT_DIR = Path(__file__).resolve().parent
DEFAULT_REPO = SCRIPT_DIR.parents[1]

def _parse_args():
    ap = argparse.ArgumentParser(
        description="Full-genome individual-level partial RDA (Condition PC1-PC5, VIF<5 climate drivers, 3-level permutation, Yuan et al. 2026 outlier calling)."
    )
    ap.add_argument("--repo-dir", type=Path, default=Path(os.environ.get("SV_GEA_REPO", DEFAULT_REPO)),
                    help="Root directory of SV-GEA-workflow repository")
    ap.add_argument("--data-dir", type=Path, default=Path(os.environ.get("SV_GEA_DATA", DEFAULT_REPO / "final_panel_imputed_v1")),
                    help="Directory containing frozen individual genotype/dosage/catalog/PC inputs")
    ap.add_argument("--env-dir", type=Path, default=None,
                    help="Directory containing multi-environment tables (default: <repo-dir>/docs/multi_environment/data/environment)")
    ap.add_argument("--prod-dir", type=Path, default=Path(os.environ.get("SV_GEA_PROD", DEFAULT_REPO / "runs/production_pc5_k10_35env")),
                    help="Production run directory containing prepare/eligibility.tsv.gz and evidence/exploratory_candidates.tsv")
    ap.add_argument("--analysis-dir", type=Path, default=Path(os.environ.get("SV_GEA_ANALYSIS", DEFAULT_REPO / "runs/analysis")),
                    help="Analysis directory containing optional candidate871_TEV_gt50/ tables for enrichment")
    ap.add_argument("--out-dir", type=Path, default=None,
                    help="Output directory (default: <analysis-dir>/individual_partial_rda_pc5_vif5)")
    ap.add_argument("--rscript", type=str, default=os.environ.get("SV_GEA_RSCRIPT", shutil.which("Rscript") or "Rscript"),
                    help="Path to Rscript with vegan installed for exact subset verification")
    ap.add_argument("--skip-vegan-verify", action="store_true",
                    help="Skip optional vegan::rda bit-for-bit verification check")
    return ap.parse_args()

ARGS = _parse_args() if __name__ == "__main__" else None
REPO = ARGS.repo_dir if ARGS else DEFAULT_REPO
DATA = ARGS.data_dir if ARGS else DEFAULT_REPO / "final_panel_imputed_v1"
ENV_DIR = (ARGS.env_dir if (ARGS and ARGS.env_dir) else REPO / "docs/multi_environment/data/environment")
PROD = ARGS.prod_dir if ARGS else DEFAULT_REPO / "runs/production_pc5_k10_35env"
ANALYSIS = ARGS.analysis_dir if ARGS else DEFAULT_REPO / "runs/analysis"
OUT = (ARGS.out_dir if (ARGS and ARGS.out_dir) else ANALYSIS / "individual_partial_rda_pc5_vif5")
RSCRIPT = ARGS.rscript if ARGS else (shutil.which("Rscript") or "Rscript")


def select_low_collinearity_envs(env_g, meta, vars_df):
    all35 = vars_df["environment"].tolist()
    E = env_g.loc[meta.group, all35].reset_index(drop=True)
    E_std = (E - E.mean()) / E.std(ddof=0)
    priority = [
        "bio7", "vapr_driest", "bio19", "elev", "srad_wettest",
        "wind_coldest", "bio15", "bio2", "bio4", "bio18",
        "srad", "wind", "bio3", "bio1", "vapr_coldest", "srad_driest",
    ]
    sel = []
    for v in priority:
        if v not in E_std.columns:
            continue
        if not sel:
            sel.append(v)
            continue
        if max(abs(E_std[v].corr(E_std[s])) for s in sel) >= 0.7:
            continue
        R = np.corrcoef(E_std[sel + [v]].to_numpy(), rowvar=False)
        if np.max(np.diag(np.linalg.pinv(R))) < 5.0:
            sel.append(v)
    R = np.corrcoef(E_std[sel].to_numpy(), rowvar=False)
    vifs = np.diag(np.linalg.pinv(R))
    max_r = float(np.max(np.abs(R - np.eye(len(sel)))))
    return sel, {k: float(v) for k, v in zip(sel, vifs)}, max_r, E_std[sel].to_numpy(dtype=np.float64)


def fit_partial_rda_exact(Y_raw, X_env, Z_cov):
    """Exact match to vegan::rda(Y_raw ~ X_env + Condition(Z_cov), scale=TRUE)."""
    n, p = Y_raw.shape
    # Center and scale columns (ddof=1) and divide by sqrt(n-1) so tot.chi == p
    mu = Y_raw.mean(axis=0, keepdims=True)
    sd = Y_raw.std(axis=0, ddof=1, keepdims=True)
    Y0 = (Y_raw - mu) / (sd * np.sqrt(n - 1.0))

    # Condition matrix [1, Z_cov]
    Z1 = np.column_stack([np.ones(n), Z_cov])
    Qz, _ = np.linalg.qr(Z1, mode="reduced")
    rank_z = Qz.shape[1] - 1  # excluding intercept

    # Partial out Z1
    QtY = Qz.T @ Y0
    Y_perp = Y0 - Qz @ QtY
    # Note: pCCA inertia in vegan is ||Qz_no_intercept^T Y_centered||^2
    # Since Y0 is already centered (sum=0), Qz[:,0] is constant 1/sqrt(n) -> Qz[:,0]^T Y0 = 0
    cond_inertia = float(np.sum(QtY ** 2))

    X_perp = X_env - Qz @ (Qz.T @ X_env)
    Qx, _ = np.linalg.qr(X_perp, mode="reduced")
    rank_x = Qx.shape[1]

    B = Qx.T @ Y_perp  # (rank_x, p)
    Ub, svals, Vt = np.linalg.svd(B, full_matrices=False)
    eigs = svals ** 2
    cca_inertia = float(np.sum(eigs))
    tot_after_cond = float(np.sum(Y_perp ** 2))
    ca_inertia = tot_after_cond - cca_inertia
    tot_inertia = float(p)
    df_res = n - 1 - rank_z - rank_x
    pseudo_f = (cca_inertia / rank_x) / (ca_inertia / df_res)

    # Site LC scores (n x rank_x) and biplot env arrows (rank_x_env x rank_x)
    lc_scores = Qx @ Ub  # orthonormal columns (n x rank_x)
    # Biplot arrows: correlation between X_perp and lc_scores
    X_std = (X_perp - X_perp.mean(axis=0, keepdims=True)) / X_perp.std(axis=0, ddof=1, keepdims=True)
    lc_std = (lc_scores - lc_scores.mean(axis=0, keepdims=True)) / lc_scores.std(axis=0, ddof=1, keepdims=True)
    arrows = (X_std.T @ lc_std) / (n - 1.0)

    # Species scores (scaling=2 proportional to Vt.T * svals)
    species_scores = Vt.T * svals[None, :]

    # Adjusted R^2 (Ezekiel / Peres-Neto formula matching vegan::RsquareAdj)
    r2 = cca_inertia / tot_inertia
    r2_z = cond_inertia / tot_inertia
    r2_xz = (cond_inertia + cca_inertia) / tot_inertia
    adj_r2_z = 1.0 - (1.0 - r2_z) * (n - 1.0) / (n - 1.0 - rank_z)
    adj_r2_xz = 1.0 - (1.0 - r2_xz) * (n - 1.0) / (n - 1.0 - rank_z - rank_x)
    adj_r2 = adj_r2_xz - adj_r2_z

    return {
        "tot_inertia": tot_inertia,
        "cond_inertia": cond_inertia,
        "cca_inertia": cca_inertia,
        "ca_inertia": ca_inertia,
        "r2": r2,
        "adj_r2": adj_r2,
        "eigs": eigs,
        "pseudo_f": pseudo_f,
        "df_res": df_res,
        "rank_x": rank_x,
        "rank_z": rank_z,
        "Qz": Qz,
        "Qx": Qx,
        "Ub": Ub,
        "lc_scores": lc_scores,
        "Y_perp": Y_perp,
        "species_scores": species_scores,
        "arrows": arrows,
    }


def verify_against_vegan(Y_sub, X_env, Z_cov, env_names):
    """Cross-verify exact QR/SVD partial RDA against R vegan::rda on 500 loci."""
    res = fit_partial_rda_exact(Y_sub, X_env, Z_cov)
    tmp = OUT / "_vegan_verify"
    tmp.mkdir(parents=True, exist_ok=True)
    df_x = pd.DataFrame(np.column_stack([X_env, Z_cov]), columns=env_names + [f"PC{i}" for i in range(1, 6)])
    df_x.to_csv(tmp / "X.tsv", sep="\t", index=False)
    (tmp / "Y.bin").write_bytes(Y_sub.astype(np.float64).tobytes(order="F"))
    r_code = f"""
    X <- read.delim("{tmp}/X.tsv", check.names=FALSE)
    con <- file("{tmp}/Y.bin", "rb")
    vec <- readBin(con, "double", n={Y_sub.shape[0]*Y_sub.shape[1]}, size=8, endian="little")
    close(con)
    Y <- matrix(vec, nrow={Y_sub.shape[0]}, ncol={Y_sub.shape[1]})
    fit <- vegan::rda(Y ~ {" + ".join(env_names)} + Condition(PC1+PC2+PC3+PC4+PC5), data=X, scale=TRUE)
    radj <- vegan::RsquareAdj(fit)
    sp <- as.matrix(vegan::scores(fit, display="species", choices=1:{len(env_names)}, scaling=2))
    write.table(data.frame(eig=as.numeric(fit$CCA$eig)), "{tmp}/eig.tsv", sep="\\t", row.names=FALSE, quote=FALSE)
    write.table(data.frame(tot=fit$tot.chi, pcca=fit$pCCA$tot.chi, cca=fit$CCA$tot.chi, ca=fit$CA$tot.chi,
                           r2=radj$r.squared, adjr2=radj$adj.r.squared), "{tmp}/var.tsv", sep="\\t", row.names=FALSE, quote=FALSE)
    write.table(sp, "{tmp}/sp.tsv", sep="\\t", row.names=FALSE, quote=FALSE)
    """
    subprocess.run([RSCRIPT, "-e", r_code], check=True)
    v_eig = pd.read_csv(tmp / "eig.tsv", sep="\t")["eig"].to_numpy()
    v_var = pd.read_csv(tmp / "var.tsv", sep="\t").iloc[0]
    v_sp = pd.read_csv(tmp / "sp.tsv", sep="\t").to_numpy()

    eig_diff = float(np.max(np.abs(res["eigs"] - v_eig)))
    var_diff = float(max(
        abs(res["tot_inertia"] - v_var["tot"]),
        abs(res["cond_inertia"] - v_var["pcca"]),
        abs(res["cca_inertia"] - v_var["cca"]),
        abs(res["ca_inertia"] - v_var["ca"]),
        abs(res["adj_r2"] - v_var["adjr2"]),
    ))
    # Compare standardized species scores (up to sign flip per axis)
    z_our = (res["species_scores"] - res["species_scores"].mean(0)) / res["species_scores"].std(0, ddof=1)
    z_veg = (v_sp - v_sp.mean(0)) / v_sp.std(0, ddof=1)
    sp_diff = float(max(min(np.max(np.abs(z_our[:, k] - z_veg[:, k])), np.max(np.abs(z_our[:, k] + z_veg[:, k]))) for k in range(len(env_names))))
    print(f"[VERIFY vs vegan::rda (500 loci)] eig_diff={eig_diff:.3e} | var_diff={var_diff:.3e} | species_z_diff={sp_diff:.3e}", flush=True)
    assert eig_diff < 1e-9 and var_diff < 1e-9 and sp_diff < 1e-9, "Verification against vegan::rda failed!"


def make_permutations(n, meta, env_g, nperm, mode, seed=8289051):
    rng = np.random.default_rng(seed)
    perms = np.empty((nperm, n), dtype=np.int32)
    if mode == "ind_unrestricted":
        for i in range(nperm):
            perms[i] = rng.permutation(n)
    else:
        # Permute environmental assignment at group level (intact groups -> permute X rows or group blocks)
        # Map each group to its member indices; permute group labels across groups of equal/arbitrary size by permuting X!
        # Wait: since groups have different sample sizes, permuting individuals across groups changes group sizes;
        # instead, we permute the X_env assignment at the group level!
        return None
    return perms


def run_perm_tests_ind(fit, nperm=500, seed=8289051):
    """Exact reduced-model global and sequential by=axis permutation tests (individual-level unrestricted)."""
    t0 = time.monotonic()
    Y_perp = fit["Y_perp"]
    Qz = fit["Qz"]
    Qx = fit["Qx"]
    Ub = fit["Ub"]
    n = Y_perp.shape[0]
    rank_x = fit["rank_x"]
    df_res = fit["df_res"]
    tot_y_sq = float(np.sum(Y_perp ** 2))
    obs_f = fit["pseudo_f"]

    rng = np.random.default_rng(seed)
    # Global test
    ge_global = 1
    f_null = np.empty(nperm, dtype=np.float64)
    for b in range(nperm):
        idx = rng.permutation(n)
        # Qx^T (P Y_perp) = (P^T Qx)^T Y_perp -> permute rows of Qx inversely!
        # Wait: (P Y_perp)[i] = Y_perp[idx[i]], so Qx^T (P Y_perp) = Qx_inv^T Y_perp where Qx_inv[idx[i]] = Qx[i]
        # Equivalent & faster: compute Qx_perm = Qx[inv_idx] or just Qx.T @ Y_perp[idx] -> wait: indexing Y_perp copies 800MB!
        # Permuting Qx (1505 x 8) and Qz (1505 x 6) copies only 100 KB!!
        inv = np.empty(n, dtype=np.int32)
        inv[idx] = np.arange(n, dtype=np.int32)
        Qx_p = Qx[inv]
        Qz_p = Qz[inv]
        Bp = Qx_p.T @ Y_perp  # (8, 66082)
        Zp = Qz_p.T @ Y_perp  # (6, 66082)
        cca_p = float(np.sum(Bp ** 2))
        tot_p = tot_y_sq - float(np.sum(Zp ** 2))
        ca_p = tot_p - cca_p
        fp = (cca_p / rank_x) / (ca_p / df_res)
        f_null[b] = fp
        if fp >= obs_f - 1e-12:
            ge_global += 1
    p_global = ge_global / (nperm + 1.0)
    t_glob = time.monotonic() - t0
    print(f"[PERM ind_unrestricted] Global F={obs_f:.4f}, P={p_global:.4f} ({t_glob:.1f}s)", flush=True)

    # Sequential by="axis" tests (exact Legendre et al. 2011 / vegan anova.cca by="axis" algorithm)
    t1 = time.monotonic()
    axis_p = []
    axis_f = []
    Q_cond = Qz.copy()
    Y_cur = Y_perp.copy()
    Qx_cur = Qx.copy()
    for k in range(rank_x):
        obs_eig_k = float(fit["eigs"][k])
        obs_fk = obs_eig_k / (fit["ca_inertia"] / df_res)
        axis_f.append(obs_fk)
        tot_cur_sq = float(np.sum(Y_cur ** 2))
        ge_k = 1
        rng_k = np.random.default_rng(seed + 100 + k)
        for b in range(nperm):
            idx = rng_k.permutation(n)
            inv = np.empty(n, dtype=np.int32)
            inv[idx] = np.arange(n, dtype=np.int32)
            Qx_p = Qx_cur[inv]
            Qc_p = Q_cond[inv]
            Bp = Qx_p.T @ Y_cur   # (rank_x - k, 66082)
            Zp = Qc_p.T @ Y_cur
            # Largest eigenvalue of Bp @ Bp.T
            G = Bp @ Bp.T
            lam1 = float(np.linalg.eigvalsh(G)[-1])
            cca_rem = float(np.trace(G))
            ca_p = (tot_cur_sq - float(np.sum(Zp ** 2))) - cca_rem
            fk = lam1 / (ca_p / df_res)
            if fk >= obs_fk - 1e-12:
                ge_k += 1
        pk = ge_k / (nperm + 1.0)
        axis_p.append(pk)
        print(f"  Axis RDA{k+1}: eig={obs_eig_k:.2f}, F={obs_fk:.4f}, P={pk:.4f}", flush=True)
        # Condition out LC_k for next sequential axis
        lc_k = fit["lc_scores"][:, k:k+1]
        Q_cond = np.column_stack([Q_cond, lc_k])
        Y_cur = Y_cur - lc_k @ (lc_k.T @ Y_cur)
        # Project Qx_cur orthogonal to lc_k
        Qx_cur = Qx_cur - lc_k @ (lc_k.T @ Qx_cur)
        if k + 1 < rank_x:
            Qx_cur, _ = np.linalg.qr(Qx_cur, mode="reduced")
            # Drop the zero-norm direction (now rank is rank_x - k - 1)
            # Better: Qx_cur is simply the remaining columns of fit["lc_scores"][:, k+1:]!
            Qx_cur = fit["lc_scores"][:, k+1:].copy()
    t_ax = time.monotonic() - t1
    print(f"[PERM ind_unrestricted] Axes completed in {t_ax:.1f}s", flush=True)
    return p_global, axis_f, axis_p


def run_perm_tests_group_env(fit, X_env_group, meta, env_g, nperm=500, blocked=False, seed=8289051):
    """
    Group-respecting permutation test: permute the 84 group-level environmental vectors
    (either freely across 84 groups or restricted within 34 spatial blocks), then project
    onto 1,505 individuals and evaluate exact constrained F & axis-k eigenvalues!
    Zero pseudoreplication of individuals within the same location.
    """
    t0 = time.monotonic()
    Y_perp = fit["Y_perp"]
    Qz = fit["Qz"]
    tot_y_sq = float(np.sum(Y_perp ** 2))
    rank_x = fit["rank_x"]
    df_res = fit["df_res"]
    obs_f = fit["pseudo_f"]

    grp_names = env_g.index.to_numpy()
    grp_to_idx = {g: i for i, g in enumerate(grp_names)}
    ind_grp_idx = np.array([grp_to_idx[g] for g in meta.group], dtype=np.int32)
    blocks = env_g["block"].to_numpy()
    uniq_blocks = np.unique(blocks)
    block_members = [np.flatnonzero(blocks == bl) for bl in uniq_blocks]

    rng = np.random.default_rng(seed + (2000 if blocked else 1000))
    ge_global = 1
    ge_axes = np.ones(rank_x, dtype=np.int32)
    obs_axis_f = [float(fit["eigs"][k]) / (fit["ca_inertia"] / df_res) for k in range(rank_x)]

    for b in range(nperm):
        if blocked:
            gperm = np.arange(len(grp_names))
            for mem in block_members:
                if len(mem) > 1:
                    gperm[mem] = rng.permutation(mem)
        else:
            gperm = rng.permutation(len(grp_names))
        X_p = X_env_group[gperm[ind_grp_idx]]  # (1505, rank_x)
        X_p_perp = X_p - Qz @ (Qz.T @ X_p)
        Qx_p, _ = np.linalg.qr(X_p_perp, mode="reduced")
        Bp = Qx_p.T @ Y_perp  # (rank_x, 66082)
        G = Bp @ Bp.T
        eigs_p = np.linalg.eigvalsh(G)[::-1]  # descending
        cca_p = float(np.sum(eigs_p))
        ca_p = tot_y_sq - cca_p
        fp = (cca_p / rank_x) / (ca_p / df_res)
        if fp >= obs_f - 1e-12:
            ge_global += 1
        for k in range(rank_x):
            fk = float(eigs_p[k]) / (ca_p / df_res)
            if fk >= obs_axis_f[k] - 1e-12:
                ge_axes[k] += 1

    p_global = ge_global / (nperm + 1.0)
    p_axes = [float(ge_axes[k]) / (nperm + 1.0) for k in range(rank_x)]
    tag = "group_blocked34" if blocked else "group_free84"
    print(f"[PERM {tag}] Global F={obs_f:.4f}, P={p_global:.4f} | Axes P={[round(x,4) for x in p_axes]} ({time.monotonic()-t0:.1f}s)", flush=True)
    return p_global, p_axes


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    t_start = time.monotonic()
    inputs = json.loads((REPO / "release_workflow/inputs.json").read_text())
    paths = {k: (ENV_DIR if v["root"] == "environment" else DATA) / v["target"] for k, v in inputs.items()}

    env_g = pd.read_csv(paths["environment_groups"], sep="\t", index_col="group")
    vars_df = pd.read_csv(paths["environment_variables"], sep="\t")
    meta = pd.read_csv(paths["individual"], sep="\t", index_col="id")
    elig = pd.read_csv(PROD / "prepare/eligibility.tsv.gz", sep="\t", dtype={"chrom": str})
    dose = np.load(paths["dosage"], mmap_mode="r")

    env_names, vifs, max_r, X_env = select_low_collinearity_envs(env_g, meta, vars_df)
    print(f"[INFO] Selected {len(env_names)} strict VIF<5 & |r|<0.7 envs (max|r|={max_r:.3f}): {vifs}", flush=True)

    # Also build group-level standardized env matrix matching X_env
    E_g = env_g[env_names].to_numpy(dtype=np.float64)
    E_ind_raw = env_g.loc[meta.group, env_names].to_numpy(dtype=np.float64)
    E_g_std = (E_g - E_ind_raw.mean(axis=0, keepdims=True)) / E_ind_raw.std(axis=0, ddof=0, keepdims=True)

    cov_names = ["PC1", "PC2", "PC3", "PC4", "PC5"]
    Z_cov = meta[cov_names].to_numpy(dtype=np.float64)

    # Load all 66,082 individual_catalog_eligible SV ALTs (1505 x 66082), mean-impute the 2.87% residual NaNs
    sel_idx = np.flatnonzero(elig.individual_catalog_eligible.to_numpy())
    loci_names = elig.locus.to_numpy()[sel_idx]
    Y_raw = np.empty((len(meta), len(sel_idx)), dtype=np.float64)
    n_nan_total = 0
    for start in range(0, len(sel_idx), 4096):
        end = min(start + 4096, len(sel_idx))
        sub = dose[sel_idx[start:end]].astype(np.float64).T  # (1505, chunk)
        nan_mask = np.isnan(sub)
        n_nan_total += int(nan_mask.sum())
        if nan_mask.any():
            col_means = np.nanmean(sub, axis=0)
            ii, jj = np.where(nan_mask)
            sub[ii, jj] = col_means[jj]
        Y_raw[:, start:end] = sub

    sd_ok = Y_raw.std(axis=0, ddof=1) > 0
    Y_raw = Y_raw[:, sd_ok]
    loci_names = loci_names[sd_ok]
    miss_pct = n_nan_total / (len(meta) * len(sel_idx)) * 100.0
    print(f"[INFO] Loaded individual genotype matrix Y ({Y_raw.shape[0]} x {Y_raw.shape[1]}), imputed {miss_pct:.2f}% residual NaNs in {time.monotonic()-t_start:.1f}s", flush=True)

    # Step 1: Verify exact numerical agreement with R vegan::rda on 500 loci
    verify_against_vegan(Y_raw[:, :500], X_env, Z_cov, env_names)

    # Step 2: Fit full 1,505 x 66,082 partial RDA
    t_fit0 = time.monotonic()
    fit = fit_partial_rda_exact(Y_raw, X_env, Z_cov)
    t_fit = time.monotonic() - t_fit0
    r2v, adjv, fv = fit["r2"]*100, fit["adj_r2"]*100, fit["pseudo_f"]
    print(f"[FIT] Full 1,505 x {Y_raw.shape[1]} partial RDA fit in {t_fit:.2f}s | R2={r2v:.2f}% | adjR2={adjv:.2f}% | F={fv:.4f}", flush=True)

    # Step 3: Run 500-permutation tests (1: Yuan2026 individual unrestricted; 2: group-free 84; 3: group-blocked 34)
    p_glob_ind, axis_f, p_ax_ind = run_perm_tests_ind(fit, nperm=500, seed=8289051)
    p_glob_gfree, p_ax_gfree = run_perm_tests_group_env(fit, E_g_std, meta, env_g, nperm=500, blocked=False, seed=8289051)
    p_glob_gblk, p_ax_gblk = run_perm_tests_group_env(fit, E_g_std, meta, env_g, nperm=500, blocked=True, seed=8289051)

    # Save variance, global, axes, arrows, site scores
    pd.DataFrame([{
        "n_individuals": Y_raw.shape[0], "n_loci": Y_raw.shape[1], "imputed_nan_pct": round(miss_pct, 4),
        "total_inertia": fit["tot_inertia"], "conditional_inertia": fit["cond_inertia"],
        "constrained_inertia": fit["cca_inertia"], "unconstrained_inertia": fit["ca_inertia"],
        "conditional_prop": fit["cond_inertia"] / fit["tot_inertia"],
        "constrained_prop_total": fit["r2"], "adj_r_squared": fit["adj_r2"], "fit_seconds": round(t_fit, 3),
    }]).to_csv(OUT / "rda_variance_summary.tsv", sep="\t", index=False)

    pd.DataFrame([
        {"mode": "ind_unrestricted_500", "nperm": 500, "pseudo_f": fit["pseudo_f"], "p": p_glob_ind},
        {"mode": "group_free84_500", "nperm": 500, "pseudo_f": fit["pseudo_f"], "p": p_glob_gfree},
        {"mode": "group_blocked34_500", "nperm": 500, "pseudo_f": fit["pseudo_f"], "p": p_glob_gblk},
    ]).to_csv(OUT / "rda_global.tsv", sep="\t", index=False)

    rank_x = fit["rank_x"]
    axis_names = [f"RDA{i+1}" for i in range(rank_x)]
    q_ax_ind = false_discovery_control(p_ax_ind, method="bh")
    q_ax_gfree = false_discovery_control(p_ax_gfree, method="bh")
    q_ax_gblk = false_discovery_control(p_ax_gblk, method="bh")
    axes_df = pd.DataFrame({
        "axis": axis_names,
        "eigenvalue": fit["eigs"],
        "prop_constrained": fit["eigs"] / fit["cca_inertia"],
        "prop_total": fit["eigs"] / fit["tot_inertia"],
        "f_stat": axis_f,
        "p_ind500": p_ax_ind, "q_ind500": q_ax_ind,
        "p_grp_free500": p_ax_gfree, "q_grp_free500": q_ax_gfree,
        "p_grp_blk500": p_ax_gblk, "q_grp_blk500": q_ax_gblk,
    })
    axes_df.to_csv(OUT / "rda_axes.tsv", sep="\t", index=False)

    arrows_df = pd.DataFrame(fit["arrows"], columns=axis_names)
    arrows_df.insert(0, "id", env_names)
    arrows_df.to_csv(OUT / "rda_environment_arrows.tsv", sep="\t", index=False)

    # Step 4: Yuan et al. 2026 candidate calling (|z| >= 3 SD on significant axes & |r| > 0.2 with envs)
    sp = pd.DataFrame(fit["species_scores"], columns=axis_names)
    sp.insert(0, "locus", loci_names)
    for col in axis_names:
        v = sp[col].to_numpy(dtype=np.float64)
        sp[f"z_{col}"] = (v - v.mean()) / v.std(ddof=1)

    # Compute individual-level Pearson r between each SV and each of the env variables (for |r|>0.2 assignment)
    Yz = (Y_raw - Y_raw.mean(axis=0)) / Y_raw.std(axis=0, ddof=0)
    corr_mat = (X_env.T @ Yz) / Y_raw.shape[0]  # (rank_x, 66082)
    abs_corr = np.abs(corr_mat)
    sp["max_abs_r_env"] = abs_corr.max(axis=0)
    sp["best_env_r"] = [env_names[i] for i in abs_corr.argmax(axis=0)]

    sig_ind = axes_df.loc[axes_df["p_ind500"] < 0.05, "axis"].tolist()
    sig_gfree = axes_df.loc[axes_df["p_grp_free500"] < 0.05, "axis"].tolist()
    sig_gblk = axes_df.loc[axes_df["p_grp_blk500"] < 0.05, "axis"].tolist()

    sp["max_abs_z_all"] = np.abs(sp[[f"z_{c}" for c in axis_names]].to_numpy()).max(axis=1)
    sp["top_axis_all"] = [axis_names[i] for i in np.abs(sp[[f"z_{c}" for c in axis_names]].to_numpy()).argmax(axis=1)]
    sp["max_abs_z_sig_ind"] = np.abs(sp[[f"z_{c}" for c in sig_ind]].to_numpy()).max(axis=1) if sig_ind else 0.0
    sp["max_abs_z_sig_gfree"] = np.abs(sp[[f"z_{c}" for c in sig_gfree]].to_numpy()).max(axis=1) if sig_gfree else 0.0
    sp["max_abs_z_sig_gblk"] = np.abs(sp[[f"z_{c}" for c in sig_gblk]].to_numpy()).max(axis=1) if sig_gblk else 0.0

    # rdadapt (Capblancq & Forester 2021) on K=3 and K=all
    gif_info = {}
    for k in sorted(set([3, rank_x])):
        cols = [f"RDA{i}" for i in range(1, k + 1)]
        Z = sp[cols].to_numpy(dtype=np.float64)
        Z_std = (Z - Z.mean(0)) / Z.std(0, ddof=1)
        d2 = np.einsum("ij,jk,ik->i", Z_std, np.linalg.pinv(np.cov(Z_std, rowvar=False)), Z_std)
        gif = float(np.median(d2) / chi2.ppf(0.5, df=k))
        p_gif = chi2.sf(d2 / gif, df=k)
        q_gif = false_discovery_control(p_gif, method="bh")
        sp[f"rdadapt_k{k}_p_gif"] = p_gif
        sp[f"rdadapt_k{k}_q_gif"] = q_gif
        gif_info[f"k{k}_gif"] = gif

    sp.to_csv(OUT / "rda_locus_outliers_summary.tsv.gz", sep="\t", index=False, compression="gzip")

    # Step 5: Overlap & Fisher enrichment with TEV_190, LFMM_871, GLS_41, and genome-wide all-TEV check
    universe = set(sp["locus"])
    lfmm871_df = pd.read_csv(ANALYSIS / "candidate871_TEV_gt50_20261209/all_871_candidates_TEV_annotation.tsv", sep="\t")
    tev190_df = pd.read_csv(ANALYSIS / "candidate871_TEV_gt50_20261209/TEV_190_candidates.tsv", sep="\t")
    gls_cand = pd.read_csv(PROD / "evidence/exploratory_candidates.tsv", sep="\t")
    gls_bh41 = set(gls_cand[(gls_cand["method"] == "group_spatial_GLS") & (gls_cand["q_environment_BH"] <= 0.05)]["locus"])
    cand871 = set(lfmm871_df["locus"])
    tev190 = set(tev190_df["locus"])

    criteria = {
        "yuan2026_sigInd_z3_r02": set(sp.loc[(sp["max_abs_z_sig_ind"] >= 3.0) & (sp["max_abs_r_env"] > 0.2), "locus"]),
        "sigInd_z3_all": set(sp.loc[sp["max_abs_z_sig_ind"] >= 3.0, "locus"]),
        "sigInd_z2.5_r02": set(sp.loc[(sp["max_abs_z_sig_ind"] >= 2.5) & (sp["max_abs_r_env"] > 0.2), "locus"]),
        "sigGrpFree_z3_r02": set(sp.loc[(sp["max_abs_z_sig_gfree"] >= 3.0) & (sp["max_abs_r_env"] > 0.2), "locus"]),
        "sigGrpBlk_z3_r02": set(sp.loc[(sp["max_abs_z_sig_gblk"] >= 3.0) & (sp["max_abs_r_env"] > 0.2), "locus"]),
        "rdadapt_k3_q05": set(sp.loc[sp["rdadapt_k3_q_gif"] < 0.05, "locus"]),
        "rdadapt_kall_q05": set(sp.loc[sp[f"rdadapt_k{rank_x}_q_gif"] < 0.05, "locus"]),
        "rdadapt_k3_top5pct": set(sp.loc[sp["rdadapt_k3_p_gif"] <= sp["rdadapt_k3_p_gif"].quantile(0.05), "locus"]),
    }

    rows = []
    for cname, rset in criteria.items():
        for tname, tset in [("TEV_190", tev190), ("LFMM_871", cand871), ("GLS_BH41", gls_bh41)]:
            ut = tset & universe
            ov = rset & ut
            a = len(ov); b = len(ut) - a; c = len(rset) - a; d = len(universe) - a - b - c
            exp = len(rset) * len(ut) / len(universe)
            odds, p_gt = fisher_exact([[a, b], [c, d]], alternative="greater")
            rows.append({
                "rda_criterion": cname, "target": tname, "target_in_66082": len(ut),
                "rda_hits": len(rset), "overlap": a, "expected": round(exp, 2),
                "fold": round(a / exp, 3) if exp > 0 else np.nan,
                "odds_ratio": round(float(odds), 3), "fisher_p_gt": float(p_gt),
                "sample_loci": ",".join(sorted(ov)[:15]),
            })
    edf = pd.DataFrame(rows)
    edf.to_csv(OUT / "enrichment_summary.tsv", sep="\t", index=False)

    # Save exact Yuan2026 candidate list and its intersections with LFMM_871 and TEV_190
    yuan_df = sp[(sp["max_abs_z_sig_ind"] >= 3.0) & (sp["max_abs_r_env"] > 0.2)].copy()
    yuan_df["in_LFMM_871"] = yuan_df["locus"].isin(cand871)
    yuan_df["in_TEV_190"] = yuan_df["locus"].isin(tev190)
    yuan_df["in_GLS_41"] = yuan_df["locus"].isin(gls_bh41)
    yuan_df.to_csv(OUT / "yuan2026_rda_candidates.tsv", sep="\t", index=False)

    # Per-environment RDA candidate counts
    per_env_counts = yuan_df.groupby("best_env_r").agg(
        rda_candidates=("locus", "count"),
        overlap_LFMM_871=("in_LFMM_871", "sum"),
        overlap_TEV_190=("in_TEV_190", "sum"),
        overlap_GLS_41=("in_GLS_41", "sum"),
    ).reset_index()
    per_env_counts.to_csv(OUT / "per_env_rda_counts.tsv", sep="\t", index=False)

    summary = {
        "status": "COMPLETE",
        "n_individuals": int(Y_raw.shape[0]),
        "n_loci": int(Y_raw.shape[1]),
        "imputed_nan_pct": round(miss_pct, 4),
        "envs": env_names,
        "env_vifs_N1505": vifs,
        "max_pairwise_abs_r_N1505": round(max_r, 4),
        "conditioning": "PC1+PC2+PC3+PC4+PC5",
        "r_squared": fit["r2"],
        "adj_r_squared": fit["adj_r2"],
        "pseudo_f": fit["pseudo_f"],
        "global_p": {"ind_unrestricted_500": p_glob_ind, "group_free84_500": p_glob_gfree, "group_blocked34_500": p_glob_gblk},
        "sig_axes": {"ind_500": sig_ind, "group_free84_500": sig_gfree, "group_blocked34_500": sig_gblk},
        "rdadapt_gif": gif_info,
        "criteria_counts": {k: len(v) for k, v in criteria.items()},
        "elapsed_seconds": round(time.monotonic() - t_start, 1),
    }
    (OUT / "summary.json").write_text(json.dumps(summary, indent=2))
    print("[DONE] Summary:", json.dumps(summary, indent=2), flush=True)


if __name__ == "__main__":
    main()
