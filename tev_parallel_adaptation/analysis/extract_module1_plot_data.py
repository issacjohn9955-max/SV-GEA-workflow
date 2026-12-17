import argparse
import gzip
import json
import os
import re
from pathlib import Path
import numpy as np
import pandas as pd

SCRIPT_DIR = Path(__file__).resolve().parent
DEFAULT_REPO = SCRIPT_DIR.parents[1]

ap = argparse.ArgumentParser(
    description="Extract compact Module 1 plotting TSVs (groups, individuals, RDA, ±1 Mb LD, 35-env LFMM/GLS, GTF genes)."
)
ap.add_argument("--repo-dir", type=Path, default=Path(os.environ.get("SV_GEA_REPO", DEFAULT_REPO)))
ap.add_argument("--data-dir", type=Path, default=Path(os.environ.get("SV_GEA_DATA", DEFAULT_REPO / "final_panel_imputed_v1")))
ap.add_argument("--env-dir", type=Path, default=None)
ap.add_argument("--analysis-dir", type=Path, required=True, help="Output dir from run_individual_partial_rda.py")
ap.add_argument("--prod-results-dir", type=Path, required=True, help="Production run evidence/results directory")
ap.add_argument("--gtf", type=Path, required=True, help="Reference genome GTF annotation (e.g., Ensembl GRCg7b GTF)")
ap.add_argument("--out-dir", type=Path, default=None, help="Output directory (default: <analysis-dir>/module1_plot_data)")
args = ap.parse_args()

REPO = args.repo_dir
DATA = args.data_dir
ENV_DIR = args.env_dir or (REPO / "docs/multi_environment/data/environment")
D_IND = args.analysis_dir
PROD_RES = args.prod_results_dir
GTF = args.gtf

OUT = args.out_dir or (D_IND / "module1_plot_data")
OUT.mkdir(parents=True, exist_ok=True)

M1_LOCI = [
    ("SV000026536_A1", "SOX5", "bio18", "1", 65991669),
    ("SV000019070_A1", "ELOVL4", "bio18", "3", 78952945),
    ("SV000018242_A1", "HS3ST5 (22.6kb)", "bio18", "3", 64349049),
    ("SV000033590_A1", "chr1:164.9Mb (intergenic)", "bio18", "1", 164860658),
    ("SV000050372_A1", "PSMC3", "srad_wettest", "5", 22406751),
    ("SV000060661_A1", "PDE1C", "wind_coldest", "2", 48143787),
    ("SV000034200_A1", "STARD13", "srad_wettest", "1", 173902234),
]
M1_SET = {x[0] for x in M1_LOCI}
M1_INFO = {x[0]: x for x in M1_LOCI}

inputs = json.loads((REPO / "release_workflow/inputs.json").read_text())
paths = {k: (ENV_DIR if v["root"] == "environment" else DATA) / v["target"] for k, v in inputs.items()}
env_g = pd.read_csv(paths["environment_groups"], sep="\t", index_col="group")
meta = pd.read_csv(paths["individual"], sep="\t", index_col="id")
cat = pd.read_csv(paths["catalog"], sep="\t", dtype={"chrom": str})
dose = np.load(paths["dosage"], mmap_mode="r")

def assign_region(lon, lat, elev):
    if lon < -30:
        return "北美温带(NA)"
    if -15 <= lon <= 45 and lat >= 34:
        return "欧洲温带/地中海(EU)"
    if 50 <= lon <= 95 and lat < 25:
        return "南亚热带(SA)"
    if (95 <= lon <= 130 and lat < 20) or (99 <= lon <= 103 and 20 <= lat <= 22.5 and elev < 800):
        return "东南亚/滇南热带(SEA)"
    if lon >= 125 and lat >= 28:
        return "东北亚/日韩(NEA)"
    if elev >= 2800 and 75 <= lon <= 104 and 25 <= lat <= 38:
        return "青藏高原(>2800m)"
    if 73 <= lon <= 106 and lat >= 33:
        return "西北干旱/黄土高原(NW)"
    if 97 <= lon <= 107 and 20 <= lat <= 30 and elev >= 800:
        return "云贵/横断高原(YG)"
    if 105 <= lon <= 122 and 18 <= lat <= 26:
        return "华南/岭南湿热区(SC)"
    if 106 <= lon <= 123 and 26 < lat <= 33:
        return "华中/华东/西南盆地(EC)"
    return "华北/东北温带(NC)"

env_g["region"] = [assign_region(r.lon, r.lat, r.elev) for _, r in env_g.iterrows()]
meta["region"] = env_g.loc[meta.group, "region"].to_numpy()
g_pcs = meta.groupby("group")[["PC1", "PC2", "PC3", "PC4", "PC5"]].mean()

locus_to_row = {l: i for i, l in enumerate(cat["locus"])}

# 1. Group-level spatial table (84 groups) + per-locus AF & genotype counts
rda_envs = ["bio7", "vapr_driest", "bio19", "elev", "srad_wettest", "wind_coldest", "bio18"]
g_out = env_g[["lon", "lat", "elev", "block", "n_samples", "region", "bio1", "bio7", "bio18", "bio19", "vapr_driest", "srad_wettest", "wind_coldest"]].copy()
g_out = g_out.join(g_pcs)

ind_out = meta[["group", "region", "PC1", "PC2", "PC3", "PC4", "PC5"]].copy()
for c in ["lon", "lat"] + rda_envs + ["bio1"]:
    ind_out[c] = env_g.loc[ind_out["group"], c].to_numpy()

for loc, gene, benv, ch, pos in M1_LOCI:
    y = dose[locus_to_row[loc]].astype(float)
    ind_out[loc] = y
    df_tmp = pd.DataFrame({"group": meta.group.to_numpy(), "y": y})
    df_fin = df_tmp[np.isfinite(df_tmp["y"])]
    agg = df_fin.groupby("group")["y"].agg(
        n_called="count",
        alt_sum="sum",
        n_ref=lambda s: int((s == 0).sum()),
        n_het=lambda s: int((s == 1).sum()),
        n_hom=lambda s: int((s == 2).sum()),
    )
    agg["af"] = agg["alt_sum"] / (2.0 * agg["n_called"])
    g_out[f"{loc}_n"] = agg["n_called"].reindex(g_out.index).fillna(0).astype(int)
    g_out[f"{loc}_af"] = agg["af"].reindex(g_out.index)
    g_out[f"{loc}_hom"] = agg["n_hom"].reindex(g_out.index).fillna(0).astype(int)
    g_out[f"{loc}_het"] = agg["n_het"].reindex(g_out.index).fillna(0).astype(int)

g_out.reset_index().to_csv(OUT / "groups_84_module1.tsv", sep="\t", index=False)
ind_out.reset_index().to_csv(OUT / "individuals_1505_module1.tsv", sep="\t", index=False)
print("Saved groups_84_module1.tsv & individuals_1505_module1.tsv")

# 2. RDA summary + arrows + axes + individual/group RDA constrained site scores
rda_sum = pd.read_csv(D_IND / "rda_locus_outliers_summary.tsv.gz", sep="\t")
cat_pos = cat[["locus", "chrom", "position"]].copy()
rda_m = rda_sum[["locus", "RDA1", "RDA2", "RDA3", "max_abs_r_env", "best_env_r", "max_abs_z_all", "top_axis_all"]].merge(cat_pos, on="locus", how="left")
rda_m.to_csv(OUT / "rda_66082_manhattan.tsv.gz", sep="\t", index=False, compression="gzip")

# Compute exact group-level & individual-level constrained RDA site scores from X_env | Z_PC5 and top loadings
arrows = pd.read_csv(D_IND / "rda_environment_arrows.tsv", sep="\t")
axes_df = pd.read_csv(D_IND / "rda_axes.tsv", sep="\t")
arrows.to_csv(OUT / "rda_arrows.tsv", sep="\t", index=False)
axes_df.to_csv(OUT / "rda_axes.tsv", sep="\t", index=False)

# Project standardized residualized env onto arrows (exact linear combination lc scores)
X_env = env_g.loc[meta["group"], rda_envs].to_numpy(dtype=float)
X_env = (X_env - X_env.mean(axis=0)) / X_env.std(axis=0, ddof=0)
Z_pc = meta[["PC1", "PC2", "PC3", "PC4", "PC5"]].to_numpy(dtype=float)
Z_pc = np.column_stack([np.ones(len(Z_pc)), Z_pc])
Q_z, _ = np.linalg.qr(Z_pc, mode="reduced")
X_res = X_env - Q_z @ (Q_z.T @ X_env)
# Arrow matrix: correlation of X_res with LC axes -> solve for LC axes direction
A = arrows.set_index("id").loc[rda_envs, ["RDA1", "RDA2", "RDA3"]].to_numpy(dtype=float)
# Approximate LC site coordinates proportional to X_res @ pinv(X_res.T @ X_res) @ (X_res.T @ ...) -> direct regression of A on cov(X_res)
cov_x = (X_res.T @ X_res) / len(X_res)
lc_w = np.linalg.solve(cov_x, A)
lc_scores = X_res @ lc_w
lc_scores = lc_scores / lc_scores.std(axis=0, ddof=0)
lc_df = pd.DataFrame({
    "id": meta.index,
    "group": meta["group"].to_numpy(),
    "region": meta["region"].to_numpy(),
    "RDA1": lc_scores[:, 0],
    "RDA2": lc_scores[:, 1],
    "RDA3": lc_scores[:, 2],
})
lc_df.to_csv(OUT / "rda_site_scores_1505.tsv", sep="\t", index=False)
print("Saved RDA summary & site scores")

# 3. Regional +-1 Mb neighbors + pairwise dosage LD r2
neighbor_rows = []
neighbor_set = set()
rda_idx = rda_sum.set_index("locus")
for loc, gene, benv, ch, pos in M1_LOCI:
    y = dose[locus_to_row[loc]].astype(float)
    sub_cat = cat[(cat["chrom"] == str(ch)) & (cat["position"].sub(pos).abs() <= 1_000_000)].copy()
    for _, nr in sub_cat.iterrows():
        nloc = nr["locus"]
        other = dose[locus_to_row[nloc]].astype(float)
        ok = np.isfinite(y) & np.isfinite(other)
        if ok.sum() >= 50 and y[ok].std() > 0 and other[ok].std() > 0:
            r2 = float(np.corrcoef(y[ok], other[ok])[0, 1] ** 2)
        else:
            r2 = np.nan
        rz = float(rda_idx.loc[nloc, "max_abs_z_all"]) if nloc in rda_idx.index else np.nan
        renv = str(rda_idx.loc[nloc, "best_env_r"]) if nloc in rda_idx.index else ""
        neighbor_rows.append({
            "focal_locus": loc,
            "focal_gene": gene,
            "focal_env": benv,
            "neighbor_locus": nloc,
            "chrom": str(ch),
            "pos": int(nr["position"]),
            "dist_bp": int(nr["position"]) - int(pos),
            "r2": r2,
            "rda_max_z": rz,
            "rda_best_env": renv,
        })
        neighbor_set.add((nloc, benv))

nb_df = pd.DataFrame(neighbor_rows)
print(f"Computed regional LD for {len(nb_df)} neighbor pairs across 7 loci")

# 4. Extract LFMM2_derived_GC & group_spatial_GLS for (a) 7 loci x 35 envs AND (b) regional neighbors for focal env
lfmm_35 = []
lfmm_reg = {}
with gzip.open(PROD_RES / "LFMM2_derived_GC.PC5.K10.tsv.gz", "rt") as fh:
    hdr = fh.readline().rstrip("\n").split("\t")
    col = {h: i for i, h in enumerate(hdr)}
    for line in fh:
        parts = line.rstrip("\n").split("\t")
        loc = parts[col["locus"]]
        env = parts[col["environment"]]
        if loc in M1_SET:
            lfmm_35.append({
                "method": "LFMM2_GC",
                "locus": loc,
                "environment": env,
                "category": parts[col["category"]],
                "p": float(parts[col["p"]]) if parts[col["p"]] else np.nan,
                "q_env": float(parts[col["q_environment_BH"]]) if parts[col["q_environment_BH"]] else np.nan,
                "beta": float(parts[col["beta"]]) if parts[col["beta"]] else np.nan,
                "ci95_lo": float(parts[col["ci95_lo"]]) if parts[col["ci95_lo"]] else np.nan,
                "ci95_hi": float(parts[col["ci95_hi"]]) if parts[col["ci95_hi"]] else np.nan,
            })
        if (loc, env) in neighbor_set:
            lfmm_reg[(loc, env)] = (
                float(parts[col["p"]]) if parts[col["p"]] else np.nan,
                float(parts[col["beta"]]) if parts[col["beta"]] else np.nan,
            )

gls_35 = []
gls_reg = {}
with gzip.open(PROD_RES / "group_spatial_GLS.PC5.K10.tsv.gz", "rt") as fh:
    hdr = fh.readline().rstrip("\n").split("\t")
    col = {h: i for i, h in enumerate(hdr)}
    for line in fh:
        parts = line.rstrip("\n").split("\t")
        loc = parts[col["locus"]]
        env = parts[col["environment"]]
        if loc in M1_SET:
            gls_35.append({
                "method": "GLS",
                "locus": loc,
                "environment": env,
                "category": parts[col["category"]],
                "p": float(parts[col["p"]]) if parts[col["p"]] else np.nan,
                "q_env": float(parts[col["q_environment_BH"]]) if parts[col["q_environment_BH"]] else np.nan,
                "beta": float(parts[col["beta"]]) if parts[col["beta"]] else np.nan,
                "ci95_lo": float(parts[col["ci95_lo"]]) if parts[col["ci95_lo"]] else np.nan,
                "ci95_hi": float(parts[col["ci95_hi"]]) if parts[col["ci95_hi"]] else np.nan,
            })
        if (loc, env) in neighbor_set:
            gls_reg[(loc, env)] = float(parts[col["p"]]) if parts[col["p"]] else np.nan

nb_df["lfmm_p"] = [lfmm_reg.get((r.neighbor_locus, r.focal_env), (np.nan, np.nan))[0] for r in nb_df.itertuples()]
nb_df["lfmm_beta"] = [lfmm_reg.get((r.neighbor_locus, r.focal_env), (np.nan, np.nan))[1] for r in nb_df.itertuples()]
nb_df["gls_p"] = [gls_reg.get((r.neighbor_locus, r.focal_env), np.nan) for r in nb_df.itertuples()]
nb_df.to_csv(OUT / "module1_regional_ld_and_assoc.tsv", sep="\t", index=False)
pd.DataFrame(lfmm_35 + gls_35).to_csv(OUT / "module1_35env_lfmm_gls.tsv", sep="\t", index=False)
print(f"Saved module1_regional_ld_and_assoc.tsv & module1_35env_lfmm_gls.tsv ({len(lfmm_35)} LFMM + {len(gls_35)} GLS)")

# 5. Extract Ensembl GRCg7b GTF genes & exons within +-250 kb of each Module 1 locus
windows = [(loc, str(ch), pos - 250_000, pos + 250_000) for loc, _, _, ch, pos in M1_LOCI]
win_by_chr = {}
for w in windows:
    win_by_chr.setdefault(w[1], []).append(w)

re_gn = re.compile(r'gene_name "([^"]+)"')
re_gid = re.compile(r'gene_id "([^"]+)"')
re_bt = re.compile(r'gene_biotype "([^"]+)"')

gtf_rows = []
with open(GTF, "r") as fh:
    for line in fh:
        if line.startswith("#"):
            continue
        parts = line.split("\t", 9)
        if len(parts) < 9:
            continue
        ch = parts[0]
        if ch not in win_by_chr:
            continue
        ftype = parts[2]
        if ftype not in ("gene", "exon"):
            continue
        s, e = int(parts[3]), int(parts[4])
        for loc, _, ws, we in win_by_chr[ch]:
            if e >= ws and s <= we:
                attr = parts[8]
                gid_m = re_gid.search(attr)
                gn_m = re_gn.search(attr)
                bt_m = re_bt.search(attr)
                gid = gid_m.group(1) if gid_m else ""
                gn = gn_m.group(1) if gn_m else gid
                bt = bt_m.group(1) if bt_m else ""
                if bt in ("protein_coding", "lncRNA", "miRNA", "snoRNA"):
                    gtf_rows.append({
                        "focal_locus": loc,
                        "chrom": ch,
                        "feature": ftype,
                        "start": s,
                        "end": e,
                        "strand": parts[6],
                        "gene_id": gid,
                        "gene_name": gn,
                        "biotype": bt,
                    })
pd.DataFrame(gtf_rows).drop_duplicates().to_csv(OUT / "module1_gtf_genes.tsv", sep="\t", index=False)
print(f"Saved module1_gtf_genes.tsv ({len(gtf_rows)} GTF features)")
