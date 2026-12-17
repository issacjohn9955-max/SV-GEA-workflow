import argparse
import json
import math
import os
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

SCRIPT_DIR = Path(__file__).resolve().parent
DEFAULT_REPO = SCRIPT_DIR.parents[1]

ap = argparse.ArgumentParser(
    description="Classify climate-adaptive TEVs into trans-continental/regional parallel enrichment classes (A1/A2/B/C/D)."
)
ap.add_argument("--repo-dir", type=Path, default=Path(os.environ.get("SV_GEA_REPO", DEFAULT_REPO)))
ap.add_argument("--data-dir", type=Path, default=Path(os.environ.get("SV_GEA_DATA", DEFAULT_REPO / "final_panel_imputed_v1")))
ap.add_argument("--env-dir", type=Path, default=None)
ap.add_argument("--tev-table", type=Path, default=SCRIPT_DIR.parent / "example_data/tev29_full_annotated_table.tsv",
                help="Input annotated candidate TEV table (TSV)")
ap.add_argument("--out-dir", type=Path, default=SCRIPT_DIR.parent / "output_parallel",
                help="Output directory for parallel enrichment & region AF matrices")
args = ap.parse_args()

REPO = args.repo_dir
DATA = args.data_dir
ENV_DIR = args.env_dir or (REPO / "docs/multi_environment/data/environment")
D_IND = args.out_dir
D_IND.mkdir(parents=True, exist_ok=True)

inputs = json.loads((REPO / "release_workflow/inputs.json").read_text())
paths = {k: (ENV_DIR if v["root"] == "environment" else DATA) / v["target"] for k, v in inputs.items()}
env_g = pd.read_csv(paths["environment_groups"], sep="\t", index_col="group")
meta = pd.read_csv(paths["individual"], sep="\t", index_col="id")
cat = pd.read_csv(paths["catalog"], sep="\t", dtype={"chrom": str})
dose = np.load(paths["dosage"], mmap_mode="r")
m29 = pd.read_csv(args.tev_table, sep="\t", dtype={"chrom": str})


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

clim_cols = ["elev", "bio1", "bio7", "bio18", "bio19", "vapr_driest", "srad_wettest", "wind_coldest"]
clim_z = (env_g[clim_cols] - env_g[clim_cols].mean()) / env_g[clim_cols].std(ddof=0)


def haversine_km(lon1, lat1, lon2, lat2):
    R = 6371.0
    p1, p2 = math.radians(lat1), math.radians(lat2)
    dp = math.radians(lat2 - lat1)
    dl = math.radians(lon2 - lon1)
    a = math.sin(dp / 2) ** 2 + math.cos(p1) * math.cos(p2) * math.sin(dl / 2) ** 2
    return 2 * R * math.asin(math.sqrt(a))


locus_to_row = {l: i for i, l in enumerate(cat["locus"])}

results = []
region_matrix_rows = []
region_clim_summary = []

for reg, sub in env_g.groupby("region"):
    rc = {"region": reg, "n_groups": len(sub), "n_ind": int(sub["n_samples"].sum())}
    for c in clim_cols:
        rc[f"{c}_mean"] = round(float(sub[c].mean()), 2)
        rc[f"{c}_z"] = round(float(clim_z.loc[sub.index, c].mean()), 2)
    region_clim_summary.append(rc)
pd.DataFrame(region_clim_summary).to_csv(D_IND / "region_climate_profiles.tsv", sep="\t", index=False)

for _, r in m29.iterrows():
    loc = r["locus"]
    best_env = r["best_env_r"]
    signed_r = float(r["signed_r_best_env"])
    expected_sign = 1 if signed_r >= 0 else -1

    d = dose[locus_to_row[loc]].astype(float)
    fin = np.isfinite(d)
    global_af = float(np.nanmean(d) / 2.0)

    gdf = pd.DataFrame({"group": meta.group.to_numpy()[fin], "d": d[fin]})
    g_stats = gdf.groupby("group").agg(n=("d", "count"), alt_alleles=("d", "sum"))
    g_stats["af"] = g_stats["alt_alleles"] / (2.0 * g_stats["n"])
    g_stats["region"] = env_g.loc[g_stats.index, "region"]
    g_stats["lon"] = env_g.loc[g_stats.index, "lon"]
    g_stats["lat"] = env_g.loc[g_stats.index, "lat"]
    g_stats["elev"] = env_g.loc[g_stats.index, "elev"]
    g_stats["block"] = env_g.loc[g_stats.index, "block"]
    g_stats["env_val"] = env_g.loc[g_stats.index, best_env]
    g_stats["env_z"] = clim_z.loc[g_stats.index, best_env]

    reg_df = g_stats.groupby("region").agg(
        n_groups=("n", "count"),
        n_ind=("n", "sum"),
        alt_alleles=("alt_alleles", "sum"),
        max_grp_af=("af", "max"),
    )
    reg_df["reg_af"] = reg_df["alt_alleles"] / (2.0 * reg_df["n_ind"])

    peak_rows = {}
    for reg, sub in g_stats.groupby("region"):
        top_g = sub.sort_values(["af", "alt_alleles"], ascending=[False, False]).iloc[0]
        if sub["alt_alleles"].sum() > 0:
            w = sub["alt_alleles"] / sub["alt_alleles"].sum()
            w_env = float((sub["env_val"] * w).sum())
            w_z = float((sub["env_z"] * w).sum())
            w_lon = float((sub["lon"] * w).sum())
            w_lat = float((sub["lat"] * w).sum())
            w_elev = float((sub["elev"] * w).sum())
        else:
            w_env = float(sub["env_val"].mean())
            w_z = float(sub["env_z"].mean())
            w_lon = float(sub["lon"].mean())
            w_lat = float(sub["lat"].mean())
            w_elev = float(sub["elev"].mean())
        peak_rows[reg] = {
            "peak_grp": top_g.name,
            "peak_af": float(top_g["af"]),
            "w_env": w_env,
            "w_z": w_z,
            "w_lon": w_lon,
            "w_lat": w_lat,
            "w_elev": w_elev,
        }

    rm = {"locus": loc, "gene": r["gene_context"], "best_env": best_env, "signed_r": signed_r, "global_af_pct": round(global_af * 100, 2)}
    for reg in sorted(env_g["region"].unique()):
        rm[reg] = round(float(reg_df.loc[reg, "reg_af"]) * 100, 1) if reg in reg_df.index else 0.0
    region_matrix_rows.append(rm)

    enriched = []
    tot_alt = int(g_stats["alt_alleles"].sum())
    tot_ref = int(2 * g_stats["n"].sum() - tot_alt)
    for reg, rr in reg_df.iterrows():
        pk = peak_rows[reg]
        if rr["alt_alleles"] < 4:
            continue
        if global_af <= 0.35:
            is_enr = (rr["reg_af"] >= max(0.06, 1.3 * global_af)) or (pk["peak_af"] >= max(0.20, 2.0 * global_af) and rr["alt_alleles"] >= 6)
        else:
            is_enr = (rr["reg_af"] >= min(0.80, global_af + 0.08)) or (pk["peak_af"] >= 0.85 and rr["reg_af"] >= global_af)
        if is_enr:
            a_cnt = int(rr["alt_alleles"])
            b_cnt = int(2 * rr["n_ind"] - a_cnt)
            _, fp = fisher_exact([[a_cnt, b_cnt], [tot_alt - a_cnt, tot_ref - b_cnt]], alternative="greater")
            enriched.append({
                "region": reg,
                "reg_af": float(rr["reg_af"]),
                "alt_alleles": a_cnt,
                "n_ind": int(rr["n_ind"]),
                "peak_grp": pk["peak_grp"],
                "peak_af": pk["peak_af"],
                "w_env": pk["w_env"],
                "w_z": pk["w_z"],
                "w_lon": pk["w_lon"],
                "w_lat": pk["w_lat"],
                "w_elev": pk["w_elev"],
                "fisher_p": float(fp),
                "clim_match": (pk["w_z"] * expected_sign) >= 0.25,
                "clim_weak_match": (pk["w_z"] * expected_sign) > 0.0,
            })

    enriched.sort(key=lambda x: (x["reg_af"], x["peak_af"]), reverse=True)
    if len(enriched) == 0:
        for reg, rr in reg_df.sort_values("reg_af", ascending=False).head(2).iterrows():
            pk = peak_rows[reg]
            enriched.append({
                "region": reg, "reg_af": float(rr["reg_af"]), "alt_alleles": int(rr["alt_alleles"]),
                "n_ind": int(rr["n_ind"]), "peak_grp": pk["peak_grp"], "peak_af": pk["peak_af"],
                "w_env": pk["w_env"], "w_z": pk["w_z"], "w_lon": pk["w_lon"], "w_lat": pk["w_lat"],
                "w_elev": pk["w_elev"], "fisher_p": 1.0,
                "clim_match": (pk["w_z"] * expected_sign) >= 0.25,
                "clim_weak_match": (pk["w_z"] * expected_sign) > 0.0,
            })

    regA = enriched[0]
    sec_candidates = []
    for cand in enriched[1:]:
        dist_km = haversine_km(regA["w_lon"], regA["w_lat"], cand["w_lon"], cand["w_lat"])
        if dist_km >= 700:
            pc_dist = float(np.linalg.norm(g_pcs.loc[regA["peak_grp"]].to_numpy() - g_pcs.loc[cand["peak_grp"]].to_numpy()))
            sec_candidates.append(dict(cand, dist_km=dist_km, pc_dist=pc_dist))

    sec_candidates.sort(key=lambda x: (x["clim_match"], x["clim_weak_match"], x["reg_af"]), reverse=True)
    regB = sec_candidates[0] if sec_candidates else None

    if "QC警示" in r["qc_tier"]:
        cat_label = "D-QC警示(先核查分型/混杂)"
    elif regB is not None and regA["clim_weak_match"] and regB["clim_match"] and regB["dist_km"] >= 1000:
        cat_label = "A1-强跨大区平行气候富集(≥1000km且气候高度一致)"
    elif regB is not None and regA["clim_weak_match"] and regB["clim_weak_match"] and regB["dist_km"] >= 700:
        cat_label = "A2-跨区域平行气候富集(≥700km且气候同向)"
    elif regB is not None:
        cat_label = "C-跨区高频但气候方向不一致(疑似基因流/引入)"
    elif len(enriched) >= 2:
        cat_label = "B-邻近亚区连续气候带富集(<700km)"
    else:
        cat_label = "D-单一区域局限富集"

    other_enr = "; ".join(
        f"{x['region']}(AF={x['reg_af']*100:.1f}%,峰值{x['peak_grp']}={x['peak_af']*100:.0f}%,{best_env}={x['w_env']:.1f}/z={x['w_z']:+.2f})"
        for x in enriched[:4]
    )

    results.append({
        "rank_no": int(r["rank_no"]),
        "locus": loc,
        "gene": r["gene_context"],
        "superfamily": r["dominant_superfamily"],
        "sv_type": r["sv_type"],
        "sv_len_bp": int(r["sv_len_bp"]),
        "qc_tier": r["qc_tier"],
        "best_env": best_env,
        "signed_r": signed_r,
        "global_af_pct": round(global_af * 100, 2),
        "parallel_class": cat_label,
        "regA": regA["region"],
        "regA_af_pct": round(regA["reg_af"] * 100, 1),
        "regA_peak": f"{regA['peak_grp']}({regA['peak_af']*100:.0f}%)",
        "regA_env_val": round(regA["w_env"], 1),
        "regA_env_z": round(regA["w_z"], 2),
        "regA_fisher_p": regA["fisher_p"],
        "regB": regB["region"] if regB else "-",
        "regB_af_pct": round(regB["reg_af"] * 100, 1) if regB else np.nan,
        "regB_peak": f"{regB['peak_grp']}({regB['peak_af']*100:.0f}%)" if regB else "-",
        "regB_env_val": round(regB["w_env"], 1) if regB else np.nan,
        "regB_env_z": round(regB["w_z"], 2) if regB else np.nan,
        "regB_fisher_p": regB["fisher_p"] if regB else np.nan,
        "dist_AB_km": round(regB["dist_km"], 0) if regB else np.nan,
        "pc_dist_AB": round(regB["pc_dist"], 3) if regB else np.nan,
        "all_enriched_regions": other_enr,
    })

res_df = pd.DataFrame(results)
res_df.to_csv(D_IND / "tev29_parallel_region_enrichment.tsv", sep="\t", index=False)
pd.DataFrame(region_matrix_rows).to_csv(D_IND / "tev29_region_af_matrix.tsv", sep="\t", index=False)

print("=== PARALLEL ENRICHMENT CLASSIFICATION SUMMARY ===")
print(res_df["parallel_class"].value_counts().to_string())
print("\n=== DETAILED TABLE ===")
pd.set_option("display.max_columns", None)
pd.set_option("display.width", 300)
pd.set_option("display.max_colwidth", 70)
cols = ["rank_no", "locus", "gene", "best_env", "signed_r", "parallel_class", "regA", "regA_af_pct", "regA_env_z", "regB", "regB_af_pct", "regB_env_z", "dist_AB_km", "pc_dist_AB"]
print(res_df[cols].to_string(index=False))
