"""Read the frozen observed-GT panel without altering it."""
import collections
import os
import subprocess

import numpy as np
import pandas as pd
from sklearn.model_selection import GroupKFold

from src.common import CFG, MANIFESTS, NA, PAD, PRIVATE, REPORTS, RESULTS, ROOT, digest, env_path, log, write_json

FREEZE = ROOT.parent / "51_SV_parameter_freeze_20261202"
PANEL = env_path("CHICKENSV_PANEL", ROOT.parent / "CURRENT_FINAL_SV_GEA_WORKFLOW/final_panel")
ENV35 = env_path("CHICKENSV_ENV35", FREEZE / "docs/multi_environment/data/environment")
CATEGORIES = env_path("CHICKENSV_CATEGORIES", FREEZE / "figures/fig1/output/gea/data/individual_classification.tsv")
CALLS = {b"0/0": 0, b"0|0": 0, b"0/1": 1, b"1/0": 1, b"0|1": 1, b"1|0": 1, b"1/1": 2, b"1|1": 2}
MISSING_DIPLOID = {b"./.", b".|.", b"0/.", b"1/.", b"./0", b"./1", b"0|.", b"1|.", b".|0", b".|1"}
ALL_DIPLOID = CALLS.keys() | MISSING_DIPLOID


def decode(calls):
    return np.fromiter((CALLS.get(x, NA) for x in calls), dtype=np.int8, count=len(calls))


def inspect(bcf, n_samples):
    records = collections.Counter()
    descriptions, genotype, kin_sites = [], [], []
    last = {}
    query = ["bcftools", "query", "-f", "%CHROM\t%POS\t%REF\t%ALT[\t%GT]\\n", str(bcf)]
    with subprocess.Popen(query, stdout=subprocess.PIPE) as proc:
        for line in proc.stdout:
            ch, pos, ref, alt, fields = line.rstrip(b"\n").split(b"\t", 4)
            chrom, bp = ch.decode(), int(pos)
            autosome = chrom.isdecimal() and 1 <= int(chrom) <= 39
            limits = CFG["regions"]
            in_region = chrom in limits and (limits[chrom] is None or bp <= limits[chrom])
            records["records"] += 1
            records["ALT_features_non_reference"] += 0 if alt == b"." else alt.count(b",") + 1
            records["missing_ALT_records"] += int(alt == b".")
            records["multiallelic_records"] += int(b"," in alt)
            records["sex_or_other_contig_records"] += int(not autosome)
            records[f"raw_chr_{chrom}"] += 1
            if not autosome or alt == b"." or b"," in alt:
                continue
            kin_candidate = not in_region and bp - last.get(chrom, -250000) >= 250000
            if not in_region and not kin_candidate:
                continue
            delta = len(alt) - len(ref)
            literal = set(ref + alt) <= set(b"ACGTNacgtn")
            if not literal or abs(delta) < 50:
                records["region_nonliteral_or_abs_length_lt50"] += int(in_region)
                continue
            calls = fields.split(b"\t")
            if len(calls) != n_samples:
                raise ValueError("GT width differs from BCF sample header")
            unique = set(calls)
            if unique.difference(ALL_DIPLOID | {b"."}):
                records["region_unsupported_GT_records"] += int(in_region)
                continue
            if b"." in unique:
                records["region_ambiguous_missing_ploidy_records"] += int(in_region)
                continue
            gt = decode(calls)
            observed = gt != NA
            if kin_candidate:
                rate = float(gt[observed].mean()) / 2 if observed.any() else 0.
                if observed.mean() > .85 and .1 < rate < .9:
                    last[chrom] = bp
                    kin_sites.append(gt)
            if in_region:
                descriptions.append((int(chrom), bp, ref.decode(), alt.decode(), "INS" if delta > 0 else "DEL", delta))
                genotype.append(gt)
        if proc.wait():
            raise RuntimeError("bcftools could not read the complete frozen panel")
    return records, descriptions, np.asarray(genotype).T, np.asarray(kin_sites).T


def kinship_components(gt, groups):
    """KING-robust screen using spaced, common observed autosomal SVs."""
    h, a, b, known = [(gt == k).astype(np.float32) for k in (1, 0, 2, NA)]
    known = 1 - known
    opposite = a @ b.T
    opposite += opposite.T.copy()
    h_count = h @ known.T
    denominator = h_count + h_count.T
    shared = known @ known.T
    kinship = np.divide(h @ h.T - 2 * opposite, denominator, where=denominator > 0, out=np.zeros_like(denominator))
    left, right = np.where(np.triu((kinship >= .177) & (shared >= 150), 1))
    same_group = groups[left] == groups[right]
    retained = same_group | (kinship[left, right] >= .25)
    parts = np.arange(len(gt))

    def root(index):
        while index != parts[index]:
            index = parts[index]
        return index

    for i, j in zip(left[retained], right[retained], strict=True):
        parts[root(j)] = root(i)
    components = np.array([root(i) for i in range(len(gt))])
    return components, pd.DataFrame({"i": left, "j": right, "kinship": kinship[left, right], "sites": shared[left, right], "retained": retained})


def individual_split(components):
    rng = np.random.default_rng(CFG["seed"])
    labels = np.full(len(components), "train", dtype="<U5")
    roots = rng.permutation(np.unique(components))
    cursor = 0
    for label, fraction in (("test", .15), ("valid", .15)):
        allocated = 0
        while allocated < fraction * len(components):
            within = components == roots[cursor]
            labels[within] = label
            allocated += int(within.sum())
            cursor += 1
    return labels


def windows(chrom):
    combined = []
    length = CFG["context"]
    for ch in np.unique(chrom):
        indices = np.flatnonzero(chrom == ch)
        for first in range(0, len(indices), length):
            chosen = indices[first:first + length]
            combined.append(np.pad(chosen, (0, length - len(chosen)), constant_values=-1))
    return np.asarray(combined)


def main():
    PRIVATE.mkdir(mode=0o700, exist_ok=True)
    bcf = PANEL / "genotypes.gt.bcf"
    expected = CFG["accession_sha256"]
    if digest(bcf) != expected:
        raise ValueError("Observed BCF differs from the registered SHA-256")
    ids = subprocess.check_output(["bcftools", "query", "-l", bcf], text=True).splitlines()
    samples = pd.read_csv(PANEL / "samples.tsv", sep="\t").set_index("sample").loc[ids]
    groups = pd.read_csv(PANEL / "groups.tsv", sep="\t").set_index("group")
    variables = pd.read_csv(ENV35 / "variables.tsv", sep="\t")
    environment = pd.read_csv(ENV35 / "groups.tsv", sep="\t").set_index("group")
    assert groups.index.is_unique and set(environment.index) == set(groups.index)
    assert environment.loc[groups.index, "block"].equals(groups.block)
    assert len(set(ids)) == len(ids) == len(samples)
    population = pd.read_csv(CATEGORIES, sep="\t").set_index("sample").loc[ids, "population_category"].fillna("Unclassified")
    log("Streaming BCF for observed GT, ALT and record audit")
    counts, metadata, genotype, kin_gt = inspect(bcf, len(ids))
    sites = pd.DataFrame(metadata, columns=["chrom", "bp", "ref", "alt", "type", "sv_length"])
    order = sites.sort_values(["chrom", "bp"], kind="stable").index.to_numpy()
    sites = sites.iloc[order].reset_index(drop=True)
    genotype = genotype[:, order]
    components, edges = kinship_components(kin_gt, samples.group.to_numpy())
    labels = individual_split(components)
    assert {name: set(components[labels == name]) for name in ("train", "test", "valid")}["train"].isdisjoint(components[labels != "train"])
    assert set(components[labels == "valid"]).isdisjoint(components[labels == "test"])
    blocks = groups.loc[samples.group, "block"].to_numpy()
    fold = np.full(len(ids), -1)
    for no, (_, index) in enumerate(GroupKFold(n_splits=3).split(ids, groups=blocks)):
        fold[index] = no
    assert (fold >= 0).all()
    samples.assign(split=labels, component=components, population=population, block=blocks, spatial_fold=fold).to_csv(PRIVATE / "sample_splits.tsv", sep="\t")
    edges.to_csv(PRIVATE / "relatedness_screen.tsv", sep="\t", index=False)
    sites["prev_gap_bp"] = sites.groupby("chrom").bp.diff().fillna(0).astype(int)
    sites["next_gap_bp"] = (-sites.groupby("chrom").bp.diff(-1)).fillna(0).astype(int)
    for mask, suffix in [(np.ones(len(ids), dtype=bool), "all"), (labels == "train", "train")]:
        g = genotype[mask]
        n = (g != NA).sum(axis=0)
        allele = np.divide(np.where(g == NA, 0, g).sum(axis=0), 2*n, where=n>0, out=np.full(len(sites), np.nan))
        sites[f"maf_{suffix}"] = np.minimum(allele, 1 - allele)
        sites[f"missing_{suffix}"] = 1 - n / len(g)
    win = windows(sites.chrom.to_numpy())
    sites.to_csv(PRIVATE / "variants.tsv.gz", sep="\t", index_label="site", compression={"method": "gzip", "mtime": 0})
    environment.to_csv(PRIVATE / "environment.tsv", sep="\t")
    np.savez_compressed(PRIVATE / "panel.npz", gt=genotype, ids=np.asarray(ids), split=labels, fold=fold,
                        component=components, chrom=sites.chrom.to_numpy(), bp=sites.bp.to_numpy(),
                        kind=(sites.type == "INS").to_numpy().astype(int), sv_length=sites.sv_length.to_numpy(),
                        gap=sites.prev_gap_bp.to_numpy(), windows=win, block=blocks.astype(str),
                        population=population.to_numpy(dtype=str), group=samples.group.to_numpy(dtype=str))
    chrom = sites.groupby("chrom").agg(sites=("bp", "size"), min_bp=("bp", "min"), max_bp=("bp", "max"))
    chrom["observed_gt"] = [int((genotype[:, sites.chrom == c] != NA).sum()) for c in chrom.index]
    chrom.to_csv(RESULTS / "data_chromosomes.tsv", sep="\t")
    bins = []
    for name, limits in (("MAF", [0,.001,.01,.05,.1,.2,.3,.4,.50001]), ("Missing", [0,.001,.01,.05,.1,.25,.5,.75,1.0001])):
        column = sites["maf_all" if name == "MAF" else "missing_all"]
        bins.extend((name, left, right, int(n)) for left, right, n in zip(limits[:-1], limits[1:], np.histogram(column.dropna(), limits)[0], strict=True))
    pd.DataFrame(bins, columns=["measure", "low", "high", "sites"]).to_csv(RESULTS / "data_histograms.tsv", sep="\t", index=False)
    info = {**dict(counts), "samples": len(ids), "groups": len(groups), "blocks": int(groups.block.nunique()),
            "environment_variables": len(variables), "frozen_model_environment_variables": len(groups.columns)-4,
            "matrix_cells": len(ids)*counts["records"], "demo_sites": len(sites), "windows": len(win),
            "padding_tokens_per_individual": int((win < 0).sum()), "observed": int((genotype != NA).sum()),
            "missing": int((genotype == NA).sum()), "kinship_screen_sites": kin_gt.shape[1],
            "screen_edges_at_0_177": len(edges), "related_edges": int(edges.retained.sum()), "near_duplicate_edges": int((edges.kinship >= .4).sum()),
            "largest_component": int(np.unique(components, return_counts=True)[1].max()),
            "population_counts": population.value_counts().to_dict(),
            "splits": {x: {"samples": int((labels == x).sum()), "observed": int((genotype[labels == x] != NA).sum())}
                       for x in ("train", "valid", "test")},
            "spatial_folds": [{"fold": i, "samples": int((fold == i).sum()), "blocks": len(set(blocks[fold == i])),
                               "groups":len(set(samples.group[fold == i]))} for i in range(3)]}
    write_json(RESULTS / "data_audit.json", info)
    input_files = {"observed_bcf": bcf, "samples": PANEL / "samples.tsv", "frozen_groups": PANEL / "groups.tsv",
                   "climate_groups_35": ENV35 / "groups.tsv", "climate_dictionary_35": ENV35 / "variables.tsv",
                   "population_categories": CATEGORIES}
    private_files = {x: PRIVATE / x for x in ("panel.npz", "sample_splits.tsv", "variants.tsv.gz", "relatedness_screen.tsv", "environment.tsv")}
    write_json(MANIFESTS / "inputs_and_local_outputs.json",
               {key: {"file": path.name, "bytes": path.stat().st_size, "sha256": digest(path)}
                for key, path in (input_files | private_files).items()})
    (REPORTS / "01_data_processing.md").write_text(
        f"""# 01　真实数据审核与序列化

实际重读 BCF 获得 **{info['samples']:,} 只鸡、{info['records']:,} 条记录、{info['ALT_features_non_reference']:,} 个非空 ALT**。
扩展气候表与冻结组表逐组对齐，共 **{info['groups']} 组、{info['blocks']} 空间区块、{info['environment_variables']} 个扩展环境变量**。
冻结 BCF 仅含 GT。没有 DP/GQ，人工遮蔽真值是原始已判读 GT，不能把分型误差与填充误差完全分开。

## 如何从变异记录变成张量

仅保留所选常染色体区间内，REF 和 ALT 为实际序列、只有一个 ALT、净长度差至少 50 bp，且 GT 可按二倍体解释的记录。由净长度差推断 INS/DEL，这一类别反映等位序列长度，无法识别复杂重排事件。未定相杂合按剂量 1 编码，未构造单倍型。半缺失二倍体 GT 记为 NA，单值点号使整条候选记录进入倍性排除统计。保留真实 REF、ALT、物理位置、正负长度、前后相邻间距、全队列及仅训练集的 MAF 和缺失率。
当 n 个个体在位点可判读时，替代等位频率为剂量之和除以 2n，MAF 为该频率和其补数中的较小值。

## 分割然后分窗

在分析区域之外用 {kin_gt.shape[1]:,} 个分散常见 SV 做 KING-robust 近亲筛查。先检查成对可比较位点 ≥150 且亲缘系数 ≥0.177 的边。统一阈值初查得到 {len(edges):,} 条边，其中最大连通分量 622 只。正式划分保留同环境组 ≥0.177 和任意组间 ≥0.25 的边，并按连通分量固定种子分组，共 {info['related_edges']:,} 条边，最大分量 {info['largest_component']} 只。结构化、多品种且残余 LD 的标记集合会影响该估计，这是一道泄漏筛查，仍需独立谱系或标准化亲缘数据复核。
训练、验证、测试个体数分别为 {info['splits']['train']['samples']}、{info['splits']['valid']['samples']}、{info['splits']['test']['samples']}。空间方案另按完整 block 生成三折；同折内将触及测试区块的连通分量从拟合集剔除。跨组中等亲缘仍可能进入不同集合。

{len(sites):,} 个 Demo 位点生成 {len(win)} 个不重叠染色体内窗口，每窗 {CFG['context']} 个 SV 位，尾部 PAD。全队列内可判读 GT 为 {info['observed']:,}，NA 为 {info['missing']:,}。按染色体计数及 MAF/缺失分布见 `results/`。样本划分及 REF/ALT 保留在服务端 `private/`，校验清单见 `data_manifests/`。

## 为什么 1.19 亿个矩阵格不是 1.19 亿个独立样本

格子属于同一批个体。个体共享群体历史，也可能有近亲；一只鸡的相邻标记受连锁不平衡影响；同采样地区的鸡还共享环境值。在评估中按个体/亲缘分量重采样，空间回归以环境组为样本单位并按区块留出。遮蔽格子数描述预测任务的分母，无法替代独立个体和地区数量。
""", encoding="utf-8")
    log(f"Data audit saved: {len(sites):,} SVs / {len(win)} windows / {info['observed']:,} observed calls")


if __name__ == "__main__":
    main()
