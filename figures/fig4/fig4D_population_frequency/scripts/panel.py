"""Allele counts and GT composition by environmental group and audited breed."""
import math
import numpy as np
import pandas as pd
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch

from common import UNIT, write
from style import plt, export, heading, grid, FOCAL, INK, MUTED, REF, OTHER, ENV, POP, ramp


def render(data, locus, env, panel, key, args):
    groups = data.groups_for(locus).sort_values([env, "block"], kind="stable")
    gt = data.gt(locus)
    write(groups[[env, "category", "called", "ploidy", "target", "ref_count", "other_alt",
                  "af_target", "af_ref_count", "af_other_alt"]],
          panel / "data" / f"{key}__groups.tsv", index=True)
    composition = pd.crosstab(gt.group, gt["gt"]).reindex(groups.index, fill_value=0)
    write(composition, panel / "data" / f"{key}__group_genotypes.tsv", index=True)
    alleles = groups[["af_ref_count", "af_other_alt", "af_target"]].copy()
    alleles.columns = ["REF", "Other ALT", "Target ALT"]
    alleles = alleles.loc[:, alleles.fillna(0).any()]
    allele_colors = {"REF": REF, "Other ALT": OTHER, "Target ALT": FOCAL}
    genotype_colors = ["#dce5ea", "#91aab9", FOCAL, "#ddaa58", "#608575", "#a9a180", "#6d6288"]
    genotypes = composition.drop(columns="missing", errors="ignore").div(groups.called.replace(0, np.nan), axis=0)

    def stacked(values, palette, letter, title, ylabel):
        def draw(scale, mode):
            fig, (ax, climate, category, calls) = plt.subplots(
                4, 1, figsize=(13.2*scale, 5.6*scale), sharex=True,
                gridspec_kw={"height_ratios": [4, .25, .25, .72], "hspace": .10,
                             "left": .092, "right": .965, "top": .805, "bottom": .177})
            heading(fig, letter, title, locus, env,
                    f"Each bar is an environment group  •  Groups ordered by increasing {env.upper()}  •  Counts show called chickens")
            x = np.arange(len(values))
            bottom = np.zeros(len(values))
            for col in values:
                v = values[col].to_numpy()
                ax.bar(x, v, bottom=bottom, width=.88, color=palette[col], lw=0, label=col)
                bottom += np.nan_to_num(v)
            insufficient = values.isna().all(axis=1)
            ax.scatter(x[insufficient], [.5]*sum(insufficient), color=MUTED, marker="x", s=12)
            ax.set(ylim=(0, 1), ylabel=ylabel, yticks=[0, .25, .5, .75, 1])
            grid(ax)
            ax.legend(ncols=min(6, len(values.columns)), loc="lower left", bbox_to_anchor=(0, 1),
                      fontsize="small", borderaxespad=.3)
            axes_colors = list(POP)
            climate.imshow([groups[env].to_numpy()], extent=(-.5, len(x)-.5, 0, 1),
                           aspect="auto", cmap=ramp(ENV[env]), interpolation="none")
            category.imshow([[axes_colors.index(name) for name in groups.category]], cmap=ListedColormap(list(POP.values())),
                            extent=(-.5, len(x)-.5, 0, 1), vmin=0, vmax=len(axes_colors)-1,
                            aspect="auto", interpolation="none")
            for strip, label in ((climate, env.upper()), (category, "Category")):
                strip.set_ylabel(label, rotation=0, ha="right", va="center", fontsize="small")
                strip.tick_params(axis="both", length=0)
                strip.set_yticks([])
                strip.spines[:].set_visible(False)
            calls.bar(x, groups.called, width=.78, color=MUTED, lw=0)
            calls.set_ylabel("Called", rotation=0, ha="right", va="center", fontsize="small")
            step = 1 if mode == "paper" else 4
            calls.set_xticks(x[::step], groups.index[::step], rotation=90, fontsize="xx-small")
            calls.tick_params(axis="x", length=0, pad=1)
            calls.tick_params(axis="y", labelsize="xx-small", length=2)
            fig.legend(handles=[Patch(color=POP[c], label=c) for c in sorted(groups.category.unique())],
                       loc="lower center", bbox_to_anchor=(.515, .056), ncols=6, fontsize="x-small")
            return fig
        return draw

    export(panel, key, "group_alleles", args.profile,
           stacked(alleles, allele_colors, "D1", "Allele composition by environment group", "Allele frequency"))
    export(panel, key, "group_genotypes", args.profile,
           stacked(genotypes, dict(zip(genotypes.columns, genotype_colors, strict=False)),
                   "D2", "Genotype composition by environment group", "Genotype fraction"))

    identified = gt[gt.English_name.notna()]
    identified = identified.join(data.breeds[["normalized_breed"]])
    keys = ["normalized_breed", "English_name", "population_category"]
    by_breed = identified.groupby(keys)[["target", "ploidy"]].sum()
    by_breed["called"] = identified.ploidy.gt(0).groupby([identified[k] for k in keys]).sum()
    by_breed = by_breed.reset_index().sort_values(["population_category", "English_name"])
    by_breed["af"] = by_breed.target / by_breed.ploidy
    write(by_breed, panel / "data" / f"{key}__breeds.tsv")

    def d3(scale, mode):
        columns = 3
        chunk = math.ceil(len(by_breed) / columns)
        fig, axes = plt.subplots(1, columns, figsize=(12.6*scale, max(6.1, chunk*.22+2)*scale), sharex=True,
                                 gridspec_kw={"left": .175, "right": .94, "top": .87,
                                              "bottom": .147, "wspace": 1.05})
        heading(fig, "D3", "Target ALT frequency by audited breed label", locus, env,
                f"{len(by_breed)} matched breed labels  •  {len(identified):,} matched chickens  •  Numbers show called chickens")
        for i, ax in enumerate(axes):
            page = by_breed.iloc[i*chunk:(i+1)*chunk]
            y = np.arange(len(page))
            ax.barh(y, page.af, color=page.population_category.map(POP), height=.69)
            ax.set_yticks(y, page.English_name, fontsize="x-small")
            ax.tick_params(axis="y", length=0)
            ax.set(ylim=(chunk-.4, -.6), xlim=(0, 1.13), xticks=[0, .5, 1], xlabel="Target ALT frequency")
            for j, count in enumerate(page.called):
                ax.text(1.11, j, str(count), ha="right", va="center", color=MUTED, fontsize="x-small")
            grid(ax, "x")
        fig.legend(handles=[Patch(color=POP[c], label=c) for c in sorted(by_breed.population_category.unique())],
                   loc="lower center", bbox_to_anchor=(.53, .052), ncols=5, fontsize="x-small")
        return fig

    export(panel, key, "breed_frequency", args.profile, d3)
