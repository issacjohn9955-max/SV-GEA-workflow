"""Observed frequencies and replayed partial-rank residuals."""
import numpy as np
from matplotlib.lines import Line2D

from common import NAMES, PCS, UNIT, write
from style import plt, export, heading, grid, FOCAL, ENV, MUTED, POP


def points(ax, d, x, y):
    for name, part in d.groupby("category", sort=True):
        ax.scatter(part[x], part[y], s=part.called*1.6, color=POP[name], alpha=.83,
                   linewidth=.45, edgecolor="white", zorder=3)


def legend(ax, d):
    return [Line2D([], [], linestyle="", marker="o", color=POP[name], label=name)
            for name in sorted(d.category.unique())]


def render(data, locus, env, panel, key, args):
    observed = data.groups_for(locus).dropna(subset=["af_target", env])
    unit = UNIT[env]
    x_label = f"{NAMES[env]} ({unit})"
    write(observed[[env, "af_target", "called", "category"]], panel / "data" / f"{key}__observed.tsv", index=True)

    def c1(scale, mode):
        fig = plt.figure(figsize=(8.6*scale, 5.8*scale))
        heading(fig, "C1", "ALT frequency along the environment gradient", locus, env,
                f"{len(observed)} environment groups   •   Point area ∝ called chickens   •   Line shows unweighted descriptive OLS")
        ax = fig.add_axes([.11, .19, .69, .50])
        mx = fig.add_axes([.11, .705, .69, .105], sharex=ax)
        my = fig.add_axes([.81, .19, .10, .50], sharey=ax)
        points(ax, observed, env, "af_target")
        x, y = observed[env], observed.af_target
        fit = np.polyfit(x, y, 1)
        support = np.linspace(x.min(), x.max(), 160)
        ax.plot(support, np.polyval(fit, support), color=FOCAL, lw=1.25, zorder=2)
        ax.set(xlabel=x_label, ylabel="Target ALT frequency", ylim=(0, 1), yticks=np.arange(0, 1.01, .25))
        grid(ax)
        mx.hist(x, bins=12, color=ENV[env], alpha=.7)
        my.hist(y, bins=np.linspace(0, 1, 11), orientation="horizontal", color=ENV[env], alpha=.7)
        for marginal in (mx, my):
            marginal.set_axis_off()
        fig.legend(handles=legend(ax, observed), loc="lower center", bbox_to_anchor=(.50, .048),
                   ncols=min(5, observed.category.nunique()), fontsize="x-small", handletextpad=.25)
        return fig

    export(panel, key, "raw_gradient", args.profile, c1)
    results = {pc: data.residuals(locus, env, pc) for pc in PCS}
    for pc, (res, _) in results.items():
        cols = ["environment_residual", "frequency_residual", "called", "category"]
        write(res[cols], panel / "data" / f"{key}__rank_pc{pc}.tsv", index=True)

    def c2(scale, mode):
        fig, axes = plt.subplots(1, 3, figsize=(11.6*scale, 4.9*scale), sharex=True, sharey=True,
                                 gridspec_kw={"left": .083, "right": .966, "bottom": .25,
                                              "top": .74, "wspace": .15})
        heading(fig, "C2", "Partial-rank association", locus, env,
                "Ranks residualized on PCs, longitude and latitude  •  Each model is fitted to its own residuals")
        for ax, (pc, (d, result)) in zip(axes, results.items()):
            ax.set_title(f"PC{pc}  |  ρ = {result.rho:+.3f}", weight="bold", loc="left", pad=21)
            ax.text(.0, 1.005, f"P {result.p:.3g}   q {result.q:.3g}   n {len(d)}",
                    transform=ax.transAxes, va="bottom", color=MUTED, fontsize="x-small")
            ax.axhline(0, color="#8ea5b2", lw=.7)
            ax.axvline(0, color="#8ea5b2", lw=.7)
            points(ax, d, "environment_residual", "frequency_residual")
            x = d.environment_residual
            support = np.array([x.min(), x.max()])
            beta = np.polyfit(x, d.frequency_residual, 1)
            ax.plot(support, np.polyval(beta, support), color=FOCAL, lw=1)
            grid(ax, "both")
        axes[0].set_ylabel("ALT frequency rank residual")
        fig.supxlabel(f"{env.upper()} rank residual", y=.144, size="medium")
        fig.legend(handles=legend(axes[0], observed), loc="lower center", bbox_to_anchor=(.50, .053),
                   ncols=min(5, observed.category.nunique()), fontsize="x-small", handletextpad=.20)
        return fig

    export(panel, key, "partial_rank", args.profile, c2)
