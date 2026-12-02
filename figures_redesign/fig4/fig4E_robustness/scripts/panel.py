"""Conditional LFMM2 effect estimates and genomic-control diagnostics."""
import numpy as np
from scipy import stats

from common import require, write
from style import plt, export, heading, grid, FOCAL, MUTED, INK, ENV


def render(data, locus, env, panel, key, args):
    model = data.model(data.lfmm, locus, env).merge(data.diag, on=["environment", "pc_count", "latent_k"],
                                                  validate="one_to_one")
    # models.R reports the OLS statistic beta / conditional SE and the exact residual df.
    # Reconstruct the same conditional interval and verify both original test columns.
    model["conditional_se"] = model.beta / model.statistic
    require(model.conditional_se.gt(0).all(), "Cannot reconstruct conditional OLS SE")
    margin = stats.t.ppf(.975, model.residual_df) * model.conditional_se
    model["ci_low"], model["ci_high"] = model.beta - margin, model.beta + margin
    model["interval"] = "95% conditional OLS t interval; not corrected for genomic inflation"
    require(np.allclose(stats.t.sf(abs(model.statistic), model.residual_df)*2, model.p_ols, rtol=1e-10, atol=0) and
            np.allclose(stats.chi2.sf(model.statistic**2/model.gc_lambda, 1), model.p_gc, rtol=1e-10, atol=0),
            "LFMM coefficient statistic or genomic-control replay differs")
    write(model, panel / "data" / f"{key}__lfmm.tsv")

    def fmt(x):
        if x != 0 and abs(x) < .001:
            mantissa, exponent = f"{x:.2e}".split("e")
            sup = str(int(exponent)).translate(str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹"))
            return f"{mantissa} × 10{sup}"
        return f"{x:.3g}"

    def draw(scale, mode):
        fig = plt.figure(figsize=(10.6*scale, 4.5*scale))
        heading(fig, "E", "LFMM2 association across population structure models", locus, env,
                "95% conditional OLS intervals  •  P uses genomic control  •  Models share the same chickens and tests are dependent")
        ax = fig.add_axes([.118, .245, .37, .53])
        table = fig.add_axes([.55, .235, .409, .56])
        y = np.arange(len(model))[::-1]
        ax.errorbar(model.beta, y, xerr=margin, fmt="D", color=FOCAL, linewidth=1.4, capsize=3, ms=5)
        ax.axvline(0, color=MUTED, linestyle=":", lw=.8)
        ax.set(yticks=y, yticklabels=[f"PC{pc}" for pc in model.pc_count], ylim=(-.55, 2.55),
               xlabel="ALT dosage change per 1 SD of climate")
        ax.set_title("Conditional effect (β)", loc="left", weight="bold", pad=8)
        ax.set_xlim(min(0, model.ci_low.min()*1.10)-.012, max(0, model.ci_high.max()*1.10)+.012)
        grid(ax, "x")
        table.set(xlim=(0, 1), ylim=(-.62, 2.60))
        table.set_axis_off()
        labels = ["P GC", "BH q", "n", "λ GC", "K"]
        positions = [.12, .395, .64, .825, .966]
        for x, label in zip(positions, labels):
            table.text(x, 2.60, label, ha="center", va="bottom", weight="bold", size="small")
        for row_y, row in zip(y, model.itertuples()):
            table.axhspan(row_y-.29, row_y+.29, facecolor=ENV[env], alpha=.14 if row_y % 2 == 0 else .055)
            values = (fmt(row.p_gc), fmt(row.q), f"{row.n:,}", f"{row.gc_lambda:.2f}", str(row.latent_k))
            for x, value in zip(positions, values):
                table.text(x, row_y, value, ha="center", va="center", size="small")
        return fig

    export(panel, key, "lfmm_robustness", args.profile, draw)

    extended_file = panel.parent / "shared" / "extended_lfmm.tsv"
    if not extended_file.is_file():
        return
    from common import read
    extended = read(extended_file).query("locus == @locus and environment == @env").copy()
    names = ["Joint K=3", "Joint K=5", "Joint K=10", f"Single {env.upper()} K=5"]
    extended = extended.set_index("model").loc[names].reset_index()
    require(np.isclose(extended.loc[1, "beta"], model.loc[model.pc_count.eq(3), "beta"].item()),
            "Archived extended parent effect differs")
    write(extended, panel / "data" / f"{key}__extended.tsv")

    def sensitivity(scale, mode):
        fig, (effect, significance) = plt.subplots(1, 2, figsize=(9.5*scale, 4.7*scale), sharey=True,
                                                   gridspec_kw={"left": .205, "right": .94, "top": .765,
                                                                "bottom": .205, "wspace": .30})
        heading(fig, "E2", "LFMM2 sensitivity to latent K and climate terms", locus, env,
                "PC3 in every model  •  BH correction uses each model's tested markers for the focal climate variable")
        y = np.arange(4)[::-1]
        for ax, column, xlabel in ((effect, "beta", "Conditional effect (β)"), (significance, "q", "−log₁₀(BH q)")):
            v = extended[column] if column == "beta" else -np.log10(extended[column])
            ax.axvline(0 if column == "beta" else -np.log10(.05), ls=":", color=MUTED, lw=.9)
            ax.scatter(v, y, c=[ENV[env], FOCAL, ENV[env], "#7a8790"], s=43, marker="D", zorder=3)
            ax.set(xlabel=xlabel, ylim=(-.5, 3.5))
            grid(ax, "x")
        effect.set_yticks(y, names)
        return fig

    export(panel, key, "extended_sensitivity", args.profile, sensitivity)
