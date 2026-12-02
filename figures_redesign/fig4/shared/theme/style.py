"""Fig. 4 typography, colors and output profiles."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

INK = "#243648"
MUTED = "#52677a"
LINE = "#dbe4e9"
FOCAL = "#a0394b"
REF = "#dde5ea"
OTHER = "#ddaa58"
ENV = dict(zip(("bio3", "bio15", "bio18", "wind", "srad"),
               ("#d85c37", "#49976c", "#428ab8", "#8b6bb0", "#dba33b")))
POP = {"Chinese indigenous": "#197d78", "Selected breeds": "#3d6ea8",
       "Junglefowl taxa": "#985895", "Other domestic breeds": "#d28b35",
       "Mixed": "#77838a", "Unclassified": "#a4aeb5"}
PROFILE = {"paper": (1, 8.5), "slide": (1.23, 12)}
plt.rcParams.update({"font.family": "DejaVu Sans", "axes.spines.top": False,
                     "axes.spines.right": False, "axes.linewidth": .65,
                     "axes.edgecolor": MUTED, "axes.labelcolor": INK,
                     "text.color": INK, "xtick.color": MUTED, "ytick.color": MUTED,
                     "pdf.fonttype": 42, "svg.fonttype": "none", "svg.hashsalt": "fig4",
                     "savefig.facecolor": "white", "legend.frameon": False})


def ramp(color):
    return LinearSegmentedColormap.from_list("environment", ["#f2f5f6", color, "#152d46"])


def heading(fig, letter, title, locus, variable, note):
    fig.text(.045, .97, f"{letter}   {title}", va="top", weight="bold",
             size=plt.rcParams["font.size"] * 1.55)
    fig.text(.045, .915, f"{locus}  ×  {variable.upper()}    |    Chr1 10 Mb pilot",
             va="top", color=FOCAL, weight="bold")
    fig.text(.045, .025, note, va="bottom", color=MUTED,
             size=plt.rcParams["font.size"] * .90)


def grid(ax, axis="y"):
    ax.grid(axis=axis, color=LINE, linewidth=.65)
    ax.set_axisbelow(True)


def export(panel, key, name, profile, draw):
    folder = panel / "output" / ("preview" if profile == "preview" else "pilot") / key
    folder.mkdir(parents=True, exist_ok=True)
    for mode in (("paper",) if profile == "preview" else PROFILE):
        scale, size = PROFILE[mode]
        with plt.rc_context({"font.size": size, "axes.titlesize": size * 1.12}):
            fig = draw(scale, mode)
            stem = folder / (name + ("_ppt" if mode == "slide" else ""))
            if profile == "preview":
                fig.savefig(stem.with_suffix(".png"), dpi=135)
            elif mode == "paper":
                fig.savefig(stem.with_suffix(".png"), dpi=600)
                fig.savefig(stem.with_suffix(".pdf"), metadata={"CreationDate": None})
                fig.savefig(stem.with_suffix(".svg"), metadata={"Date": None})
            else:
                fig.savefig(stem.with_suffix(".png"), dpi=200)
            plt.close(fig)
