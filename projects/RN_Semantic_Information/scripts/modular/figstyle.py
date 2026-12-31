"""Shared plotting style of the figure script (colours, fonts, non-interactive backend)."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

CAT = ["#257de0", "#f47230", "#00b894", "#f2a600", "#8e5cd9", "#c2185b"]   # categorical, in fixed order
GRAY = "#9c9c9c"
INK = "#222222"

plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.edgecolor": "#555555", "axes.labelcolor": INK, "xtick.color": "#555555",
                     "ytick.color": "#555555", "legend.frameon": False, "axes.titlesize": 9.5,
                     "axes.titleweight": "bold", "axes.titlelocation": "left"})
