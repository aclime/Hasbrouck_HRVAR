"""Figures (spec: Outputs and plots).

figures/<stock>_<regime>.png and .pdf, stock in {AAPL, NVDA}, regime in {calm, all, market,
sector}: 3 panels sharing the x-axis (evenly spaced trading dates):
  1. own quotes on other exchanges   (A-R share of m_A)
  2. other stock on other exchanges  (B-R share of m_A)
  3. other stock on NASDAQ           (B-Q share of m_A)
Each panel: the plotted summary (midpoint by default) as a line with markers, the 68% interval
as a darker band and the 95% as a lighter one, the lower and upper bounds as thin dashed lines,
y from 0 to a per-panel limit (stated in the title). Flagged days use hollow markers.
One colour per series, the same in every regime (validated categorical slots 1-3).
"""
from pathlib import Path
from typing import List

import numpy as np
import pandas as pd

SERIES_COLORS = ["#257de0", "#f47230", "#00b894"]       # categorical slots 1-3, fixed order
TEXT = "#333333"
FOOTNOTE = "Bounds over 720 Cholesky orderings; intervals from {k} intraday blocks (t$_{{{df}}}$)."


def requested_series(stock: str, other: str):
    return [(f"{stock}-R", f"Own quotes on other exchanges ({stock}-R)"),
            (f"{other}-R", f"{other} quotes on other exchanges ({other}-R)"),
            (f"{other}-Q", f"{other} quotes on NASDAQ ({other}-Q)")]


def nice_limit(x: float) -> float:
    if not np.isfinite(x) or x <= 0:
        return 0.05
    for step in (0.01, 0.02, 0.05, 0.1, 0.2, 0.25, 0.5, 1.0):
        if x * 1.1 <= step * np.ceil(x * 1.1 / step) <= 1 and np.ceil(x * 1.1 / step) <= 10:
            return float(min(1.0, step * np.ceil(x * 1.1 / step)))
    return 1.0


def figure(isd: pd.DataFrame, stock: str, other: str, regime: str, out_dir: Path, summary: str = "midpoint",
           n_blocks: int = 8) -> List[Path]:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    d = isd[(isd["price"] == stock) & (isd["regime"] == regime)].copy()
    dates = sorted(d["date"].unique())
    x = np.arange(len(dates))
    fig, axes = plt.subplots(3, 1, figsize=(8, 8.5), sharex=True)
    for ax, (group, label), color in zip(axes, requested_series(stock, other), SERIES_COLORS):
        s = d[d["group"] == group].set_index("date").reindex(dates)
        y = s[summary].to_numpy(float)
        lo68, hi68 = s["ci68_lo"].to_numpy(float), s["ci68_hi"].to_numpy(float)
        lo95, hi95 = s["ci95_lo"].to_numpy(float), s["ci95_hi"].to_numpy(float)
        lb, ub = s["lower"].to_numpy(float), s["upper"].to_numpy(float)
        flagged = s["is_flagged"].fillna(False).to_numpy(bool) if "is_flagged" in s else np.zeros(len(x), bool)
        top = nice_limit(np.nanmax(np.concatenate([hi95, ub, y, [0]])))
        ax.fill_between(x, lo95, hi95, color=color, alpha=0.15, lw=0, label="95% interval")
        ax.fill_between(x, lo68, hi68, color=color, alpha=0.32, lw=0, label="68% interval")
        ax.plot(x, lb, color=color, lw=0.8, ls="--", label="lower / upper bound")
        ax.plot(x, ub, color=color, lw=0.8, ls="--")
        ax.plot(x, y, color=color, lw=2, zorder=3)
        ax.plot(x[~flagged], y[~flagged], "o", ms=7, color=color, mec="white", mew=1.5, zorder=4,
                label=summary)
        if flagged.any():
            ax.plot(x[flagged], y[flagged], "o", ms=7, mfc="white", mec=color, mew=2, zorder=4,
                    label=f"{summary} (flagged day)")
        ax.set_ylim(0, top)
        ax.set_title(f"{stock} efficient price: {label}, {regime} regime (y-axis 0 to {top:g})",
                     fontsize=9.5, color=TEXT, loc="left")
        ax.set_ylabel("Information share", fontsize=9, color=TEXT)
        ax.grid(axis="y", color="#e6e6e6", lw=0.8)
        ax.spines[["top", "right"]].set_visible(False)
        ax.spines[["left", "bottom"]].set_color("#bbbbbb")
        ax.tick_params(colors=TEXT, labelsize=8)
    axes[-1].set_xticks(x, [str(t)[5:] for t in dates], rotation=0)
    axes[-1].set_xlabel("Trading date (MM-DD)", fontsize=9, color=TEXT)
    # one shared legend in neutral gray (each panel's title names its series and colour)
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
    g = "#555555"
    handles = [Line2D([], [], color=g, lw=2, marker="o", ms=6, mec="white", label=summary),
               Line2D([], [], color=g, lw=0, marker="o", ms=6, mfc="white", mec=g, mew=2, label="flagged day"),
               Patch(color=g, alpha=0.45, lw=0, label="68% interval"),
               Patch(color=g, alpha=0.18, lw=0, label="95% interval"),
               Line2D([], [], color=g, lw=0.8, ls="--", label="lower / upper bound")]
    fig.legend(handles=handles, loc="upper center", ncol=5, frameon=False, fontsize=8, bbox_to_anchor=(0.5, 1.0))
    fig.text(0.01, 0.005, FOOTNOTE.format(k=n_blocks, df=n_blocks - 1), fontsize=8, color="#666666")
    fig.tight_layout(rect=(0, 0.02, 1, 0.965))
    out = []
    for ext in ("png", "pdf"):
        p = Path(out_dir) / f"{stock}_{regime}.{ext}"
        fig.savefig(p, dpi=170)
        out.append(p)
    plt.close(fig)
    return out


def all_figures(cfg, isd: pd.DataFrame, out_dir: Path) -> List[Path]:
    syms = cfg["system_symbols"]
    a, b = syms[0], syms[1]
    summary = cfg["estimation"].get("plot_summary", "midpoint")
    paths = []
    for stock, other in ((a, b), (b, a)):
        for regime in ("calm", "all", "market", "sector"):
            paths += figure(isd, stock, other, regime, out_dir, summary, int(cfg["ci"]["n_blocks"]))
    return paths
