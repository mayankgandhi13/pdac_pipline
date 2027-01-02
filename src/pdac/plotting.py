"""Shared figure styling.

Colours follow a colour-blind-checked categorical order. Scatter-type maps use
at most three colours at once (plus grey); finer categories are shown as small
multiples. Diverging values use blue <-> red with a grey midpoint.
"""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402

SLOTS = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2",
         "#ec4647"]
GREY = "#c2c2c2"
BACKGROUND = "#e7e7e7"
INK = "#191919"
INK_2 = "#666666"
DIVERGING = LinearSegmentedColormap.from_list("blue_grey_red", ["#1757ac", "#efefef",
                                                                 "#ec4647"])
SEQUENTIAL = LinearSegmentedColormap.from_list("blue_seq", ["#ffffff", "#9dc8f7",
                                                            "#257de0", "#0e3d7e"])

plt.rcParams.update({
    "figure.facecolor": "white",
    "axes.edgecolor": "#c2c2c2",
    "axes.labelcolor": INK_2,
    "axes.titlecolor": INK,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "xtick.color": INK_2,
    "ytick.color": INK_2,
    "legend.frameon": False,
    "font.size": 9,
})


def save(fig: plt.Figure, path: Path) -> None:
    fig.savefig(path, dpi=150, bbox_inches="tight")
    plt.close(fig)


def _section_axes(n: int, size: float = 5.0):
    fig, axes = plt.subplots(1, n, figsize=(size * n, size), squeeze=False)
    return fig, axes[0]


def _clean_map_ax(ax, title: str) -> None:
    ax.set_aspect("equal")
    ax.invert_yaxis()
    ax.set_xticks([])
    ax.set_yticks([])
    for s in ax.spines.values():
        s.set_visible(False)
    ax.set_title(title)


def _scale_bar(ax, coords: np.ndarray, length_um: float = 1000.0) -> None:
    x0, y1 = coords[:, 0].min(), coords[:, 1].max()
    ax.plot([x0, x0 + length_um], [y1, y1], color=INK, lw=2)
    ax.text(x0 + length_um / 2, y1, f"{length_um / 1000:g} mm", ha="center", va="top",
            color=INK, fontsize=8)


def category_map(coords: np.ndarray, sections: np.ndarray, labels: np.ndarray,
                 colors: dict[str, str], path: Path, title: str, point: float = 0.6) -> None:
    """One panel per section; cells coloured by a small number of categories."""
    secs = list(pd.unique(sections))
    fig, axes = _section_axes(len(secs))
    for ax, s in zip(axes, secs):
        m = sections == s
        for name, col in colors.items():
            mm = m & (labels == name)
            ax.scatter(coords[mm, 0], coords[mm, 1], s=point, c=col, lw=0,
                       rasterized=True, label=f"{name} ({mm.sum():,})")
        _scale_bar(ax, coords[m])
        _clean_map_ax(ax, f"{s} ({m.sum():,} cells)")
        ax.legend(loc="upper left", bbox_to_anchor=(0, -0.02), ncol=2, markerscale=8,
                  fontsize=8)
    fig.suptitle(title, color=INK)
    save(fig, path)


def highlight_grid(coords: np.ndarray, sections: np.ndarray, labels: np.ndarray,
                   order: list[str], path: Path, title: str, point: float = 0.5) -> None:
    """Small multiples: rows = categories, columns = sections; one category is
    highlighted per panel over all other cells in grey."""
    secs = list(pd.unique(sections))
    fig, axes = plt.subplots(len(order), len(secs), squeeze=False,
                             figsize=(3.2 * len(secs), 3.0 * len(order)))
    for i, name in enumerate(order):
        for j, s in enumerate(secs):
            ax = axes[i, j]
            m = sections == s
            hit = m & (labels == name)
            ax.scatter(coords[m & ~hit, 0], coords[m & ~hit, 1], s=point, c=BACKGROUND,
                       lw=0, rasterized=True)
            ax.scatter(coords[hit, 0], coords[hit, 1], s=point, c=SLOTS[0], lw=0,
                       rasterized=True)
            pct = 100 * hit.sum() / max(m.sum(), 1)
            _clean_map_ax(ax, f"{name} - {s}\n{hit.sum():,} cells ({pct:.1f}%)")
    fig.suptitle(title, color=INK)
    fig.tight_layout()
    save(fig, path)


def value_map(coords: np.ndarray, sections: np.ndarray, values: np.ndarray, mask: np.ndarray,
              path: Path, title: str, label: str, point: float = 0.8) -> None:
    """Cells in ``mask`` coloured by a diverging value; others in light grey."""
    secs = list(pd.unique(sections))
    lim = np.nanpercentile(np.abs(values[mask]), 98)
    fig, axes = _section_axes(len(secs))
    for ax, s in zip(axes, secs):
        m = sections == s
        ax.scatter(coords[m & ~mask, 0], coords[m & ~mask, 1], s=point * 0.6,
                   c=BACKGROUND, lw=0, rasterized=True)
        mm = m & mask
        sca = ax.scatter(coords[mm, 0], coords[mm, 1], s=point, c=values[mm],
                         cmap=DIVERGING, vmin=-lim, vmax=lim, lw=0, rasterized=True)
        _scale_bar(ax, coords[m])
        _clean_map_ax(ax, s)
    cb = fig.colorbar(sca, ax=list(axes), shrink=0.6, pad=0.02)
    cb.set_label(label, color=INK_2)
    cb.outline.set_visible(False)
    fig.suptitle(title, color=INK)
    save(fig, path)


def heatmap(df: pd.DataFrame, path: Path, title: str, label: str, diverging: bool = True,
            fmt: str = "{:.1f}", clip: float | None = None) -> None:
    """Annotated heatmap; diverging scales are centred on zero."""
    vals = df.to_numpy(dtype=float)
    fig, ax = plt.subplots(figsize=(1.0 + 0.75 * df.shape[1], 1.0 + 0.55 * df.shape[0]))
    if diverging:
        lim = clip or np.nanmax(np.abs(vals))
        im = ax.imshow(np.clip(vals, -lim, lim), cmap=DIVERGING, vmin=-lim, vmax=lim,
                       aspect="auto")
    else:
        im = ax.imshow(vals, cmap=SEQUENTIAL, vmin=0, aspect="auto")
    for (i, j), v in np.ndenumerate(vals):
        ax.text(j, i, fmt.format(v), ha="center", va="center", fontsize=7, color=INK)
    ax.set_xticks(range(df.shape[1]), df.columns, rotation=40, ha="right")
    ax.set_yticks(range(df.shape[0]), df.index)
    for s in ax.spines.values():
        s.set_visible(False)
    ax.tick_params(length=0)
    cb = fig.colorbar(im, ax=ax, shrink=0.8)
    cb.set_label(label, color=INK_2)
    cb.outline.set_visible(False)
    ax.set_title(title)
    save(fig, path)


def stacked_bars(frac: pd.DataFrame, colors: dict[str, str], path: Path, title: str,
                 ylabel: str) -> None:
    """Horizontal 100% stacked bars (rows = bars, columns = segments)."""
    fig, ax = plt.subplots(figsize=(8, 0.8 + 0.6 * len(frac)))
    left = np.zeros(len(frac))
    for col in frac.columns:
        v = frac[col].to_numpy()
        ax.barh(frac.index, v, left=left, color=colors.get(col, GREY), label=col,
                edgecolor="white", linewidth=1.5, height=0.6)
        for y, (lft, w) in enumerate(zip(left, v)):
            if w >= 0.06:
                txt = "#0b0b0b" if colors.get(col) == "#f2a600" else "white"
                ax.text(lft + w / 2, y, f"{100 * w:.0f}%", ha="center", va="center",
                        fontsize=7, color=txt)
        left += v
    ax.set_xlim(0, 1)
    ax.xaxis.set_major_formatter(plt.FuncFormatter(lambda x, _: f"{100 * x:.0f}%"))
    ax.set_xlabel(ylabel)
    ax.invert_yaxis()
    ax.legend(loc="upper left", bbox_to_anchor=(1.01, 1), fontsize=8)
    ax.set_title(title)
    save(fig, path)


def box_by_group(values: pd.Series, groups: pd.Series, order: list[str], path: Path,
                 title: str, ylabel: str, log: bool = False) -> None:
    fig, ax = plt.subplots(figsize=(1.0 + 0.8 * len(order), 3.8))
    data = [values[groups == g].dropna().to_numpy() for g in order]
    bp = ax.boxplot(data, showfliers=False, patch_artist=True, widths=0.55,
                    medianprops={"color": INK, "lw": 1.5})
    for b in bp["boxes"]:
        b.set(facecolor="#9dc8f7", edgecolor=SLOTS[0])
    ax.set_xticks(range(1, len(order) + 1), [f"{g}\n(n={len(d):,})" for g, d in
                                             zip(order, data)], rotation=30, ha="right")
    if log:
        ax.set_yscale("log")
    ax.set_ylabel(ylabel)
    ax.yaxis.grid(True, color=BACKGROUND, lw=0.6)
    ax.set_axisbelow(True)
    ax.set_title(title)
    save(fig, path)


def mixing_lollipop(mix: pd.DataFrame, path: Path, count_col: str, batch_noun: str,
                    k: int = 30) -> None:
    """Same-batch neighbour share per cell type: expected, before and after Harmony.

    One row per cell type; the bar links its before- and after-Harmony values so the
    drop towards the 'expected if fully mixed' dot is easy to read.
    """
    fig, ax = plt.subplots(figsize=(6.8, 0.9 + 0.8 * len(mix)))
    y = np.arange(len(mix))
    for col, color, label in [("expected_if_fully_mixed", GREY, "expected if fully mixed"),
                              ("before_harmony", SLOTS[1], "before Harmony"),
                              ("after_harmony", SLOTS[0], "after Harmony")]:
        ax.scatter(mix[col], y, s=60, color=color, label=label, zorder=3)
        for yy, v in zip(y, mix[col]):
            ax.annotate(f"{100 * v:.0f}%", (v, yy), textcoords="offset points",
                        xytext=(0, 8), ha="center", fontsize=7)
    for yy, (_, r) in zip(y, mix.iterrows()):
        ax.plot([r.after_harmony, r.before_harmony], [yy, yy], color=BACKGROUND, lw=3,
                zorder=1)
    ax.set_yticks(y, [f"{r.cell_type}\n({r.cells:,} cells, {r[count_col]} {batch_noun})"
                      for _, r in mix.iterrows()])
    ax.set_xlim(0, 1.05)
    ax.set_ylim(-0.6, len(mix) - 0.4)
    ax.xaxis.set_major_formatter(plt.FuncFormatter(lambda x, _: f"{100 * x:.0f}%"))
    ax.set_xlabel(f"share of each cell's {k} nearest neighbours from its own {batch_noun[:-1]}")
    ax.invert_yaxis()
    ax.legend(loc="upper left", bbox_to_anchor=(1.01, 1), fontsize=8, frameon=False)
    ax.set_title(f"{batch_noun.capitalize()[:-1]} mixing within each cell type "
                 "(lower = better mixed)")
    save(fig, path)
