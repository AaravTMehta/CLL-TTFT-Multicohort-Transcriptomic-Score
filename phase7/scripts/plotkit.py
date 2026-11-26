"""Reusable plotting primitives (Kaplan-Meier with risk table, interval plots)."""
from __future__ import annotations

import numpy as np
from lifelines import KaplanMeierFitter

from style import C


def km_panel(ax, ax_tab, groups, xmax, xticks, ylabel, xlabel, scale=1.0,
             censor_ms=3.5, table_fs=None, label_fs=None):
    """groups: list of dicts {label, time, event, color}. Plots KM estimates with
    95% log(-log) Greenwood confidence bands (lifelines default), censoring
    ticks, and a numbers-at-risk table on ax_tab. Returns at-risk table."""
    table = {}
    for g in groups:
        kmf = KaplanMeierFitter().fit(g["time"], g["event"], label=g["label"])
        sf = kmf.survival_function_.iloc[:, 0]
        ci = kmf.confidence_interval_
        ax.fill_between(sf.index, ci.iloc[:, 0], ci.iloc[:, 1], step="post",
                        color=g["color"], alpha=0.15, lw=0)
        ax.step(sf.index, sf.values, where="post", color=g["color"], lw=1.1 * scale,
                label=g["label"])
        cens = np.sort(np.asarray(g["time"])[np.asarray(g["event"]) == 0])
        if len(cens):
            ax.plot(cens, kmf.survival_function_at_times(cens).values, ls="none",
                    marker="|", ms=censor_ms * scale, mew=0.7 * scale, color=g["color"])
        t = np.asarray(g["time"])
        table[g["label"]] = [int((t >= x).sum()) for x in xticks]
    ax.set_xlim(0, xmax)
    ax.set_ylim(0, 1.02)
    ax.set_xticks(xticks)
    ax.set_yticks([0, .25, .5, .75, 1])
    ax.set_yticklabels(["0", "0.25", "0.50", "0.75", "1.00"])
    ax.set_ylabel(ylabel)
    ax.set_xlabel(xlabel)
    # risk table
    fs = table_fs or 6 * scale
    ax_tab.set_xlim(ax.get_xlim())
    ax_tab.set_ylim(-0.5, len(groups) - 0.5)
    ax_tab.axis("off")
    for i, g in enumerate(groups):
        y = len(groups) - 1 - i
        for x, n in zip(xticks, table[g["label"]]):
            ax_tab.text(x, y, str(n), ha="center", va="center", fontsize=fs, color="black")
        ax_tab.text(-0.07, y, g["short"], ha="right", va="center", fontsize=fs,
                    color=g["color"], fontweight="bold", transform=ax_tab.get_yaxis_transform())
    ax_tab.text(-0.07, len(groups) - 0.35, "No. at risk", ha="right", va="bottom",
                fontsize=label_fs or fs, transform=ax_tab.get_yaxis_transform())
    return table


def interval_row(ax, y, est, lo, hi, color, ms=4, lw=1.0, marker="o", filled=True):
    ax.plot([lo, hi], [y, y], color=color, lw=lw, solid_capstyle="butt")
    ax.plot([lo, lo], [y - .12, y + .12], color=color, lw=lw)
    ax.plot([hi, hi], [y - .12, y + .12], color=color, lw=lw)
    ax.plot(est, y, marker=marker, ms=ms, color=color,
            mfc=color if filled else "white", mec=color, mew=lw, ls="none", zorder=3)
