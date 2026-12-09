#!/usr/bin/env python3
"""Clean 2x2 panel of the four significant susceptibility MLOs (all green module)."""
import os, re
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = os.environ.get("DUAL_RNASEQ_DIR", ".")
VSTP = os.path.join(ROOT, "Analysis/DeSeq2/chardonay/Adjusted_data/chardonay_vst_matrix.csv")
OUT_DIR = os.path.join(ROOT, "Analysis/MLO")

# gene_id -> display label (all in WGCNA green module)
PANEL = [
    ("gene-LOC100233065", "VvMLO6"),
    ("gene-LOC100233064", "MLO3-like"),
    ("gene-MLO15",        "VvMLO15"),
    ("gene-MLO9",         "VvMLO9"),
]
HPI = [2, 4, 8, 12, 24, 48, 72, 96]
CONDS = ["Cont", "E1", "Q5"]
STYLE = {"Cont": ("#7f7f7f", "o", "Mock"),
         "E1":   ("#1f77b4", "s", "E1"),
         "Q5":   ("#d62728", "^", "Q5")}

vst = pd.read_csv(VSTP, index_col=0)
pat = re.compile(r"^(Cont|E1|Q5)[-_](\d+)hpi_R(\d)$")
cond = {c: pat.match(c).group(1) for c in vst.columns if pat.match(c)}
hpi = {c: int(pat.match(c).group(2)) for c in vst.columns if pat.match(c)}

def mean_series(g, cnd):
    return [vst.loc[g, [c for c in vst.columns if cond.get(c) == cnd and hpi.get(c) == h]].mean()
            for h in HPI]

x = list(range(len(HPI)))
fig, axes = plt.subplots(2, 2, figsize=(9, 7.5), sharex=True)
for ax, (g, lab) in zip(axes.ravel(), PANEL):
    for cnd, (color, mark, leg) in STYLE.items():
        ax.plot(x, mean_series(g, cnd), marker=mark, color=color, lw=2.2, ms=6, label=leg)
    ax.set_title(f"{lab}   ({g})", fontsize=11, weight="bold")
    ax.set_xticks(x); ax.set_xticklabels(HPI, fontsize=9)
    ax.grid(alpha=0.25, lw=0.5)
    ax.tick_params(labelsize=9)
for ax in axes[-1, :]:
    ax.set_xlabel("hours post inoculation", fontsize=10)
for ax in axes[:, 0]:
    ax.set_ylabel("mean VST expression", fontsize=10)
h, l = axes[0, 0].get_legend_handles_labels()
fig.legend(h, l, loc="upper center", ncol=3, frameon=False, fontsize=11, bbox_to_anchor=(0.5, 0.965))
fig.suptitle("Susceptibility MLOs induced during infection (WGCNA green module)",
             y=0.995, fontsize=13, weight="bold")
fig.tight_layout(rect=[0, 0, 1, 0.93])
png = os.path.join(OUT_DIR, "MLO_susceptibility4_panel.png")
pdf = os.path.join(OUT_DIR, "MLO_susceptibility4_panel.pdf")
fig.savefig(png, dpi=300, bbox_inches="tight")
fig.savefig(pdf, bbox_inches="tight")
print("Wrote:", png)
print("Wrote:", pdf)
