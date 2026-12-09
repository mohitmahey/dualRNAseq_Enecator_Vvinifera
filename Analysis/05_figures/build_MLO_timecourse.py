#!/usr/bin/env python3
"""Time-course expression for the 12 Chardonnay MLO genes -> multi-sheet xlsx.

Expression = ComBat-adjusted VST (chardonay_vst_matrix.csv, 72 samples).
Also carries the significant DESeq2 infection calls that exist per timepoint.
"""
import os
import re
import pandas as pd

ROOT = os.environ.get("DUAL_RNASEQ_DIR", ".")
BASE = os.path.join(ROOT, "Analysis/DeSeq2/chardonay")
RES = os.path.join(BASE, "results")
OUT_DIR = os.path.join(ROOT, "Analysis/MLO")
os.makedirs(OUT_DIR, exist_ok=True)
OUT = os.path.join(OUT_DIR, "MLO_timecourse_expression.xlsx")
FIG_PNG = os.path.join(OUT_DIR, "MLO_timecourse_lineplots.png")
FIG_PDF = os.path.join(OUT_DIR, "MLO_timecourse_lineplots.pdf")

# gene_id -> (entrez, product, VvMLO label, WGCNA module)
GENES = {
    "gene-LOC100233057": ("100233057", "MLO-like protein 13", "VvMLO13", "darkred"),
    "gene-LOC100233061": ("100233061", "MLO-like protein 10", "", "yellow"),
    "gene-LOC100233062": ("100233062", "MLO-like protein 3", "VvMLO3", "cyan"),
    "gene-LOC100233064": ("100233064", "MLO-like protein 3", "", "green"),
    "gene-LOC100233065": ("100233065", "MLO-like protein 6", "VvMLO6", "green"),
    "gene-LOC100233066": ("100233066", "MLO-like protein 11", "", "grey60"),
    "gene-LOC100233067": ("100233067", "MLO-like protein 4", "VvMLO4", "floralwhite"),
    "gene-LOC100233068": ("100233068", "MLO-like protein 4", "", "grey60"),
    "gene-LOC100259807": ("100259807", "MLO-like protein 9", "", "blue"),
    "gene-LOC100267554": ("100267554", "MLO-like protein 6-like", "", "salmon"),
    "gene-MLO15":        ("100233053", "mildew resistance locus o 15", "VvMLO15", "green"),
    "gene-MLO9":         ("100259221", "MLO-like protein 9", "VvMLO9", "green"),
}
GENE_ORDER = list(GENES.keys())
HPI = [2, 4, 8, 12, 24, 48, 72, 96]
CONDS = ["Cont", "E1", "Q5"]

info = pd.DataFrame(
    [(g,) + GENES[g] for g in GENE_ORDER],
    columns=["gene_id", "entrez", "product", "VvMLO_label", "WGCNA_module"],
)
meta_cols = ["product", "VvMLO_label", "WGCNA_module"]
info_idx = info.set_index("gene_id")[meta_cols]

# ---- 1. VST expression ---------------------------------------------------------
vst = pd.read_csv(os.path.join(BASE, "Adjusted_data/chardonay_vst_matrix.csv"), index_col=0)
vst_mlo = vst.loc[GENE_ORDER]

pat = re.compile(r"^(Cont|E1|Q5)[-_](\d+)hpi_R(\d)$")
col_cond, col_hpi = {}, {}
for c in vst.columns:
    m = pat.match(c)
    if m:
        col_cond[c] = m.group(1)
        col_hpi[c] = int(m.group(2))

# per-sample sheet (ordered cond, hpi, rep)
ordered = sorted(vst_mlo.columns, key=lambda c: (CONDS.index(col_cond[c]), HPI.index(col_hpi[c]), c))
per_sample = info_idx.join(vst_mlo[ordered]).reset_index()

# mean VST per condition x hpi
mean_tbl = {}
for cond in CONDS:
    for h in HPI:
        cols = [c for c in vst_mlo.columns if col_cond.get(c) == cond and col_hpi.get(c) == h]
        mean_tbl[f"{cond}_{h}h"] = vst_mlo[cols].mean(axis=1)
mean_df = pd.DataFrame(mean_tbl)
vst_mean = info_idx.join(mean_df).reset_index()

# infected - mock (E1-Cont, Q5-Cont) per hpi, from VST means -> full time-course response
resp = {}
for iso in ["E1", "Q5"]:
    for h in HPI:
        resp[f"{iso}-Cont_{h}h"] = mean_df[f"{iso}_{h}h"] - mean_df[f"Cont_{h}h"]
resp_df = info_idx.join(pd.DataFrame(resp)).reset_index()

# ---- 2. significant DESeq2 calls (where they exist) ----------------------------
def sig_calls(kind):
    rows = []
    hpis = HPI if kind == "infmock" else HPI[1:]  # vs-2h drops the 2h baseline
    for iso in ["E1", "Q5"]:
        for h in hpis:
            if kind == "infmock":
                p = os.path.join(RES, f"Cont_vs_{iso}", f"Time_{h}h_{iso}_vs_Cont.csv")
            else:
                p = os.path.join(RES, f"{iso}_TimeCourse_vs_baseline", f"{iso}_{h}h_vs_2h.csv")
            if not os.path.exists(p):
                continue
            d = pd.read_csv(p, index_col=0)
            for g in GENE_ORDER:
                if g in d.index:
                    r = d.loc[g]
                    rows.append({
                        "gene_id": g, "VvMLO_label": GENES[g][2], "product": GENES[g][1],
                        "isolate": iso, "hpi": h,
                        "baseMean": r["baseMean"], "log2FoldChange": r["log2FoldChange"],
                        "lfcSE": r["lfcSE"], "pvalue": r["pvalue"], "padj": r["padj"],
                    })
    return pd.DataFrame(rows)

sig_im = sig_calls("infmock")
sig_tc = sig_calls("timecourse")

# ---- write -------------------------------------------------------------------
with pd.ExcelWriter(OUT, engine="openpyxl") as xl:
    info.to_excel(xl, sheet_name="Gene_info", index=False)
    vst_mean.to_excel(xl, sheet_name="VST_mean_timecourse", index=False)
    resp_df.to_excel(xl, sheet_name="Infection_response_VST", index=False)
    per_sample.to_excel(xl, sheet_name="VST_per_sample", index=False)
    sig_im.to_excel(xl, sheet_name="SigDE_InfectedVsMock", index=False)
    sig_tc.to_excel(xl, sheet_name="SigDE_vs2h", index=False)

# ---- 3. figure: mean VST time-course per gene ---------------------------------
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

STYLE = {"Cont": ("#7f7f7f", "o", "Mock (Cont)"),
         "E1":   ("#1f77b4", "s", "E1"),
         "Q5":   ("#d62728", "^", "Q5")}
x = list(range(len(HPI)))
fig, axes = plt.subplots(4, 3, figsize=(13, 15), sharex=True)
for ax, g in zip(axes.ravel(), GENE_ORDER):
    for cond, (color, mark, lab) in STYLE.items():
        y = [mean_df.loc[g, f"{cond}_{h}h"] for h in HPI]
        ax.plot(x, y, marker=mark, color=color, lw=1.8, ms=5, label=lab)
    lbl = GENES[g][2] or GENES[g][1]
    ax.set_title(f"{lbl}\n{g}  ({GENES[g][3]})", fontsize=9)
    ax.set_xticks(x); ax.set_xticklabels(HPI, fontsize=8)
    ax.grid(alpha=0.25, lw=0.5)
for ax in axes[-1, :]:
    ax.set_xlabel("hours post inoculation", fontsize=9)
for ax in axes[:, 0]:
    ax.set_ylabel("mean VST expression", fontsize=9)
handles, labels = axes[0, 0].get_legend_handles_labels()
fig.legend(handles, labels, loc="upper center", ncol=3, frameon=False, fontsize=11,
           bbox_to_anchor=(0.5, 0.995))
fig.suptitle("Chardonnay MLO genes — time-course expression (ComBat-adjusted VST)",
             y=1.005, fontsize=13, weight="bold")
fig.tight_layout(rect=[0, 0, 1, 0.975])
fig.savefig(FIG_PNG, dpi=300, bbox_inches="tight")
fig.savefig(FIG_PDF, bbox_inches="tight")
plt.close(fig)

print("Wrote:", OUT)
print("Wrote:", FIG_PNG)
print("Wrote:", FIG_PDF)
print("VST genes:", len(vst_mlo), "/12   samples:", len(ordered))
print("Significant infected-vs-mock MLO calls:", len(sig_im))
print("Significant vs-2h MLO calls:", len(sig_tc))
print("\nMean VST time-course (rows=gene):")
with pd.option_context("display.width", 220, "display.max_columns", 40):
    show = vst_mean.drop(columns=["product"]).round(2)
    print(show.to_string(index=False))
