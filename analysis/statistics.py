"""Statistical analyses reported in the manuscript.

Reads results/summary/AllRuns.csv (written by Evaluate_All.m) and
results/extras/CCRuns.csv (written by Analyze_Revision_Extras.m) and prints

  1) the pairwise ablation comparisons (Mann-Whitney U, Holm, Cliff's delta)
  2) the sensitivity comparisons of the repair parameters
  3) the CC-coherence comparisons
  4) the Welch tests between LAMOC and the published TOMOC values

Usage:  python analysis/statistics.py
Requires: pandas, numpy, scipy
"""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, ttest_ind_from_stats

ROOT = Path(__file__).resolve().parents[1]
NETS = ["Gavin", "Collins", "Krogan", "DIP-Hsapi"]
NAMES = {"TOPO": "TOPO", "TOPO_REP": "TOPO-R", "PPI_GO": "PPI-GO", "MUT": "PPI-GO-M",
         "REP_NOGO": "LAMOC-TR", "REP": "LAMOC", "REP_NOCC": "LAMOC-noCC", "FULL": "LAMOC+M"}


def cliff(a, b):
    a, b = np.asarray(a), np.asarray(b)
    return ((a[:, None] > b).sum() - (a[:, None] < b).sum()) / (len(a) * len(b))


def holm(p):
    p = np.asarray(p)
    order = np.argsort(p)
    adj = np.empty(len(p))
    running = 0.0
    for i, k in enumerate(order):
        running = max(running, (len(p) - i) * p[k])
        adj[k] = min(1.0, running)
    return adj


def ablation(runs):
    fair = runs[(runs.Protocol == "fair") & (runs.Tag == "")]
    pairs = [("REP", "TOPO"), ("TOPO_REP", "TOPO"), ("PPI_GO", "TOPO"), ("REP", "TOPO_REP"),
             ("REP", "REP_NOGO"), ("REP", "REP_NOCC"), ("MUT", "PPI_GO"), ("FULL", "REP")]
    for metric in ["F1", "MMR"]:
        rows = []
        for a, b in pairs:
            for n in NETS:
                x = fair[(fair.Dataset == n) & (fair.Variant == a)][metric].values
                y = fair[(fair.Dataset == n) & (fair.Variant == b)][metric].values
                rows.append([f"{NAMES[a]} vs. {NAMES[b]}", n, x.mean() - y.mean(),
                             mannwhitneyu(x, y).pvalue, cliff(x, y)])
        t = pd.DataFrame(rows, columns=["Comparison", "Dataset", "Diff", "p", "Delta"])
        t["p_Holm"] = holm(t.p)
        print(f"\n=== Ablation, {metric} (32 comparisons, Holm) ===")
        print(t.round(4).to_string(index=False))


def sensitivity(runs):
    rep = runs[(runs.Protocol == "fair") & (runs.Variant == "REP")]
    rows = []
    for n in ["Collins", "DIP-Hsapi"]:
        base = rep[(rep.Dataset == n) & (rep.Tag == "")].F1
        for tag in sorted(t for t in rep[rep.Dataset == n].Tag.unique() if t):
            x = rep[(rep.Dataset == n) & (rep.Tag == tag)].F1
            rows.append([n, tag, x.mean(), x.std(), x.mean() - base.mean(),
                         mannwhitneyu(x, base).pvalue])
    t = pd.DataFrame(rows, columns=["Dataset", "Setting", "F1", "Std", "Diff", "p"])
    t["p_Holm"] = holm(t.p)
    print("\n=== Sensitivity of the repair parameters (16 comparisons, Holm) ===")
    print(t.round(4).to_string(index=False))


def cc_coherence(cc):
    pairs = [("LAMOC-noCC", "TOPO"), ("LAMOC-noCC", "Random connected"), ("LAMOC", "LAMOC-noCC")]
    rows = []
    for n in NETS:
        for a, b in pairs:
            x = cc[(cc.Dataset == n) & (cc.Set == a)].MeanCC.values
            y = cc[(cc.Dataset == n) & (cc.Set == b)].MeanCC.values
            rows.append([n, f"{a} vs. {b}", x.mean() - y.mean(), mannwhitneyu(x, y).pvalue, cliff(x, y)])
    t = pd.DataFrame(rows, columns=["Dataset", "Comparison", "Diff", "p", "Delta"])
    t["p_Holm"] = holm(t.p)
    print("\n=== CC coherence (12 comparisons, Holm) ===")
    print(t.round(4).to_string(index=False))


def tomoc(runs):
    # Published TOMOC values (mean, std over 10 runs), legacy protocol.
    published = {("Yeast-D1", "Complex-D1"): (0.8854, 0.0143),
                 ("Yeast-D2", "Complex-D2"): (0.8427, 0.0114),
                 ("Collins-PM", "CYC2008"): (0.869, 0.008),
                 ("Collins-PM", "MIPS"): (0.8733, 0.0053)}
    leg = runs[(runs.Protocol == "legacy_bestF1") & (runs.Variant == "REP") & (runs.Tag == "")]
    print("\n=== LAMOC vs. published TOMOC (Welch t-test, legacy protocol) ===")
    for (ds, ref), (m, s) in published.items():
        x = leg[(leg.Dataset == ds) & (leg.Reference == ref)].F1
        r = ttest_ind_from_stats(x.mean(), x.std(), len(x), m, s, 10, equal_var=False)
        print(f"{ds:11s} {ref:11s} LAMOC {x.mean():.4f}  TOMOC {m:.4f}  diff {x.mean() - m:+.4f}  p = {r.pvalue:.3f}")


if __name__ == "__main__":
    runs = pd.read_csv(ROOT / "results" / "summary" / "AllRuns.csv")
    runs["Tag"] = runs["Tag"].fillna("")
    ablation(runs)
    sensitivity(runs)
    cc_path = ROOT / "results" / "extras" / "CCRuns.csv"
    if cc_path.exists():
        cc_coherence(pd.read_csv(cc_path))
    tomoc(runs)
