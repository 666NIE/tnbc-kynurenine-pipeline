# 41_figure8_final.py — Figure 8, fully regenerated from current R outputs.
# Run after scripts 47, 30, 36, 40 and 48: python3 R/41_figure8_final.py
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

RESULTS = Path("results")
FIGURES = Path("figures")
FIGURES.mkdir(parents=True, exist_ok=True)
VERSION = "CD8A_CD8B_IDO1_z_within_TNBC_v1"


def read_current(filename):
    d = pd.read_csv(RESULTS / filename)
    if "profile_definition" not in d.columns:
        raise RuntimeError(f"{filename}: old output; profile_definition is missing. Rerun its R source script.")
    if d.profile_definition.isna().any() or not d.profile_definition.astype(str).eq(VERSION).all():
        raise RuntimeError(f"{filename}: stale or mixed profile definition. Rerun its R source script.")
    return d


def as_bool(s):
    if pd.api.types.is_bool_dtype(s):
        return s.astype("boolean")
    return s.map({True: True, False: False, "TRUE": True, "FALSE": False,
                  "True": True, "False": False, 1: True, 0: False}).astype("boolean")


def fmt_p(p):
    if pd.isna(p):
        return "NA"
    return "< 0.001" if p < 0.001 else f"= {p:.3f}".rstrip("0").rstrip(".")


def summary_value(d, test):
    hit = d.loc[d.test.astype(str) == test, "value"]
    if len(hit) != 1:
        raise RuntimeError(f"Summary field {test} is missing or non-unique.")
    return float(hit.iloc[0])


def km_curve(t, e):
    t, e = np.asarray(t, dtype=float), np.asarray(e, dtype=int)
    ok = np.isfinite(t) & np.isfinite(e) & (t > 0)
    t, e = t[ok], e[ok]
    if len(t) == 0:
        raise RuntimeError("Empty KM group.")
    order = np.argsort(t)
    t, e = t[order], e[order]
    event_times = np.unique(t[e == 1])
    survival = 1.0
    pt, ps, cx, cy = [0.0], [1.0], [], []
    for tt in event_times:
        at_risk = (t >= tt).sum()
        deaths = ((t == tt) & (e == 1)).sum()
        survival *= (1 - deaths / at_risk)
        pt += [tt, tt]
        ps += [ps[-1], survival]
        for tc in t[(t == tt) & (e == 0)]:
            cx.append(tc)
            cy.append(survival)
    pt.append(t.max() + 0.01)
    ps.append(survival)
    return pt, ps, cx, cy


# ---------- Load and audit current outputs ----------
tcga = read_current("47_tcga_profile_perpatient.csv")
met_prev = read_current("48_metabric_profile_prevalence.csv")
g53 = read_current("36_gse21653_perpatient.csv")
g53_prev = read_current("36_gse21653_profile_prevalence.csv")
g53_sum = read_current("36_gse21653_decomposition_summary.csv")
ispy = read_current("30_ispY2_annot_scores.csv")
ispy_prev = read_current("30_ispY2_profile_prevalence.csv")
ispy_sum = pd.read_csv(RESULTS / "30_icb_validation_summary.csv")
g66 = read_current("40_gse25066_trap_assignment.csv")
g66_prev = read_current("40_gse25066_profile_prevalence.csv")
g66_sum = pd.read_csv(RESULTS / "40_gse25066_summary.csv")
for frame in [tcga, g53, ispy, g66]:
    frame["profile"] = as_bool(frame["profile"])

# ---------- Panel A: all-TNBC profile prevalence ----------
prev_rows = []
for name, d in [("TCGA", tcga), ("GSE21653", g53), ("I-SPY2", ispy), ("GSE25066", g66)]:
    prev_rows.append((name, int(d.profile.notna().sum()), int(d.profile.sum()),
                      100 * float(d.profile.mean())))
met_row = met_prev.iloc[0]
prev_rows.insert(1, ("METABRIC", int(met_row.n_tnbc), int(met_row.profile_n), float(met_row.profile_pct)))
# Replace denominators for non-TCGA cohorts with the explicit all-TNBC prevalence outputs.
for idx, prev in [(2, g53_prev.iloc[0]), (3, ispy_prev.iloc[0]), (4, g66_prev.iloc[0])]:
    prev_rows[idx] = (prev_rows[idx][0], int(prev.n_tnbc), int(prev.profile_n), float(prev.profile_pct))

# ---------- Panel B: GSE21653 DFS ----------
b_trap = g53.loc[g53.profile == True]
b_other = g53.loc[g53.profile == False]
tr_trap, tr_oth = km_curve(b_trap.t, b_trap.e), km_curve(b_other.t, b_other.e)
b_sum = g53_sum.loc[g53_sum.test == "trap"].iloc[0]

# ---------- Panel C: GSE25066 pCR and DRFS ----------
c_pcr = g66.loc[g66.pcr.isin(["pCR", "RD"]) & g66.profile.notna()].copy()
c_pos = c_pcr.loc[c_pcr.profile == True]
c_neg = c_pcr.loc[c_pcr.profile == False]
c_rates = [100 * (c_pos.pcr == "pCR").mean(), 100 * (c_neg.pcr == "pCR").mean()]
c_counts = [(int((c_pos.pcr == "pCR").sum()), len(c_pos)),
            (int((c_neg.pcr == "pCR").sum()), len(c_neg))]
c_drfs = g66.loc[g66.drfs_time.notna() & g66.drfs_event.notna() & (g66.drfs_time > 0) & g66.profile.notna()]
c_tr = km_curve(c_drfs.loc[c_drfs.profile == True, "drfs_time"], c_drfs.loc[c_drfs.profile == True, "drfs_event"])
c_ot = km_curve(c_drfs.loc[c_drfs.profile == False, "drfs_time"], c_drfs.loc[c_drfs.profile == False, "drfs_event"])

# ---------- Panel D: I-SPY2 exploratory within-arm pCR ----------
ispy["tnbc"] = as_bool(ispy["tnbc"])
d_pem = ispy.loc[(ispy.tnbc == True) & (ispy.arm == "Paclitaxel + Pembrolizumab") & ispy.pcr.notna() & ispy.profile.notna()]
d_ctl = ispy.loc[(ispy.tnbc == True) & (ispy.arm == "Paclitaxel") & ispy.pcr.notna() & ispy.profile.notna()]
arm_data = [d_pem.loc[d_pem.profile == True], d_pem.loc[d_pem.profile == False],
            d_ctl.loc[d_ctl.profile == True], d_ctl.loc[d_ctl.profile == False]]
d_rates = [100 * (x.pcr == 1).mean() if len(x) else np.nan for x in arm_data]
d_counts = [(int((x.pcr == 1).sum()), len(x)) for x in arm_data]
interaction_p = summary_value(ispy_sum, "interaction_p")

# ---------- Draw ----------
fig = plt.figure(figsize=(14, 10.5))
gs = fig.add_gridspec(2, 2, hspace=0.42, wspace=0.28)
title_style = dict(loc="left", fontsize=11.5, fontweight="bold")

axA = fig.add_subplot(gs[0, 0])
labels = [f"{name}\n(n={n})" for name, n, _, _ in prev_rows]
pcts = [x[3] for x in prev_rows]
axA.bar(range(len(prev_rows)), pcts, color=["#4C72B0", "#4C72B0", "#55A868", "#DD8452", "#C44E52"])
for i, (_, _, npos, pct) in enumerate(prev_rows):
    axA.text(i, pct + 0.8, f"{pct:.1f}%\n({npos})", ha="center", fontsize=8.5, fontweight="bold")
axA.set_xticks(range(len(prev_rows)))
axA.set_xticklabels(labels, fontsize=8.5)
axA.set_ylabel("CD8-low/IDO1-low profile (%)")
axA.set_ylim(0, max(45, max(pcts) + 12))
axA.set_title("A  Profile prevalence across five cohorts", **title_style)

axB = fig.add_subplot(gs[0, 1])
axB.plot(*tr_trap[:2], drawstyle="steps-post", color="#E41A1C", lw=1.8,
         label=f"CD8-low/IDO1-low (n={len(b_trap)})")
axB.plot(*tr_oth[:2], drawstyle="steps-post", color="#377EB8", lw=1.8, label=f"Others (n={len(b_other)})")
axB.plot(tr_trap[2], tr_trap[3], "|", color="#E41A1C", ms=8, mew=1.2)
axB.plot(tr_oth[2], tr_oth[3], "|", color="#377EB8", ms=8, mew=1.2)
axB.set_xlim(-0.02 * g53.t.max(), 1.06 * g53.t.max())
axB.set_ylim(-0.035, 1.06)
axB.set_title("B  GSE21653: disease-free survival", **title_style)
axB.set_xlabel("Time (years)")
axB.set_ylabel("DFS probability")
axB.grid(True, alpha=0.3)
axB.legend(fontsize=9, loc="lower left")
axB.text(0.97, 0.62,
         f"log-rank p {fmt_p(float(b_sum.logrank_p))}\n"
         f"HR {float(b_sum.HR):.2f} (95% CI {float(b_sum.HR_lo):.2f}–{float(b_sum.HR_hi):.2f})\n"
         f"n = {int(b_sum.n)}, {int(b_sum.events)} events",
         transform=axB.transAxes, ha="right", fontsize=8.7,
         bbox=dict(boxstyle="round", fc="white", ec="grey", alpha=0.9))

axC1 = fig.add_subplot(gs[1, 0])
axC1.bar([0, 1], c_rates, color=["#E41A1C", "#377EB8"], width=0.55)
for i, (rate, (num, den)) in enumerate(zip(c_rates, c_counts)):
    axC1.text(i, rate + 2, f"{rate:.1f}%\n({num}/{den})", ha="center", fontsize=9)
axC1.set_xticks([0, 1])
axC1.set_xticklabels(["CD8-low/IDO1-low", "Others"], fontsize=9.5)
axC1.set_ylabel("pCR rate (%)")
axC1.set_ylim(0, 80)
axC1.set_title("C  GSE25066 (neoadjuvant chemotherapy): pCR", **title_style)
axC1.text(0.02, 0.96, f"Fisher's p {fmt_p(summary_value(g66_sum, 'pCR_fisher'))}",
          transform=axC1.transAxes, va="top", fontsize=9, style="italic")

axC2 = axC1.inset_axes([0.43, 0.53, 0.53, 0.40])
axC2.plot(*c_tr[:2], drawstyle="steps-post", color="#E41A1C", lw=1.4, label="CD8-low/IDO1-low")
axC2.plot(*c_ot[:2], drawstyle="steps-post", color="#377EB8", lw=1.4, label="Others")
axC2.plot(c_tr[2], c_tr[3], "|", color="#E41A1C", ms=5, mew=1)
axC2.plot(c_ot[2], c_ot[3], "|", color="#377EB8", ms=5, mew=1)
axC2.set_title(f"DRFS (n = {len(c_drfs)})", fontsize=9, fontweight="bold")
axC2.set_ylim(-0.05, 1.08)
axC2.set_xlim(-0.02 * c_drfs.drfs_time.max(), 1.06 * c_drfs.drfs_time.max())
axC2.tick_params(labelsize=7)
axC2.set_xlabel("Years", fontsize=8)
axC2.set_ylabel("DRFS", fontsize=8)
axC2.grid(True, alpha=0.25)
axC2.legend(fontsize=6.5, loc="lower left")
axC2.text(0.97, 0.63,
          f"p {fmt_p(summary_value(g66_sum, 'DRFS_logrank'))}\n"
          f"HR {summary_value(g66_sum, 'DRFS_HR'):.2f} "
          f"({summary_value(g66_sum, 'DRFS_HR_lo'):.2f}–{summary_value(g66_sum, 'DRFS_HR_hi'):.2f})",
          transform=axC2.transAxes, ha="right", fontsize=7.2,
          bbox=dict(boxstyle="round", fc="white", ec="grey", alpha=0.9))

axD = fig.add_subplot(gs[1, 1])
x = [0, 1, 3, 4]
axD.bar(x, d_rates, color=["#E41A1C", "#377EB8", "#E41A1C", "#377EB8"], width=0.6)
for xx, rate, (num, den) in zip(x, d_rates, d_counts):
    axD.text(xx, rate + 2.2, f"{rate:.1f}%\n({num}/{den})", ha="center", fontsize=8.5)
axD.set_xticks([0.5, 3.5])
axD.set_xticklabels([f"Pembrolizumab arm\n(n = {len(d_pem)} TNBC)",
                     f"Paclitaxel control arm\n(n = {len(d_ctl)} TNBC)"], fontsize=9)
axD.set_ylabel("pCR rate (%)")
axD.set_ylim(0, max(90, np.nanmax(d_rates) + 18))
axD.set_title("D  I-SPY2: exploratory pCR association by arm", **title_style)
axD.text(0.5, 0.78, f"within-arm Fisher p {fmt_p(summary_value(ispy_sum, 'fisher_profile_pcr'))}",
         transform=axD.transAxes, ha="center", fontsize=8.5)
axD.text(0.5, 0.68, f"profile × treatment interaction p {fmt_p(interaction_p)}",
         transform=axD.transAxes, ha="center", fontsize=8.5, style="italic")

fig.suptitle("Locked profile: CD8A/CD8B and IDO1 z-standardized within each cohort's TNBC samples",
             fontsize=10, y=0.995)
fig.savefig(FIGURES / "Figure8.pdf", bbox_inches="tight")
fig.savefig(FIGURES / "Figure8.png", dpi=300, bbox_inches="tight")
audit = pd.DataFrame(prev_rows, columns=["cohort", "n_tnbc", "profile_n", "profile_pct"])
audit["profile_definition"] = VERSION
audit.to_csv(RESULTS / "41_figure8_prevalence_audit.csv", index=False)
print("done -> figures/Figure8.pdf and figures/Figure8.png; all values came from current outputs")
