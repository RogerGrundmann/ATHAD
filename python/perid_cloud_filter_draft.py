#!/usr/bin/env python3
"""DRAFT, no model run: option 3 (a limited higher-order filter) for the north-south smoothing of the CLOUD WATER in ATHAD_PERID. All curves are offline
arithmetic from perid_cloud_filter_calc.py (V1's own state at iteration 50), except the model curve of V1.

    python3 perid_cloud_filter_draft.py [../doc/perid_cloud_filter_draft.png]        (run in ATHAD/python)
"""
import sys, os, numpy as np
out = os.path.abspath(sys.argv[1] if len(sys.argv) > 1 else "../doc/perid_cloud_filter_draft.png"); sys.argv = sys.argv[:1]
import perid_cloud_filter_calc as K
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
INK, MUTED, GRID = "#1f1f1f", "#6b6b6b", "#e6e6e6"
S = (("today", "today's cloud smoothing", "#c2410c", "-"), ("none", "no cloud smoothing (W1, running)", "#8a5cd1", "-"), ("opt3", "option 3: higher-order, limited", "#257de0", "--"))
plt.rcParams.update({"font.size": 10, "axes.edgecolor": MUTED, "xtick.color": MUTED, "ytick.color": MUTED, "text.color": INK, "axes.labelcolor": INK})
lat = 90 - np.arange(181); r = slice(1, 180); L15 = 15
fig, ax = plt.subplots(2, 3, figsize=(17.5, 11.4), dpi=110); ax = ax.ravel()
a = ax[0]; n = 12; x = np.arange(n); q = np.array([1., 1, 1, 1, 1, 1, .1, .1, .1, .1, .1, .1]); g = np.diff(q)
F = np.zeros(n - 1); F[1:-1] = -(q[3:] - 3 * q[2:-1] + 3 * q[1:-2] - q[:-3]) / 16; R = q + (np.r_[F, 0] - np.r_[0, F]); Fl = np.where(F * g > 0, F, 0.); Fl = np.clip(Fl, -.25 * abs(g), .25 * abs(g)); Q = q + (np.r_[Fl, 0] - np.r_[0, Fl])
a.plot(x, q, color=INK, lw=2, ls="--", marker="o", ms=5, label="cloud edge before the pass"); a.plot(x, R, color="#b45309", lw=2, marker="^", ms=6, label="filter WITHOUT limiter: too high and too low"); a.plot(x, Q, color="#257de0", lw=2.2, marker="s", ms=5, label="option 3, WITH limiter: no new highs or lows")
a.set(xlabel="latitude row", ylabel="cloud (made-up numbers)", ylim=(-.12, 1.55), xticks=x); a.axhline(0, color=MUTED, lw=.8); a.legend(frameon=False, fontsize=9.3, loc="upper right"); a.set_title("1  SKETCH: one pass at a sharp edge (equal cells)", loc="left", fontsize=12)
m = K.col(K.C1) - K.col(K.C0); P = {k: K.rep(K.FN[k], 75) for k, *_ in S}; E = {k: K.col(P[k]) - K.col(K.C0) for k in P}
a = ax[1]; a.plot(lat[r], m[r], color="#bdbdbd", lw=6, label="MODEL run V1")
for k, t, c, ls in S: a.plot(lat[r], E[k][r], color=c, lw=2.2, ls=ls, label=t)
a.set(xlabel="latitude [°N]", ylabel="change of the cloud column [mm]"); a.legend(frameon=False, fontsize=9.3, loc="upper center"); a.set_title("2  OFFLINE: cloud change, iteration 50 to 200", loc="left", fontsize=12)
a = ax[2]; z = slice(140, 158); a.plot(lat[z], K.C0[L15][z], color="#bdbdbd", lw=6, label="start: V1, iteration 50")
for k, t, c, ls in S: a.plot(lat[z], P[k][L15][z], color=c, lw=2.2, ls=ls, marker="o", ms=3.5, label=t)
a.set(xlabel="latitude [°N] (negative = south)", ylabel="cloud water [g/kg]"); a.legend(frameon=False, fontsize=9.3, loc="upper left"); a.set_title(f"3  OFFLINE: the sharpest edge ({K.Z[15]:.1f} km)", loc="left", fontsize=12); a.margins(y=.35)
a = ax[3]; grp = [(5, 5, K.MID, "70°S-70°N\n2.9 km"), (5, 5, K.POL, "82-88° N, S\n2.9 km"), (5, 12, K.POL, "82-88° N, S\n9.2 km"), (20, 12, K.POL, "82-88° N, S\n9.2 km\n20 passes")]
for b, (k, t, c, ls) in enumerate(S):
    v = [K.left(K.FN[k], p, L, rr) for p, L, rr, _ in grp]; xs = np.arange(4) + (b - 1) * .26; a.bar(xs, v, .24, color=c, label={"today": "today", "none": "none", "opt3": "option 3"}[k])
    for X, y in zip(xs, v): a.text(X, y + 1.5, "%.0f" % y, ha="center", fontsize=9)
a.set_xticks(range(4)); a.set_xticklabels([(s if "20" in s else s + "\n5 passes") for *_, s in grp], fontsize=9); a.set(ylabel="left of a 1 % zigzag [%]", ylim=(0, 125)); a.legend(frameon=False, fontsize=9.3, ncol=3, loc="upper center", columnspacing=1.1); a.set_title("4  OFFLINE: a zigzag added to the cloud", loc="left", fontsize=12)
a = ax[4]; raw = K.rep(K.opt3raw, 75); lo = [K.rep(K.FN[k], 75)[1:, 1:180].min() * 1e3 for k in ("today", "none", "opt3")] + [raw[1:, 1:180].min() * 1e3]
a.bar(range(4), lo, .6, color=["#c2410c", "#8a5cd1", "#257de0", "#b45309"]); a.axhline(0, color=INK, lw=1)
for X, y in enumerate(lo): a.text(X, y - .0012 if y < -1e-9 else .0008, "%.3f" % y if y < -1e-9 else "0", ha="center", va="top" if y < -1e-9 else "bottom", fontsize=10)
a.set_xticks(range(4)); a.set_xticklabels(["today", "none", "option 3", "option 3\nWITHOUT limiter"]); a.set(ylabel="lowest cloud after 75 passes [0.001 g/kg]", ylim=(min(lo) * 1.2, .008)); a.set_title("5  OFFLINE: without the limiter, cloud falls below 0", loc="left", fontsize=12)
a = ax[5]; a.axis("off"); a.text(0, 1, "Option 3 for the cloud", fontsize=13, va="top")
for i, (c, k, v) in enumerate((("#257de0", "The rule, between two rows", "F = -1/16 min(W) x third difference of the cloud,\nonly from more to less cloud, at most today's flux.\nW = cos(latitude) x air mass; the pole rows take no part."),
        ("#0f8a6d", "For", "Broad patterns hardly change: at most %.2f mm in 75 passes\n(today: %.2f mm). Water is kept to rounding, cloud stays\nat or above 0, and the first pass makes no new highs or lows.\nNo saturation value needed." % (np.abs(E["opt3"][1:180]).max(), np.abs(E["today"][1:180]).max())),
        ("#c2410c", "Against", "Weaker near the poles: 19-20 % of the zigzag stays at 9.2 km,\neven after 20 passes. The faces next to a pole are not\nfiltered. Edges can still soften (panel 3)."),
        (INK, "Not shown", "Condensation, rain, wind and RK4, so also whether noise\ngrows in the model. Nothing here is in the model."))):
    y = .92 - (0, .205, .46, .675)[i]; a.text(0, y, k, fontsize=11, fontweight="bold", color=c, va="top"); a.text(0, y - .045, v, fontsize=10, va="top", linespacing=1.25)
for a in ax[:5]:
    a.grid(True, color=GRID, lw=.6, axis="y" if a in (ax[3], ax[4]) else "both"); a.set_axisbelow(True)
    for e in ("top", "right"): a.spines[e].set_visible(False)
fig.suptitle("DRAFT (no model run): option 3 for the north-south smoothing of the cloud water, ATHAD_PERID", x=.008, ha="left", fontsize=16)
fig.text(.008, .01, "Panels 2-5: offline arithmetic from V1's OWN saved state at iteration 50 (slice k = 87; V1 = no vapour smoothing, today's cloud smoothing). Panels 2, 3 and 5: 75 passes of the cloud smoothing alone (iteration 50 to 200);\n"
         "only the grey curve in panel 2 is a model result (grey in panel 3: the saved start). Panel 4: ±1 % added to the cloud from row to row, passes only. Panel 1: made-up numbers. No other process is included.", fontsize=9, color=MUTED)
fig.tight_layout(rect=(0, .05, 1, .97)); fig.savefig(out); print("wrote", out, "| sketch raw min/max %.3f %.3f limited %.3f %.3f | lowest" % (R.min(), R.max(), Q.min(), Q.max()), lo)
