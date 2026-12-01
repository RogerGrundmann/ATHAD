#!/usr/bin/env python3
"""DRAFT, no model run: fixes 2 and 3 for SaturationAdjustment (ATHAD_PERID) against today, all without north-south smoothing. Offline: ../../ATHAD_PERID/python/
satfix_2026-12-01 (cells.cpp, cells.py, compare.py), from I1's states.    python3 perid_satfix_draft.py [../doc/perid_satfix_draft.png]   (in ATHAD/python)"""
import sys, os, io, contextlib, numpy as np
S = os.path.abspath("../../ATHAD_PERID/python/satfix_2026-12-01"); out = os.path.abspath(sys.argv[1] if len(sys.argv) > 1 else "../doc/perid_satfix_draft.png"); sys.argv = sys.argv[:1]; sys.path.insert(0, S)
with contextlib.redirect_stdout(io.StringIO()): from compare import run, model, zz
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
INK, MUTED, GRID = "#1f1f1f", "#6b6b6b", "#e6e6e6"; F = ((0, "today", "#c2410c", "-", "s"), (2, "fix 2", "#8a5cd1", "--", "o"), (3, "fix 3", "#257de0", "-.", "D"))
plt.rcParams.update({"font.size": 10, "axes.edgecolor": MUTED, "xtick.color": MUTED, "ytick.color": MUTED, "text.color": INK, "axes.labelcolor": INK})
lat = 90 - np.arange(181); q = slice(1, 180); HT = {15: "13.1", 16: "14.6", 17: "16.2"}; M = model(50); P = {f: run(f, 25, 0) for f, *_ in F}
fig, ax = plt.subplots(2, 3, figsize=(17.5, 11.4), dpi=110); ax = ax.ravel()
def bars(a, vals, labels, fmt, dy):                                     # vals: name -> list
    w = .2
    for b, (n, c) in enumerate((("MODEL I1", "#8c8c8c"),) + tuple((t, c) for _, t, c, *_ in F)):
        if n not in vals: continue
        xs = np.arange(len(labels)) + (b - 1.5) * w; a.bar(xs, vals[n], w - .02, color=c, label=n)
        for X, y in zip(xs, vals[n]): a.text(X, y + dy, fmt % y, ha="center", fontsize=8.4)
    a.set_xticks(range(len(labels))); a.set_xticklabels(labels)
a = ax[0]; z = slice(28, 37); a.plot(lat[z], M[2][15][z] * 1e3, color="#bdbdbd", lw=7, label="MODEL I1, iteration 50")
for f, t, c, ls, m in F: a.plot(lat[z], P[f][2][15][z] * 1e3, color=c, lw=2.2, ls=ls, marker=m, ms=5, label=t)
a.invert_xaxis(); a.set(xlabel="latitude [°N]", ylabel="ice at 13.1 km [0.001 g/kg]", ylim=(-.5, 14)); a.legend(frameon=False, fontsize=9.5, loc="upper right", ncol=2); a.set_title("1  OFFLINE, 25 calls from 0: 58° stays without ice", loc="left", fontsize=12)
a = ax[1]; bars(a, {"MODEL I1": [zz(M[2], l) for l in HT], **{t: [zz(P[f][2], l) for l in HT] for f, t, *_ in F}}, [h + " km" for h in HT.values()], "%.2f", .006)
a.set(ylabel="north-south ice zigzags (rms)", ylim=(0, .5)); a.legend(frameon=False, fontsize=9.5, ncol=2, loc="upper right"); a.set_title("2  OFFLINE, from 0: ice noise by height", loc="left", fontsize=12)
a = ax[2]; bars(a, {"MODEL I1": [M[2][l][q].mean() * 1e3 for l in HT], **{t: [P[f][2][l][q].mean() * 1e3 for l in HT] for f, t, *_ in F}}, [h + " km" for h in HT.values()], "%.1f", .04)
a.set(ylabel="mean ice, all rows [0.001 g/kg]", ylim=(0, 3.4)); a.legend(frameon=False, fontsize=9.5, ncol=2, loc="upper right"); a.set_title("3  OFFLINE, from 0: fix 3 loses most of the ice", loc="left", fontsize=12)
a = ax[3]; w = .25; L = ((0, 1, "from 0,\ncall 1"), (0, 25, "from 0,\ncall 25"), (50, 1, "from 50,\ncall 1"), (50, 25, "from 50,\ncall 25"))
for b, (f, t, c, *_) in enumerate(F):
    y = [int((run(f, n, it)[3][14:18, q] == 0).sum()) for it, n, _ in L]; xs = np.arange(4) + (b - 1) * w; a.bar(xs, y, w - .02, color=c, label=t)
    for X, v in zip(xs, y): a.text(X, v + 2, str(v), ha="center", fontsize=9)
a.set_xticks(range(4)); a.set_xticklabels([x[2] for x in L]); a.set(ylabel="cells not settled, of 716 (11.7-16.2 km)", ylim=(0, 205)); a.legend(frameon=False, fontsize=9.5, ncol=3, loc="upper left"); a.set_title("4  OFFLINE: does the loop settle? (20 passes)", loc="left", fontsize=12)
a = ax[4]; z = slice(54, 63); a.plot(lat[z], M[1][17][z] * 1e3, color="#bdbdbd", lw=7, label="MODEL I1, iteration 50")
for f, t, c, ls, m in F: a.plot(lat[z], P[f][1][17][z] * 1e3, color=c, lw=2.2, ls=ls, marker=m, ms=5, label=t)
a.invert_xaxis(); a.set(xlabel="latitude [°N]", ylabel="cloud at 16.2 km [0.001 g/kg]", ylim=(-.4, 12.5)); a.legend(frameon=False, fontsize=9.5, loc="upper left", ncol=2); a.set_title("5  OFFLINE, 25 calls from 0: the thin cloud", loc="left", fontsize=12)
a = ax[5]; a.axis("off"); a.text(0, 1, "What the comparison shows", fontsize=13, va="top")
pc = lambda f, l: 100 * (P[f][2][l][q].mean() / P[0][2][l][q].mean() - 1)
for i, (c, k, v) in enumerate(((INK, "Can it be trusted?", "Today's version follows I1 well for the first 50 iterations at\n13.1-16.2 km (grey = model). It misses almost all later\nchanges, and the changes at 18 km."),
        ("#8a5cd1", "Fix 2: return ice as ice", "+ Almost the same cloud, ice and vapour as today.\n+ Less ice noise at 13.1 km (%.2f to %.2f).\n- 58° still has no ice, and started from iteration 50\n  that noise is unchanged. About as many unsettled\n  cells as today (up to 0.049 g/kg of cloud + ice)." % (zz(P[0][2], 15), zz(P[2][2], 15))),
        ("#257de0", "Fix 3: one limit in both steps", "- Far more ice noise from 0, and %.0f to %.0f %% less ice.\n+ Settles wherever there is more than a trace (call 1).\n  Unsettled from 50: cells of at most 0.000002 g/kg." % (-pc(3, 17), -pc(3, 16))),
        (MUTED, "Neither is enough", "Both keep the split by temperature, and leave rows with\nand without ice next to each other. Water and heat are\nkept in every call by all three (one call: rounding; < 1e-4 K)."))):
    y = .93 - (0, .2, .49, .70)[i]; a.text(0, y, k, fontsize=11, fontweight="bold", color=c, va="top"); a.text(0, y - .043, v, fontsize=9.8, va="top", linespacing=1.22)
for a in ax[:5]:
    a.grid(True, color=GRID, lw=.6, axis="y" if a in (ax[1], ax[2], ax[3]) else "both"); a.set_axisbelow(True)
    for e in ("top", "right"): a.spines[e].set_visible(False)
fig.suptitle("DRAFT (no model run): fixes 2 and 3 for SaturationAdjustment, without north-south smoothing (ATHAD_PERID)", x=.008, ha="left", fontsize=16)
fig.text(.008, .01, "Offline copy of both steps (loop + clampAndFade) with the model's own water formulas, on I1's slice (k = 87). T and p fixed, no rain, wind, RK4 or smoothing. 25 calls = 50 iterations. Zigzags: 4th difference over the local value,\n"
         "cells above 0.001 g/kg, 8 rows at each pole left out. Grey = model run I1 at iteration 50. Fixes 2 and 3 are not in the model.", fontsize=9, color=MUTED)
fig.tight_layout(rect=(0, .05, 1, .97)); fig.savefig(out); print("wrote", out, "| fix 3 ice change [%] at 13.1 / 14.6 / 16.2 km:", ["%.0f" % pc(3, l) for l in HT], "fix 2:", ["%.0f" % pc(2, l) for l in HT])
