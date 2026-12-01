#!/usr/bin/env python3
"""RESULTS of fix 1 in ATHAD_PERID: MODEL RUNS W1 (python/nocmerid_2026-12-01, no vapour / cloud smoothing north-south) and I1 (noimerid_2026-12-01, also
no ice smoothing), 200 iterations; V1 where it is the reference.   python3 perid_noimerid_results.py [../doc/perid_noimerid_results.png]  (ATHAD/python)"""
import sys, io, os, re, contextlib, numpy as np
B = os.path.abspath("../../ATHAD_PERID/python/noimerid_2026-12-01"); out = os.path.abspath(sys.argv[1] if len(sys.argv) > 1 else "../doc/perid_noimerid_results.png")
sys.path.insert(0, B); sys.argv = sys.argv[:1]
with contextlib.redirect_stdout(io.StringIO()):
    from vert import D, IT, POLE, C
    from cmp import zh, zv, T
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
INK, MUTED, GRID, GW, BI, VV = "#1f1f1f", "#6b6b6b", "#e6e6e6", "#0f8a6d", "#257de0", "#8a5cd1"
plt.rcParams.update({"font.size": 10, "axes.edgecolor": MUTED, "xtick.color": MUTED, "ytick.color": MUTED, "text.color": INK, "axes.labelcolor": INK})
R = (("W1", GW, "D", "W1: ice smoothed"), ("I1", BI, "o", "I1: no ice smoothing")); lat = 90 - np.arange(181); rest = ~POLE
def snow(a):
    k = 0; o = {}
    for l in T[a].splitlines():
        m = re.search(r"ice-scheme call (\d+), j = (\d+)", l)
        if m: k = (int(m[1]), int(m[2])); continue
        if k and k[1] == 4 and "[rate probe] P_snow used [mm/d]" in l: o[2 * (k[0] - 1)] = float(l.split("[rate probe] ")[1][24:].split()[1])
    return o
fig, ax = plt.subplots(2, 3, figsize=(17.5, 11.2), dpi=110); ax = ax.ravel()
a = ax[0]
for n, c, m, t in R: a.plot(IT, [D[n, it]["cl"][15, 32] for it in IT], color=c, lw=2.4, marker=m, ms=7, mec="white", label=t)
a.axhline(.09, color=INK, lw=1.2, ls=":"); a.text(200, .0912, "limit for I1 at 200", ha="right", va="bottom", fontsize=9.3)
a.set(xlabel="iteration", ylabel="cloud at 58°N, 13.1 km [g/kg]", xticks=IT, ylim=(.05, .17)); a.legend(frameon=False, fontsize=9.5, loc="upper left"); a.set_title("1  The spike stops growing: limits met", loc="left", fontsize=12)
a = ax[1]; z = slice(1, 41)
for n, c, m, t in R:
    for it, ls in ((50, ":"), (200, "-")): a.plot(lat[z], D[n, it]["ice"][16][z], color=c, lw=2.2, ls=ls, label=f"{n}, iteration {it}")
a.axvline(86, color=MUTED, lw=1, ls="--"); a.text(86.3, .0074, "86°", fontsize=9.3); a.set(xlabel="latitude [°N]", ylabel="ice at 14.6 km [g/kg]", ylim=(0, .0095)); a.legend(frameon=False, fontsize=9.5, loc="upper left", ncol=2); a.set_title("2  Ice near the pole: limit met", loc="left", fontsize=12)
a = ax[2]
for n, c, m, t in R:
    s = snow(n); k = [x for x in sorted(s) if x >= 18]; a.plot(k, [s[x] for x in k], color=c, lw=2.4, marker=m, ms=5, mec="white", label=t)
s = snow("I1"); a.plot([48, 198], [1.1 * s[48]] * 2, color=INK, lw=1.2, ls=":", label="limit for I1: +10 % on iteration 48")
a.set(xlabel="iteration", ylabel="snow into 9.2 km at 86°N [mm/d]", ylim=(35, 75)); a.legend(frameon=False, fontsize=9.5, loc="upper left"); a.set_title("3  Snow: limit met (it feeds the rain rate)", loc="left", fontsize=12)
a = ax[3]
for k, n, ls in (("ice", "ice", "-"), ("cl", "cloud", "--")):
    for r, c, m, t in R: a.plot(IT[1:], [zh(D[r, it][k], rest, 1e-3) for it in IT[1:]], color=c, lw=2.2, ls=ls, marker=m, ms=6, mec="white", label=f"{r}, {n}")
for y, t in ((.05, "limit for I1's ice: NOT MET (0.053 at 150)"), (.02, "limit for I1's cloud: level met, growth NOT MET")): a.axhline(y, color=INK, lw=1.2, ls=":"); a.text(200, y - .0006, t, ha="right", va="top", fontsize=9.3)
a.set(xlabel="iteration (from 50)", ylabel="north-south zigzags, relative (rms)", xticks=IT[1:], ylim=(0, .075)); a.legend(frameon=False, fontsize=9.5, loc="upper left", ncol=2); a.set_title("4  North-south noise away from the poles", loc="left", fontsize=12)
a = ax[4]; z = slice(27, 40)
a.plot(lat[z], D["I1", 200]["ice"][15][z] * 1e3, color=BI, lw=2.3, marker="o", ms=5, label="I1, iteration 200"); a.plot(lat[z], D["I1", 50]["ice"][15][z] * 1e3, color=BI, lw=1.6, ls=":", label="I1, iteration 50"); a.plot(lat[z], D["W1", 200]["ice"][15][z] * 1e3, color=GW, lw=2.3, marker="D", ms=4, label="W1, iteration 200")
a.invert_xaxis(); a.set(xlabel="latitude [°N]", ylabel="ice at 13.1 km [0.001 g/kg]", ylim=(-.4, 12.5)); a.legend(frameon=False, fontsize=9.5, loc="upper right"); a.set_title("5  The ice: 57° and 59° have it, 58° does not", loc="left", fontsize=12)
a = ax[5]; x = np.arange(2); w = .25
for b, (n, c) in enumerate((("V1", VV), ("W1", GW), ("I1", BI))):
    y = [zv(D[n, 200][k], rest, 1e-3) for k in ("cl", "ice")]; xs = x + (b - 1) * w; a.bar(xs, y, w - .02, color=c, label=n)
    for X, q in zip(xs, y): a.text(X, q + .004, "%.3f" % q, ha="center", fontsize=9.3)
for i, y in enumerate((1.2 * zv(D["V1", 200]["cl"], rest, 1e-3), 1.2 * zv(D["W1", 200]["ice"], rest, 1e-3))): a.plot([i + .5 * w, i + 1.75 * w], [y] * 2, color=INK, lw=1.6, ls=":"); a.text(i + 1.8 * w, y, "limit\n%.3f" % y, va="center", fontsize=9)
a.set_xticks(x); a.set_xticklabels(["cloud (limit: V1 + 20 %)", "ice (limit: W1 + 20 %)"]); a.set(ylabel="vertical zigzags, relative (rms)", ylim=(0, .36), xlim=(-.5, 1.75)); a.legend(frameon=False, fontsize=9.5, loc="upper left", ncol=3); a.set_title("6  Vertical noise away from the poles, 200: BOTH NOT MET", loc="left", fontsize=12)
for a in ax:
    a.grid(True, color=GRID, lw=.6, axis="y" if a is ax[5] else "both"); a.set_axisbelow(True)
    for e in ("top", "right"): a.spines[e].set_visible(False)
fig.suptitle("RESULTS of fix 1: no north-south smoothing of the ice, ATHAD_PERID (200 iterations)", x=.008, ha="left", fontsize=16)
fig.text(.008, .012, "Model runs, 24 threads: option C, ATM_SAT_PHASE_AVAIL=1, ATM_RK_MOIST_BASE=1, ATM_RATE_SCALE off. V1: ATM_C_NO_MERID=1; W1: also ATM_CLOUD_NO_MERID=1; I1: also ATM_ICE_NO_MERID=1. Slice k = 87. No graupel in W1 or I1.\n"
         "Near the poles = 8 rows at each. Panel 4 starts at iteration 50 (at 0 the ice value is 0.30 in I1). Zigzags: 4th difference over the local value, cells above 0.001 g/kg. 200 iterations are about 2 min of horizontal transport: not a converged climate.", fontsize=9, color=MUTED)
fig.tight_layout(rect=(0, .05, 1, .97)); fig.savefig(out); print("wrote", out)
