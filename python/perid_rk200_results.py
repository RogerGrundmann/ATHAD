#!/usr/bin/env python3
"""RESULTS of the 200-iteration pair in ATHAD_PERID: MODEL RUNS P0 (ATM_RK_MOIST_BASE=0) and P1 (=1), ../../ATHAD_PERID/python/rk200_2026-12-01,
option C + ATM_SAT_PHASE_AVAIL=1, and the OFFLINE test of the cause (offline.py there: only the meridional pass + condensation).

    python3 perid_rk200_results.py [../doc/perid_rk200_results.png]        (run in ATHAD/python, after offline.py)
"""
import sys, io, os, contextlib, numpy as np
B = os.path.abspath("../../ATHAD_PERID/python/rk200_2026-12-01"); out = os.path.abspath(sys.argv[1] if len(sys.argv) > 1 else "../doc/perid_rk200_results.png")
sys.path.insert(0, B); sys.argv = sys.argv[:1]
with contextlib.redirect_stdout(io.StringIO()): from cmp import D, IT, h4, T, zv
import re, matplotlib.pyplot as plt
F = np.load(B + "/offline.npz"); j = F["j"]; lat = 90 - j; INK, MUTED, GRID, RED, GRN, BLUE = "#1f1f1f", "#6b6b6b", "#e6e6e6", "#c2410c", "#0f8a6d", "#257de0"
plt.rcParams.update({"font.size": 10, "axes.edgecolor": MUTED, "xtick.color": MUTED, "ytick.color": MUTED, "text.color": INK, "axes.labelcolor": INK})
def colm(a, it):
    d = D[a, it]; p = d["p"] * 1e5; return ((p[1:19] - p[2:20]) / 9.8066 * d["cl"][1:19] * 1e-3).sum(0)[1:180]
rest = np.array([min(k, 180 - k) >= 8 for k in range(181)])
def thick(a, it):
    x = D[a, it]["cl"]; h = h4(x, 0)[:17][:, rest]; y = x[2:-2][:17][:, rest]; return np.sqrt(np.nanmean(np.where(y > .01, h / np.maximum(y, .01), np.nan) ** 2))
fig, ax = plt.subplots(2, 3, figsize=(17.5, 11.2), dpi=110); ax = ax.ravel()
a = ax[0]
for it, c in zip(IT, ("#1f1f1f", "#a9d8c9", "#62b59c", "#248a6f", "#07523f")): a.plot(lat, colm("P1", it), color=c, lw=2.2, ls="--" if it == 0 else "-", label=f"iteration {it}")
a.plot(lat, colm("P0", 200), color=RED, lw=1.6, ls=":", label="fix off, iteration 200"); a.set(xlabel="latitude [°N]", ylabel="cloud water in the column, levels 1-18 [mm]"); a.legend(frameon=False, fontsize=9.3, loc="lower center")
a.set_title("1  MODEL, fix on: cloud builds up at the poles", loc="left", fontsize=12)
a = ax[1]; a.plot(lat, F["model"], color=GRN, lw=5, alpha=.45, label="model (P1)"); a.plot(lat, F["off"], color=INK, lw=1.6, ls="--", label="offline: only the meridional smoothing\nand condensation")
a.set(xlabel="latitude [°N]", ylabel="change of the cloud column [mm]"); a.axhline(0, color=MUTED, lw=.8); a.legend(frameon=False, fontsize=9.5, loc="upper center"); a.set_title("2  The cause: iteration 50 to 200", loc="left", fontsize=12)
a = ax[2]
for n, c, m in (("P0", RED, "s"), ("P1", GRN, "o")):
    lab = "fix off" if n == "P0" else "fix on"
    a.plot(IT, [zv(D[n, it]["cl"], rest, 1e-3) for it in IT], color=c, ls=":", lw=1.8, marker=m, ms=6, mfc="white", label=f"{lab}: cloud, all cells above 0.001 g/kg")
    a.plot(IT, [thick(n, it) for it in IT], color=c, lw=2.2, marker=m, ms=6, mec="white", label=f"{lab}: cloud, cells above 0.01 g/kg")
a.set(xlabel="iteration", ylabel="vertical zigzags, relative (rms)", xticks=IT, ylim=(0, .42)); a.legend(frameon=False, fontsize=9, loc="upper left"); a.set_title("3  Cloud noise away from the poles", loc="left", fontsize=12)
a = ax[3]
for n, c, m, lab in (("P0", RED, "s", "fix off"), ("P1", GRN, "o", "fix on")):
    for msk, ls, w in ((rest, "-", "away from the poles"), (~rest, "--", "8 rows at each pole")): a.plot(IT, [zv(D[n, it]["q"], msk, 1e-7) for it in IT], color=c, ls=ls, lw=2, marker=m, ms=5.5, mec="white", label=f"{lab}, {w}")
a.set(xlabel="iteration", ylabel="vertical zigzags, relative (rms)", xticks=IT, ylim=(.05, .068)); a.legend(frameon=False, fontsize=9.2, loc="upper right", ncol=2); a.set_title("4  Vapour noise (note the narrow scale)", loc="left", fontsize=12)
a = ax[4]
for n, c, m, lab in (("P0", RED, "s", "fix off"), ("P1", GRN, "o", "fix on")): a.plot(IT, [abs(D[n, it]["Sr"][:, ~rest]).max() for it in IT], color=c, lw=2.2, marker=m, ms=6, mec="white", label=f"{lab}: near the poles"); a.plot(IT, [abs(D[n, it]["Sr"][:, rest]).max() for it in IT], color=c, lw=1.6, ls="--", marker=m, ms=5, mfc="white", label=f"{lab}: away from them")
a.set(xlabel="iteration", ylabel="largest rain rate S_r [g/(kg s)], cap 1", xticks=IT, ylim=(0, .062)); a.legend(frameon=False, fontsize=9.2, loc="upper left", ncol=2); a.set_title("5  Rain rates", loc="left", fontsize=12)
a = ax[5]; a.axis("off"); a.text(0, 1, "What the pair shows", fontsize=13, va="top")
for i, (c, k, v) in enumerate(((RED, "Problem: the poles (1, 2)", "The meridional smoothing carries vapour to the colder poles,\nwhere it condenses; RK4 keeps that cloud. 86° N: 121 -> 177 mm.\nIt acts like a diffusivity of about 2.6e9 m2/s (estimate)."),
        (RED, "Graupel falls at the pole", "Fix on only: none at iteration 100, falling by 150 and still\ngrowing at 200 (up to 92 mm/d). None reaches the ground\nin the slice. Fix off: none."),
        (RED, "Noise is mixed (3, 4)", "Vapour: not growing. Cloud: 0.026-0.030 above 0.01 g/kg, but it\nrises to 0.27 if cloud of 0.001-0.01 g/kg is included. Ice away\nfrom the poles: 0.35 -> 0.46 (iteration 50 to 200)."),
        (GRN, "The water total is steady", "Air levels: -0.006 % over iterations 2-200 (fix on)."), (BLUE, "Condensation per call has levelled off", "0.0047 % of the water. The air at 18 km still dries slowly\n(0.997 -> 0.978 of saturation)."))):
    y = .9 - .187 * i; a.text(0, y, k, fontsize=11, fontweight="bold", color=c, va="top"); a.text(0, y - .045, v, fontsize=10, va="top")
for a in ax[:5]:
    a.grid(True, color=GRID, lw=.6); a.set_axisbelow(True)
    for e in ("top", "right"): a.spines[e].set_visible(False)
fig.suptitle("RESULTS: the 200-iteration pair in ATHAD_PERID, RK4 fix off (P0) and on (P1)", x=.008, ha="left", fontsize=16)
fig.text(.008, .01, "Model runs P0 and P1: 24 threads, the same settings apart from ATM_RK_MOIST_BASE: smoothing option C with the conserving meridional pass, ATM_SAT_PHASE_AVAIL=1, ATM_RATE_SCALE off. Zonal slice k = 87, no ground row. Panel 2: OFFLINE arithmetic\n"
         "from P1's saved state at iteration 50 (75 moist calls, fixed pressure and saturation, ice left out), not a model run. Zigzags: 4th difference over the local value, levels 2-18. 200 iterations are about 2 min of horizontal transport: not a converged climate.", fontsize=9, color=MUTED)
fig.tight_layout(rect=(0, .05, 1, .97)); fig.savefig(out); print("wrote", out)
