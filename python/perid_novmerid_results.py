#!/usr/bin/env python3
"""RESULTS of option 1 in ATHAD_PERID: MODEL RUNS P1 (../../ATHAD_PERID/python/rk200_2026-12-01) and V1 (novmerid_2026-12-01, = P1 + ATM_C_NO_MERID=1),
and the OFFLINE check of what is left in V1 (novmerid_2026-12-01/offline.py).   python3 perid_novmerid_results.py [../doc/perid_novmerid_results.png]
(run in ATHAD/python, after offline.py)"""
import sys, io, os, re, contextlib, numpy as np
B = os.path.abspath("../../ATHAD_PERID/python/novmerid_2026-12-01"); out = os.path.abspath(sys.argv[1] if len(sys.argv) > 1 else "../doc/perid_novmerid_results.png")
sys.path.insert(0, B); sys.argv = sys.argv[:1]
with contextlib.redirect_stdout(io.StringIO()): from cmp import D, IT, T, POLE, zv, zh
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
F = np.load(B + "/offline.npz"); lat = 90 - np.arange(181); r = slice(1, 180); INK, MUTED, GRID = "#1f1f1f", "#6b6b6b", "#e6e6e6"
R = (("P1", "with vapour smoothing (P1)", "#c2410c", "s"), ("V1", "option 1: without it (V1)", "#8a5cd1", "o"))
plt.rcParams.update({"font.size": 10, "axes.edgecolor": MUTED, "xtick.color": MUTED, "ytick.color": MUTED, "text.color": INK, "axes.labelcolor": INK})
def col(a, it):
    d = D[a, it]; p = d["p"] * 1e5; return ((p[1:19] - p[2:20]) / 9.8066 * d["cl"][1:19] * 1e-3).sum(0)
fig, ax = plt.subplots(2, 3, figsize=(17.5, 11.2), dpi=110); ax = ax.ravel()
a = ax[0]; a.plot(lat[r], col("P1", 0)[r], color=INK, lw=1.8, ls="--", label="iteration 0 (both almost equal)")
for n, t, c, m in R: a.plot(lat[r], col(n, 50)[r], color=c, lw=1.6, ls=":", label=t + ", it 50"); a.plot(lat[r], col(n, 200)[r], color=c, lw=2.4, label=t + ", it 200")
a.set(xlabel="latitude [°N]", ylabel="cloud water in the column, levels 1-18 [mm]", ylim=(110, 222)); a.legend(frameon=False, fontsize=9.2, loc="upper center"); a.set_title("1  MODEL: far less polar build-up, but still growing", loc="left", fontsize=12)
a = ax[1]; a.plot(lat[r], F["mod"][r], color="#8a5cd1", lw=5.5, alpha=.45, label="model (V1)"); a.plot(lat[r], F["off"][r], color=INK, lw=1.7, ls="--", label="offline: only today's CLOUD smoothing,\nfrom V1's own state at iteration 50")
a.axhline(0, color=MUTED, lw=.8); a.set(xlabel="latitude [°N]", ylabel="change of the cloud column [mm]"); a.legend(frameon=False, fontsize=9.5, loc="upper center"); a.set_title("2  What is left in V1, iteration 50 to 200", loc="left", fontsize=12)
a = ax[2]
for n, t, c, m in R: a.plot(IT, [abs(D[n, it]["Sr"][:, POLE]).max() for it in IT], color=c, lw=2.3, marker=m, ms=6.5, mec="white", label=t)
s50 = abs(D["V1", 50]["Sr"][:, POLE]).max(); a.plot([50, 200], [1.1 * s50] * 2, color=INK, lw=1.3, ls="--", label="limit for V1 at 200: +10 % on iteration 50")
a.set(xlabel="iteration", ylabel="largest rain rate S_r [g/(kg s)], cap 1", xticks=IT, ylim=(0, .06)); a.legend(frameon=False, fontsize=9.3, loc="upper left"); a.set_title("3  Rain rate near the poles: LIMIT NOT MET", loc="left", fontsize=12)
a = ax[3]
for n, t, c, m in R:
    for msk, ls, w in ((POLE, "-", "near the poles"), (~POLE, "--", "elsewhere")): a.plot(IT, [zh(D[n, it]["q"], msk, 1e-7) for it in IT], color=c, lw=2, ls=ls, marker=m, ms=5.5, mec="white", label=f"{n}, {w}")
a.axhline(.005, color=INK, lw=1.3, ls=":"); a.text(200, .00506, "limit 0.005", ha="right", va="bottom", fontsize=9.3)
a.set(xlabel="iteration", ylabel="north-south zigzags, relative (rms)", xticks=IT, ylim=(0, .0062)); a.legend(frameon=False, fontsize=9.3, ncol=2, loc="upper center", bbox_to_anchor=(.5, .8)); a.set_title("4  Vapour noise, north-south (levels 1-18)", loc="left", fontsize=12)
a = ax[4]
for n, t, c, m in R:
    for msk, ls, w in ((POLE, "-", "near the poles"), (~POLE, "--", "elsewhere")): a.plot(IT, [zv(D[n, it]["ice"], msk, 1e-3) for it in IT], color=c, lw=2, ls=ls, marker=m, ms=5.5, mec="white", label=f"{n}, {w}")
a.set(xlabel="iteration", ylabel="vertical zigzags, relative (rms)", xticks=IT, ylim=(0, 1.4)); a.legend(frameon=False, fontsize=9.3, ncol=2, loc="upper left"); a.set_title("5  Ice noise, vertical (no limit was set): V1 GROWS at the poles", loc="left", fontsize=12)
a = ax[5]
for n, t, c, m in R:
    E = {}; k = None
    for l in T[n].splitlines():
        q = re.search(r"\[cloud probe\] iter (\d+) level (\d+)", l)
        if q: k = (int(q[1]), int(q[2])); continue
        if k and k[1] == 18 and "[cloud probe] densities " in l: E[k[0]] = float(l.split("|")[1].split()[4])
    xs = sorted(E); a.plot(xs, [E[x] for x in xs], color=c, lw=2.3, marker=m, ms=5, mec="white", label=t)
a.axhline(1, color=MUTED, lw=.8); a.set(xlabel="iteration", ylabel="vapour / saturation", ylim=(.975, 1.003)); a.legend(frameon=False, fontsize=9.5, loc="lower left"); a.set_title("6  18 km, equator: the drying stops", loc="left", fontsize=12)
for a in ax:
    a.grid(True, color=GRID, lw=.6); a.set_axisbelow(True)
    for e in ("top", "right"): a.spines[e].set_visible(False)
g = {n: sum(float(x) > 0 for x in re.findall(r"P_graupel mean = \S+ mm/a +max = (\S+) mm/a", T[n])) for n in ("P1", "V1")}
fig.suptitle("RESULTS: option 1, no north-south smoothing of the vapour, ATHAD_PERID (200 iterations)", x=.008, ha="left", fontsize=16)
fig.text(.008, .012, f"Model runs P1 and V1: 24 threads, the same settings apart from ATM_C_NO_MERID (V1: 1): option C, ATM_SAT_PHASE_AVAIL=1, ATM_RK_MOIST_BASE=1, ATM_RATE_SCALE off. Slice k = 87; near the poles = 8 rows at each. Iterations with\n"
         f"falling graupel anywhere: P1 {g['P1']}, V1 {g['V1']} of 201 printed. Panel 2, dashed: OFFLINE arithmetic (75 cloud passes, no condensation, wind, precipitation or RK4). 200 iterations are about 2 min of horizontal transport: not a converged climate.", fontsize=9, color=MUTED)
fig.tight_layout(rect=(0, .05, 1, .97)); fig.savefig(out); print("wrote", out, g)
