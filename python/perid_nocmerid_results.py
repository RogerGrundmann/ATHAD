#!/usr/bin/env python3
"""RESULTS in ATHAD_PERID: MODEL RUNS P1 (rk200_2026-12-01), V1 (novmerid_, no vapour smoothing) and W1 (nocmerid_, no vapour AND no cloud smoothing,
north-south), all 200 iterations; dashed in panel 5: offline.   python3 perid_nocmerid_results.py [../doc/perid_nocmerid_results.png]  (in ATHAD/python)"""
import sys, io, os, contextlib, numpy as np
Q = os.path.abspath("../../ATHAD_PERID/python"); B = Q + "/nocmerid_2026-12-01"; out = os.path.abspath(sys.argv[1] if len(sys.argv) > 1 else "../doc/perid_nocmerid_results.png")
sys.path.insert(0, B); sys.argv = sys.argv[:1]
with contextlib.redirect_stdout(io.StringIO()):
    import cmp as C
    from spike import noise, o3
C.DIR["P1"] = Q + "/rk200_2026-12-01/P1"; D, IT, POLE, zh, zv, Z = C.D, C.IT, C.POLE, C.zh, C.zv, C.Z
for it in IT: D["P1", it] = C.sl("P1", it)
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
INK, MUTED, GRID = "#1f1f1f", "#6b6b6b", "#e6e6e6"; lat = 90 - np.arange(181); r = slice(1, 180)
R = (("P1", "P1: vapour + cloud smoothed", "#c2410c", "s"), ("V1", "V1: no vapour smoothing", "#8a5cd1", "o"), ("W1", "W1: no vapour, no cloud smoothing", "#0f8a6d", "D"))
plt.rcParams.update({"font.size": 10, "axes.edgecolor": MUTED, "xtick.color": MUTED, "ytick.color": MUTED, "text.color": INK, "axes.labelcolor": INK})
def col(a, it):
    d = D[a, it]; p = d["p"] * 1e5; return ((p[1:19] - p[2:20]) / 9.8066 * d["cl"][1:19] * 1e-3).sum(0)
fig, ax = plt.subplots(2, 3, figsize=(17.5, 11.2), dpi=110); ax = ax.ravel()
a = ax[0]; a.plot(lat[r], col("W1", 0)[r], color=INK, lw=1.8, ls="--", label="W1, iteration 0")
for n, t, c, m in R: a.plot(lat[r], col(n, 200)[r], color=c, lw=2.4, label=t)
a.set(xlabel="latitude [°N]", ylabel="cloud water in the column, levels 1-18 [mm]", ylim=(110, 222)); a.legend(frameon=False, fontsize=9.3, loc="upper center"); a.set_title("1  MODEL, iteration 200", loc="left", fontsize=12)
a = ax[1]
for n, t, c, m in R[1:]: a.plot(lat[r], (col(n, 200) - col(n, 50))[r], color=c, lw=2.4, label=t)
a.axhline(0, color=MUTED, lw=.8); a.axhline(1, color=INK, lw=1.2, ls=":"); a.axhline(-1, color=INK, lw=1.2, ls=":"); a.text(0, 1.06, "limits for W1: ±1 mm", ha="center", va="bottom", fontsize=9.3)
a.set(xlabel="latitude [°N]", ylabel="change of the cloud column [mm]", ylim=(-1.5, 6)); a.legend(frameon=False, fontsize=9.3, loc="upper center"); a.set_title("2  Change, iteration 50 to 200: limits met", loc="left", fontsize=12)
a = ax[2]
for n, t, c, m in R: a.plot(IT, [abs(D[n, it]["Sr"][:, POLE]).max() for it in IT], color=c, lw=2.3, marker=m, ms=6, mec="white", label=n + ": largest near the poles")
a.plot(IT, [abs(D["W1", it]["Sr"][12, 177]) for it in IT], color="#0f8a6d", lw=1.8, ls=":", marker="D", ms=4.5, mfc="white", label="W1 at 87°S, 9.2 km: still rises, cloud flat after 50")
a.set(xlabel="iteration", ylabel="rain rate |S_r| [g/(kg s)], cap 1", xticks=IT, ylim=(0, .065)); a.legend(frameon=False, fontsize=9.3, loc="upper left"); a.set_title("3  Rain rate near the poles: W1 meets the limit", loc="left", fontsize=12)
a = ax[3]
a.plot(IT, [zh(D["V1", it]["cl"], ~POLE, 1e-3) for it in IT], color="#8a5cd1", lw=2.2, marker="o", ms=6, mec="white", label="V1, all cells")
a.plot(IT, [zh(D["W1", it]["cl"], ~POLE, 1e-3) for it in IT], color="#0f8a6d", lw=2.4, marker="D", ms=6, mec="white", label="W1, all cells: LIMITS NOT MET")
a.plot(IT, [noise(D["W1", it]["cl"], 1) for it in IT], color="#0f8a6d", lw=1.8, ls=":", marker="D", ms=5, mfc="white", label="W1 without 55-61° at 13.1 km (left out AFTERWARDS)")
a.axhline(.02, color=INK, lw=1.2, ls=":"); a.text(200, .0203, "limit 0.02", ha="right", va="bottom", fontsize=9.3)
a.set(xlabel="iteration", ylabel="north-south zigzags, relative (rms)", xticks=IT, ylim=(0, .04)); a.legend(frameon=False, fontsize=9.3, loc="upper left"); a.set_title("4  Cloud noise away from the poles", loc="left", fontsize=12)
a = ax[4]; z = slice(26, 41)
for it, ls, al in ((0, ":", .7), (50, "--", .85), (200, "-", 1)): a.plot(lat[z], D["W1", it]["cl"][15][z], color="#0f8a6d", lw=2, ls=ls, alpha=al, marker="D", ms=4, label=f"W1, iteration {it}")
a.plot(lat[z], D["V1", 200]["cl"][15][z], color="#8a5cd1", lw=2, marker="o", ms=4, label="V1, iteration 200")
q = D["W1", 200]["cl"].copy()
for _ in range(5): q = o3(q)
a.plot(lat[z], q[15][z], color="#257de0", lw=2, ls="--", marker="s", ms=4, label="OFFLINE: option 3, 5 passes on W1 at 200")
a.axvline(57.5, color=MUTED, lw=1, ls=":"); a.text(57.4, .027, "0 °C, one level below,\nlies between 57 and 58°", fontsize=9.2, ha="left", va="bottom", color=INK)
a.invert_xaxis(); a.set(xlabel="latitude [°N]", ylabel="cloud water [g/kg]", ylim=(.02, .215)); a.legend(frameon=False, fontsize=9.3, loc="upper left"); a.set_title(f"5  The cloud spike ({Z[15]:.1f} km; the same in the south)", loc="left", fontsize=12)
a = ax[5]
for n, t, c, m in R: a.plot(IT, [zv(D[n, it]["ice"], POLE, 1e-3) for it in IT], color=c, lw=2.2, marker=m, ms=6, mec="white", label=n)
v = zv(D["W1", 50]["ice"], POLE, 1e-3); a.plot([50, 200], [1.2 * v] * 2, color=INK, lw=1.3, ls=":", label="limit for W1 at 200: +20 % on iteration 50")
a.set(xlabel="iteration", ylabel="vertical zigzags, relative (rms)", xticks=IT, ylim=(0, 1.45)); a.legend(frameon=False, fontsize=9.3, loc="upper left"); a.set_title("6  Ice near the poles: LIMIT NOT MET", loc="left", fontsize=12)
for a in ax:
    a.grid(True, color=GRID, lw=.6); a.set_axisbelow(True)
    for e in ("top", "right"): a.spines[e].set_visible(False)
fig.suptitle("RESULTS: no north-south smoothing of the vapour and the cloud water, ATHAD_PERID (200 iterations)", x=.008, ha="left", fontsize=16)
fig.text(.008, .012, "Model runs, 24 threads: option C, ATM_SAT_PHASE_AVAIL=1, ATM_RK_MOIST_BASE=1, ATM_RATE_SCALE off; V1 adds ATM_C_NO_MERID=1, W1 also ATM_CLOUD_NO_MERID=1. Slice k = 87; near the poles = 8 rows at each. Graupel: none in V1 and W1.\n"
         "Panel 4: the dotted curve leaves out the spike, chosen after seeing it; it does not replace the limit. Panel 5, dashed blue: offline, no source of new cloud. 200 iterations are about 2 min of horizontal transport: not a converged climate.", fontsize=9, color=MUTED)
fig.tight_layout(rect=(0, .05, 1, .97)); fig.savefig(out); print("wrote", out)
