#!/usr/bin/env python3
"""DRAFT, no model run: options for the meridional smoothing of the vapour in ATHAD_PERID. All curves come from perid_merid_options_calc.py
(offline arithmetic on P1's saved state at iteration 50), except the model curve of P1.

    python3 perid_merid_options_draft.py [../doc/perid_merid_options_draft.png]        (run in ATHAD/python)
"""
import sys, os, numpy as np
out = os.path.abspath(sys.argv[1] if len(sys.argv) > 1 else "../doc/perid_merid_options_draft.png"); sys.argv = sys.argv[:1]
np.seterr(divide="ignore")
import perid_merid_options_calc as K
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
INK, MUTED, GRID = "#1f1f1f", "#6b6b6b", "#e6e6e6"
S = (("now", "today's smoothing", "#c2410c", "-"), ("opt1", "option 1: no vapour pass", "#8a5cd1", "-"), ("opt2", "option 2: smooth vapour / saturation", "#0f8a6d", "--"), ("opt3", "option 3: higher-order filter, limited", "#257de0", ":"))
plt.rcParams.update({"font.size": 10, "axes.edgecolor": MUTED, "xtick.color": MUTED, "ytick.color": MUTED, "text.color": INK, "axes.labelcolor": INK})
lat = 90 - np.arange(181); r = slice(1, 180); L = 5
fig, ax = plt.subplots(2, 3, figsize=(17.5, 11.4), dpi=110); ax = ax.ravel()
a = ax[0]; a.plot(lat[r], (K.Q0[L] / K.Q0[L, 90])[r], color="#c2410c", lw=2.4); a.plot(lat[r], (K.Q0 / K.QS)[L, r], color="#0f8a6d", lw=2.4)
a.text(0, 1.03, "vapour / saturation (smoothed by option 2): almost flat", color=INK, ha="center", va="bottom", fontsize=9.5); a.text(0, .55, "vapour, as a fraction of its equator value\n(smoothed today): falls towards the cold poles", color=INK, ha="center", fontsize=9.5)
a.set(xlabel="latitude [°N]", ylabel="fraction", ylim=(0, 1.15)); a.set_title(f"1  What is smoothed (level {L}, {K.Z[L]:.1f} km, saved state)", loc="left", fontsize=12)
a = ax[1]; w = np.geomspace(2, 60, 300); s = np.sin(np.pi / w) ** 2
a.plot(w, 100 * (1 - s), color="#c2410c", lw=2.4, label="today, and option 2 (on vapour / saturation)"); a.plot(w, 100 * (1 - s * s), color="#257de0", lw=2.4, label="option 3, without its limiter"); a.axhline(100, color="#8a5cd1", lw=2, label="option 1: nothing removed")
a.set_xscale("log"); a.set_xticks([2, 4, 8, 16, 30, 60]); a.set_xticklabels(["2", "4", "8", "16", "30", "60"]); a.minorticks_off(); a.set(xlabel="length of one wave [degrees of latitude]; 2 = zigzag", ylabel="left after ONE pass [%]", ylim=(0, 108)); a.legend(frameon=False, fontsize=9.3, loc="lower right")
a.set_title("2  Formula: what one pass leaves (equal cell weights)", loc="left", fontsize=12)
mod = K.col(K.d1["cl"] * 1e-3) - K.col(K.C0); E = {n: K.col(K.run(getattr(K, n))[1]) - K.col(K.C0) for n, *_ in S}
a = ax[2]; a.plot(lat[r], mod[r], color="#bdbdbd", lw=6, label="MODEL run P1")
for n, t, c, ls in S: a.plot(lat[r], E[n][r], color=c, lw=2.2, ls=ls, label=t)
a.axhline(0, color=MUTED, lw=.8); a.set(xlabel="latitude [°N]", ylabel="change of the cloud column [mm]"); a.legend(frameon=False, fontsize=9.3, loc="upper center"); a.set_title("3  OFFLINE: cloud change, iteration 50 to 200", loc="left", fontsize=12)
a = ax[3]; z = slice(1, 41)
for n, t, c, ls in S[1:]: a.plot(lat[z], E[n][z], color=c, lw=2.4, ls=ls, label=t)
a.axhline(0, color=MUTED, lw=.8); a.set(xlabel="latitude [°N]", ylabel="change of the cloud column [mm]"); a.legend(frameon=False, fontsize=9.3, loc="lower left")
a.set_title("4  OFFLINE, zoom of 3: the options are close together", loc="left", fontsize=12); a.text(51, -5.2, "This loss comes from the START STATE (P1,\ncloud already piled up), spread by today's\nCLOUD smoothing. The option 1 model run\n(V1) GAINED cloud instead: +4.6 mm at\n89 degrees (see perid_novmerid_results).", fontsize=9.5, color=INK, va="top")
a = ax[4]; sg = (-1.) ** np.arange(181); qz = K.Q0 * (1 + .01 * sg); mid, pol = np.arange(20, 161), np.r_[2:9, 172:179]; grp = [(1, mid), (1, pol), (5, mid), (5, pol)]
for b, (n, t, c, ls) in enumerate(S):
    f = getattr(K, n); v = []
    for k, rr in grp:
        u, q = qz.copy(), K.Q0.copy()
        for _ in range(k): u, q = f(u), f(q)
        v.append(100 * np.abs(((u - q) * sg / K.Q0)[L, rr]).mean() / .01)
    xs = np.arange(4) + (b - 1.5) * .2; a.bar(xs, v, .18, color=c, label=t.split(":")[0])
    for X, y in zip(xs, v): a.text(X, y + 1.5, "%.0f" % y, ha="center", fontsize=9)
a.set_xticks(range(4)); a.set_xticklabels(["1 pass,\n10-170 rows*", "1 pass,\nnear poles", "5 passes,\n10-170 rows*", "5 passes,\nnear poles"]); a.set_xticklabels(["1 pass,\n70°S-70°N", "1 pass,\n82-88° N, S", "5 passes,\n70°S-70°N", "5 passes,\n82-88° N, S"])
a.set(ylabel="left of a 1 % zigzag [%]", ylim=(0, 128)); a.legend(frameon=False, fontsize=9.3, ncol=4, loc="upper center", columnspacing=1.1, handlelength=1.2); a.set_title(f"5  OFFLINE: zigzag added to the vapour (level {L}, no condensation)", loc="left", fontsize=12)
a = ax[5]; a.axis("off"); a.text(0, 1, "Options 2 and 3, compared", fontsize=13, va="top")
for i, (c, k, v) in enumerate((("#0f8a6d", "Option 2: smooth vapour / saturation", "F = 1/4 min(W q_sat) x difference of (vapour / q_sat).\n+ Removes the added zigzag about as well as today.\n+ One pass makes no new highs in vapour / saturation.\n- Needs q_sat in every cell. A zigzag in TEMPERATURE\n  is copied into the vapour. Vapour alone can get new highs."),
        ("#257de0", "Option 3: higher-order filter, limited", "F = -1/16 min(W) x third difference of the vapour, only\nfrom more to less vapour, at most today's flux.\n+ No q_sat needed. One pass makes no new highs or lows.\n- Weaker on zigzags, most of all near the poles.\n- No flux at faces whose formula needs a pole row."),
        (INK, "Both", "What one row loses, the next one gains: water is conserved\nand stays above 0 (checked here: one pass). Cloud and ice\nkeep today's smoothing. Nothing here is in the model."))):
    y = .92 - .345 * i; a.text(0, y, k, fontsize=11, fontweight="bold", color=c, va="top"); a.text(0, y - .05, v, fontsize=10, va="top", linespacing=1.25)
for a in ax[:5]:
    a.grid(True, color=GRID, lw=.6, axis="y" if a is ax[4] else "both"); a.set_axisbelow(True)
    for e in ("top", "right"): a.spines[e].set_visible(False)
fig.suptitle("DRAFT (no model run): options for the north-south smoothing of the vapour, ATHAD_PERID", x=.008, ha="left", fontsize=16)
fig.text(.008, .01, "Panels 3 and 4: offline arithmetic from P1's saved state at iteration 50 (slice k = 87): 75 moist calls of the smoothing, then condensation or evaporation back to the state's own vapour; pressure and saturation fixed, ice left out, no wind,\n"
         "precipitation or RK4; only the grey curve is a model run. With fixed saturation the noise a model run could build up cannot appear. Panel 5: added zigzag of ±1 % from row to row, passes only. W = cos(lat) x air mass; the pole rows take no part.", fontsize=9, color=MUTED)
fig.tight_layout(rect=(0, .05, 1, .97)); fig.savefig(out); print("wrote", out)
