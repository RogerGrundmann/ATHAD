#!/usr/bin/env python3
"""DRAFT: how ATHAD_PERID loses the moist step's changes today, and the proposed RK4 fix (register row HAD-RK-BASE; NOT WRITTEN).
Top: the loop of one iteration with a moist step, today and with the fix (sketch). Bottom: MEASURED in run MP (../../ATHAD_PERID/python/
moistsmooth_2026-12-01: ATM_MOIST_SMOOTH=2 + ATM_SAT_PHASE_AVAIL=1), equator mean, iteration 20, from the cloud probe.

    python3 perid_rk4_draft.py [../doc/perid_rk4_draft.png]        (run in ATHAD/python; prints the numbers)
"""
import sys, re, numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
out = sys.argv[1] if len(sys.argv) > 1 else "../doc/perid_rk4_draft.png"
LOG = "../../ATHAD_PERID/python/moistsmooth_2026-12-01/MP/run.log"
ST = ["before SaturationAdjustment", "SaturationAdjustment", "damp_wiggles c, cloud, ice", "densities", "RK4", "apply_radiative_heating (MLR+blend+couple)"]
D, key, H = {}, None, {}
for l in open(LOG, errors="replace"):
    m = re.search(r"\[cloud probe\] iter (\d+) level (\d+) \((\d+) m\)", l)
    if m: key = (int(m[1]), int(m[2])); H[key[1]] = int(m[3]) / 1e3; continue
    if key and "[cloud probe] " in l and "|" in l:
        t = l.split("[cloud probe] ")[1]
        for s in ST:
            if t.startswith(s + " "): D[key, s] = [float(x) for x in l.split("|")[1].split()[:5]]
LEV = 15; V = np.array([D[(20, LEV), s] for s in ST]); V10 = np.array([D[(10, LEV), s] for s in ST])
print(f"level {LEV} ({H[LEV]:.1f} km), it 20: T, c, cloud, ice, c/q_sat per stage")
for s, v in zip(ST, V): print("  %-45s" % s, " ".join("%9.4f" % x for x in v))
print("largest difference between iterations 10 and 20 (c, cloud, c/q_sat):", abs(V - V10)[:, [1, 2, 4]].max())
L = range(11, 19); dT = [D[(20, i), ST[5]][0] - D[(20, i), "RK4"][0] for i in L]
R = {s: [D[(20, i), s][4] for i in L] for s in ("RK4", ST[0], "densities")}
for n, v in (("height km", [H[i] for i in L]), ("dT radiation", dT), *R.items()): print("  %-28s" % n, " ".join("%8.3f" % x for x in v))

INK, MUTED, GRID, RED, GRN, BLUE = "#1f1f1f", "#6b6b6b", "#e6e6e6", "#c2410c", "#0f8a6d", "#257de0"
plt.rcParams.update({"font.size": 10, "axes.edgecolor": MUTED, "xtick.color": MUTED, "ytick.color": MUTED, "text.color": INK, "axes.labelcolor": INK})
fig = plt.figure(figsize=(17, 15), dpi=110)
gs = fig.add_gridspec(3, 12, height_ratios=[2.2, 1, 1], hspace=.3, wspace=1.6, left=.045, right=.985, top=.94, bottom=.075)
def box(a, y, text, fc="#eef2f6", ec=MUTED, h=.92, lw=1.2):
    a.add_patch(FancyBboxPatch((1.5, y), 5.2, h, boxstyle="round,pad=0.02,rounding_size=0.12", fc=fc, ec=ec, lw=lw, zorder=3))
    a.text(4.1, y + h / 2, text, ha="center", va="center", fontsize=10.2, zorder=4)
def down(a, y0, y1, col=MUTED): a.annotate("", (4.1, y1), (4.1, y0), arrowprops=dict(arrowstyle="->", color=col, lw=1.8), zorder=2)
for n, (fix, title) in enumerate(((False, "Today"), (True, "With the proposed fix (not written yet)"))):
    a = fig.add_subplot(gs[0, 6 * n:6 * n + 6]); a.set(xlim=(0, 10), ylim=(.4, 10.5)); a.axis("off"); a.set_title(title, loc="left", fontsize=14, fontweight="bold")
    Y = [9.35, 7.75, 6.45, 5.15, 3.85, 2.55, 1.0] if fix else [9.0, 7.35, 5.7, 5.7, 3.85, 2.2, .55]
    if fix:
        box(a, Y[0], "1  Temperature for the moist step:\nback to the saved copy (no radiation change)", "#dff3ec", GRN, lw=2)
        box(a, Y[1], "2  Moist step: condensation, smoothing,\nrain and snow rates"); box(a, Y[2], "3  densities(): T back to its set profile")
        box(a, Y[3], "4  Save T, vapour, cloud, ice, graupel\n(air levels 1-39)", "#dff3ec", GRN, lw=2)
        box(a, Y[4], "5  Evaporation from the sea, boundaries"); box(a, Y[5], "6  RK4: new = SAVED COPY + wind, rates ...\n(S_c_c taken out of the rates)", "#dff3ec", GRN, lw=2)
        box(a, Y[6], "7  Save a copy, then radiation changes T")
        for i in range(6): down(a, Y[i], Y[i + 1] + .94)
        a.annotate("", (6.75, Y[5] + .5), (6.75, Y[3] + .45), arrowprops=dict(arrowstyle="->", color=GRN, lw=2.6, connectionstyle="arc3,rad=-0.75"), zorder=2)
        a.text(7.75, (Y[3] + Y[5]) / 2 + .48, "RK4 starts from\nwhat the moist\nstep made", color=GRN, fontsize=10.5, va="center", fontweight="bold")
        a.text(7.75, Y[4] - .62, "Evaporation comes after\nthe copy: RK4 still drops\nits air part, as today\n(a separate decision).", color=MUTED, fontsize=9.6, va="center")
        a.text(6.95, Y[0] + .45, "The moist step no longer\nsees air cooled for it alone.", color=GRN, fontsize=9.8, va="center")
        a.text(6.95, Y[2] + .45, "Still drops the heat that\ncondensation releases\n(HAD-PROG-T).", color=RED, fontsize=9.6, va="center")
        bot, top = Y[6], Y[0]
    else:
        box(a, Y[0], "1  Moist step: condensation, smoothing,\nrain and snow rates", h=1.0); box(a, Y[1], "2  densities(): T back to its set profile", h=1.0)
        box(a, Y[2], "3  Evaporation from the sea, boundaries", h=1.0)
        box(a, Y[4], "4  RK4: new = OLD SAVED COPY\n+ wind, rates ...", "#fbe6dc", RED, h=1.0, lw=2); box(a, Y[5], "5  Save a copy", h=1.0); box(a, Y[6], "6  Radiation cools T (after the copy)", "#fbe6dc", RED, h=1.0, lw=2)
        for p, q in ((0, 1), (1, 2), (4, 5), (5, 6)): down(a, Y[p], Y[q] + 1.02)
        down(a, Y[2], Y[4] + 1.02, "#d9a38a"); a.text(4.1, (Y[2] + Y[4] + 1.0) / 2, "✕", color=RED, fontsize=22, ha="center", va="center", zorder=6, fontweight="bold")
        a.text(6.95, (Y[2] + Y[4] + 1.0) / 2, "Direct changes to T and water at\nlevels 1-39 are dropped here.\n(The rates do reach RK4.)", color=RED, fontsize=10.3, va="center", fontweight="bold")
        a.text(6.95, Y[0] + .5, "Sees air the radiation has\njust cooled, so it condenses\nvapour at every call.", color=RED, fontsize=9.8, va="center")
        a.text(6.95, Y[1] + .5, "Warms the air again: it is now\nbelow saturation, with cloud.", color=RED, fontsize=9.8, va="center")
        a.text(6.95, Y[6] + .5, "RK4 does not use this change,\nbut the next moist step does.", color=RED, fontsize=9.8, va="center")
        bot, top = Y[6], Y[0]
    a.plot([1.45, .8, .8, 1.35], [bot + .5, bot + .5, top + .5, top + .5], color=MUTED, lw=1.8, zorder=1); a.annotate("", (1.48, top + .5), (1.1, top + .5), arrowprops=dict(arrowstyle="->", color=MUTED, lw=1.8))
    a.text(.62, (bot + top) / 2, "next iteration (a moist step in every second one)", rotation=90, fontsize=9.3, color=MUTED, ha="center", va="center")
x = np.arange(len(ST)); lab = ["radiation\n(iteration 19)", "condensation", "smoothing", "densities()", "RK4", "radiation\n(iteration 20)"]
for n, (f, c, t, yl) in enumerate(((4, BLUE, f"MEASURED today, {H[LEV]:.1f} km: vapour / saturation in iteration 20", "vapour / saturation"), (2, GRN, f"MEASURED today, {H[LEV]:.1f} km: cloud water in iteration 20", "cloud water [g/kg]"))):
    a = fig.add_subplot(gs[1, 6 * n:6 * n + 6]); a.plot(x, V[:, f], color=c, lw=2.2, marker="o", ms=8, mec="white", zorder=5); lo, hi = V[:, f].min(), V[:, f].max()
    for i, v in enumerate(V[:, f]):
        dx, dy = {(4, 1): (0, -20), (4, 3): (0, -20), (4, 4): (22, -16), (2, 0): (0, -20), (2, 4): (0, -20), (2, 5): (0, -20)}.get((f, i), (0, 10))
        a.annotate(f"{v:.3f}", (i, v), (dx, dy), textcoords="offset points", ha="center", fontsize=10)
    if f == 4: a.axhline(1, color=INK, lw=1.2); a.text(-.45, 1.002, "1 = saturated", fontsize=9, va="bottom", ha="left")
    else: a.annotate("RK4 goes back to the saved copy:\nthe new cloud is gone", (4, V[4, 2]), (2.3, lo + .035), fontsize=10, color=RED, ha="center", va="center", arrowprops=dict(arrowstyle="->", color=RED, lw=1.6))
    a.set_xticks(x); a.set_xticklabels(["after\n" + q for q in lab]); a.set(ylabel=yl, xlim=(-.5, 5.5), ylim=(lo - .3 * (hi - lo), hi + .25 * (hi - lo)))
    a.set_title(t, loc="left", fontsize=11.5); a.grid(True, axis="y", color=GRID, lw=.6)
    for e in ("top", "right"): a.spines[e].set_visible(False)
h = [H[i] for i in L]
a = fig.add_subplot(gs[2, 0:4]); a.plot(dT, h, color=RED, lw=2.2, marker="o", ms=7, mec="white"); a.set(xlim=(-2, 0), xlabel="temperature change [K]", ylabel="height [km]")
a.set_title("MEASURED: radiation's change per iteration", loc="left", fontsize=11.5); b = fig.add_subplot(gs[2, 4:8], sharey=a)
for s, c, mk, nm in (("RK4", INK, "s", "after RK4"), (ST[0], RED, "o", "at the moist step (after radiation)"), ("densities", BLUE, "^", "after densities()")): b.plot(R[s], h, color=c, lw=2, marker=mk, ms=6.5, mec="white", label=nm)
b.axvline(1, color=MUTED, lw=1); b.set(xlabel="vapour / saturation", xlim=(.78, 1.5)); b.legend(frameon=False, fontsize=9.3, loc="upper right", bbox_to_anchor=(1.03, .62)); b.set_title("MEASURED: what that does to saturation", loc="left", fontsize=11.5)
for q in (a, b):
    q.grid(True, color=GRID, lw=.6)
    for e in ("top", "right"): q.spines[e].set_visible(False)
t = fig.add_subplot(gs[2, 8:12]); t.axis("off"); t.set_title("What would change, and what is open", loc="left", fontsize=11.5)
rows = (("Condensation kept", "about 0.8 % of the water turns into cloud and ice\nat every call today; with the fix it should\nshrink after the first calls: to be tested", GRN),
        ("Why box 1 is needed", "kept without it, the air would stay below\nsaturation with cloud in it, about as the blue\nline shows (estimate)", GRN),
        ("Evaporation: your decision", "about +0.0035 % of the water per call (run S0,\nground row included; the air part not measured),\nwith no physical rate. Dropped at first.", BLUE),
        ("Open", "noise with option C; too little vertical mixing?;\nthe missing ice at 14.6 km (not phase_split);\ncondensation heat still lost", RED))
for i, (k, v, c) in enumerate(rows): t.text(0, .96 - .265 * i, k, fontsize=10.2, fontweight="bold", color=c, va="top"); t.text(0, .88 - .265 * i, v, fontsize=9.5, va="top")
fig.suptitle("DRAFT: the RK4 fix for ATHAD_PERID (HAD-RK-BASE)", x=.012, ha="left", fontsize=17, y=.985)
fig.text(.012, .012, "Top: sketch of the order in the code; only the steps that matter here are drawn. The fix would be a setting, off by default; its copies (boxes 1 and 4) are made only in iterations with a moist step, and box 1 only while the temperature is\n"
         "prescribed (ATM_PROGNOSTIC_T = 0). Middle and bottom (left, centre): MEASURED without the fix in run MP (20 iterations, 24 threads, smoothing option C + ATM_SAT_PHASE_AVAIL=1, ATM_RATE_SCALE off; equator mean,\n"
         "iteration 20; the 'iteration 19' points are what the moist step of iteration 20 starts from). Not a converged climate.", fontsize=9.3, color=MUTED)
fig.savefig(out); print("wrote", out)
