#!/usr/bin/env python3
"""RESULTS of ATM_RK_MOIST_BASE (the RK4 fix, default 0) in ATHAD_PERID: MODEL RUNS ../../ATHAD_PERID/python/rkbase_2026-12-01/R0 (off) and
R1 (on), 20 iterations, smoothing option C + ATM_SAT_PHASE_AVAIL=1.

    python3 perid_rk4_results.py [../doc/perid_rk4_results.png]        (run in ATHAD/python)
"""
import sys, re, glob, numpy as np
import family_phase_guide as g
plt = g.plt; out = sys.argv[1] if len(sys.argv) > 1 else "../doc/perid_rk4_results.png"
B = "../../ATHAD_PERID/python/rkbase_2026-12-01/"; Mn, Mw = g.Dry(g.EP["ATHAD_PERID"]["x"]).M, g.M["H2O"]
ARMS = (("R0", "#c2410c", "s", "fix off (today)"), ("R1", "#0f8a6d", "o", "fix on")); T = {a: open(f"{B}{a}/run.log", errors="replace").read() for a, *_ in ARMS}
def col(a, it):
    L = open(glob.glob(f"{B}{a}/out/*zonal*_{it}.vtk")[0], errors="replace").read().splitlines()
    def f(n):
        i = [k for k, l in enumerate(L) if l.startswith("SCALARS " + n + " ")][0] + 2; v = []
        while len(v) < 41 * 181: v += L[i].split(); i += 1
        return np.array(v[:41 * 181], float).reshape(41, 181)[:, 90]
    t, p, q = f("Temperature") + 273.15, f("Pressure_bar"), f("H2O")
    return dict(r=p * (q / Mw) / (q / Mw + (1 - q) / Mn) / np.array([g.psat(x) for x in t]), cl=f("CloudWater"), ice=f("CloudIce"))
Z = []
for l in T["R0"].splitlines():
    w = l.split()
    if len(w) >= 11 and w[0].isdigit() and int(w[0]) == len(Z) < 41: Z.append(float(w[1]))
z = np.array(Z); s = slice(1, 19)
cond = {a: [abs(float(x)) for x in re.findall(r"\[moist budget\] SaturationAdjustment +(\S+)", T[a])] for a in T}
air = {a: [(int(i), float(x)) for i, x in re.findall(r"iter (\d+), air rows only, post-RK4: (\S+)", T[a])] for a in T}
print("vapour moved per moist call [% of the water]", {a: (v[0], v[-1]) for a, v in cond.items()}, "\nair-only water, change from it 2 to it 20 [%]", {a: v[-1][1] - v[0][1] for a, v in air.items()})
INK, MUTED, GRID = "#1f1f1f", "#6b6b6b", "#e6e6e6"
plt.rcParams.update({"font.size": 10, "axes.edgecolor": MUTED, "xtick.color": MUTED, "ytick.color": MUTED, "text.color": INK, "axes.labelcolor": INK})
fig, ax = plt.subplots(2, 3, figsize=(17, 11.2), dpi=110); ax = ax.ravel()
for a, c, mk, lab in ARMS:
    kw = dict(color=c, marker=mk, ms=6, lw=2, mec="white", mew=.8, label=lab, zorder=5); d = col(a, 20); it = [i for i, _ in air[a]]
    ax[0].plot(it, cond[a][:len(it)], **kw)
    ax[1].plot(d["r"][s], z[s], **kw); ax[2].plot(d["cl"][s], z[s], **kw); ax[3].plot(d["ice"][s], z[s], **kw); ax[4].plot(it, [x - air[a][0][1] for _, x in air[a]], **kw)
d0 = col("R1", 0)
for n, k in ((1, "r"), (2, "cl"), (3, "ice")): ax[n].plot(d0[k][s], z[s], color=INK, ls="--", lw=1.4, label="start (both)", zorder=6)
for n, (t, x, y) in enumerate((("1  Vapour the condensation step moves, per moist call", "iteration", "% of the water, size only (log scale)"), ("2  Vapour / saturation, equator, iteration 20", "vapour / saturation", "height [km]"),
        ("3  Cloud water, equator, iteration 20", "cloud water [g/kg]", "height [km]"), ("4  Cloud ice, equator, iteration 20", "cloud ice [g/kg]", "height [km]"),
        ("5  Water in the air levels since iteration 2", "iteration", "change [% of the water]"))):
    a = ax[n]; a.set_title(t, loc="left", fontsize=12); a.set(xlabel=x, ylabel=y); a.grid(True, color=GRID, lw=.6); a.set_axisbelow(True); a.legend(frameon=False, fontsize=9.5, loc={0: "center right", 1: "center left", 2: "upper right", 3: "lower right", 4: "lower left"}[n])
    for e in ("top", "right"): a.spines[e].set_visible(False)
ax[0].set(yscale="log", ylim=(3e-4, 2), xticks=range(2, 21, 2)); ax[4].set(xticks=range(2, 21, 2)); ax[1].axvline(1, color=MUTED, lw=1)
ax[0].annotate("the vapour changes direction here\n(first evaporation, then condensation)", (5, 6e-4), (9.2, 9e-4), fontsize=9.5, va="center", arrowprops=dict(arrowstyle="->", color=MUTED))
t = ax[5]; t.axis("off"); t.text(0, .97, "What the runs show", fontsize=12.5, va="top")
for i, (k, v) in enumerate((("The repeated condensation is almost gone (1)", "0.817 % per call with the fix off; 0.0024 % at\niteration 20 with it on (its cause is not traced)."), ("The air stays near saturation (2)", "0.988 or more at 8-18 km; with the fix off down to 0.80."),
        ("Cloud and ice stay near the start (3, 4)", "The gap and the spike in the ice are gone."), ("New: a small steady water loss (5)", "About -0.0024 % per moist call: the meridional\nsmoothing, now kept. If steady, about -0.6 % in\n500 iterations (estimate)."),
        ("Not shown", "slow noise, a climate, the heat of condensation."))): t.text(0, .86 - .18 * i, k, fontsize=10.5, fontweight="bold", va="top"); t.text(0, .815 - .18 * i, v, fontsize=10, va="top")
fig.suptitle("RESULTS: the RK4 fix in ATHAD_PERID (model runs, ATM_RK_MOIST_BASE, off by default)", x=.008, ha="left", fontsize=15.5)
fig.text(.008, .01, "Runs R0 and R1: 20 iterations, 24 threads, the same settings apart from ATM_RK_MOIST_BASE: smoothing option C, ATM_SAT_PHASE_AVAIL=1, ATM_RATE_SCALE off. Profiles: zonal slice k = 87, levels 1-18 (after densities(); saturation over\n"
         "ice below 0 °C). Panels 1 and 5: global, fixed air weights; the ground row is left out of panel 5 because bcRadius() sets its cloud. Not a converged climate.", fontsize=9.2, color=MUTED)
fig.tight_layout(rect=(0, .05, 1, .97)); fig.savefig(out); print("wrote", out)
