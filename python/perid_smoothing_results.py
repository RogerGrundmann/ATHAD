#!/usr/bin/env python3
"""DRAFT: what the three smoothing choices (ATM_MOIST_SMOOTH = 0, 1 = B, 2 = C) do in ATHAD_PERID: equator, start and iteration 20.
MODEL RUNS ../../ATHAD_PERID/python/moistsmooth_2026-12-01/M0, MB, MC (zonal slices k = 87). The ground row is left out.

    python3 perid_smoothing_results.py [../doc/perid_smoothing_results.png]        (run in ATHAD/python)
"""
import sys, glob, numpy as np
import family_phase_guide as g
plt = g.plt; out = sys.argv[1] if len(sys.argv) > 1 else "../doc/perid_smoothing_results.png"
B = "../../ATHAD_PERID/python/moistsmooth_2026-12-01/"; Mn, Mw = g.Dry(g.EP["ATHAD_PERID"]["x"]).M, g.M["H2O"]
def col(a, it):
    L = open(glob.glob(f"{B}{a}/out/*zonal*_{it}.vtk")[0], errors="replace").read().splitlines()
    def f(n):
        i = [k for k, l in enumerate(L) if l.startswith("SCALARS " + n + " ")][0] + 2; v = []
        while len(v) < 41 * 181: v += L[i].split(); i += 1
        return np.array(v[:41 * 181], float).reshape(41, 181)[:, 90]
    T, p, q = f("Temperature") + 273.15, f("Pressure_bar"), f("H2O")
    return dict(r=p * (q / Mw) / (q / Mw + (1 - q) / Mn) / np.array([g.psat(t) for t in T]), cl=f("CloudWater"), ice=f("CloudIce"))
Z = []
for l in open(B + "M0/run.log", errors="replace"):
    w = l.split()
    if len(w) >= 11 and w[0].isdigit() and int(w[0]) == len(Z) < 41: Z.append(float(w[1]))
z = np.array(Z); ARMS = (("M0", "#c2410c", "s", "0: today"), ("MB", "#257de0", "^", "1: option B"), ("MC", "#0f8a6d", "o", "2: option C"))
INK, MUTED, GRID = "#1f1f1f", "#6b6b6b", "#e6e6e6"; s = slice(1, 19)
plt.rcParams.update({"font.size": 10, "axes.edgecolor": MUTED, "xtick.color": MUTED, "ytick.color": MUTED, "text.color": INK, "axes.labelcolor": INK})
fig, ax = plt.subplots(1, 4, figsize=(18, 6.9), dpi=115, sharey=True)
for a, c, mk, lab in ARMS:
    for n, (it, key) in enumerate(((0, "r"), (20, "r"), (20, "cl"), (20, "ice"))):
        ax[n].plot(col(a, it)[key][s], z[s], color=c, marker=mk, ms=5.5, lw=2, mec="white", mew=.8, label=lab, zorder=5, alpha=.95)
for n, (t, x) in enumerate((("Vapour / saturation: start", "vapour / saturation (1 = saturated)"), ("Vapour / saturation: iteration 20", "vapour / saturation (1 = saturated)"),
                            ("Cloud water: iteration 20", "cloud water [g/kg]"), ("Cloud ice: iteration 20", "cloud ice [g/kg]"))):
    a = ax[n]; a.set_title(t, loc="left", fontsize=12); a.set_xlabel(x); a.grid(True, color=GRID, lw=.6); a.set_axisbelow(True)
    for e in ("top", "right"): a.spines[e].set_visible(False)
    if n < 2: a.axvline(1, color=INK, lw=1.3); a.set_xlim(.7, 2.4)
ax[0].set(ylabel="height [km]", ylim=(0, 19.5)); ax[0].legend(loc="center right", bbox_to_anchor=(1, .56), frameon=False, title="smoothing")
ax[0].annotate("C starts almost\nexactly saturated", (1.0, 5.2), (1.45, 3.6), fontsize=9.5, arrowprops=dict(arrowstyle="->", color=MUTED))
ax[1].annotate("C: below saturation\nafter densities()", (.83, 17), (1.25, 10.8), fontsize=9.5, arrowprops=dict(arrowstyle="->", color=MUTED))
ax[3].annotate("C: almost no ice at 14.6 km,\nsteady, probably from\nphase_split (not tested)", (.0004, 14.6), (.008, 8.6), fontsize=9.5, arrowprops=dict(arrowstyle="->", color=MUTED))
fig.suptitle("DRAFT: the three smoothing choices in ATHAD_PERID, equator (model runs)", x=.008, ha="left", fontsize=15)
fig.text(.008, .012, "Runs M0, MB, MC: 20 iterations, 24 threads, the same settings apart from ATM_MOIST_SMOOTH, ATM_RATE_SCALE off; zonal slice k = 87; markers: model levels 1-18. Saturation is over ice below 0 °C. The ground row is left out:\n"
         "bcRadius() sets its cloud by extrapolation, not by physics. RK4 still drops what the moist block does, so these runs cannot show whether noise grows with C. Not a converged climate.", fontsize=9, color=MUTED)
fig.tight_layout(rect=(0, .075, 1, .97)); fig.savefig(out); print("wrote", out)
