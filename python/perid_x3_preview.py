#!/usr/bin/env python3
"""PREVIEW: ATHAD_PERID's equator at iteration 200 with the three ground / moist settings on (X3), against saturation, X3 at iteration 50
and X2 at iteration 200 (ATM_SAT_KEEP_GROUND off: the ground warms). Input: the zonal slices (k = 87) in ../../ATHAD_PERID/python/
keepground_2026-11-30/X3/out and moist200_2026-11-30/X2/out. Not a converged climate.

    python3 perid_x3_preview.py [../doc/perid_x3_preview.png]        (run in ATHAD/python; prints the table)
"""
import sys, glob, math, numpy as np
import family_phase_guide as g
plt = g.plt; out = sys.argv[1] if len(sys.argv) > 1 else "../doc/perid_x3_preview.png"
B = "../../ATHAD_PERID/python/"; J = 90
Mn, Mw = g.Dry(g.EP["ATHAD_PERID"]["x"]).M, g.M["H2O"]; TS = 221.08
def q_of(e, p): x = min(1.0, e / p); return x * Mw / (x * Mw + (1 - x) * Mn)
def e_of(q, p): return p * (q / Mw) / (q / Mw + (1 - q) / Mn)
DIR = {"x2": ("moist200_2026-11-30/X2", 200), "x3a": ("keepground_2026-11-30/X3", 50), "x3b": ("keepground_2026-11-30/X3", 200)}
def column(arm):
    d, it = DIR[arm]; f = glob.glob(f"{B}{d}/out/*zonal*_{it}.vtk"); assert len(f) == 1, (arm, f)
    L = open(f[0], errors="replace").read().splitlines()
    def fld(name):
        i = [n for n, l in enumerate(L) if l.startswith("SCALARS " + name + " ")][0] + 2; v = []
        while len(v) < 41 * 181: v += L[i].split(); i += 1
        return np.array(v[:41 * 181], float).reshape(41, 181)[:, J]
    return fld("Temperature") + 273.15, fld("Pressure_bar"), fld("H2O")
Z = {}
for l in open(B + "keepground_2026-11-30/X3/run.log", errors="replace"):
    w = l.split()
    if len(w) >= 11 and w[0].isdigit() and int(w[0]) == len(Z) < 41: Z[int(w[0])] = float(w[1])
z = np.array([Z[i] for i in range(41)])
ARMS = [("x2", "#eb6834", "s", "X2, iteration 200: two settings on (ground warms)"), ("x3a", "#257de0", "o", "X3, iteration 50: all three on"),
        ("x3b", "#7b2d8b", "^", "X3, iteration 200: all three on")]
C = {a: column(a) for a, *_ in ARMS}
def border(arm):                                                # where the moist adiabat from the last warmer level reaches 221.08 K
    T, p, _ = C[arm]; i = next(a for a in range(41) if T[a] < TS + 0.05)
    pb = g.moist(T[i-1], p[i-1], g.Dry(g.EP["ATHAD_PERID"]["x"]), TS, 400)[-1][1]; return pb, q_of(g.psat(TS), pb)
BD = {a: border(a) for a in ("x2", "x3b")}
for a, (pb, qb) in BD.items(): print(f"border, {a}: {TS} K, {pb:.4f} bar, q_sat = {qb:.3e} kg/kg")
print(" i    km   " + "   ".join(f"{a:^33s}" for a in C) + "\n           " + "   ".join("  T [K]   q [kg/kg]   e/p_sat   " for _ in C))
for i in (0, 1, 2, 4, 5, 8, 11, 14, 15, 16, 17, 18, 20, 24):
    print(f"{i:2d} {z[i]:6.1f}  " + "   ".join(f"{C[a][0][i]:7.1f}  {C[a][2][i]:.3e}  {e_of(C[a][2][i], C[a][1][i]) / g.psat(C[a][0][i]):8.3f}   " for a in C))

INK, MUTED, GRID = "#1f1f1f", "#6b6b6b", "#e6e6e6"
plt.rcParams.update({"font.size": 9.5, "axes.edgecolor": MUTED, "xtick.color": MUTED, "ytick.color": MUTED, "text.color": INK, "axes.labelcolor": INK})
fig, (a1, a2, a3) = plt.subplots(1, 3, figsize=(14, 6.2), dpi=140)
Ts = np.linspace(200, 370, 400); a1.plot(Ts, [g.psat(t) for t in Ts], color=INK, lw=1.3, label="saturation")
a2.axvline(1.0, color=INK, lw=1.3)
for a, col, mk, lab in ARMS:
    T, p, q = C[a]; e = np.array([e_of(x, y) for x, y in zip(q, p)]); r = e / np.array([g.psat(t) for t in T])
    kw = dict(color=col, lw=2, marker=mk, ms=5.5, mec="white", mew=.8, zorder=5)
    n = z < 45
    a1.plot(T[n], e[n], label=lab, **kw); low = z < 18.5; a2.plot(r[low], z[low], **kw); a3.plot(q[n], p[n], **kw)
a1.plot([TS], [g.psat(TS)], "D", color=INK, ms=7, mec="white", zorder=7, label="the 221 K border, equator (X2 and X3 at iteration 200 in panel 3)")
for a, col, ls, lab in (("x2", "#eb6834", "--", "border water, X2"), ("x3b", "#7b2d8b", ":", "border water, X3 at iteration 200")):
    pb, qb = BD[a]; a3.plot([qb, qb], [pb, 2e-3], color=col, lw=1.6, ls=ls, label=lab)
    a3.plot([qb], [pb], "D", color=INK, ms=6.5, mec="white", zorder=7)
a3.annotate(f"border values\n{BD['x2'][1]*1e5:.2f}e-5 (X2)\n{BD['x3b'][1]*1e5:.2f}e-5 (X3)", (BD["x3b"][1], 0.05), (-8, 0),
            textcoords="offset points", fontsize=8.5, color=INK, va="center", ha="right")
a1.set(yscale="log", xlim=(212, 365), ylim=(1e-6, 2), xlabel="temperature [K]", ylabel="water vapour partial pressure [bar]")
a2.set(xlim=(0.68, 1.2), ylim=(0, 18.5), xlabel="water vapour ÷ saturation (1 = saturated)", ylabel="height [km]")
a3.set(xscale="log", yscale="log", xlim=(8e-9, 4e-2), ylim=(14, 4e-3), xlabel="water vapour [kg/kg]", ylabel="pressure [bar] (ground at the bottom)")
for ax, t in ((a1, "Water against temperature"), (a2, "Distance from saturation, up to 18 km"), (a3, "Water against pressure: the dry top")):
    ax.set_title(t, loc="left", fontsize=10.5); ax.grid(True, color=GRID, lw=.6); ax.set_axisbelow(True)
    for s in ("top", "right"): ax.spines[s].set_visible(False)
h, l = a1.get_legend_handles_labels(); h3, l3 = a3.get_legend_handles_labels()
fig.legend(h + h3, l + l3, loc="lower center", ncol=3, frameon=False, fontsize=8.8, bbox_to_anchor=(.5, .095))
fig.suptitle("PREVIEW: ATHAD_PERID, equator, iteration 200 with all three ground and moist settings on (X3)", x=.012, ha="left", fontsize=13)
fig.text(.012, .012, "New cold start, both rate fixes, prescribed temperature, coupled ground; zonal slice k = 87; markers: model levels. X3 = ATM_MOIST_CLOUDY, ATM_C_DAMP_GROUND and ATM_SAT_KEEP_GROUND on; X2 = the first two.\n"
         "200 iterations are ~6 s of model time on a profile close to its start: not a converged climate. X3 is steady to ~12 km and still rises slowly at ~13-18 km (cause not found). Both are too dry at the top: the cold\n"
         "fade in SaturationAdjustment removes water there. Water is written in steps of 1e-8 kg/kg, so 2e-8 is rough. The borders are computed offline.", fontsize=7.8, color=MUTED)
fig.tight_layout(rect=(0, .19, 1, 1)); fig.savefig(out); print("wrote", out)
