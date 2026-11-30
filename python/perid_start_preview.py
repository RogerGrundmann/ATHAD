#!/usr/bin/env python3
"""PREVIEW: ATHAD_PERID's equator at iteration 20 for three starts (old warm, new cold, new + ATM_C_DAMP_GROUND=1) against saturation.
Input: the zonal slices (k = 87) in ../../ATHAD_PERID/python/preview_2026-11-30/{old,new,ground}/out. Not a converged climate.

    python3 perid_start_preview.py [../doc/perid_start_preview.png]        (run in ATHAD/python; prints the table)
"""
import sys, glob, math, numpy as np
import family_phase_guide as g
plt = g.plt; out = sys.argv[1] if len(sys.argv) > 1 else "../doc/perid_start_preview.png"
B = "../../ATHAD_PERID/python/preview_2026-11-30/"; IT, J = 20, 90
Mn, Mw = g.Dry(g.EP["ATHAD_PERID"]["x"]).M, g.M["H2O"]; TS, PB = 221.08, 0.7524      # border: drytop_2026-11-30/border.py, equator
def q_of(e, p): x = min(1.0, e / p); return x * Mw / (x * Mw + (1 - x) * Mn)
def e_of(q, p): return p * (q / Mw) / (q / Mw + (1 - q) / Mn)
def column(arm):
    f = glob.glob(f"{B}{arm}/out/*zonal*_{IT}.vtk"); assert len(f) == 1, (arm, f)
    L = open(f[0], errors="replace").read().splitlines()
    def fld(name):
        i = [n for n, l in enumerate(L) if l.startswith("SCALARS " + name + " ")][0] + 2; v = []
        while len(v) < 41 * 181: v += L[i].split(); i += 1
        return np.array(v[:41 * 181], float).reshape(41, 181)[:, J]
    return fld("Temperature") + 273.15, fld("Pressure_bar"), fld("H2O")
Z = {}
for l in open(B + "new/run.log", errors="replace"):
    w = l.split()
    if len(w) >= 11 and w[0].isdigit() and int(w[0]) == len(Z) < 41: Z[int(w[0])] = float(w[1])
z = np.array([Z[i] for i in range(41)])
ARMS = [("old", "#eb6834", "s", "old start (262.9 K top)"), ("new", "#257de0", "o", "new start (221.1 K top, border on)"),
        ("ground", "#7b2d8b", "^", "new start, ground kept out of water smoothing")]
C = {a: column(a) for a, *_ in ARMS}
qb = q_of(g.psat(TS), PB); print(f"border: {TS} K, {PB} bar, q_sat = {qb:.3e} kg/kg")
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
    a1.plot(T[n], e[n], label=lab, **kw); low = z < 13; a2.plot(r[low], z[low], **kw); a3.plot(q[n], p[n], **kw)
a1.plot([TS], [g.psat(TS)], "D", color=INK, ms=7, mec="white", zorder=7, label="the 221 K border, equator")
a3.plot([qb, qb], [PB, 2e-3], color=INK, lw=1.3, ls="--", label="border water, constant above")
a3.plot([qb], [PB], "D", color=INK, ms=7, mec="white", zorder=7)
a3.annotate(f"border value\n{qb*1e5:.2f}e-5 kg/kg", (qb, 0.05), (-8, 0), textcoords="offset points", fontsize=8.5, color=INK, va="center", ha="right")
a1.set(yscale="log", xlim=(212, 365), ylim=(1e-6, 2), xlabel="temperature [K]", ylabel="water vapour partial pressure [bar]")
a2.set(xlim=(0.9, 1.6), ylim=(0, 13), xlabel="water vapour ÷ saturation (1 = saturated)", ylabel="height [km]")
a3.set(xscale="log", yscale="log", xlim=(8e-9, 4e-2), ylim=(14, 4e-3), xlabel="water vapour [kg/kg]", ylabel="pressure [bar] (ground at the bottom)")
for ax, t in ((a1, "Water against temperature"), (a2, "Lower air: distance from saturation"), (a3, "Water against pressure: the dry top")):
    ax.set_title(t, loc="left", fontsize=10.5); ax.grid(True, color=GRID, lw=.6); ax.set_axisbelow(True)
    for s in ("top", "right"): ax.spines[s].set_visible(False)
h, l = a1.get_legend_handles_labels(); h3, l3 = a3.get_legend_handles_labels()
fig.legend(h + h3, l + l3, loc="lower center", ncol=3, frameon=False, fontsize=8.8, bbox_to_anchor=(.5, .095))
fig.suptitle("PREVIEW: ATHAD_PERID, equator, iteration 20, three starts", x=.012, ha="left", fontsize=13)
fig.text(.012, .012, "Same binary and settings (both rate fixes on, prescribed temperature); zonal slice k = 87; markers: model levels. 20 iterations, not a converged climate. In the first panel the 221 K top is one\n"
         "vertical line, which hides how dry it is: see the third. Both new starts are too dry at the top: the cold fade in SaturationAdjustment removes water at set-up\nand again in each moist step (after which this slice is written). Water is written in steps of 1e-8 kg/kg, so their 2e-8 is rough. The border is computed offline.",
         fontsize=7.8, color=MUTED)
fig.tight_layout(rect=(0, .19, 1, 1)); fig.savefig(out); print("wrote", out)
