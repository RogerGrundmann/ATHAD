#!/usr/bin/env python3
"""PREVIEW: ATHAD_PERID's equator at iteration 200 with the three ground / moist settings on (X3), against saturation, X3 at iteration 50
and X2 at iteration 200 (ATM_SAT_KEEP_GROUND off: the ground warms); panels 4 and 5: X3's cloud water and ice, rain and
snow, at the start and at iteration 200.
Made before ATM_SAT_KEEP_COLD, ATM_PRECIP_PROBE and ATM_SNOW_MELT_ICON became defaults. Input: the zonal slices (k = 87) in ../../ATHAD_PERID/python/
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
DIR = {"x2": ("moist200_2026-11-30/X2", 200), "x3a": ("keepground_2026-11-30/X3", 50), "x3b": ("keepground_2026-11-30/X3", 200), "x3s": ("keepground_2026-11-30/X3", 0)}
def column(arm, names=("Temperature", "Pressure_bar", "H2O")):
    d, it = DIR[arm]; f = glob.glob(f"{B}{d}/out/*zonal*_{it}.vtk"); assert len(f) == 1, (arm, f)
    L = open(f[0], errors="replace").read().splitlines()
    def fld(name):
        i = [n for n, l in enumerate(L) if l.startswith("SCALARS " + name + " ")][0] + 2; v = []
        while len(v) < 41 * 181: v += L[i].split(); i += 1
        return np.array(v[:41 * 181], float).reshape(41, 181)[:, J]
    v = [fld(n) for n in names]
    return tuple([v[0] + 273.15] + v[1:]) if names[0] == "Temperature" else tuple(v)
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
fig, ((a1, a2, a3), (a4, a5, a6)) = plt.subplots(2, 3, figsize=(17.5, 11), dpi=130)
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
CL = {a: column(a, ("CloudWater", "CloudIce")) for a in ("x3s", "x3b")}
print("\npanel 4, X3: i, km, cloud water start / it 200, cloud ice start / it 200 [g/kg]")
for i in range(0, 21): print(f"{i:2d} {z[i]:6.1f}  " + "  ".join(f"{CL[a][n][i]:9.5f}" for n in (0, 1) for a in ("x3s", "x3b")))
XMIN = 1e-3
for n, col, mk, lab in ((0, "#0f8a6d", "o", "cloud water"), (1, "#c2410c", "^", "cloud ice")):
    for a, ls, mfc, t in (("x3s", "--", "white", "start (iteration 0)"), ("x3b", "-", col, "iteration 200")):
        v = np.where((z < 21) & (CL[a][n] >= XMIN), CL[a][n], np.nan)
        a4.plot(v, z, color=col, lw=2, ls=ls, marker=mk, ms=5.5, mfc=mfc, mec=col if mfc == "white" else "white", mew=1 if mfc == "white" else .8, label=f"X3 {lab}, {t}", zorder=5)
Tb = C["x3b"][0]; i0 = next(a for a in range(40) if Tb[a + 1] < 273.15); z0 = z[i0] + (Tb[i0] - 273.15) / (Tb[i0] - Tb[i0 + 1]) * (z[i0 + 1] - z[i0])
a4.axhline(z0, color=MUTED, lw=1, ls=":"); a4.annotate(f"0 °C at {z0:.1f} km", (4.6, z0), (0, 4), textcoords="offset points", fontsize=8.5, color=MUTED, ha="right")
a4.annotate("ground row not shown: its 0 is a boundary formula", (XMIN * 1.15, 0.25), fontsize=8.5, color=MUTED)
a4.set(xscale="log", xlim=(XMIN, 5), ylim=(0, 20.5), xlabel="cloud water or ice [g/kg], log scale (below 0.001 not drawn)", ylabel="height [km]")
a4.legend(loc="lower left", bbox_to_anchor=(.01, .07), fontsize=8.5, frameon=False)
PR = {a: column(a, ("PrecipitationRain", "PrecipitationSnow", "PrecipitationGraupel")) for a in ("x3s", "x3b")}; CAP = 259.2   # mm/d = 3e-3 kg/(m2 s)
print("\npanel 5, X3: i, km, rain start / it 200, snow start / it 200 [mm/d]; graupel max", max(PR[a][2].max() for a in PR))
for i in range(0, 21): print(f"{i:2d} {z[i]:6.1f}  " + "  ".join(f"{PR[a][n][i]:9.4f}" for n in (0, 1) for a in ("x3s", "x3b")))
for n, col, mk, lab in ((0, "#0f8a6d", "o", "rain"), (1, "#c2410c", "^", "snow")):
    for a, ls, mfc, t in (("x3s", "--", "white", "start (iteration 0)"), ("x3b", "-", col, "iteration 200")):
        v = np.where(z < 21, PR[a][n], np.nan)
        a5.plot(v, z, color=col, lw=2, ls=ls, marker=mk, ms=5.5, mfc=mfc, mec=col if mfc == "white" else "white", mew=1 if mfc == "white" else .8, label=f"X3 {lab}, {t}", zorder=5)
a5.axvline(CAP, color=INK, lw=1.3, ls="-.", zorder=2); a5.annotate("the model's cap,\n259.2 mm/d each", (CAP, 19.9), (-5, 0), textcoords="offset points", fontsize=8.5, color=INK, ha="right", va="top")
a5.axhline(z0, color=MUTED, lw=1, ls=":"); a5.annotate(f"0 °C at {z0:.1f} km", (5, z0), (14, 4), textcoords="offset points", fontsize=8.5, color=MUTED)
a5.set(xlim=(-8, 290), ylim=(0, 20.5), xlabel="rain or snow flux [mm/d]", ylabel="height [km]")
a5.legend(loc="lower left", bbox_to_anchor=(.1, .04), fontsize=8.5, frameon=False)
a6.axis("off")
for ax, t in ((a5, "Rain and snow in X3: start against iteration 200"), (a4, "Cloud water and ice in X3: start against iteration 200"), (a1, "Water against temperature"), (a2, "Distance from saturation, up to 18 km"), (a3, "Water against pressure: the dry top")):
    ax.set_title(t, loc="left", fontsize=10.5); ax.grid(True, color=GRID, lw=.6); ax.set_axisbelow(True)
    for s in ("top", "right"): ax.spines[s].set_visible(False)
h, l = a1.get_legend_handles_labels(); h3, l3 = a3.get_legend_handles_labels()
a6.legend(h + h3, l + l3, loc="upper left", frameon=False, fontsize=9, title="Panels 1-3", title_fontsize=9.5, bbox_to_anchor=(0, 1))
a6.text(.01, .47, "Panels 4-5: green = liquid, orange = frozen,\nopen markers and dashes = start, filled = iteration 200.\n\n"
        "Reading panel 5: these fluxes are limited by the cap, so they\nare not a computed rainfall or snowfall. No graupel.\n\n"
        "At iteration 200 the 64.8 and 194.4 mm/d at 10.4 and\n11.7 km are exactly 1/4 and 3/4 of the cap: the\nsmoothing after the ice scheme spreads the steps.", transform=a6.transAxes, va="top", fontsize=9, color=INK)
fig.suptitle("PREVIEW: ATHAD_PERID, equator, iteration 200 with all three ground and moist settings on (X3)", x=.012, ha="left", fontsize=13)
fig.text(.012, .012, "New cold start, both rate fixes, prescribed temperature, coupled ground; zonal slice k = 87; markers: model levels. X3 = ATM_MOIST_CLOUDY, ATM_C_DAMP_GROUND and ATM_SAT_KEEP_GROUND on; X2 = the first two.\n"
         "200 iterations are ~2 min of horizontal transport (~6 s with the unit L_atm/u_0) on a profile close to its start: not a converged climate. X3 is steady to ~12 km and still rises slowly at ~13-18 km (cause not found). Both are too dry at the top: the cold\n"
         "fade in SaturationAdjustment removes water there. Water is written in steps of 1e-8 kg/kg, so 2e-8 is rough. The borders are computed offline.\n"
         "OLD SETTINGS: made before ATM_SAT_KEEP_COLD (the cold-fade fix), ATM_PRECIP_PROBE and ATM_SNOW_MELT_ICON became defaults. Saturation is over ice below 0 °C. 1 = saturated does not by itself mean cloud: see panel 4.", fontsize=7.8, color=MUTED)
fig.tight_layout(rect=(0, .075, 1, 1)); fig.savefig(out); print("wrote", out)
