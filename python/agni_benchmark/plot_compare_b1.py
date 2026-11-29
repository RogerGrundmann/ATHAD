#!/usr/bin/env python3
"""ATHAD's prescribed equatorial column against AGNI's own dry radiative-convective equilibrium (benchmark b1).

    python3 plot_compare_b1.py -o compare_b1.png

Left: temperature against pressure (log, surface at the bottom), AGNI's convecting layers shaded. Right: AGNI minus
ATHAD at the same pressures. Reads athad_column.csv (make_column.py) and agni_b1_profile.csv (exported from out_b1/atm.nc).
"""
import argparse
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ap = argparse.ArgumentParser(); ap.add_argument("-o", default="compare_b1.png"); a = ap.parse_args()
ath = np.loadtxt("athad_column.csv", delimiter=",", comments="#")
agn = np.loadtxt("agni_b1_profile.csv", delimiter=",", comments="#")
pa, Ta = ath[:, 0] / 1e5, ath[:, 1]
pg, Tg, fc = agn[:, 0] / 1e5, agn[:, 1], agn[:, 2]

INK, MUTED, GRID = "#1f1f1f", "#6b6b6b", "#e6e6e6"
C_ATH, C_AGN = "#f47230", "#257de0"                 # validated categorical slots (orange = ATHAD, as in family_phase)
plt.rcParams.update({"font.size": 10, "axes.edgecolor": MUTED, "axes.labelcolor": INK,
                     "xtick.color": MUTED, "ytick.color": MUTED, "text.color": INK})
fig, (ax, bx) = plt.subplots(1, 2, figsize=(10.0, 6.2), dpi=150, gridspec_kw={"width_ratios": [1.6, 1]}, sharey=True)

for x in (ax, bx):
    x.set_yscale("log"); x.set_ylim(300, 1.5e-4)
    x.grid(True, which="major", color=GRID, lw=0.6); x.set_axisbelow(True)
    for s in ("top", "right"): x.spines[s].set_visible(False)

# AGNI's convecting layers
conv = fc > 0.5                      # W/m2; one level near the lid carries 0.1, not shown
for i in range(len(pg) - 1):
    if conv[i] or conv[i + 1]:
        ax.axhspan(pg[i], pg[i + 1], color="#eef4fb", lw=0)
ax.plot(Ta, pa, color=C_ATH, lw=2.0, label="ATHAD (prescribed: dry adiabat + isothermal top at t_skin)")
ax.plot(Tg, pg, color=C_AGN, lw=2.0, label="AGNI (own radiative-convective equilibrium)")
ax.plot(Ta[0], pa[0], "o", ms=7, color=C_ATH, mec="white", mew=1.2, zorder=5)
ax.annotate("isothermal top\n221 K = t_skin", (221.1, 3e-3), (330, 1.2e-3), fontsize=8.5,
            arrowprops=dict(arrowstyle="-", color=C_ATH, lw=0.8))
ax.annotate("no isothermal top:\n147 K at the lid", (Tg[0], pg[0]), (300, 2.5e-4), fontsize=8.5,
            arrowprops=dict(arrowstyle="-", color=C_AGN, lw=0.8))
ax.text(1150, 0.6, "AGNI convects only here", fontsize=8.5, color=MUTED, ha="center", va="center")
ax.annotate("deep column radiative,\n100-200 K warmer than\nATHAD's adiabat", (1022, 9.97), (1080, 2.5), fontsize=8.5,
            arrowprops=dict(arrowstyle="-", color=C_AGN, lw=0.8))
ax.set_xlabel("temperature [K]"); ax.set_ylabel("pressure [bar]")
ax.set_xlim(100, 1550)
ax.legend(loc="lower left", frameon=False, fontsize=8.5, bbox_to_anchor=(0.0, 0.0))

# difference at AGNI's pressures
Ta_at = np.interp(np.log(pg), np.log(pa[::-1]), Ta[::-1])
d = Tg - Ta_at
bx.axvline(0, color=MUTED, lw=0.8)
bx.plot(d, pg, color=INK, lw=1.8)
bx.fill_betweenx(pg, 0, d, where=d > 0, color=C_AGN, alpha=0.15, lw=0)
bx.fill_betweenx(pg, 0, d, where=d < 0, color=C_ATH, alpha=0.15, lw=0)
bx.set_xlabel("AGNI - ATHAD [K]")
bx.text(120, 2.0, "AGNI warmer", fontsize=8.5, color=MUTED, ha="center")
bx.text(-45, 6e-4, "AGNI\ncolder", fontsize=8.5, color=MUTED, ha="center")

fig.suptitle("ATHAD's prescribed column against AGNI's equilibrium for the same surface", x=0.02, ha="left",
             fontsize=12, color=INK)
fig.text(0.01, 0.01,
         "Equator, 1489.8 K surface at 250 bar, ATHAD's eight gases, 0.71 S0, albedo 0.5. ATHAD: iteration 500 of run_1000 "
         "(prescribed on the default branch). AGNI (Nicholls et al. 2025):\n1D, non-grey (64-band SOCRATES), clear sky, dry "
         "(no condensation), surface temperature fixed; net flux 2.15 W/m2 at every level, OLR 100.4 W/m2 (ATHAD: 135.5).\n"
         "Shaded: where AGNI's convective flux exceeds 0.5 W/m2 (~0.2-3 bar).", fontsize=7.5, color=MUTED)
fig.tight_layout(rect=(0, 0.08, 1, 0.96))
fig.savefig(a.o); print("wrote", a.o)
