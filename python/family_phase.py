#!/usr/bin/env python3
"""The three Hadean epochs on water's phase diagram (draft for the README intros).

Reads the equatorial column profile ("Column profile - equator, iter N") that each model prints in its run log,
converts the water mass fraction to a partial pressure, and draws it against temperature over the IAPWS saturation
and sublimation curves. Water's phase is decided by its PARTIAL pressure, so that is the solid line; the total
pressure of the column is drawn thin and dashed for scale.

    python3 family_phase.py ATHAD.log ATHAD_COND.log ATHAD_PERID.log --iter 500 -o family_phase.png

A log may carry its own iteration as LOG:ITER (e.g. .../T5/run.log:1000); --iter is the default for the others.
--note replaces the first caption line (markers included; may hold a newline)'s description of where the columns come from.
"""
import argparse, math, re
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

R_UNIV, M_H2O = 8314.46, 18.015
TC, PC = 647.096, 220.64            # K, bar
TT, PT = 273.16, 6.11657e-3         # K, bar

def p_sat_liquid(T):                # IAPWS-95 auxiliary (Wagner & Pruss), bar
    tau = 1.0 - T / TC
    a = (-7.85951783, 1.84408259, -11.7866497, 22.6807411, -15.9618719, 1.80122502)
    s = a[0]*tau + a[1]*tau**1.5 + a[2]*tau**3 + a[3]*tau**3.5 + a[4]*tau**4 + a[5]*tau**7.5
    return PC * np.exp(TC / T * s)

def p_sat_ice(T):                   # IAPWS 2011 sublimation, bar
    th = T / TT
    a = (-0.212144006e2, 0.273203819e2, -0.610598130e1)
    b = (0.333333333e-2, 0.120666667e1, 0.170333333e1)
    return PT * np.exp(sum(ai * th**bi for ai, bi in zip(a, b)) / th)

def read_column(path, it):
    lines = open(path, errors="replace").read().splitlines()
    head = [n for n, l in enumerate(lines) if re.search(r"Column profile .* equator, iter %d\b" % it, l)]
    if not head:
        raise SystemExit(f"{path}: no equatorial column at iter {it}")
    rows = []
    for l in lines[head[-1] + 2:]:
        f = l.split()
        if len(f) < 11 or not f[0].isdigit():
            break
        z, T, p, R, q = float(f[1]), float(f[2]), float(f[3]), float(f[5]), float(f[6])
        x = q * R_UNIV / (M_H2O * R)          # mole fraction of water vapour in the gas
        rows.append((z, T, p, x * p, f[10]))
    return rows

ap = argparse.ArgumentParser()
ap.add_argument("logs", nargs=3)
ap.add_argument("--iter", type=int, default=500)
ap.add_argument("-o", default="family_phase.png")
ap.add_argument("--note", default=None, help="caption text for the source of the columns")
ap.add_argument("--agni", default="agni_benchmark/agni_b1_profile.csv",
                help="AGNI's equilibrium column for ATHAD's surface (benchmark b1); '' to leave it out")
ap.add_argument("--km", default="50,100,150,200,250;10,20,30;5,10,15",
                help="heights [km] marked on each model's curve, ';' between ATHAD, ATHAD_COND, ATHAD_PERID; '' for none")
ap.add_argument("--extra", action="append", default=[],
                help="extra ATHAD arm drawn over the figure: LOG:ITER:LABEL:LINESTYLE (water partial pressure only; e.g. '--' or ':')")
ap.add_argument("--title", default=None)
ap.add_argument("--supersat", action="store_true",
                help="shade where ATHAD's main curve lies above saturation (vapour partial pressure > p_sat(T))")
ap.add_argument("--zoom", default=None, help="Tmin,Tmax,pmin,pmax: axis limits for a close-up (labels outside are dropped by matplotlib)")
ap.add_argument("--inset", default=None, nargs="?", const="auto",
                help="a zoomed panel beside the plot: 'auto' (around ATHAD's supersaturated band) or Tmin,Tmax,pmin,pmax")
ap.add_argument("--flip", action="store_true", help="pressure axis upside down: high pressure at the bottom, as in an atmosphere")
ap.add_argument("--perid-desc", default="12 bar over a 70 °C ocean",
                help="second line of ATHAD_PERID's label (its ground pressure and temperature in the run drawn)")
a = ap.parse_args()
# each --extra arm adds a legend row above the AGNI text (flipped axis): move that text, and ATHAD's label under it,
# down by about one row so the legend's last row and the AGNI text keep a line's distance (the user, 2026-12-05)
EXTRA_SHIFT = 1.8 ** len(a.extra) if a.flip else 1.0

INK, MUTED, GRID = "#1f1f1f", "#6b6b6b", "#e6e6e6"
EPOCHS = [  # name, colour (validated 3-slot set, all pairs), marker, description, (T at which to point, text xy)
    ("ATHAD",       "#f47230", "o", "~4.4 billion years ago:\n250 bar steam over a magma ocean", (1150, (1120, 1.0))),
    ("ATHAD_COND",  "#00b894", "s", "~1 to ~500 million years later: the steam\nrained out, 60 bar over a 240 °C sea", (430, (180, 110))),
    ("ATHAD_PERID", "#257de0", "D", "~10 to several hundred million years later:\n" + a.perid_desc, (290, (330, 4e-4))),
]

plt.rcParams.update({"font.size": 10, "axes.edgecolor": MUTED, "axes.labelcolor": INK,
                     "xtick.color": MUTED, "ytick.color": MUTED, "text.color": INK})
if a.inset:                                  # a zoom panel to the right (no free area inside the plot is large enough)
    fig, (ax, axz) = plt.subplots(1, 2, figsize=(11.6, 6.4), dpi=150, gridspec_kw=dict(width_ratios=(3.3, 1.0)))
else:
    fig, ax = plt.subplots(figsize=(9.0, 6.4), dpi=150)
ZOOM = []                                    # what the zoom panel redraws: ("line", T, p, kwargs) / ("sup", Td, Tdew, pd, sup, col)
ax.set_yscale("log")
ax.set_xlim(150, 1600); ax.set_ylim((1000, 1e-5) if a.flip else (1e-5, 1000))

# phase regions and boundaries
Tl = np.linspace(TT, TC, 400); Ti = np.linspace(150, TT, 200)
ax.fill_between(Tl, p_sat_liquid(Tl), 1000, color="#eef4fb", lw=0)         # liquid
ax.fill_between(Ti, p_sat_ice(Ti), 1000, color="#f1f1f1", lw=0)            # ice
ax.fill_between([TC, 1600], 1e-5, 1000, color="#f8f1ea", lw=0)             # T > T_c: no liquid at any pressure
ax.plot(Tl, p_sat_liquid(Tl), color=MUTED, lw=1.2)
ax.plot(Ti, p_sat_ice(Ti), color=MUTED, lw=1.2)
ax.plot([TC, TC], [1e-5, 1000], color=MUTED, lw=0.8, ls=":")
ax.plot([TT, TT], [PT, 1000], color=MUTED, lw=0.8, ls=":")          # ice / liquid: the melting line, ~vertical at 273.16 K
ax.plot([TC, 1600], [PC, PC], color=MUTED, lw=0.8, ls=":")
ax.plot([TC], [PC], "o", ms=5, color=INK)
ax.annotate("critical point\n647 K, 221 bar", (TC, PC), (TC + 30, PC * 2.2), fontsize=8.5, color=MUTED,
            arrowprops=dict(arrowstyle="-", color=MUTED, lw=0.6))
for txt, xy in (("LIQUID", (430, 400)), ("ICE", (180, 3e-4)), ("VAPOUR", (560, 3e-5)),
                ("ABOVE THE CRITICAL TEMPERATURE\nno liquid at any pressure", (1120, 3e-5))):
    ax.text(*xy, txt, fontsize=8.5, color=MUTED, ha="center", va="center", weight="bold", alpha=0.85)

# ---------- two reference columns, computed (not model output) ----------
REF = "#4a4a4a"
# (1) today's Earth: US Standard Atmosphere 1976 to 47 km; water at 70 % relative humidity in the troposphere,
#     5 ppmv above the tropopause
def us_std():
    layers = [(0.0, 288.15, -6.5e-3, 1.01325), (11.0, 216.65, 0.0, None), (20.0, 216.65, 1.0e-3, None),
              (32.0, 228.65, 2.8e-3, None), (47.0, 270.65, 0.0, None)]
    g0, Rd = 9.80665, 287.053
    zs, Ts, ps = [], [], []
    p_b = 1.01325
    for n in range(4):
        z0, T0, L, _ = layers[n]; z1 = layers[n + 1][0]
        for z in np.linspace(z0, z1, 60, endpoint=(n == 3)):
            dz = (z - z0) * 1e3
            T = T0 + L * dz
            p = p_b * ((T / T0) ** (-g0 / (Rd * L)) if L != 0 else math.exp(-g0 * dz / (Rd * T0)))
            zs.append(z); Ts.append(T); ps.append(p)
        dz1 = (z1 - z0) * 1e3; T1 = T0 + L * dz1
        p_b = p_b * ((T1 / T0) ** (-g0 / (Rd * L)) if L != 0 else math.exp(-g0 * dz1 / (Rd * T0)))
    zs, Ts, ps = map(np.array, (zs, Ts, ps))
    trop = zs <= 11.0
    pw = np.where(trop, 0.70 * np.where(Ts >= TT, p_sat_liquid(Ts), p_sat_ice(Ts)), 5e-6 * ps)
    return Ts, ps, pw
Te, pe, pwe = us_std()
ax.plot(Te, pe, color=REF, lw=0.9, ls=(0, (4, 3)), alpha=0.7)
ax.plot(Te, pwe, color=REF, lw=1.6, ls="-.")
ax.plot(Te[0], pwe[0], "*", ms=11, color=REF, mec="white", mew=1.0, zorder=5)
ax.annotate("today's Earth\n(US Standard Atmosphere,\n70 % RH, 5 ppmv aloft)", (Te[0], pwe[0]), (380, 2e-2 * 0.25),
            fontsize=8.5, color=INK, arrowprops=dict(arrowstyle="-", color=REF, lw=0.8))
ax.plot([], [], color=REF, lw=1.6, ls="-.", marker="*", ms=8, label="today's Earth")
# (2) the 1D runaway structure of a PURE-steam column: the dry adiabat of steam up from the ATHAD surface (1500 K,
#     250 bar) until it meets the saturation curve, then the saturation curve itself (for pure steam the moist adiabat
#     IS the saturation curve) up to a 220 K top. Constant R/cp = 0.19 (steam, cp ~2.4 kJ/(kg K) at 1000-1500 K).
kap = 0.19
Ta = np.linspace(1500.0, 200.0, 2000)
pa = 250.0 * (Ta / 1500.0) ** (1.0 / kap)
ps_ = np.where(Ta < TC, p_sat_liquid(np.clip(Ta, TT, TC)), np.inf)
cross = int(np.argmax(pa > ps_))                     # first temperature where the adiabat is supersaturated
Tsat = np.linspace(Ta[cross], 220.0, 300)
psat_branch = np.where(Tsat >= TT, p_sat_liquid(np.clip(Tsat, TT, TC)), p_sat_ice(np.minimum(Tsat, TT)))
ax.plot(np.r_[Ta[:cross], Tsat], np.r_[pa[:cross], psat_branch], color=REF, lw=1.6, ls=":")
ax.annotate("pure-steam 1D runaway column\n(dry adiabat from 1500 K, 250 bar,\nthen the saturation curve)",
            (Ta[cross] + 40, 250.0 * ((Ta[cross] + 40) / 1500.0) ** (1.0 / kap)), (760, 1.5e-3),
            fontsize=8.5, color=INK, arrowprops=dict(arrowstyle="-", color=REF, lw=0.8))
ax.plot([], [], color=REF, lw=1.6, ls=":", label="pure-steam 1D column")

# (3) AGNI's own dry radiative-convective equilibrium for ATHAD's surface (benchmark b1: 1D, non-grey, clear sky,
#     surface fixed at 1489.8 K, ATHAD's composition well mixed -> water = 0.8 of the pressure)
import os
if a.agni and os.path.exists(a.agni):
    ag = np.loadtxt(a.agni, delimiter=",", comments="#")
    pg_, Tg_ = ag[:, 0] / 1e5, ag[:, 1]
    ax.plot(Tg_, pg_, color=REF, lw=0.9, ls=(0, (4, 3)), alpha=0.7)
    ax.plot(Tg_, 0.8 * pg_, color=REF, lw=1.6, ls=(0, (6, 2, 1, 2, 1, 2)))
    ax.annotate("AGNI's own equilibrium for ATHAD's surface\n(1D, non-grey, clear sky): warmer deep column,\nno isothermal top; condensation off, so its\ncold top crosses into the ice field",
                (Tg_[np.argmin(abs(pg_ - 2.0))], 0.8 * 2.0),
                # each --extra arm adds a legend row above this text: move it down by one row plus a blank line per arm
                (880, 1.2e-1 * EXTRA_SHIFT), fontsize=8.5, color=INK,
                arrowprops=dict(arrowstyle="-", color=REF, lw=0.8))
    ax.plot([], [], color=REF, lw=1.6, ls=(0, (6, 2, 1, 2, 1, 2)), label="AGNI equilibrium (ATHAD surface)")

def split_log(arg):
    m = re.match(r"^(.*):(\d+)$", arg)
    return (m.group(1), int(m.group(2))) if m else (arg, a.iter)

for (name, col, mk, desc, (Tp, txy)), arg in zip(EPOCHS, a.logs):
    path, it = split_log(arg)
    c = read_column(path, it)
    T = np.array([r[1] for r in c]); p = np.array([r[2] for r in c]); pw = np.array([r[3] for r in c])
    ax.plot(T, p, color=col, lw=0.9, ls=(0, (4, 3)), alpha=0.7)                 # total pressure, for scale
    ax.plot(T, pw, color=col, lw=2.0, solid_capstyle="round")                  # water partial pressure
    ZOOM.append(("line", T, pw, dict(color=col, lw=2.0, label=name)))
    if a.supersat and name == "ATHAD":
        # supersaturated: the vapour's partial pressure above saturation at the cell's temperature (over ice below the
        # triple point, over liquid up to the critical point; none above it). Shaded between the curve and the
        # saturation curve at the same partial pressure, i.e. from the cell's T to its frost / dew point.
        Tg = np.linspace(150.0, TC, 4000)
        pg = np.where(Tg < TT, p_sat_ice(Tg), p_sat_liquid(np.clip(Tg, TT, TC)))
        good = pw > 0
        lp = np.log10(pw[good]); o = np.argsort(lp)
        lpd = np.linspace(lp.min(), lp.max(), 3000)
        Td = np.interp(lpd, lp[o], T[good][o]); pd = 10 ** lpd
        Tdew = np.interp(lpd, np.log10(pg), Tg, left=np.nan, right=TC)
        sup = (Td < Tdew) & np.isfinite(Tdew)
        ax.fill_betweenx(pd, Td, Tdew, where=sup, color=col, alpha=0.28, lw=0, zorder=2)
        ZOOM.append(("sup", Td, Tdew, pd, sup, col))
        if sup.any() and not a.inset:         # label on the patch itself (a legend row would push the legend onto the AGNI text)
            k = np.flatnonzero(sup)[np.argmax((Tdew - Td)[sup])]
            ax.annotate("super-\nsaturated", (0.5 * (Td[k] + Tdew[k]), pd[k]), (157, pd[k] * (25.0 if a.flip else 0.04)),
                        fontsize=7.5, color=col, ha="left", va="center", zorder=6,
                        arrowprops=dict(arrowstyle="-", color=col, lw=0.8))
    ax.plot(T[0], pw[0], mk, ms=8, color=col, mec="white", mew=1.5, zorder=5)  # surface
    if name == "ATHAD":
        # ATHAD's ground row is the magma-ocean surface (FluidPhase 12), not air: label it so the marker is not
        # read as the lowest atmospheric level (the user, 2026-12-05). COND / PERID: their seas are in their labels.
        right = T[0] < 1300.0                     # a cold ground (e.g. the uncoupled long run): room to its right
        ax.annotate("magma-ocean surface (the ground, not air)", (T[0], pw[0]), (-10 if right else 10, -7),
                    textcoords="offset points", fontsize=7.5, color=col, ha="left" if right else "right",
                    va="top" if a.flip else "bottom", zorder=6)
    # height marks: the column's own z, interpolated in z (T linear, log of the water pressure), only inside the plot
    km_sets = a.km.split(";") if a.km else []
    k_idx = [e[0] for e in EPOCHS].index(name)
    if k_idx < len(km_sets) and km_sets[k_idx].strip():
        z = np.array([r[0] for r in c])
        good = pw > 0
        for zk in [float(v) for v in km_sets[k_idx].split(",")]:
            if not (z[good].min() < zk < z[good].max()):
                continue
            Tk = np.interp(zk, z, T); pk = 10 ** np.interp(zk, z[good], np.log10(pw[good]))
            if pk < 1.2e-5:
                continue
            ax.plot(Tk, pk, "o", ms=3.5, color=col, mec="white", mew=0.6, zorder=6)
            left = Tk < 260.0                     # ATHAD's cold top: the label goes into the empty ice field on the left
            ax.annotate(f"{zk:g} km", (Tk, pk), (-5 if left else 6, 0 if left else -3), textcoords="offset points",
                        fontsize=7, color=col, va="center" if left else "top", ha="right" if left else "left", zorder=6)
    cond = [i for i, r in enumerate(c) if r[4] == "CONDENSING"]
    if cond and cond[0] > 0:                                                   # lowest condensing level (not the ground)
        i = cond[0]
        ax.plot(T[i], pw[i], mk, ms=8, mfc="white", mec=col, mew=1.8, zorder=5)
    n = int(np.argmin(abs(T - Tp)))
    if name == "ATHAD":                       # keep ATHAD's label below the AGNI text when that has moved down
        txy = (txy[0], txy[1] * EXTRA_SHIFT)
    ax.annotate(f"{name}\n{desc}", (T[n], pw[n]), txy, fontsize=8.5, color=INK,
                arrowprops=dict(arrowstyle="-", color=col, lw=1.0))
    ax.plot([], [], color=col, lw=2.0, marker=mk, ms=6, label=name)

for ex in a.extra:                                                             # extra ATHAD arms, same colour, other dashes
    path, it, lab, ls = ex.split(":", 3)
    c = read_column(path, int(it))
    T = np.array([r[1] for r in c]); pw = np.array([r[3] for r in c])
    ax.plot(T, pw, color=EPOCHS[0][1], lw=1.6, ls=ls, label=lab)
    ZOOM.append(("line", T, pw, dict(color=EPOCHS[0][1], lw=1.6, ls=ls, label=lab)))
    ax.plot(T[0], pw[0], "o", ms=6, mfc="white", mec=EPOCHS[0][1], mew=1.2, zorder=5)

if a.zoom:
    z0, z1, z2, z3 = map(float, a.zoom.split(","))
    ax.set_xlim(z0, z1); ax.set_ylim((z3, z2) if a.flip else (z2, z3))
    for t_ in list(ax.texts):                          # keep the small height marks, drop the long labels and arrows
        if t_.get_fontsize() > 7.5: t_.remove()
ax.legend(loc="upper right", frameon=False, fontsize=8.5, bbox_to_anchor=(1.0, 0.87)) if a.flip else \
    ax.legend(loc="lower right", frameon=False, fontsize=8.5, bbox_to_anchor=(1.0, 0.13))
if a.inset:
    sups = [z for z in ZOOM if z[0] == "sup" and z[4].any()]
    if a.inset != "auto":
        x0, x1, y0, y1 = map(float, a.inset.split(","))
    elif sups:                                  # the band with a margin: a factor 3 in p, 15 K in T
        _, Td_, Tdew_, pd_, sup_, _ = sups[0]
        x0, x1 = Td_[sup_].min() - 15.0, Tdew_[sup_].max() + 15.0
        y0, y1 = pd_[sup_].min() / 3.0, pd_[sup_].max() * 3.0
    else:
        x0, x1, y0, y1 = 190.0, 320.0, 1e-4, 1e-1
    axz.set_yscale("log"); axz.set_xlim(x0, x1); axz.set_ylim((y1, y0) if a.flip else (y0, y1))
    Tl_ = np.linspace(max(x0, TT), max(x1, TT + 1e-3), 200); Ti_ = np.linspace(x0, min(x1, TT), 200)
    if x1 > TT: axz.fill_between(Tl_, p_sat_liquid(Tl_), y1 * 10, color="#eef4fb", lw=0); axz.plot(Tl_, p_sat_liquid(Tl_), color=MUTED, lw=1.2)
    if x0 < TT: axz.fill_between(Ti_, p_sat_ice(Ti_), y1 * 10, color="#f1f1f1", lw=0); axz.plot(Ti_, p_sat_ice(Ti_), color=MUTED, lw=1.2)
    if x0 < TT < x1: axz.axvline(TT, color=MUTED, lw=0.8, ls=":")
    for z in ZOOM:
        if z[0] == "line": axz.plot(z[1], z[2], **{k: v for k, v in z[3].items() if k != "label"})
        else:
            _, Td_, Tdew_, pd_, sup_, col_ = z
            axz.fill_betweenx(pd_, Td_, Tdew_, where=sup_, color=col_, alpha=0.35, lw=0, zorder=2)
            k = np.flatnonzero(sup_)[np.argmax((Tdew_ - Td_)[sup_])]
            axz.annotate("supersaturated:\nvapour above\nsaturation", (0.5 * (Td_[k] + Tdew_[k]), pd_[k]),
                         (0.06, 0.06 if a.flip else 0.94), textcoords="axes fraction", fontsize=8, color=col_,
                         va="bottom" if a.flip else "top", arrowprops=dict(arrowstyle="-", color=col_, lw=0.8))
    axz.text(0.97, 0.97 if a.flip else 0.03, "ICE" if x1 <= TT else "", transform=axz.transAxes, ha="right",
             va="top" if a.flip else "bottom", fontsize=8.5, color=MUTED, weight="bold")
    axz.set_title("zoom", loc="left", fontsize=10, color=INK)
    axz.set_xlabel("temperature [K]")
    axz.grid(True, which="major", color=GRID, lw=0.6); axz.set_axisbelow(True)
    for s in ("top", "right"): axz.spines[s].set_visible(False)
    ind = ax.indicate_inset_zoom(axz, edgecolor=INK, alpha=0.8)
    cons = ind.connectors if hasattr(ind, "connectors") else ind[1]    # matplotlib >= 3.10 / older
    for cn in (cons or []): cn.set_visible(False)                       # they would cross the whole plot; the rectangle is enough
    ax.text(x1 + 4, y0, "zoom ->", fontsize=7.5, color=INK, va="top" if a.flip else "bottom", ha="left")
ax.set_xlabel("temperature [K]")
ax.set_ylabel("pressure [bar]  (solid: water vapour partial pressure; dashed: total)")
if a.km: ax.text(0.995, 0.005, "dots on the coloured curves: height above the ground in that column", transform=ax.transAxes, ha="right", va="bottom", fontsize=7.5, color=MUTED)
ax.grid(True, which="major", color=GRID, lw=0.6); ax.set_axisbelow(True)
for s in ("top", "right"): ax.spines[s].set_visible(False)
ax.set_title(a.title or "The three Hadean epochs on water's phase diagram", loc="left", fontsize=12, color=INK, pad=10)
note = a.note or (f"Equatorial column, iteration {a.iter} of each model's default run. Filled marker: the ground; "
                  "open marker: the lowest condensing level.")
fig.text(0.012, 0.012, f"{note}\nThe profiles are the models' own and are prescribed on their "
         "default branch -- not a converged climate. Curves: IAPWS saturation and sublimation.\n"
         "Grey: reference columns -- today's Earth and the pure-steam column computed here, AGNI (Nicholls et al. 2025) run here.\n"
         "Times after the Moon-forming impact: literature ranges -- magma ocean ~1-2 Myr (Zahnle et al. 2007) to ~30-500 Myr "
         "with tidal heating (van Dijk et al. 2025) --\nnot set by the models, which all run with the 4.4-billion-year-old faint Sun.",
         fontsize=7.5, color=MUTED)
fig.tight_layout(rect=(0, 0.10 + 0.017 * note.count("\n"), 1, 1))
fig.savefig(a.o)
print("wrote", a.o)
