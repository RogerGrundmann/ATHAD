#!/usr/bin/env python3
"""DRAFT: idealised guide curves for the three Hadean epochs on water's phase diagram (NOT a climate solution).

One panel per epoch: the model's own water partial pressure (colour, as family_phase.py reads it) against idealised guides (ink):
  below the clouds   ATHAD only: the dry adiabat of its well-mixed gas from 1500 K, 250 bar; or AGNI's dry equilibrium (benchmark b1)
                     up to where it meets saturation. ATHAD_COND and ATHAD_PERID start saturated at their configured equatorial seas.
  cloudy layer       saturated pseudoadiabat, condensate removed at once, ideal gas, ANY water content (per kg of dry gas, r = eps e/p_d):
                        dlnT/dlnp_d = (R_d + r L/T) / (cp_d + r cp_v + r (dln e/dlnT) (L/T - R_v))
                     (ds_d + r ds_v + (L/T) dr = 0). For COND and PERID also the same T(p) with the water at 70 % of saturation.
  above              from the level where T reaches T_TOP: isothermal, constant water share. T_TOP is a CHOICE, drawn as a range:
                     221 K (the models' grey t_skin) and 190 K (about Earth's tropical cold point; illustrative only).
T(p) IS UNCERTAIN WHERE STEAM IS DENSE: dln e/dlnT is the IAPWS slope, while L and R_v are ideal-gas. At ATHAD_COND's sea the ideal-gas
slope L/(R_v T) is 21 % smaller, and that choice alone moves the lapse rate 3.82 -> 4.75 K/km (the models' moistLapse(), which uses the
ideal slope: 4.84; with the IAPWS slope: 3.92 -- so the two FORMULAS agree within ~3 %, the slope is the difference). PERID: 5.58 / 5.67.
Neither treats real steam consistently. The drawn lines (p_H2O against T) do not depend on it in the saturated layer; the total pressure,
the water share and the csv do. Printed for both slopes.
Not included: radiation, clouds, real-gas effects, sinking air other than the 70 % version, supersaturation.

    python3 family_phase_guide.py [-o ../doc/family_phase_guide_draft.png]     (also writes the guides as .csv beside it)
"""
import argparse, csv, math, re
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

RS = 8.314462618
TC, PC, TT, PT = 647.096, 220.64, 273.16, 6.11657e-3
M = dict(H2O=.018015, CO2=.044010, N2=.028014, CH4=.016043, NH3=.017031, H2=.002016, CO=.028010, SO2=.064066)
RV = RS / M["H2O"]
T_TOPS = (221.0, 190.0)

def psat(T):                                                    # bar, IAPWS liquid / IAPWS 2011 ice, as family_phase.py
    if T >= TT:
        t = 1.0 - T / TC
        a = (-7.85951783, 1.84408259, -11.7866497, 22.6807411, -15.9618719, 1.80122502)
        return PC * math.exp(TC / T * (a[0]*t + a[1]*t**1.5 + a[2]*t**3 + a[3]*t**3.5 + a[4]*t**4 + a[5]*t**7.5))
    th = T / TT
    a = (-0.212144006e2, 0.273203819e2, -0.610598130e1); b = (0.333333333e-2, 0.120666667e1, 0.170333333e1)
    return PT * math.exp(sum(x * th**y for x, y in zip(a, b)) / th)
def beta(T, h=1e-3):                                            # dln e/dlnT along the curve actually drawn
    return T * (math.log(psat(T + h)) - math.log(psat(T - h))) / (2 * h)
def L_of(T):                                                    # the models' latent heat (Watson + fusion below 273.16 K)
    return 2.501e6 * ((TC - T) / (TC - 273.15))**0.38 + (0.0 if T >= TT else 3.337e5)
def shomate(T, A, B, C, D, E):
    t = min(max(T, 298.0), 2000.0) * 1e-3
    return A + B*t + C*t*t + D*t**3 + E/(t*t)
def cpv(T):  return shomate(T, 30.09200, 6.832514, 6.793435, -2.534480, 0.082139) / M["H2O"]
def cpc(T):  return shomate(T, 24.99735, 55.18696, -33.69137, 7.948387, -0.136638)          # molar, CO2
def cpb(T):  return shomate(T, 28.98641, 1.853978, -9.647459, 16.63537, 0.000117)           # molar, background (as the models)

class Dry:                                                      # everything but water, from the mole fractions
    def __init__(s, x):
        d = {k: v for k, v in x.items() if k != "H2O"}; n = sum(d.values())
        s.M = sum(v * M[k] for k, v in d.items()) / n; s.xc = d["CO2"] / n; s.R = RS / s.M
    def cp(s, T): return (s.xc * cpc(T) + (1 - s.xc) * cpb(T)) / s.M

IDEAL_SLOPE = False                                             # True: L/(R_v T) in place of the IAPWS slope (sensitivity print only)
def dlnT_dlnpd(T, pd, d):
    e, b, L = psat(T), (L_of(T) / (RV * T) if IDEAL_SLOPE else beta(T)), L_of(T)
    r = (M["H2O"] / d.M) * e / pd
    return (d.R + r * L / T) / (d.cp(T) + r * cpv(T) + r * b * (L / T - RV))

def moist(T0, p0, d, Tmin, n=4000):                             # saturated ascent; T is the variable -> any water content
    lnT = np.linspace(math.log(T0), math.log(Tmin), n); lnpd = math.log(p0 - psat(T0)); out = [(T0, p0, psat(T0))]
    for a, b in zip(lnT[:-1], lnT[1:]):
        h = b - a
        k1 = 1 / dlnT_dlnpd(math.exp(a), math.exp(lnpd), d)
        k2 = 1 / dlnT_dlnpd(math.exp(a + h/2), math.exp(lnpd + h/2 * k1), d)
        lnpd += h * k2
        T = math.exp(b); e = psat(T); out.append((T, math.exp(lnpd) + e, e))
    return np.array(out)

def top(row, floor):                                            # isothermal, constant water share, down to the plot floor
    T, p, e = row; f = np.geomspace(1.0, min(1.0, floor / e), 40)
    return np.column_stack([np.full(40, T), p * f, e * f])

def dry_to_sat(T0, p0, xw, d):                                  # dry adiabat of the well-mixed gas until x p = psat
    qv = xw * M["H2O"] / (xw * M["H2O"] + (1 - xw) * d.M); R = qv * RV + (1 - qv) * d.R
    out = [(T0, p0, xw * p0)]; T, lnp = T0, math.log(p0)
    while True:
        Tn = T - 0.1; Tm = 0.5 * (T + Tn)
        lnp += (qv * cpv(Tm) + (1 - qv) * d.cp(Tm)) / R * math.log(Tn / T); T = Tn; p = math.exp(lnp)
        if T < TC and xw * p >= psat(T): return np.array(out)
        out.append((T, p, xw * p))

# ---- checks (printed) --------------------------------------------------------------------------------------------------
def checks():
    air = Dry(dict(H2O=0, CO2=0.0, N2=1.0)); air.M = .02896; air.R = RS / .02896; air.cp = lambda T: 1005.0
    T, p = 300.0, 1.0; e = psat(T); pd = p - e; s = dlnT_dlnpd(T, pd, air)
    # dp = dp_d + de with dln e = beta dlnT -> dlnT/dlnp
    g_p = s * p / (pd + e * beta(T) * s); r = M["H2O"] / air.M * e / pd; R = (air.R + r * RV) / (1 + r)
    print(f"check Earth 300 K, 1000 hPa: {9.8066 / R * g_p * 1e3:.2f} K/km (standard value ~3.7-3.8)")
    d = Dry(EP["ATHAD"]["x"]); pd = 1e-7 * psat(500.0); s = dlnT_dlnpd(500.0, pd, d); e = psat(500.0)
    print(f"check pure-steam limit, 500 K: dlnT/dlnp = {s * (pd + e) / (pd + e * beta(500.0) * s):.5f}, saturation curve 1/beta = {1 / beta(500.0):.5f}")
    for n in ("ATHAD_COND", "ATHAD_PERID"):                     # the models' moistLapse() at the sea, same L, cp
        q = EP[n]; d = Dry(q["x"]); T, p = q["T"], q["p"]; e = psat(T); x = e / p; pd = p - e
        s = dlnT_dlnpd(T, pd, d); gp = s * p / (pd + e * beta(T) * s); m = x * M["H2O"] + (1 - x) * d.M
        R = RS / m; qv = x * M["H2O"] / m; cp = qv * cpv(T) + (1 - qv) * d.cp(T); L = L_of(T); A = x * M["H2O"] * d.M / m**2
        print(f"check {n} at the sea: this script {9.8066 / (R * 1.0) * gp * 1e3:.2f} K/km, the models' moistLapse form "
              f"{9.8066e3 * (1 + L*A/(R*T)) / (cp + L*L*A/(RV*T*T)):.2f} K/km; ideal-gas L/(R_v T) / beta = {L/(RV*T)/beta(T):.3f}")

EP = {
  "ATHAD":       dict(T=1500.0, p=250.0, col="#f47230", mk="o", xlim=(100, 1550), sub="250 bar steam over a magma ocean",
                      x=dict(H2O=.800, CO2=.100, N2=.030, CH4=.014, NH3=.014, H2=.014, CO=.014, SO2=.014)),
  "ATHAD_COND":  dict(T=513.15, p=60.0, col="#00b894", mk="s", xlim=(150, 560), sub="60 bar over a 240 °C sea",
                      x=dict(H2O=.5578, CO2=.3459, N2=.0263, CH4=.014, NH3=.014, H2=.014, CO=.014, SO2=.014)),
  "ATHAD_PERID": dict(T=358.15, p=12.5, col="#257de0", mk="D", xlim=(150, 400), sub="12.5 bar over an 85 °C ocean",
                      x=dict(H2O=.0463, CO2=.7417, N2=.159, CH4=.0106, NH3=.0106, H2=.0106, CO=.0106, SO2=.0106)),
}

def read_column(path, it):                                      # as family_phase.py: T, water partial pressure
    L = open(path, errors="replace").read().splitlines()
    h = [n for n, l in enumerate(L) if re.search(r"Column profile .* equator, iter %d\b" % it, l)][-1]
    out = []
    for l in L[h + 2:]:
        f = l.split()
        if len(f) < 11 or not f[0].isdigit(): break
        T, p, R, q = float(f[2]), float(f[3]), float(f[5]), float(f[6])
        out.append((T, q * RS / (M["H2O"] * R) * p))
    return np.array(out)

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--iter", type=int, default=500)
    ap.add_argument("--agni", default="agni_benchmark/agni_b1_profile.csv")
    ap.add_argument("-o", default="../doc/family_phase_guide_draft.png")
    a = ap.parse_args()
    checks()
    FLOOR = 1e-8
    INK, MUTED, GRID = "#1f1f1f", "#6b6b6b", "#e6e6e6"
    plt.rcParams.update({"font.size": 9.5, "axes.edgecolor": MUTED, "xtick.color": MUTED, "ytick.color": MUTED, "text.color": INK,
                         "axes.labelcolor": INK})
    fig, axs = plt.subplots(1, 3, figsize=(13.2, 6.2), dpi=150, sharey=True)
    table = []
    def keep(ep, guide, part, arr):
        idx = np.unique(np.linspace(0, len(arr) - 1, 60).astype(int))
        for T, p, e in arr[idx]: table.append([ep, guide, part, f"{T:.2f}", f"{p:.5e}", f"{e:.5e}", f"{e/p:.5f}", f"{e/psat(T):.4f}" if T < TC else ""])
    for ax, (name, q) in zip(axs, EP.items()):
        d = Dry(q["x"]); Tmin = min(T_TOPS)
        Ts = np.linspace(150, min(TC, q["xlim"][1]), 600)
        ax.plot(Ts, [psat(t) for t in Ts], color=MUTED, lw=1.1, zorder=2)
        if q["xlim"][1] > TC: ax.axvline(TC, color=MUTED, lw=0.8, ls=":"); ax.plot([TC], [PC], "o", ms=4, color=MUTED)
        guides = []
        if name == "ATHAD":
            lo = dry_to_sat(q["T"], q["p"], q["x"]["H2O"], d); guides.append(("dry adiabat below", lo, "-"))
            A = np.loadtxt(a.agni, delimiter=",", comments="#"); A = A[np.argsort(-A[:, 0])]; xw = q["x"]["H2O"]; pts = []
            for P, T in A[:, :2]:
                if T < TC and xw * P / 1e5 >= psat(T): break
                pts.append((T, P / 1e5, xw * P / 1e5))
            T1, p1, _ = pts[-1]; T2, p2 = T, P / 1e5            # the crossing, interpolated between the two AGNI levels
            f = np.linspace(0, 1, 2001); Tc = T1 + f * (T2 - T1); pc = np.exp(np.log(p1) + f * (math.log(p2) - math.log(p1)))
            n = int(np.argmax([xw * pp >= psat(t) for t, pp in zip(Tc, pc)])); pts.append((Tc[n], pc[n], xw * pc[n]))
            guides.append(("AGNI (b1) below", np.array(pts), (0, (5, 2))))
        else:
            guides.append(("saturated from the sea", np.array([(q["T"], q["p"], psat(q["T"]))]), "-"))
        for gname, low, ls in guides:
            T0, p0, _ = low[-1]
            mo = moist(T0, p0, d, Tmin)
            if len(low) > 1: ax.plot(low[:, 0], low[:, 2], color=INK, lw=1.6, ls=ls, zorder=4); keep(name, gname, "below the clouds", low)
            ax.plot(mo[:, 0], mo[:, 2], color=INK, lw=1.6, ls=ls, zorder=4); keep(name, gname, "saturated", mo)
            print(f"{name} / {gname}: saturated from T = {T0:.1f} K, p = {p0:.4g} bar, water share {psat(T0)/p0:.4f}")
            IDEAL_SLOPE = True; alt = moist(T0, p0, d, Tmin); IDEAL_SLOPE = False
            for Tt in T_TOPS:
                w = alt[np.argmin(abs(alt[:, 0] - Tt))]
                print(f"    at {w[0]:.1f} K with the ideal-gas slope: p = {w[1]:.4g} bar, water share of the gas = {w[2]/w[1]:.3e}")
                row = mo[np.argmin(abs(mo[:, 0] - Tt))]; tp = top(row, FLOOR)
                print(f"    at {row[0]:.1f} K: p = {row[1]:.4g} bar, water share of the gas = {row[2]/row[1]:.3e}")
                keep(name, gname, f"above {Tt:.0f} K", tp)
                ax.plot(tp[:, 0], tp[:, 2], color=INK, lw=1.2, ls=":", zorder=4)
        if name != "ATHAD":
            ax.fill_between(mo[:, 0], 0.7 * mo[:, 2], mo[:, 2], color=INK, alpha=0.18, lw=0, zorder=3)
            ax.plot(mo[:, 0], 0.7 * mo[:, 2], color=INK, lw=0.9, ls="--", zorder=4)
            s70 = mo.copy(); s70[:, 2] *= 0.7; keep(name, "70 % RH on the same T(p)", "70 % RH", s70)
        c = read_column({"ATHAD": "run_1000/run.log"}.get(name, f"../../{name}/python/run_1000/run.log"), a.iter)
        c = c[c[:, 1] > 0]
        ax.plot(c[:, 0], c[:, 1], color=q["col"], lw=2.2, zorder=5, solid_capstyle="round")
        ax.plot(c[0, 0], c[0, 1], q["mk"], ms=8, color=q["col"], mec="white", mew=1.5, zorder=6)
        ax.set_yscale("log"); ax.set_ylim(FLOOR, 1000); ax.set_xlim(*q["xlim"]); ax.grid(True, color=GRID, lw=0.6); ax.set_axisbelow(True)
        for s in ("top", "right"): ax.spines[s].set_visible(False)
        ax.set_title(f"{name}\n{q['sub']}", loc="left", fontsize=10.5); ax.set_xlabel("temperature [K]")
        for Tt, dx, ha in ((221.0, 4, "left"), (190.0, -4, "right")):
            ax.annotate(f"{Tt:.0f}" if name == "ATHAD" and Tt < 200 else f"{Tt:.0f} K", (Tt, FLOOR * 1.6), (dx, 0), textcoords="offset points",
                        fontsize=8, color=MUTED, ha=ha)
    axs[0].set_ylabel("water vapour partial pressure [bar]")
    H = [plt.Line2D([], [], color=MUTED, lw=1.1), plt.Line2D([], [], color=INK, lw=1.6), plt.Line2D([], [], color=INK, lw=1.6, ls=(0, (5, 2))),
         plt.Rectangle((0, 0), 1, 1, fc=INK, alpha=0.18, ec="none"), plt.Line2D([], [], color=INK, lw=1.2, ls=":"),
         tuple(plt.Line2D([], [], color=q["col"], lw=2.2, marker=q["mk"], ms=6) for q in EP.values())]
    from matplotlib.legend_handler import HandlerTuple
    fig.legend(H, ["saturation curve (liquid / ice)", "guide (ATHAD: dry adiabat below the clouds)", "ATHAD guide from AGNI's dry equilibrium (b1)",
                   "guide, 70–100 % relative humidity", "guide top: constant 221 or 190 K (chosen) and water share (computed)",
                   "the models, run_1000 of 27 Nov (marker: the ground)"], handler_map={tuple: HandlerTuple(ndivide=None)},
               loc="lower center", ncol=3, frameon=False, fontsize=8.5, bbox_to_anchor=(0.5, 0.075), handlelength=3.4)
    fig.suptitle("DRAFT: idealised guide curves, not a climate solution", x=0.012, ha="left", fontsize=13, y=0.975)
    fig.text(0.012, 0.012, f"Models: equatorial column, iteration {a.iter} of each default run_1000 (2026-11-27); prescribed profiles, not a converged climate. "
             "Temperature ranges differ between panels; the pressure axis is shared.\nGuides: configured equatorial surfaces; saturated layer = ideal-gas "
             "pseudoadiabat with all condensate removed at once. No radiation or clouds; real-steam effects are not treated consistently. The saturation curve is a ceiling, not a target:\n"
             "real columns can lie below it. 221 K is the models' own grey skin temperature, 190 K about Earth's tropical cold point; neither is a prediction.",
             fontsize=7.8, color=MUTED, va="bottom")
    fig.tight_layout(rect=(0, 0.17, 1, 1.0))
    fig.savefig(a.o)
    with open(re.sub(r"\.png$", ".csv", a.o), "w", newline="") as f:
        w = csv.writer(f); w.writerow(["epoch", "guide", "part", "T_K", "p_total_bar", "p_H2O_bar", "water_mole_fraction", "p_H2O_over_psat"]); w.writerows(table)
    print("wrote", a.o, "and the .csv,", len(table), "rows")
