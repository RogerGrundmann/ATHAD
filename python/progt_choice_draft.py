#!/usr/bin/env python3
"""Draft for HAD-PROG-T (2026-12-04): what sets the top ~60 km once densities() stops pinning it?
The user chose A (keep the prescription); C was then run for comparison. Second version: with the 40-it runs and the
saturation curves.

MODEL OUTPUT, equatorial column ('Column profile - equator') from the run logs:
    A  prescribed (default)          step2_2026-12-04/base1, it 40   (and run_1000 it 500, thin)
    B  ATM_PROGNOSTIC_T=1            step2_2026-12-04/b,     it 40   (and tskin_2026-11-28/run_T2 it 400, thin)
    C  ATM_PROGNOSTIC_T=2 (hybrid)   step2_2026-12-04/c,     it 40
    R  AGNI b1 (dry non-grey RCE, reference only): agni_benchmark/agni_b1_profile.csv
Saturation curves: IAPWS (family_phase.py's functions). Sketch of the options: drawn, not computed.

    python3 progt_choice_draft.py   ->  ../doc/progt_choice_draft.png
"""
import re
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

R_UNIV, M_H2O = 8314.46, 18.015
TC, PC, TT, PT = 647.096, 220.64, 273.16, 6.11657e-3


def p_sat_liquid(T):
    tau = 1.0 - T / TC
    a = (-7.85951783, 1.84408259, -11.7866497, 22.6807411, -15.9618719, 1.80122502)
    s = a[0]*tau + a[1]*tau**1.5 + a[2]*tau**3 + a[3]*tau**3.5 + a[4]*tau**4 + a[5]*tau**7.5
    return PC * np.exp(TC / T * s)


def p_sat_ice(T):
    th = T / TT
    a = (-0.212144006e2, 0.273203819e2, -0.610598130e1); b = (0.333333333e-2, 0.120666667e1, 0.170333333e1)
    return PT * np.exp(sum(ai * th**bi for ai, bi in zip(a, b)) / th)


def column(log, it):
    L = open(log, errors="replace").read().splitlines()
    h = [n for n, l in enumerate(L) if re.search(r"Column profile .* equator, iter %d\b" % it, l)][-1]
    rows = []
    for l in L[h + 2:]:
        f = l.split()
        if len(f) < 11 or not f[0].isdigit():
            break
        z, T, p, R, q, qs = float(f[1]), float(f[2]), float(f[3]), float(f[5]), float(f[6]), float(f[7])
        rows.append(dict(z=z, T=T, p=p, q=q, qs=qs, pw=q * R_UNIV / (M_H2O * R) * p))
    return rows


def balance(log, it):
    t = open(log, errors="replace").read()
    b = t[t.rfind("Planetary balance — iter %d\n" % it):]
    g = lambda k: re.search(k + r"[ .]*= *([-\d.]+)", b).group(1)
    ph = re.search(r"photosphere.*?= *([\d.]+) km, +T there = ([\d.]+)", b)
    sk = re.search(r"isothermal skin \.* = ([\d.]+) %", b)
    return dict(olr=g(r"outgoing long wave \(OLR\)"), imb=g(r"imbalance \(in - out\)"), zph=ph.group(1), Tph=ph.group(2), skin=sk.group(1))


S = "step2_2026-12-04/"
RUNS = [("A  prescribed (default)", "tab:blue", "o", S + "base1/run.log", 40),
        ("B  free everywhere", "tab:red", "s", S + "b/run.log", 40),
        ("C  hybrid: free above the t_skin crossing", "tab:green", "D", S + "c/run.log", 40)]
LONG = [("A, run_1000 it 500", "tab:blue", "run_1000/run.log", 500),
        ("B, tskin T2 it 400", "tab:red", "tskin_2026-11-28/run_T2/run.log", 400)]
cols = {r[0]: column(r[3], r[4]) for r in RUNS}
R = [tuple(map(float, l.split(",")[:2])) for l in open("agni_benchmark/agni_b1_profile.csv") if not l.startswith("#")]

fig = plt.figure(figsize=(16, 10))
fig.suptitle("HAD-PROG-T draft (2026-12-04, v2): what sets the top ~60 km?  The user kept A; B and C are comparisons.  "
             "Equatorial column, 40 it, 24 threads", fontsize=11)

ax = fig.add_axes([0.05, 0.36, 0.28, 0.57])
for name, col, mk, log, it in RUNS:
    c = cols[name]; ax.plot([r["T"] for r in c], [r["p"] for r in c], mk + "-", ms=3, c=col, label=name)
for name, col, log, it in LONG:
    c = column(log, it); ax.plot([r["T"] for r in c], [r["p"] for r in c], "-", lw=0.8, c=col, alpha=0.45, label=name + " (thin)")
ax.plot([t for p, t in R], [p / 1e5 for p, t in R], "-", c="0.45", lw=1.3, label="AGNI b1 (reference)")
ax.set_yscale("log"); ax.set_ylim(300, 1e-4); ax.set_xlim(100, 1600)
ax.axhspan(2e-4, 0.13, color="gold", alpha=0.15); ax.text(700, 0.004, "the top ~60 km", fontsize=9)
ax.axvline(221.1, c="k", ls=":", lw=0.7); ax.text(226, 100, "t_skin", fontsize=8, rotation=90)
ax.set_xlabel("T [K]"); ax.set_ylabel("total pressure [bar]"); ax.legend(fontsize=7.5, loc="lower left")
ax.set_title("MODEL OUTPUT: temperature profile", fontsize=10)

ph = fig.add_axes([0.40, 0.36, 0.30, 0.57])
Tl = np.linspace(TT, TC, 300); Ti = np.linspace(150, TT, 200)
ph.fill_between(Tl, p_sat_liquid(Tl), 1e3, color="#eef4fb", lw=0); ph.fill_between(Ti, p_sat_ice(Ti), 1e3, color="#f1f1f1", lw=0)
ph.plot(Tl, p_sat_liquid(Tl), c="0.35", lw=1.2); ph.plot(Ti, p_sat_ice(Ti), c="0.35", lw=1.2, label="IAPWS saturation / sublimation")
ph.text(330, 3e-1, "LIQUID", color="0.5", weight="bold", fontsize=9); ph.text(165, 2e-2, "ICE", color="0.5", weight="bold", fontsize=9)
ph.text(430, 1e-4, "VAPOUR", color="0.5", weight="bold", fontsize=9)
for name, col, mk, log, it in RUNS:
    c = [r for r in cols[name] if r["z"] > 180]
    ph.plot([r["T"] for r in c], [r["pw"] for r in c], mk + "-", ms=4, c=col, lw=1.6, label=name)
    if name.startswith("C"):
        for r in c:
            if r["z"] > 230:
                ph.annotate("%.0f km" % r["z"], (r["T"], r["pw"]), (6, 0), textcoords="offset points", fontsize=7, color=col, va="center")
ph.text(400, 2e-3, "C = A up to 244 km (the seam):\nthe blue curve lies under the green there", fontsize=7.5, color="0.3")
ph.set_yscale("log"); ph.set_xlim(150, 650); ph.set_ylim(1e-5, 3)
ph.set_xlabel("T [K]"); ph.set_ylabel("water vapour partial pressure [bar]")
ph.legend(fontsize=7.5, loc="lower right")
ph.set_title("MODEL OUTPUT on the IAPWS curves: the top (levels above 180 km)\nleft of / above the curve = supersaturated", fontsize=10)

sk = fig.add_axes([0.73, 0.36, 0.26, 0.57]); sk.axis("off"); sk.set_xlim(0, 3); sk.set_ylim(0, 1)
sk.set_title("SKETCH: what sets the temperature where", fontsize=10)
opts = [("A  keep\n(default)", ("t_skin,\nisothermal", "#9ecae1"), ("dry adiabat\nprescribed", "#c6dbef")),
        ("B  free\neverywhere", ("radiation +\nlatent heat", "#fcae91"), ("radiation +\ndry adjustm.", "#fee0d2")),
        ("C  hybrid", ("radiation +\nlatent heat", "#fcae91"), ("dry adiabat\nprescribed", "#c6dbef"))]
for n, (nm, top, deep) in enumerate(opts):
    x = n + 0.08
    sk.add_patch(plt.Rectangle((x, 0.62), 0.84, 0.22, fc=top[1], ec="k")); sk.text(x + 0.42, 0.73, top[0], ha="center", va="center", fontsize=8)
    sk.add_patch(plt.Rectangle((x, 0.12), 0.84, 0.50, fc=deep[1], ec="k")); sk.text(x + 0.42, 0.37, deep[0], ha="center", va="center", fontsize=8)
    sk.text(x + 0.42, 0.90, nm, ha="center", fontsize=9, weight="bold")
sk.text(0.0, 0.03, "C: the seam is the first level where A's adiabat\nfalls below t_skin (per column, sticky to the lid)", fontsize=7.5)

tab = fig.add_axes([0.05, 0.05, 0.92, 0.22]); tab.axis("off")
hdr = ["it 40", "OLR [W/m2]", "imbalance", "photosphere", "skin emission"] + ["q/q_sat, T  lev %d" % i for i in range(35, 41)]
rows = [hdr]
for name, col, mk, log, it in RUNS:
    b = balance(log, it); c = cols[name]
    rows.append([name.split(":")[0].split(" (")[0], b["olr"], b["imb"], "%s km, %s K" % (b["zph"], b["Tph"]), b["skin"] + " %"]
                + ["%.3g, %.0f K" % (c[i]["q"] / c[i]["qs"], c[i]["T"]) for i in range(35, 41)])
t = tab.table(cellText=rows, loc="upper center", cellLoc="center"); t.auto_set_font_size(False); t.set_fontsize(8); t.scale(1, 1.6)
for j in range(len(hdr)):
    t[0, j].set_text_props(weight="bold")
tab.text(0, 0.30, "q/q_sat from the column print (q_sat over the curve the model uses at that T); levels 35-40 = 234.5, 243.9, 254.4, "
         "266.0, 278.9, 293.4 km. 40 iterations: the free tops have NOT settled (B at 400 it = thin red line, left).", fontsize=8,
         transform=tab.transAxes)
fig.savefig("../doc/progt_choice_draft.png", dpi=100)
print("wrote ../doc/progt_choice_draft.png")
