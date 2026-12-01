#!/usr/bin/env python3
"""DRAFT: the three choices for smoothing vapour, cloud and ice in ATHAD_PERID (ATM_MOIST_SMOOTH = 0, 1 = B, 2 = C).
Top: how the vertical pass works (sketch, not to scale). Bottom: the vertical pass ALONE, applied n times offline to the saved equator cloud
of ../../ATHAD_PERID/python/moistgain_2026-12-01/G (k = 87, it 20). Arithmetic, not a model run.

    python3 perid_smoothing_draft.py [../doc/perid_smoothing_draft.png]        (run in ATHAD/python; prints the numbers)
"""
import sys, glob, numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
out = sys.argv[1] if len(sys.argv) > 1 else "../doc/perid_smoothing_draft.png"
G = "../../ATHAD_PERID/python/moistgain_2026-12-01/G/"
L = open(glob.glob(G + "out/*zonal*_20.vtk")[0], errors="replace").read().splitlines()
def fld(n):
    i = [a for a, l in enumerate(L) if l.startswith("SCALARS " + n + " ")][0] + 2; v = []
    while len(v) < 41 * 181: v += L[i].split(); i += 1
    return np.array(v[:41 * 181], float).reshape(41, 181)[:, 90]
p, cl = fld("Pressure_bar"), fld("CloudWater"); Z = []
for l in open(G + "run.log", errors="replace"):
    w = l.split()
    if len(w) >= 11 and w[0].isdigit() and int(w[0]) == len(Z) < 41: Z.append(float(w[1]))
z = np.array(Z); M = np.append(p[:-1] - p[1:], p[-1])
def old(q):                                                     # 1-2-1 in the level number, ground row included, clamped ends
    e = np.r_[q[0], q, q[-1]]; return q + .25 * (e[:-2] - 2 * q + e[2:])
def B(q):                                                       # flux form on the air rows
    F = .25 * np.minimum(M[1:-1], M[2:]) * (q[2:] - q[1:-1]); n = q.copy()
    I = np.where(M > 0, 1 / np.where(M > 0, M, 1), 0.)           # the saved pressure is rounded to 0 at the top; the model skips such rows too
    n[1:-1] += F * I[1:-1]; n[2:] -= F * I[2:]; return n
def C(q): return q.copy()
def run(f, n):
    q = cl.copy()
    for _ in range(n): q = f(q)
    return q
N = (10, 50, 250); R = {k: {n: run(f, n) for n in N} for k, f in (("0", old), ("B", B), ("C", C))}
tot = lambda q: (M * q).sum()
print("vertical pass alone, equator cloud: change of the total (ground + air) in % and cloud in the ground row [g/kg]")
for k in R: print(" ", k, "  ".join(f"n = {n}: {100 * (tot(R[k][n]) / tot(cl) - 1):+.2e} %, ground {R[k][n][0]:.3f}, max {R[k][n].max():.3f} at {z[R[k][n].argmax()]:.1f} km" for n in N))
assert abs(tot(R["B"][250]) / tot(cl) - 1) < 1e-12 and R["B"][250].min() >= 0 and (R["C"][250] == cl).all()

INK, MUTED, GRID, AIR, GND, RED, GRN = "#1f1f1f", "#6b6b6b", "#e6e6e6", "#e3eef9", "#e2d3bf", "#c2410c", "#0f8a6d"
plt.rcParams.update({"font.size": 10, "axes.edgecolor": MUTED, "xtick.color": MUTED, "ytick.color": MUTED, "text.color": INK, "axes.labelcolor": INK})
fig, ax = plt.subplots(2, 3, figsize=(16, 12), dpi=120, gridspec_kw=dict(height_ratios=[1.08, 1]))
T = ("0: today (default)", "1: option B", "2: option C")
S = ("Smooths neighbouring levels as if every\nlayer held the same amount of air.", "What one layer loses, the next one gains.\nThe ground row takes no part.", "No vertical smoothing.\nThe ground row takes no part.")
NOTE = ("Vapour: the ground row is put back afterwards,\nbut the air keeps what it took: water is created.\nCloud: the pass puts cloud into the ground row.",
        "The total water stays the same, but repeated\npasses still spread vapour and cloud to other\nlevels (bottom row).",
        "The smoothing spreads nothing vertically and\nleaves the ground row alone. Open question: does level-to-level\nnoise grow? It has to be tested with the RK4 fix.")
W = (6.4, 5.6, 4.8, 4.1)                                        # drawn widths of the air layers: the mass they hold (sketch only)
for n in range(3):
    a = ax[0, n]; a.set(xlim=(0, 10), ylim=(-2.75, 8.35)); a.axis("off"); a.set_title(T[n], loc="left", fontsize=14, fontweight="bold")
    a.text(0, 8.2, S[n], fontsize=10.5, va="top")
    a.add_patch(Rectangle((.4, 0), 7.2, 1.0, fc=GND, ec=MUTED)); a.text(4, .5, "ground row", ha="center", va="center", fontsize=10)
    for i, w in enumerate(W):
        a.add_patch(Rectangle((4 - w / 2, 1.5 + 1.4 * i), w, .95, fc=AIR, ec=MUTED)); a.text(4, 1.97 + 1.4 * i, f"air level {i + 1}", ha="center", va="center", fontsize=10)
    def arrow(y0, y1, col, dx=0, style="<->"): a.annotate("", (4 + dx, y1), (4 + dx, y0), arrowprops=dict(arrowstyle=style, color=col, lw=2.2, shrinkA=0, shrinkB=0), zorder=6)
    if n < 2:
        for i in range(3): arrow(2.22 + 1.4 * i, 3.15 + 1.4 * i, RED if n == 0 else GRN, 1.55)
    if n == 0:
        arrow(.75, 1.75, RED, 1.55); a.text(7.75, 4.6, "amounts don't\nmatch when the\nlayers differ\nin air mass", color=RED, fontsize=9.5, va="center")
        a.annotate("vapour only:\nput back\nafterwards", (7.6, .5), (8.0, 1.9), color=RED, fontsize=9.5, va="center", arrowprops=dict(arrowstyle="->", color=RED, lw=1.6))
    else:
        a.plot([.4, 7.6], [1.25, 1.25], color=INK, lw=3, zorder=7); a.text(7.75, 1.25, "no exchange", fontsize=9.5, va="center")
        if n == 1: a.text(7.75, 4.6, "equal amounts\nout and in", color=GRN, fontsize=9.5, va="center")
        else: a.text(7.75, 4.6, "no vertical\nsmoothing; wind\nand turbulence\nstill mix", color=MUTED, fontsize=9.5, va="center")
    a.text(0, -.45, NOTE[n], fontsize=10.2, va="top")
xm = 1.08 * cl.max()
for n, k in enumerate("0BC"):
    a = ax[1, n]; m = z < 25
    a.plot(cl[m], z[m], color=INK, lw=2, ls="--", marker="o", ms=4, mfc="white", label="saved profile", zorder=6)
    for c, col in zip(N, ("#8ccbb7", "#3f9f86", "#07523f")):
        if k != "C": a.plot(R[k][c][m], z[m], color=col, lw=2.2, label=f"after {c} passes")
    if k == "C": a.plot(R[k][250][m], z[m], color="#07523f", lw=2.2, label="after 10, 50 and 250 passes (same)", zorder=5)
    d = 100 * (tot(R[k][250]) / tot(cl) - 1)
    tx = {"0": f"after 250 passes:\ntotal {d:+.1f} %\nground row {R[k][250][0]:.2f} g/kg of cloud", "B": f"after 250 passes:\ntotal unchanged\nground row unchanged", "C": "the vertical profile\ndoes not change"}[k]
    a.text(.97, .55, tx, transform=a.transAxes, ha="right", va="top", fontsize=10)
    a.set(xlim=(-.03, xm), ylim=(0, 25), xlabel="cloud water [g/kg]", ylabel="height [km]"); a.legend(loc="upper right", frameon=False, fontsize=9.5)
    a.set_title("Calculated: the vertical pass alone, repeated", loc="left", fontsize=11); a.grid(True, color=GRID, lw=.6); a.set_axisbelow(True)
    for s in ("top", "right"): a.spines[s].set_visible(False)
fig.suptitle("DRAFT: three choices for smoothing vapour, cloud and ice in ATHAD_PERID", x=.012, ha="left", fontsize=16)
fig.text(.012, .012, "The arrows show the smoothing only: wind and turbulence (in RK4) mix water between the layers in all three. All three keep the horizontal smoothing (not drawn);\n temperature smoothing is not changed. Top: sketch, not to scale; a wider box holds more air. "
         "Bottom: the equator's saved cloud (run G, k = 87, iteration 20) with only the vertical pass, repeated: a calculation, NOT a model run.\n"
         "Condensation, precipitation, densities(), RK4 and bcRadius() (it overwrites the ground row's cloud with an extrapolation) are left out,\nand today RK4 drops what the smoothing in the time loop does. 250 passes = 500 iterations (one pass every second iteration).", fontsize=9, color=MUTED)
fig.tight_layout(rect=(0, .055, 1, .985)); fig.savefig(out); print("wrote", out)
