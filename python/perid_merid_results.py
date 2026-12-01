#!/usr/bin/env python3
"""RESULTS of the meridional smoothing in flux form (ATM_MOIST_SMOOTH = 1, 2) in ATHAD_PERID: MODEL RUNS R1 (old pass, ../../ATHAD_PERID/python/
rkbase_2026-12-01) and R2 (flux form, meridflux_2026-12-01): 20 iterations, option C + ATM_SAT_PHASE_AVAIL=1 + ATM_RK_MOIST_BASE=1.
Panel 1 is a sketch. Nothing is drawn before R2 has finished.

    python3 perid_merid_results.py [../doc/perid_merid_results.png]        (run in ATHAD/python)
"""
import sys, re, os, glob, numpy as np
import family_phase_guide as g
plt = g.plt; out = sys.argv[1] if len(sys.argv) > 1 else "../doc/perid_merid_results.png"
P = "../../ATHAD_PERID/python/"; DIR = {"R1": P + "rkbase_2026-12-01/R1", "R2": P + "meridflux_2026-12-01/R2"}
if not os.path.exists(DIR["R2"] + "/exit") or open(DIR["R2"] + "/exit").read().strip() != "0": sys.exit("R2 has not finished cleanly: nothing drawn")
ARMS = (("R1", "#c2410c", "s", "old smoothing (R1)"), ("R2", "#0f8a6d", "o", "new smoothing (R2)")); T = {a: open(DIR[a] + "/run.log", errors="replace").read() for a in DIR}
Mn, Mw = g.Dry(g.EP["ATHAD_PERID"]["x"]).M, g.M["H2O"]
def col(a, it=20):
    L = open(glob.glob(f"{DIR[a]}/out/*zonal*_{it}.vtk")[0], errors="replace").read().splitlines()
    def f(n):
        i = [k for k, l in enumerate(L) if l.startswith("SCALARS " + n + " ")][0] + 2; v = []
        while len(v) < 41 * 181: v += L[i].split(); i += 1
        return np.array(v[:41 * 181], float).reshape(41, 181)
    t, p, q = f("Temperature") + 273.15, f("Pressure_bar"), f("H2O")
    return dict(r=(p * (q / Mw) / (q / Mw + (1 - q) / Mn) / np.vectorize(g.psat)(t))[:, 90], cl=f("CloudWater"), ice=f("CloudIce")[:, 90])
Z = []
for l in T["R1"].splitlines():
    w = l.split()
    if len(w) >= 11 and w[0].isdigit() and int(w[0]) == len(Z) < 41: Z.append(float(w[1]))
z = np.array(Z); s = slice(1, 19)
air = {a: [(int(i), float(x)) for i, x in re.findall(r"iter (\d+), air rows only, post-RK4: (\S+)", T[a])] for a in T}
step = {a: [float(x) for x in re.findall(r"air rows only, post-moist: \S+ \(change (\S+)\)", T[a])] for a in T}
real = [float(x) for x in re.findall(r"current masses, post-moist: \S+ mm \(change \S+ mm, (\S+) %\)", T["R2"])]
cond = {a: [float(x) for x in re.findall(r"\[moist budget\] SaturationAdjustment +(\S+)", T[a])] for a in T}
for a in T: print(a, "moist step, frozen weights, last [%]:", step[a][-1], "| air rows, it 2 -> 20 [%]:", air[a][-1][1] - air[a][0][1], "| condensation, last [%]:", cond[a][-1])
print("R2, moist step, current masses, largest [%]:", max(map(abs, real)))
INK, MUTED, GRID, RED, GRN = "#1f1f1f", "#6b6b6b", "#e6e6e6", "#c2410c", "#0f8a6d"
plt.rcParams.update({"font.size": 10, "axes.edgecolor": MUTED, "xtick.color": MUTED, "ytick.color": MUTED, "text.color": INK, "axes.labelcolor": INK})
fig, ax = plt.subplots(2, 3, figsize=(17, 11), dpi=110); ax = ax.ravel()
a = ax[0]; a.axis("off"); a.set(xlim=(0, 10), ylim=(0, 10)); a.set_title("1  Sketch: area of each latitude band, equator to pole", loc="left", fontsize=12)
for i, (lat, y) in enumerate(((0, 1.0), (30, 2.75), (60, 4.5), (80, 6.25))):
    w = 6.4 * np.cos(np.radians(lat)); a.add_patch(plt.Rectangle((3.6 - w / 2, y), w, 1.1, fc="#e3eef9", ec=MUTED)); a.text(7.1, y + .55, f"{lat}°", va="center", fontsize=10.5)
for y in (2.1, 3.85, 5.6): a.annotate("", (3.6, y + .65), (3.6, y), arrowprops=dict(arrowstyle="<->", color=GRN, lw=2.2))
a.text(0, 9.6, "Old: every cell counted the same, so a wide band\nand a narrow one did not exchange equal amounts.", color=RED, va="top", fontsize=10.3)
a.text(0, 8.4, "New: area x air mass counts; what one band loses,\nthe next one gains.", color=GRN, va="top", fontsize=10.3)
a.text(0, .55, "Not to scale in height; real neighbours are 1° apart.", fontsize=9, color=MUTED)
for n, c, mk, lab in ARMS:
    kw = dict(color=c, marker=mk, ms=6, lw=2, mec="white", mew=.8, label=lab, zorder=5); it = [i for i, _ in air[n]]; d = col(n)
    ax[1].plot(it, [x - air[n][0][1] for _, x in air[n]], **kw); ax[2].plot(it, step[n][:len(it)], **kw); ax[3].plot(d["r"][s], z[s], **kw); ax[4].plot(d["ice"][s], z[s], **kw)
    ax[5].plot(90 - np.arange(181), d["cl"][15], color=c, lw=2, label=lab, ls="-" if n == "R1" else "--", zorder=5 + (n == "R2"))
ax[2].plot([i for i, _ in air["R2"]], real, color=INK, ls=":", lw=2, label="new smoothing, actual air masses", zorder=7)
for n, (t, x, y) in enumerate((("2  Water in the air levels since iteration 2", "iteration", "change [% of the water], fixed weights"), ("3  Water change in each moist step", "iteration", "% of the water (solid: fixed weights)"),
        ("4  Vapour / saturation, equator, iteration 20", "vapour / saturation", "height [km]"), ("5  Cloud ice, equator, iteration 20", "cloud ice [g/kg]", "height [km]"),
        (f"6  Cloud water at {z[15]:.1f} km, all latitudes, iteration 20", "latitude [°N]", "cloud water [g/kg]")), start=1):
    b = ax[n]; b.set_title(t, loc="left", fontsize=12); b.set(xlabel=x, ylabel=y); b.grid(True, color=GRID, lw=.6); b.set_axisbelow(True); b.legend(frameon=False, fontsize=9.5, loc="best")
    for e in ("top", "right"): b.spines[e].set_visible(False)
for n in (1, 2): ax[n].set_xticks(range(2, 21, 2)); ax[n].axhline(0, color=MUTED, lw=.8)
ax[3].axvline(1, color=MUTED, lw=1); ax[3].set_xlim(.975, 1.005)
fig.suptitle("RESULTS: meridional smoothing that conserves water, ATHAD_PERID (model runs, used only by options B and C)", x=.008, ha="left", fontsize=15)
fig.text(.008, .01, "Runs R1 and R2: 20 iterations, 24 threads, the same settings (option C, ATM_SAT_PHASE_AVAIL=1, ATM_RK_MOIST_BASE=1, ATM_RATE_SCALE off); only the meridional smoothing differs. Zonal slice k = 87; profiles: levels 1-18, after densities().\n"
         "Panels 2 and 3: global, air levels only; the fixed weights only approximate the real air masses (dotted line: the model's own masses, printed in R2 only). Not a converged climate.", fontsize=9.2, color=MUTED)
fig.tight_layout(rect=(0, .05, 1, .97)); fig.savefig(out); print("wrote", out)
