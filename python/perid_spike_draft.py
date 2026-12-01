#!/usr/bin/env python3
"""The cloud spike of W1 (ATHAD_PERID, 58 N / S, 13.1 km): cause, and a DRAFT of the fixes. Model: W1, S1 (python/nocmerid_2026-12-01, spike_2026-12-01).
Offline: spike_2026-12-01/newton.cpp (one call, equal to S1 to 1e-6 g/kg), pump.cpp (repeated calls), ice_offline.py. No fix is in the model.
    python3 perid_spike_draft.py [../doc/perid_spike_draft.png]        (in ATHAD/python, after building newton and pump there)"""
import sys, io, os, subprocess, contextlib, re, numpy as np
S = os.path.abspath("../../ATHAD_PERID/python/spike_2026-12-01"); out = os.path.abspath(sys.argv[1] if len(sys.argv) > 1 else "../doc/perid_spike_draft.png")
sys.argv = sys.argv[:1]; sys.path.insert(0, S)
import pump as PM
D, IT = PM.D, PM.IT
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
INK, MUTED, GRID, RED, GRN, BLU, VIO = "#1f1f1f", "#6b6b6b", "#e6e6e6", "#c2410c", "#0f8a6d", "#257de0", "#8a5cd1"
plt.rcParams.update({"font.size": 10, "axes.edgecolor": MUTED, "xtick.color": MUTED, "ytick.color": MUTED, "text.color": INK, "axes.labelcolor": INK})
def newton(txt):
    o = subprocess.run([S + "/newton", "x", "20"], input=txt, capture_output=True, text=True).stdout.splitlines(); R = []
    for l in o: R.append([float(x) for x in re.findall(r"d(?:c|cloud|ice) ([-+][0-9.]+)", l)])
    return R                                                            # loop dc dcloud dice, clamp .., both ..
rows = {l.split()[0]: l for l in open(S + "/newton_in.txt").read().splitlines()}
fig, ax = plt.subplots(2, 3, figsize=(17.5, 11.4), dpi=110); ax = ax.ravel()
a = ax[0]; v = newton(rows["58N"] + "\n")[0]; w = .26
for b, (n, c, k) in enumerate((("vapour", MUTED, 0), ("cloud", BLU, 1), ("ice", GRN, 2))):
    y = [v[k], v[3 + k], v[6 + k]]; xs = np.arange(3) + (b - 1) * w; a.bar(xs, y, w - .02, color=c, label=n)
    for g, (X, q) in enumerate(zip(xs, y)):
        if abs(q) > .01: a.text(X, q + (.002 if q >= 0 else -.002), "%+.4f" % q, ha="center", va="bottom" if q >= 0 else "top", fontsize=8.6)
    if b == 2:
        for g, t in ((0, "ice %+.4f" % v[2]), (1, "ice 0"), (2, "vapour %+.5f\ncloud %+.4f\nice %+.4f" % (v[6], v[7], v[8]))): a.text(g + (.28 if g < 2 else 0), -.012, t, ha="center", va="top", fontsize=9)
a.axhline(0, color=INK, lw=.8); a.set_xticks(range(3)); a.set_xticklabels(["1. the loop", "2. clampAndFade", "both = the model"]); a.set(ylabel="change in one call [g/kg]", ylim=(-.092, .11)); a.legend(frameon=False, fontsize=9.5, loc="upper right", ncol=3); a.set_title("1  One call at 58°N: the ice comes back as cloud", loc="left", fontsize=12)
a = ax[1]; f = rows["58N"].split(); cl = np.arange(.04, .1201, .001); y = [r[8] * 1e3 for r in newton("".join("x %s %.9e %s %s\n" % (" ".join(f[1:4]), q * 1e-3, f[5], f[6]) for q in cl))]
a.plot(cl, y, color=VIO, lw=1.6, marker="o", ms=3.5); a.axhline(0, color=INK, lw=.8); a.axvline(.0706, color=MUTED, lw=1.2, ls=":"); a.text(.0722, 3.5, "0.0706 g/kg: cloud + ice the\nloop needs to evaporate", fontsize=9.5, va="center"); a.text(.0722, 1.1, "more cloud: all the ice\nbecomes cloud (-0.0007)", fontsize=9.5, va="center"); a.text(.0405, 5.9, "below about 0.049 the\nice goes too; there the\nloop does not settle", fontsize=9.2, va="center")
a.set(xlabel="cloud in the 58°N cell before the call [g/kg]", ylabel="ice change in one call [0.001 g/kg]"); a.set_title("2  OFFLINE: the outcome switches with the cloud", loc="left", fontsize=12)
a = ax[2]; n = list(range(0, 101, 5)); j = 32
a.plot(IT, [D["W1", it]["cl"][15, j] for it in IT], color=INK, lw=0, marker="D", ms=8, label="MODEL W1")
for ip, c, ls, t in ((1, RED, "-", "offline, with today's ice smoothing"), (0, GRN, "--", "offline, without ice smoothing")):
    a.plot([2 * k for k in n], [D["W1", 0]["cl"][15, j] if k == 0 else PM.run(0, ip, k, 0)[0][1, j] for k in n], color=c, lw=2.3, ls=ls, label=t)
a.set(xlabel="iteration (2 per call)", ylabel="cloud at 58°N, 13.1 km [g/kg]", ylim=(.05, .19)); a.legend(frameon=False, fontsize=9.5, loc="upper left"); a.set_title("3  The spike, from iteration 0", loc="left", fontsize=12)
a = ax[3]; lat = 90 - np.arange(181); z = slice(27, 40)
for m, ip, c, ls, t in ((0, 1, RED, "-", "today"), (0, 0, GRN, "--", "fix 1: no ice smoothing"), (2, 1, VIO, "-.", "fix 2: return each phase"), (3, 1, BLU, ":", "fix 3: one limit")):
    a.plot(lat[z], PM.run(m, ip, 100, 0)[0][1][z], color=c, lw=2.3, ls=ls, marker="o", ms=3.5, label=t)
a.plot(lat[z], D["W1", 0]["cl"][15][z], color=MUTED, lw=1.5, label="start: W1, iteration 0")
a.invert_xaxis(); a.set(xlabel="latitude [°N]", ylabel="cloud water [g/kg]", ylim=(.03, .205)); a.legend(frameon=False, fontsize=9.5, loc="upper left"); a.set_title("4  OFFLINE: after 100 calls (iteration 200)", loc="left", fontsize=12)
a = ax[4]; d = D["W1", 50]; p = d["p"] * 1e5; M = np.maximum(np.r_[p[:-1] - p[1:], p[-1:]], 0.); cs = np.cos((np.arange(181) / 180. - .5) * np.pi); cs[[0, -1]] = 0.; W = M * cs; Wm = np.minimum(W[:, :-1], W[:, 1:]); z0 = np.zeros((41, 1)); x = d["ice"].copy()
for _ in range(75):
    F = .25 * Wm * np.diff(x, axis=1); x = np.where(W > 0, x + (np.c_[F, z0] - np.c_[z0, F]) / np.where(W > 0, W, 1.), x)
q = slice(1, 31); a.plot(lat[q], d["ice"][16][q], color=MUTED, lw=2, label="MODEL W1, iteration 50"); a.plot(lat[q], D["W1", 200]["ice"][16][q], color=INK, lw=5, alpha=.3, label="MODEL W1, iteration 200"); a.plot(lat[q], x[16][q], color=RED, lw=2, ls="--", label="offline: only ice smoothing, 50 to 200")
a.set(xlabel="latitude [°N]", ylabel="ice at 14.6 km [g/kg]", ylim=(0, .0085)); a.legend(frameon=False, fontsize=9.5, loc="upper right"); a.set_title("5  Ice smoothing also carries ice to the pole", loc="left", fontsize=12)
a = ax[5]; a.axis("off"); a.text(0, 1, "DRAFT: three possible fixes", fontsize=13, va="top")
for i, (c, k, v) in enumerate(((INK, "Cause", "The loop stops at a limit between water and ice; clampAndFade\nat the ICE limit, and returns all of it as CLOUD. Ice smoothing\nkeeps bringing new ice to 58°."),
        (GRN, "Fix 1: no north-south ice smoothing", "+ Stops the supply; could also stop the polar ice (5).\n- The two limits still differ. Ice noise must be watched."),
        (VIO, "Fix 2: clampAndFade returns each phase", "Ice the loop took comes back as ice, the rest as cloud.\n+ Small change.  - The two limits still differ; elsewhere the\nloop can still not settle (2 rows, from iteration 50)."),
        (BLU, "Fix 3: the same limit in both steps", "The loop uses clampAndFade's limit (ice below 0 °C).\n+ Every row settles here.  - Larger change: about 0.01 g/kg\nless cloud and less ice here; cloud then exists at ice saturation."),
        (MUTED, "Offline limits", "One level, fixed T and p; no rain, wind or RK4."))):
    y = .93 - (0, .185, .335, .53, .74)[i]; a.text(0, y, k, fontsize=11, fontweight="bold", color=c, va="top"); a.text(0, y - .043, v, fontsize=9.8, va="top", linespacing=1.22)
for a in ax[:5]:
    a.grid(True, color=GRID, lw=.6, axis="y" if a is ax[0] else "both"); a.set_axisbelow(True)
    for e in ("top", "right"): a.spines[e].set_visible(False)
fig.suptitle("The cloud spike at 58° N and S, 13.1 km (ATHAD_PERID): cause, and a DRAFT of the fixes", x=.008, ha="left", fontsize=16)
fig.text(.008, .01, "Panel 1: newton.cpp, a copy of both steps with the model's own water formulas; its changes equal the trace run S1 (iteration 50) to 0.000001 g/kg at 56-60°N. Panel 2: the same cell with other cloud amounts. Panels 3 and 4: pump.cpp, repeated calls\n"
         "of both steps (plus the ice smoothing where stated), level 15, from W1's iteration 0. Panel 5: ice smoothing alone, from W1's iteration 50. Only points and curves marked MODEL are model results. No fix is in the model.", fontsize=9, color=MUTED)
fig.tight_layout(rect=(0, .05, 1, .97)); fig.savefig(out); print("wrote", out)
