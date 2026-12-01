"""OFFLINE arithmetic for the draft of option 3 on the CLOUD WATER (no model run): V1's own saved state at iteration 50 (../../ATHAD_PERID/python/
novmerid_2026-12-01: no vapour smoothing, today's cloud smoothing). 75 moist calls = it 50 -> 200 of the cloud pass alone: no condensation, rain, wind or RK4.
today: F = 0.25 min(W) dq.  none: no pass.  opt3: F = -(1/16) min(W) d3q, only down the gradient and at most 0.25 min(W) |dq|, no flux at a face whose
formula needs a pole row.  opt3raw: without that limiter. W = cos(lat) dp; the pole rows have W = 0."""
import io, os, sys, contextlib, numpy as np
B = os.path.abspath(os.path.dirname(os.path.abspath(__file__)) + "/../../ATHAD_PERID/python/novmerid_2026-12-01"); sys.path.insert(0, B)
with contextlib.redirect_stdout(io.StringIO()):
    from cmp import D, Z, IT
d0, d1 = D["V1", 50], D["V1", 200]; p = d0["p"] * 1e5; M = np.maximum(np.r_[p[:-1] - p[1:], p[-1:]], 0.)
c = np.cos((np.arange(181) / 180. - .5) * np.pi); c[[0, -1]] = 0.; W = M * c; Wm = np.minimum(W[:, :-1], W[:, 1:]); Z0 = np.zeros((41, 1)); C0 = d0["cl"].copy(); C1 = d1["cl"].copy()
def app(q, F): return np.where(W > 0, q + (np.c_[F, Z0] - np.c_[Z0, F]) / np.where(W > 0, W, 1.), q)
def today(q): return app(q, .25 * Wm * np.diff(q, axis=1))
def none(q): return q.copy()
def third(q):
    F = np.zeros((41, 180)); d3 = q[:, 3:] - 3 * q[:, 2:-1] + 3 * q[:, 1:-2] - q[:, :-3]; F[:, 1:179] = -Wm[:, 1:179] * d3 / 16.; F[:, [0, 1, 178, 179]] = 0.; return F
def opt3raw(q): return app(q, third(q))
def opt3(q):
    g = np.diff(q, axis=1); F = third(q); F = np.where(F * g > 0, F, 0.); cap = .25 * Wm * np.abs(g); return app(q, np.clip(F, -cap, cap))
FN = dict(today=today, none=none, opt3=opt3, opt3raw=opt3raw)
def rep(f, n, q=None):
    q = C0.copy() if q is None else q.copy()
    for _ in range(n): q = f(q)
    return q
def col(q): return ((M[1:19] / 9.8066) * q[1:19]).sum(0) * 1e-3
def tot(q): return (W[1:].astype(np.longdouble) * q[1:]).sum()
def newext(q0, q1):
    a = np.stack([q0[1:19, :-2], q0[1:19, 1:-1], q0[1:19, 2:]]); hi, lo, x = a.max(0), a.min(0), q1[1:19, 1:-1]; return int((x > hi + 1e-12).sum()), int((x < lo - 1e-12).sum())
sg = (-1.) ** np.arange(181); MID, POL = np.arange(20, 161), np.r_[2:9, 172:179]
def left(f, n, L, rr, a=.01):
    u, q = C0 * (1 + a * sg), C0.copy()
    for _ in range(n): u, q = f(u), f(q)
    return 100 * np.abs(((u - q) * sg)[L, rr]).mean() / (a * np.abs(C0[L, rr]).mean())
if __name__ == "__main__":
    print("V1 it 50: cloud max %.3f g/kg; saved state, after 1 and after 75 passes: water change, lowest value [g/kg]; new highs / lows against the row and its neighbours, 1st pass" % C0[1:].max())
    for n, f in FN.items():
        a, b = rep(f, 1), rep(f, 75); print("  %-8s 1: %+.0e %.1e | 75: %+.0e %.1e | new highs/lows %s" % (n, tot(a) / tot(C0) - 1, a[1:, 1:180].min(), tot(b) / tot(C0) - 1, b[1:, 1:180].min(), newext(C0, a)))
    js = (90, 60, 33, 10, 4, 2, 1); print("cloud column change it 50 -> 200 [mm], latitudes", [90 - j for j in js], "| largest size, rows 1-179")
    m = col(C1) - col(C0); print("  model V1 " + " ".join("%+7.3f" % m[j] for j in js) + " | %.3f" % np.abs(m[1:180]).max())
    for n, f in FN.items():
        e = col(rep(f, 75)) - col(C0); print("  %-8s " % n + " ".join("%+7.3f" % e[j] for j in js) + " | %.3f" % np.abs(e[1:180]).max())
    print("zigzag of 1 % added to the cloud, left after 1 / 5 / 20 passes [%]: level 5 70S-70N, level 5 82-88 N+S, level 12 82-88 N+S")
    for n, f in FN.items(): print("  %-8s " % n + " | ".join(" ".join("%5.1f" % left(f, k, L, rr) for k in (1, 5, 20)) for L, rr in ((5, MID), (5, POL), (12, POL))))
    print("edges: largest |step| between two rows, level, latitude (V1 it 50)")
    for L in (13, 14, 15, 16, 17):
        g = np.abs(np.diff(C0[L]))[1:179]; k = 1 + g.argmax(); print("  L%d %.1f km: step %.4f g/kg at %.1f deg, cloud %.4f / %.4f; step left there after 75 passes [%%]: " % (L, Z[L], g.max(), 89.5 - k, C0[L, k], C0[L, k + 1]) + ", ".join("%s %.0f" % (n, 100 * abs(rep(f, 75)[L, k + 1] - rep(f, 75)[L, k]) / g.max()) for n, f in FN.items()))
    print("rough cost of the filter on S_r's cell (9.2 km, 87 S), cloud change it 50 -> 200 [g/kg]: model %+.4f, " % (C1[12, 177] - C0[12, 177]) + ", ".join("%s %+.4f" % (n, rep(f, 75)[12, 177] - C0[12, 177]) for n, f in FN.items()))
