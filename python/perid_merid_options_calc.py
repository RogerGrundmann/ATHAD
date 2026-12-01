"""OFFLINE arithmetic for the draft of the meridional vapour options (no model run): P1's saved state at iteration 50 (../../ATHAD_PERID/python/
rk200_2026-12-01). 75 moist calls = it 50 -> 200, p and saturation fixed, ice left out, no wind, precipitation or RK4. CLOUD keeps today's pass in all.
now: F = 0.25 min(W) dq.  opt1: no vapour pass.  opt2: F = 0.25 min(W qs) d(q/qs).  opt3: F = -(1/16) min(W) d3q, only down the gradient and
at most 0.25 min(W) |dq| (so no new highs or lows), no flux at a face that would need a pole row. opt3raw: without that limiter."""
import io, os, sys, contextlib, numpy as np
B = os.path.abspath(os.path.dirname(os.path.abspath(__file__)) + "/../../ATHAD_PERID/python/rk200_2026-12-01"); sys.path.insert(0, B)
with contextlib.redirect_stdout(io.StringIO()):
    from cmp import D, Z, IT, Mn, Mw, ps
d0, d1 = D["P1", 50], D["P1", 200]; p = d0["p"] * 1e5; M = np.maximum(np.r_[p[:-1] - p[1:], p[-1:]], 0.)
c = np.cos((np.arange(181) / 180. - .5) * np.pi); c[[0, -1]] = 0.; W = M * c
x = np.minimum(ps(d0["T"] + 273.15) / d0["p"], 1.); QS = x * Mw / (x * Mw + (1 - x) * Mn); Q0 = d0["q"].copy(); C0 = d0["cl"] * 1e-3
Wm = np.minimum(W[:, :-1], W[:, 1:]); WQ = np.minimum((W * QS)[:, :-1], (W * QS)[:, 1:]); Z0 = np.zeros((W.shape[0], 1))
def app(q, F): return np.where(W > 0, q + (np.c_[F, Z0] - np.c_[Z0, F]) / np.where(W > 0, W, 1.), q)
def now(q): return app(q, .25 * Wm * np.diff(q, axis=1))
def opt1(q): return q.copy()
def opt2(q): return app(q, .25 * WQ * np.diff(q / QS, axis=1))
def third(q):
    F = np.zeros((q.shape[0], 180)); d3 = q[:, 3:] - 3 * q[:, 2:-1] + 3 * q[:, 1:-2] - q[:, :-3]; F[:, 2:178] = (-Wm[:, 1:179] * d3 / 16.)[:, 1:177]; return F
def opt3raw(q): return app(q, third(q))
def opt3(q):
    g = np.diff(q, axis=1); F = third(q); F = np.where(F * g > 0, F, 0.); cap = .25 * Wm * np.abs(g); return app(q, np.clip(F, -cap, cap))
OPT = dict(now=now, opt1=opt1, opt2=opt2, opt3=opt3, opt3raw=opt3raw)
def run(f, n=75, mode="own"):
    """mode own: back to the state's own vapour (offline.py's rule, the one compared with P1); sat: cloud-free cells condense only above max(own, qs)"""
    q = Q0.copy(); cl = C0.copy()
    for _ in range(n):
        q = f(q); cl = now(cl); top = Q0 if mode == "own" else np.where(cl > 1e-9, Q0, np.maximum(Q0, QS))
        take = np.where(q > top, q - top, np.where(q < Q0, np.maximum(q - Q0, -cl), 0.)); take[0] = take[19:] = 0.; q = q - take; cl = cl + take
    return q, cl
def col(cl): return ((M[1:19] / 9.8066) * cl[1:19]).sum(0)
def water(q): return (W[1:].astype(np.longdouble) * q[1:]).sum()
if __name__ == "__main__":
    print("q/qs, levels 1-13, rows 1-179: %.4f..%.4f; levels 14-18 %.4f..%.4f; x capped at 1 in %d cells of levels 1-18" % ((Q0 / QS)[1:14, 1:180].min(), (Q0 / QS)[1:14, 1:180].max(), (Q0 / QS)[14:19, 1:180].min(), (Q0 / QS)[14:19, 1:180].max(), (x[1:19] >= 1).sum()))
    print("ONE pass on the saved state, all levels: relative change of sum(W q), lowest value; q/qs maximum L1-18 before %.5f" % (Q0 / QS)[1:19, 1:180].max())
    for n, f in OPT.items():
        q = f(Q0); print("  %-8s %+.1e  %.2e  q/qs max %.5f" % (n, water(q) / water(Q0) - 1, q[1:, 1:180].min(), (q / QS)[1:19, 1:180].max()))
    mod = col(d1["cl"] * 1e-3) - col(C0)
    for mode in ("own", "sat"):
        print("cloud column change it 50 -> 200 [mm], rule", mode, "| latitudes 0 30 57 80 86 88 89, largest and lowest of rows 1-179")
        if mode == "own": print("  model P1 " + " ".join("%+7.2f" % mod[90 - q] for q in (0, 30, 57, 80, 86, 88, 89)) + "  | %+.2f %+.2f" % (mod[1:180].max(), mod[1:180].min()))
        for n, f in OPT.items():
            q, cl = run(f, mode=mode); e = col(cl) - col(C0); print("  %-8s " % n + " ".join("%+7.2f" % e[90 - a] for a in (0, 30, 57, 80, 86, 88, 89)) + "  | %+.2f %+.2f" % (e[1:180].max(), e[1:180].min()) + "  18 km eq vapour %+.3f %%" % (100 * (q[18, 90] / Q0[18, 90] - 1)))
    print("ZIGZAG TEST: vapour x (1 + 0.01 (-1)^j) on every row, passes only (no condensation); what is left of the zigzag at level 5 [% of it]: rows 20-160 | rows 2-8 and 172-178")
    s = (-1.) ** np.arange(181); qz = Q0 * (1 + .01 * s)
    def amp(q, qr, r): a = ((q - qr) * s / Q0)[5, r]; return 100 * np.abs(a).mean() / .01
    mid = np.arange(20, 161); pol = np.r_[2:9, 172:179]
    for n, f in OPT.items():
        o = []
        for k in (1, 2, 5, 20):
            a, b = qz.copy(), Q0.copy()
            for _ in range(k): a, b = f(a), f(b)
            o.append("%d passes %5.1f | %5.1f" % (k, amp(a, b, mid), amp(a, b, pol)))
        q = f(qz); print("  %-8s " % n + ";  ".join(o) + "   water %+.0e, lowest %.1e, above the neighbours' max: %d cells" % (water(q) / water(qz) - 1, q[1:, 1:180].min(), int((q[1:19, 1:180] > np.maximum(np.maximum(qz[1:19, :-2], qz[1:19, 1:-1]), qz[1:19, 2:]) * (1 + 1e-12)).sum())))
