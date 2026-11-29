#!/usr/bin/env python3
"""Write ATHAD's equatorial column (from the run log's 'Column profile - equator, iter N') as AGNI's CSV input.

    python3 make_column.py ../run_1000/run.log --iter 500 -o athad_column.csv

AGNI's `initial_state = ["csv", path]` reads lines 'p [Pa], T [K]' (and '#' comments) and interpolates them to its
own grid. Also prints the surface values and the top pressure, which go into the AGNI config.
"""
import argparse, re
ap = argparse.ArgumentParser(); ap.add_argument("log"); ap.add_argument("--iter", type=int, default=500)
ap.add_argument("-o", default="athad_column.csv"); a = ap.parse_args()
L = open(a.log, errors="replace").read().splitlines()
h = [n for n, l in enumerate(L) if re.search(r"Column profile .* equator, iter %d\b" % a.iter, l)][-1]
rows = []
for l in L[h + 2:]:
    f = l.split()
    if len(f) < 11 or not f[0].isdigit(): break
    rows.append((float(f[3]) * 1e5, float(f[2]), float(f[1]), float(f[6])))   # p [Pa], T [K], z [km], q_H2O
with open(a.o, "w") as o:
    o.write(f"# ATHAD equatorial column, iteration {a.iter}, from {a.log}\n# p [Pa], T [K]\n")
    for p, T, z, q in rows: o.write(f"{p:.6e},{T:.4f}\n")
print(f"wrote {a.o}: {len(rows)} levels; surface T {rows[0][1]} K, p {rows[0][0]/1e5:.5f} bar; "
      f"top {rows[-1][0]/1e5:.3e} bar at {rows[-1][2]} km")
