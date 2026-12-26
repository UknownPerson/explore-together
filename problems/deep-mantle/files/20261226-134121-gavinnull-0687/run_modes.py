"""Driver: frequencies, Stoneley check, degree-s density responses per sub-layer,
reduced-formula cross-check, s=0 finite-difference validation.  Output JSON."""
import json, sys, time
import numpy as np
import nm

MODES = [(1, 11, 2347.58), (1, 12, 2555.09), (1, 13, 2766.28), (1, 14, 2975.83), (2, 15, 3240.91),
         (2, 16, 3443.51), (2, 17, 3657.0), (2, 25, 5398.30), (3, 26, 5620.57)]
SUBS = [(0, 100), (100, 191), (191, 200), (200, 391), (391, 491), (491, 582), (582, 591)]
which = sys.argv[1:] if len(sys.argv) > 1 else None
out = {}
m0 = nm.Model()
for n, l, fc in MODES:
    name = f"{n}S{l}"
    if which and name not in which:
        continue
    t = time.time()
    roots = nm.find_freq(m0, l, fc, half=12.0, n=25)
    f = min(roots, key=lambda r: abs(r - fc))
    w, rows = nm.eigfun(m0, l, f)
    rec = dict(roots=roots, f=f, ke300=nm.ke_near_cmb(rows, l))
    for s in (2, 4, 6):
        mine, red = [], []
        for h0, h1 in SUBS:
            dw, gaunt, t1, t2 = nm.density_response(w, rows, l, s, h0, h1)
            mine.append(0.01 * nm.to_uHz(dw / gaunt))
            red.append(0.01 * nm.to_uHz(nm.reduced_formula(w, rows, l, s, h0, h1)))
        rec[f"B{s}_mine"] = mine
        rec[f"B{s}_reduced"] = red
    # s=0 validation: uniform delta ln rho = eps on 0-391 km at fixed velocities
    dw0 = sum(nm.density_response(w, rows, l, 0, h0, h1, ys_const=True)[0] for h0, h1 in SUBS[:4])
    eps = 1e-3
    fp = nm.find_freq(nm.Model(pert=[(0, 391, eps)]), l, f, half=2.5, n=6)
    fm = nm.find_freq(nm.Model(pert=[(0, 391, -eps)]), l, f, half=2.5, n=6)
    rec["s0_quad_uHz_per_unit"] = nm.to_uHz(dw0)
    rec["s0_fd_uHz_per_unit"] = (min(fp, key=lambda r: abs(r - f)) - min(fm, key=lambda r: abs(r - f))) / (2 * eps)
    rec["sec"] = time.time() - t
    out[name] = rec
    print(name, json.dumps(rec), flush=True)
json.dump(out, open("modes_out_" + "_".join(which or ["all"]) + ".json", "w"), indent=1)
