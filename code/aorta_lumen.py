#!/usr/bin/env python3
"""
aorta_lumen.py — prace s CISTYM lumen (bez balastu), pres cellSet z topoSet.

internalMesh = 15,7 M bunek / 11 622 mL  (aorta + obal kolem ni)
lumenCells   =  3,3 M bunek /   ~860 mL  (jen krev)   <- topoSet + lumen_closed.stl

Rezimy:
  stats  : volumetricke statistiky + histogramy jen v lumen (zonalne thoracic/abdominal)
  export : VTU serie jen s lumen (pro ParaView: proudnice, glyfy, rezy)

Run:
  python3 aorta_lumen.py stats  <case_dir> <PRE|POST> <outdir> [cas]
  python3 aorta_lumen.py export <case_dir> <PRE|POST> <outdir> [stride]
"""
import sys, os, csv, re
import numpy as np
import pyvista as pv

MODE  = sys.argv[1]
CASE  = sys.argv[2]
LABEL = sys.argv[3]
OUT   = sys.argv[4]
ARG5  = sys.argv[5] if len(sys.argv) > 5 else None
os.makedirs(OUT, exist_ok=True)
RHO, NBINS = 1060.0, 60

def read_cellset(path):
    """ASCII cellSet -> np.array ID bunek"""
    txt = open(path, "r", errors="ignore").read()
    body = txt.split("(", 1)[1]
    body = body.rsplit(")", 1)[0]
    return np.fromstring(body, dtype=np.int64, sep=" ")

SETS = os.path.join(CASE, "constant/polyMesh/sets")
lum = read_cellset(os.path.join(SETS, "lumenCells"))
print("lumenCells: %d bunek" % lum.size)
zones = {}
for zn, fn in (("thoracic","thoracicCells"), ("abdominal","abdominalCells")):
    p = os.path.join(SETS, fn)
    if os.path.exists(p):
        s = read_cellset(p)
        zones[zn] = np.intersect1d(lum, s, assume_unique=False)
        print("  lumen n %-10s : %d bunek" % (zn, zones[zn].size))
if not zones:
    zones = {"whole": lum}

r = pv.OpenFOAMReader(os.path.join(CASE, "case.foam"))
r.cell_to_point_creation = False
times = [t for t in r.time_values if 1.0-1e-6 <= t <= 2.0+1e-6]

def internal(root):
    return [root[i] for i in range(root.n_blocks)
            if root.get_block_name(i) == "internalMesh"][0]

# ---------------------------------------------------------------- STATS
if MODE == "stats":
    T = float(ARG5) if ARG5 else 1.3
    r.set_active_time_value(T)
    m = internal(r.read())
    vol = np.asarray(m.compute_cell_sizes(length=False, area=False,
                                          volume=True).cell_data["Volume"], float)
    print("\nobjem internalMesh : %.1f mL" % (vol.sum()*1e6))
    print("objem LUMEN        : %.1f mL   <- ma byt ~860" % (vol[lum].sum()*1e6))

    FIELDS = [("U","velocity","m/s",1.0,True,True),
              ("p","pressure","Pa",RHO,False,False),
              ("k","TKE","m2/s2",1.0,False,True),
              ("omega","omega","1/s",1.0,False,True),
              ("nut","nut","m2/s",1.0,False,True)]
    def wq(v, w, q):
        i = np.argsort(v); v, w = v[i], w[i]
        cw = np.cumsum(w) - 0.5*w; cw /= w.sum()
        return float(np.interp(q, cw, v))

    srows, hrows = [], []
    print("\n" + "="*90)
    print(f"{'pole':12}{'zona':12}{'P5':>12}{'median':>12}{'P95':>12}{'max':>12}")
    print("="*90)
    for zn, idx in zones.items():
        w = vol[idx]
        for of, lab, unit, fac, isvec, logb in FIELDS:
            if of not in m.cell_data: continue
            v = np.asarray(m.cell_data[of], float)
            v = np.linalg.norm(v, axis=1) if (isvec and v.ndim > 1) else v.ravel()
            v = v[idx] * fac
            g = np.isfinite(v); v2, w2 = v[g], w[g]
            if v2.size == 0: continue
            p5, med, p95 = wq(v2,w2,.05), wq(v2,w2,.50), wq(v2,w2,.95)
            print(f"{lab:12}{zn:12}{p5:12.4g}{med:12.4g}{p95:12.4g}{v2.max():12.4g}")
            srows.append([lab, unit, zn, "%.6g"%v2.min(), "%.6g"%v2.max(),
                          "%.6g"%np.average(v2, weights=w2), "%.6g"%p5,
                          "%.6g"%wq(v2,w2,.25), "%.6g"%med, "%.6g"%wq(v2,w2,.75),
                          "%.6g"%p95, "%.6g"%(w2.sum()*1e6)])
            lo, hi = np.percentile(v2, [1, 99])
            if logb and lo > 0 and hi/lo > 100:
                edges = np.logspace(np.log10(lo), np.log10(hi), NBINS+1)
            else:
                edges = np.linspace(lo, hi, NBINS+1)
            h, _ = np.histogram(v2, bins=edges, weights=w2)
            h = h/(h.sum()*np.diff(edges))
            for j in range(NBINS):
                hrows.append([lab, unit, zn, "%.6g"%edges[j], "%.6g"%edges[j+1], "%.6g"%h[j]])
    print("="*90)
    with open(f"{OUT}/vol_stats_lumen_{LABEL}.csv","w",newline="") as f:
        w_=csv.writer(f); w_.writerow(["field","unit","zone","min","max","mean_w","P5","P25","median","P75","P95","zone_vol_mL"]); w_.writerows(srows)
    with open(f"{OUT}/vol_histograms_lumen_{LABEL}.csv","w",newline="") as f:
        w_=csv.writer(f); w_.writerow(["field","unit","zone","bin_left","bin_right","density"]); w_.writerows(hrows)
    print("-> vol_stats_lumen_%s.csv + vol_histograms_lumen_%s.csv" % (LABEL, LABEL))

# ---------------------------------------------------------------- EXPORT
elif MODE == "export":
    stride = int(ARG5) if ARG5 else 1
    tt = times[::stride]
    d = os.path.join(OUT, f"lumen_{LABEL}")
    os.makedirs(d, exist_ok=True)
    print("\nexport %d casu -> %s" % (len(tt), d))
    for i, t in enumerate(tt):
        r.set_active_time_value(t)
        m = internal(r.read())
        sub = m.extract_cells(lum)
        for a in list(sub.cell_data.keys()):
            if a not in ("U", "p", "k", "omega", "nut", "Q", "vorticity", "enstrophy", "Lambda2"):
                del sub.cell_data[a]
        sub.cell_data["p_Pa"] = np.asarray(sub.cell_data["p"], float)*RHO
        fn = os.path.join(d, "lumen_%04d.vtu" % i)
        sub.save(fn, binary=True)
        print("   t=%.3f  (%d/%d)  %d bunek -> %s" % (t, i+1, len(tt), sub.n_cells, os.path.basename(fn)))
    with open(os.path.join(d, "series.pvd"), "w") as f:
        f.write('<?xml version="1.0"?>\n<VTKFile type="Collection" version="0.1">\n  <Collection>\n')
        for i, t in enumerate(tt):
            f.write(f'    <DataSet timestep="{t}" file="lumen_{i:04d}.vtu"/>\n')
        f.write("  </Collection>\n</VTKFile>\n")
    print("-> otevri v ParaView:", os.path.join(d, "series.pvd"))
else:
    sys.exit("rezim: stats | export")
