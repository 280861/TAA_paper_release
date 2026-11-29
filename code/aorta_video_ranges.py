#!/usr/bin/env python3
"""
aorta_video_ranges.py — SDILENE colorbar rozsahy pro KOMPARATIVNI VIDEA (PRE vs POST).
Projde oba case pres cyklus, pro kazde "video" pole spocita percentily pres OBE data
dohromady -> jeden spolecny rozsah, aby byla videa porovnatelna. Prevede na Pa kde patri.
Zaroven vypise, ktera pole v kterem case CHYBI (Q/vorticity/enstrophy/Lambda2 v PRE).

Run:  python3 aorta_video_ranges.py [STRIDE]        (STRIDE=3 doporuceno; 1 = vsechny casy)
Out:  video_colorbar_ranges.csv + vypis tabulky
"""
import sys, csv
import numpy as np
import pyvista as pv

STRIDE = int(sys.argv[1]) if (len(sys.argv) > 1 and sys.argv[1].isdigit()) else 3
RHO = 1060.0
NSUB = 250000          # nahodny vzorek bunek na timestep (percentily staci)
CASES = {
 "PRE":  {"foam": "/mnt/d/TAA_CFD/cases/IT4_PRE/TAA_case_02_cycle2/case.foam", "t0": 1.0,  "t1": 2.0},
 "POST": {"foam": "/mnt/d/TAA_CFD/cases/IT4_POST/TAA_case_01/case.foam",       "t0": 1.0,  "t1": 2.0},
}
# (of_name, label, unit, factor, vector?)
FIELDS = [
 ("U",        "velocity |U|", "m/s",    1.0,  True),
 ("p",        "pressure",     "Pa",     RHO,  False),
 ("k",        "TKE",          "m2/s2",  1.0,  False),
 ("omega",    "omega",        "1/s",    1.0,  False),
 ("Q",        "Q-criterion",  "1/s2",   1.0,  False),
 ("vorticity","vorticity",    "1/s",    1.0,  True),
 ("enstrophy","enstrophy",    "1/s2",   1.0,  False),
 ("Lambda2",  "Lambda2",      "1/s2",   1.0,  False),
]

def find_internal(b):
    if isinstance(b, pv.MultiBlock):
        for i in range(b.n_blocks):
            if b.get_block_name(i) == "internalMesh" and b[i] is not None: return b[i]
            if isinstance(b[i], pv.MultiBlock):
                r = find_internal(b[i])
                if r is not None: return r
    return None

pool = {f[0]: [] for f in FIELDS}
missing = {c: [] for c in CASES}
rng = np.random.default_rng(0)

for cname, cfg in CASES.items():
    print(f"\n== {cname}: {cfg['foam']}")
    r = pv.OpenFOAMReader(cfg["foam"]); r.cell_to_point_creation = False
    times = sorted(t for t in r.time_values if cfg["t0"]-1e-6 <= t <= cfg["t1"]+1e-6)[::STRIDE]
    print(f"   casu: {len(times)} (stride {STRIDE})")
    idx = None
    for i, t in enumerate(times):
        r.set_active_time_value(t)
        m = find_internal(r.read()); cd = m.cell_data
        if idx is None:
            n = m.n_cells
            idx = rng.choice(n, size=min(NSUB, n), replace=False)
            have = [f[0] for f in FIELDS if f[0] in cd]
            miss = [f[0] for f in FIELDS if f[0] not in cd]
            missing[cname] = miss
            print(f"   pole PRITOMNA: {have}")
            if miss: print(f"   pole CHYBI  : {miss}   <-- nutno dopocitat (postProcess)")
        for of, lab, unit, fac, isvec in FIELDS:
            if of not in cd: continue
            v = np.asarray(cd[of], float)
            v = np.linalg.norm(v, axis=1) if (isvec and v.ndim > 1) else v.ravel()
            pool[of].append(v[idx] * fac)
        if (i+1) % 5 == 0 or i == len(times)-1:
            print(f"   t={t:.3f} ({i+1}/{len(times)})")

rows = []
print("\n" + "="*104)
print(f"{'field':14}{'unit':8}{'P1':>12}{'P5':>12}{'P95':>12}{'P99':>12}{'max':>12}{'scale':>7}  colorbar (doporuceno)")
print("="*104)
for of, lab, unit, fac, isvec in FIELDS:
    if not pool[of]:
        print(f"{lab:14}{unit:8}  --- CHYBI v obou/PRE, dopocitat ---"); continue
    a = np.concatenate(pool[of]); a = a[np.isfinite(a)]
    p1,p5,p95,p99 = np.percentile(a,[1,5,95,99]); mx = a.max()
    pos = a[a>0]
    span = (p99/p5) if (p5>0) else np.inf
    scale = "log" if (span > 100 and p5 > 0) else "lin"
    lo,hi = (p5,p95) if of in ("U","p","k","omega") else (p5,p99)
    if of == "Lambda2":
        lo,hi = np.percentile(a,[1,50]); scale="lin"   # Lambda2 < 0 = vortex cores -> isosurface
    rows.append([lab,unit,f"{p1:.4g}",f"{p5:.4g}",f"{p95:.4g}",f"{p99:.4g}",f"{mx:.4g}",scale,f"{lo:.4g}",f"{hi:.4g}"])
    print(f"{lab:14}{unit:8}{p1:12.4g}{p5:12.4g}{p95:12.4g}{p99:12.4g}{mx:12.4g}{scale:>7}  [{lo:.4g}, {hi:.4g}]")
print("="*104)
print("Pozn.: Q/enstrophy maji extremni chvosty (max z 1 bunky) -> POUZIVAT P95/P99, NIKDY max.")
print("       Q a Lambda2 se pro videa typicky delaji jako IZOPLOCHA (threshold ~P99 / zaporne Lambda2), obarvena rychlosti.")
with open("video_colorbar_ranges.csv","w",newline="") as f:
    w=csv.writer(f); w.writerow(["field","unit","P1","P5","P95","P99","max","scale","cb_lo","cb_hi"]); w.writerows(rows)
print("\n-> video_colorbar_ranges.csv")
for c,m in missing.items():
    if m: print(f"!! {c} CHYBI: {m}  ->  postProcess -funcs '({' '.join(m)})' -case <case>")
