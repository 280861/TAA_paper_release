#!/usr/bin/env python3
# Axial hemodynamic profile of WALL metrics along the aorta (distance from thoracic/abdominal split).
# Area-weighted mean + P25/P50/P75 per axial bin, in Pa. TSVI from POINT data.
# Run:  python3 aorta_axial_profile.py <wss_*.vtp> <OUTDIR> [bin_mm]
import sys, os, csv, numpy as np
import pyvista as pv

VTP = sys.argv[1]
OUT = sys.argv[2] if len(sys.argv) > 2 else "axial"
BIN_MM = float(sys.argv[3]) if len(sys.argv) > 3 else 5.0     # axial bin width [mm]
os.makedirs(OUT, exist_ok=True)

m = pv.read(VTP)
if isinstance(m, pv.MultiBlock): m = m.combine()
m = m.compute_cell_sizes(length=False, area=True, volume=False)
if "TSVI" in m.point_data:                       # TSVI stored as point data
    conv = m.point_data_to_cell_data(pass_point_data=False)
    m.cell_data["TSVI"] = np.asarray(conv.cell_data["TSVI"], float)
area = np.asarray(m.cell_data["Area"], float)
cc = m.cell_centers().points
b = m.bounds; ext = [b[1]-b[0], b[3]-b[2], b[5]-b[4]]; up = int(np.argmax(ext))
SPLIT = 0.5*(b[2*up] + b[2*up+1])                # geometric midplane = thoracic/abdominal split
dz_mm = (cc[:, up] - SPLIT) * 1000.0             # signed distance from transition [mm]
print(f"axis={'xyz'[up]}  split={SPLIT:.4f} m  dz range=[{dz_mm.min():.0f},{dz_mm.max():.0f}] mm  n_cells={m.n_cells}")

METRICS = [
 ("TAWSS", ["TAWSS_Pa","TAWSS"], 1060.0),
 ("OSI",   ["OSI"], 1.0),
 ("RRT",   ["RRT_Pa","RRT"], 1/1060.0),
 ("ECAP",  ["ECAP_Pa","ECAP"], 1/1060.0),
 ("transWSS", ["transWSS_Pa","transWSS"], 1060.0),
 ("TSVI",  ["TSVI"], 1.0),
 ("CFI",   ["CFI"], 1.0),
 ("WSSangle_deg", ["WSSangle_deg","WSSangle"], 1.0),
 ("DCI",   ["DCI"], 1.0),
 ("HFR",   ["HFR"], 1.0),
]
def getv(cands, fac):
    for nm in cands:
        if nm in m.cell_data:
            v = np.asarray(m.cell_data[nm], float)
            if v.ndim > 1: v = np.linalg.norm(v, axis=1)
            return (v if nm.endswith("_Pa") else v*fac)
    return None

def wq(v, w, q):
    i = np.argsort(v); v, w = v[i], w[i]
    cw = np.cumsum(w) - 0.5*w; cw /= w.sum()
    return float(np.interp(q, cw, v))

edges = np.arange(np.floor(dz_mm.min()), np.ceil(dz_mm.max())+BIN_MM, BIN_MM)
cent = 0.5*(edges[:-1]+edges[1:])
f = open(os.path.join(OUT, "axial_profile.csv"), "w", newline="")
w = csv.writer(f); w.writerow(["metric","z_mm","n_cells","area","mean","p25","p50","p75"])
for nm, cands, fac in METRICS:
    vals = getv(cands, fac)
    if vals is None: print("  MISSING:", nm); continue
    for j in range(len(cent)):
        mm = (dz_mm >= edges[j]) & (dz_mm < edges[j+1]) & np.isfinite(vals)
        if mm.sum() < 5:
            w.writerow([nm, f"{cent[j]:.1f}", int(mm.sum()), 0, "", "", "", ""]); continue
        vv, ww = vals[mm], area[mm]
        mean = np.average(vv, weights=ww)
        w.writerow([nm, f"{cent[j]:.1f}", int(mm.sum()), f"{ww.sum():.6g}",
                    f"{mean:.6g}", f"{wq(vv,ww,.25):.6g}", f"{wq(vv,ww,.5):.6g}", f"{wq(vv,ww,.75):.6g}"])
    print("  profile", nm)
f.close()
print("HOTOVO ->", os.path.join(OUT, "axial_profile.csv"), f"| split at z={SPLIT:.4f} m (dz=0)")
