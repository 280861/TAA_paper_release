#!/usr/bin/env python3
# Wall-metric histogram bin data from wss_*.vtp (area-weighted, Pa). v2: TSVI from POINT data.
# Run:  python3 aorta_wall_hist_pyvista_v2.py <wss_*.vtp> <OUTDIR>
import sys, os, csv, numpy as np
import pyvista as pv

VTP = sys.argv[1]
OUT = sys.argv[2] if len(sys.argv) > 2 else "wall_hist"
NB  = 50
os.makedirs(OUT, exist_ok=True)

m = pv.read(VTP)
if isinstance(m, pv.MultiBlock):
    m = m.combine()
m = m.compute_cell_sizes(length=False, area=True, volume=False)
# TSVI is stored as POINT data -> convert to cell so it can be area-weighted like the rest
if "TSVI" in m.point_data:
    conv = m.point_data_to_cell_data(pass_point_data=False)
    m.cell_data["TSVI"] = np.asarray(conv.cell_data["TSVI"], float)
    print("TSVI: point->cell OK")
area = np.asarray(m.cell_data["Area"], float)
cc = m.cell_centers().points
b = m.bounds
ext = [b[1]-b[0], b[3]-b[2], b[5]-b[4]]; up = int(np.argmax(ext))
SPLIT = 0.5*(b[2*up] + b[2*up+1]); axis = cc[:, up]
REG = {"thoracic": axis >= SPLIT, "abdominal": axis < SPLIT}
print("split axis =", "xyz"[up], "value =", SPLIT,
      "| thoracic =", int(REG['thoracic'].sum()), "abdominal =", int(REG['abdominal'].sum()))
print("available cell arrays:", list(m.cell_data.keys()))

METRICS = [
 ("TAWSS",        ["TAWSS_Pa","TAWSS"],               1060.0),
 ("transWSS",     ["transWSS_Pa","transWSS"],         1060.0),
 ("OSI",          ["OSI"],                            1.0),
 ("RRT",          ["RRT_Pa","RRT"],                   1/1060.0),
 ("ECAP",         ["ECAP_Pa","ECAP"],                 1/1060.0),
 ("CFI",          ["CFI"],                            1.0),
 ("WSSangle_deg", ["WSSangle_deg","WSSangle"],        1.0),
 ("DCI",          ["DCI"],                            1.0),
 ("TSVI",         ["TSVI"],                           1.0),
 ("HFR",          ["HFR"],                            1.0),
 ("HI_DCI_POD",   ["HI_DCI_POD"],                     1.0),
 ("POD_E1_localST",      ["POD_E1_localST"],          1.0),
 ("POD_reff_localST",    ["POD_reff_localST"],        1.0),
 ("POD_entropy_localST", ["POD_entropy_localST"],     1.0),
 ("POD_m1_mag",   ["POD_m1_mag_Pa","POD_m1_mag"],     1060.0),
 ("POD_m2_mag",   ["POD_m2_mag_Pa","POD_m2_mag"],     1060.0),
 ("POD_m3_mag",   ["POD_m3_mag_Pa","POD_m3_mag"],     1060.0),
 ("POD_m4_mag",   ["POD_m4_mag_Pa","POD_m4_mag"],     1060.0),
 ("POD_m5_mag",   ["POD_m5_mag_Pa","POD_m5_mag"],     1060.0),
]

def get(cands, factor):
    for nm in cands:
        if nm in m.cell_data:
            v = np.asarray(m.cell_data[nm], float)
            if v.ndim > 1: v = np.linalg.norm(v, axis=1)
            return (v if nm.endswith("_Pa") else v*factor), nm
    return None, None

f = open(os.path.join(OUT, "wall_histograms.csv"), "w", newline="")
w = csv.writer(f); w.writerow(["field", "region", "bin_left", "bin_right", "density"])
for out_nm, cands, fac in METRICS:
    vals, used = get(cands, fac)
    if vals is None:
        print("  MISSING:", out_nm); continue
    allv = np.concatenate([vals[REG[r]] for r in REG]); allv = allv[np.isfinite(allv)]
    rng = np.nanpercentile(allv, [1, 99])
    if rng[0] == rng[1]: rng = [float(allv.min()), float(allv.max()) + 1e-12]
    edges = np.linspace(rng[0], rng[1], NB + 1)
    for r in REG:
        mm = REG[r] & np.isfinite(vals)
        hist, _ = np.histogram(vals[mm], bins=edges, weights=area[mm], density=True)
        for i in range(NB):
            w.writerow([out_nm, r, "%.6g" % edges[i], "%.6g" % edges[i+1], "%.6g" % hist[i]])
    print("  hist", out_nm, "<-", used)
f.close()
print("HOTOVO ->", os.path.join(OUT, "wall_histograms.csv"))
