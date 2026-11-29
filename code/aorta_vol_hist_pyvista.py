#!/usr/bin/env python3
# ParaView-free replacement for aorta_vol_hist.py (WSL pvpython/pvbatch segfaults on GL).
# Reads OpenFOAM internalMesh via pyvista, volume-weighted histograms of U|,p,k,omega,
# thoracic/abdominal split = mid-plane of the longest bounding-box axis, [1,99] linear bins.
# Output: <OUT>/vol_histograms.csv  (field,region,bin_left,bin_right,density)  -- same as original.
#
# Install once:  pip install --user pyvista
# Run:           python3 aorta_vol_hist_pyvista.py <case.foam> <OUTDIR> <TIME>
import sys, os, csv, numpy as np
import pyvista as pv

CASE = sys.argv[1]
OUT  = sys.argv[2] if len(sys.argv) > 2 else "vol_hist"
TIME = float(sys.argv[3]) if len(sys.argv) > 3 else None
NB   = 50
os.makedirs(OUT, exist_ok=True)

reader = pv.OpenFOAMReader(CASE)
try: reader.cell_to_point_creation = False   # keep native CELL data
except Exception: pass
try: reader.enable_all_cell_arrays()
except Exception: pass

times = list(getattr(reader, "time_values", []) or [0.0])
if TIME is None: TIME = times[-1]
TIME = min(times, key=lambda x: abs(x - TIME))
try: reader.set_active_time_value(TIME)
except Exception:
    try: reader.active_time_value = TIME
    except Exception: pass
print("cas =", TIME)

multi = reader.read()
if "internalMesh" in multi.keys():
    mesh = multi["internalMesh"]
else:
    mesh = multi[0]
    for k in multi.keys():
        if "internal" in str(k).lower(): mesh = multi[k]; break

mesh = mesh.compute_cell_sizes(length=False, area=False, volume=True)
vol = np.asarray(mesh.cell_data["Volume"], float)
cc  = mesh.cell_centers().points
b   = mesh.bounds  # xmin,xmax,ymin,ymax,zmin,zmax
ext = [b[1]-b[0], b[3]-b[2], b[5]-b[4]]
up  = int(np.argmax(ext))
SPLIT = 0.5*(b[2*up] + b[2*up+1])
axis = cc[:, up]
REG = {"thoracic": axis >= SPLIT, "abdominal": axis < SPLIT}   # thoracic = upper part
print("split axis =", "xyz"[up], " value =", SPLIT,
      " | thoracic cells =", int(REG['thoracic'].sum()), " abdominal =", int(REG['abdominal'].sum()))

def mag(name):
    if name not in mesh.cell_data: return None
    a = np.asarray(mesh.cell_data[name], float)
    return np.linalg.norm(a, axis=1) if a.ndim > 1 else a

RAW = {"U": mag("U"), "p": mag("p"), "k": mag("k"), "omega": mag("omega")}
FIELDS = [f for f in ("U", "p", "k", "omega") if RAW[f] is not None]
print("fields:", FIELDS)

f = open(os.path.join(OUT, "vol_histograms.csv"), "w", newline="")
w = csv.writer(f); w.writerow(["field", "region", "bin_left", "bin_right", "density"])
for nm in FIELDS:
    vals = RAW[nm]
    allv = np.concatenate([vals[REG[r]] for r in REG])
    allv = allv[np.isfinite(allv)]
    rng = np.nanpercentile(allv, [1, 99])
    if rng[0] == rng[1]: rng = [float(allv.min()), float(allv.max()) + 1e-12]
    edges = np.linspace(rng[0], rng[1], NB + 1)
    for r in REG:
        m = REG[r] & np.isfinite(vals)
        vv, ww = vals[m], vol[m]
        hist, _ = np.histogram(vv, bins=edges, weights=ww, density=True)
        for i in range(NB):
            w.writerow([nm, r, "%.6g" % edges[i], "%.6g" % edges[i+1], "%.6g" % hist[i]])
    print("  hist", nm, "done")
f.close()
print("HOTOVO ->", os.path.join(OUT, "vol_histograms.csv"))
