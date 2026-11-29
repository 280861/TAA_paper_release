# =====================================================================
import os
# ParaView Python Shell script — extract PEAK-SYSTOLE (t=1.3 s)
# wallShearStress zonal stats (thoracic vs abdominal), area-weighted.
# Paste into: ParaView  ->  View  ->  Python Shell
# Run once per case with THAT case's wall source active.
# Output: tiny CSV (only wallShearStress rows) -> upload it to me.
# =====================================================================
import numpy as np
from paraview.simple import GetActiveSource, CellCenters, CellSize, MergeBlocks, UpdatePipeline
from paraview import servermanager as sm
from vtk.numpy_interface import dataset_adapter as dsa

# ---------------- USER SETTINGS ----------------
CASE     = "PRE"                                  # "PRE" or "POST"
OUT      = os.path.join(os.environ.get("TAA_OUT", "."), "wss_peak_%s.csv" % CASE)   # output path
TIME     = 1.3                                    # peak systole
# Zone split. Two modes:
#   (A) coordinate split: set SPLIT_AXIS (0=x,1=y,2=z) and SPLIT_VALUE.
#       "thoracic" = coord >= SPLIT_VALUE, "abdominal" = below (flip with THORACIC_ABOVE).
#   (B) region array: set REGION_ARRAY to an existing cell-array name that is
#       1 for thoracic / 0 for abdominal (leave SPLIT_VALUE=None to use this).
SPLIT_AXIS     = 2          # z
SPLIT_VALUE    = None       # <-- set the z boundary between thoracic and abdominal (in mesh units)
THORACIC_ABOVE = True       # thoracic is the higher-coordinate side
REGION_ARRAY   = None       # or e.g. "region" / "zone" (cell data, thoracic=1)
# ------------------------------------------------

src = GetActiveSource()
UpdatePipeline(TIME, src)
cs  = CellSize(Input=src); cs.ComputeArea = 1; cs.ComputeVolume = 0; cs.ComputeLength = 0; cs.ComputeVertexCount = 0
mb  = MergeBlocks(Input=cs)
cc  = CellCenters(Input=mb)      # centroids carry the cell data as point data
UpdatePipeline(TIME, cc)
d   = dsa.WrapDataObject(sm.Fetch(cc))
pd  = d.PointData
pts = np.asarray(d.Points)

# --- WSS magnitude in Pa ---
if 'wallShearStress_Pa' in pd.keys():
    wss = np.asarray(pd['wallShearStress_Pa']); factor = 1.0
elif 'wallShearStress' in pd.keys():
    wss = np.asarray(pd['wallShearStress']);    factor = 1060.0   # kinematic -> Pa (rho=1060)
else:
    raise SystemExit("No wallShearStress field found. Arrays: %s" % list(pd.keys()))
mag = (np.linalg.norm(wss, axis=1) if wss.ndim == 2 else np.abs(wss)) * factor
area = np.asarray(pd['Area']).astype(float)

# --- zone masks ---
if REGION_ARRAY and REGION_ARRAY in pd.keys():
    reg = np.asarray(pd[REGION_ARRAY]); m_th = reg > 0.5
else:
    if SPLIT_VALUE is None:
        lo, hi = pts[:, SPLIT_AXIS].min(), pts[:, SPLIT_AXIS].max()
        raise SystemExit("Set SPLIT_VALUE. Coord range on axis %d: %.6g .. %.6g" % (SPLIT_AXIS, lo, hi))
    c = pts[:, SPLIT_AXIS]
    m_th = c >= SPLIT_VALUE if THORACIC_ABOVE else c <= SPLIT_VALUE
m_ab = ~m_th

def wq(v, w, q):                       # area-weighted quantile (q in 0..1)
    i = np.argsort(v); v, w = v[i], w[i]
    cw = np.cumsum(w) - 0.5 * w; cw /= w.sum()
    return float(np.interp(q, cw, v))

def stats(v, w):
    m = np.average(v, weights=w)
    sd = float(np.sqrt(np.average((v - m) ** 2, weights=w)))
    p5, p25, med, p75, p95 = (wq(v, w, q) for q in (.05, .25, .5, .75, .95))
    return [float(v.min()), float(v.max()), float(m), sd, p5, p25, med, p75, p95, p75 - p25]

hdr = "metric,region,min,max,mean_w,SD_w,P5,P25,median,P75,P95,IQR"
lines = [hdr]
for reg_name, mask in (("thoracic", m_th), ("abdominal", m_ab)):
    s = stats(mag[mask], area[mask])
    lines.append("wallShearStress_Pa," + reg_name + "," + ",".join("%.6g" % x for x in s))
    print(reg_name, "n=%d" % mask.sum(), "mean=%.4g Pa median=%.4g Pa" % (s[2], s[6]))

with open(OUT, "w") as f:
    f.write("\n".join(lines) + "\n")
print("WROTE", OUT, "  (values already in Pa)")
