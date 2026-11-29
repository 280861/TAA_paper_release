#!/usr/bin/env python3
"""
aorta_roi_transition_waveforms.py  (TAA, ParaView-free / pyvista)
ROI = SLAB kolem thoracic/abdominal PŘECHODU (kritická zóna progrese).
Volume-weighted časové vlny |U|, p [Pa], k, omega přes cyklus, PRE vs POST.

Run:  python3 aorta_roi_transition_waveforms.py [STRIDE]
Vystup do OUTDIR: roi_transition_PRE.csv, roi_transition_POST.csv,
                  roi_transition_waveforms.png
"""
import sys
from pathlib import Path
import numpy as np
import pyvista as pv
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# ---------------- CONFIG ----------------
OUTDIR = Path("/mnt/d/TAA_CFD/cases/NEW_Paper_TAA_CFD/06_ROI_transition")
RHO = 1060.0
HALF_THK = 0.015          # m, tloušťka slabu = ±15 mm kolem přechodu (uprav dle anatomie)
STRIDE = int(sys.argv[1]) if (len(sys.argv) > 1 and sys.argv[1].isdigit()) else 1
CASES = {
 "PRE":  {"foam": "/mnt/d/TAA_CFD/cases/IT4_PRE_v2/TAA_PRE_complete/case.foam",
          "t0": 1.0,  "t1": 2.0, "z_split": None, "color": "#C55A11"},   # v2: cyklus 2 t=1.0-2.0, geometricky midplane (jako histogramy)
 "POST": {"foam": "/mnt/d/TAA_CFD/cases/IT4_POST_v2/TAA_POST_complete/case.foam",
          "t0": 1.0,  "t1": 2.0, "z_split": None, "color": "#1F6FB2"},
}
# pole: (key, label, unit, log_y)
FIELDS = [("U_mag","Velocity |U|","m/s",False),
          ("p_Pa","Pressure","Pa",False),
          ("k","Turbulent KE","m^2/s^2",True),
          ("omega","omega","1/s",True)]
# ----------------------------------------

def find_internal(block):
    if isinstance(block, pv.MultiBlock):
        for i in range(block.n_blocks):
            nm = block.get_block_name(i)
            if nm == "internalMesh" and block[i] is not None: return block[i]
            if isinstance(block[i], pv.MultiBlock):
                r = find_internal(block[i])
                if r is not None: return r
    return None

def wmean(v, w):
    return float(np.sum(w*v)/np.sum(w)) if np.sum(w) > 0 else np.nan

def process(name, cfg):
    print(f"\n== {name}: {cfg['foam']}")
    r = pv.OpenFOAMReader(cfg["foam"]); r.cell_to_point_creation = False
    times = sorted(t for t in r.time_values if cfg["t0"]-1e-6 <= t <= cfg["t1"]+1e-6)[::STRIDE]
    # geometry + ROI mask from last timestep
    r.set_active_time_value(times[-1])
    mesh = find_internal(r.read())
    vol = np.asarray(mesh.compute_cell_sizes(length=False, area=False, volume=True).cell_data["Volume"], float)
    cc = np.asarray(mesh.cell_centers().points, float)
    b = mesh.bounds; ext = [b[1]-b[0], b[3]-b[2], b[5]-b[4]]; up = int(np.argmax(ext))
    zsplit = cfg["z_split"] if cfg["z_split"] is not None else 0.5*(b[2*up]+b[2*up+1])
    axis = cc[:, up]
    m = np.abs(axis - zsplit) <= HALF_THK
    w = vol[m]
    print(f"  split axis={'xyz'[up]}  z_split={zsplit:.4f}  slab=±{HALF_THK*1000:.0f} mm  "
          f"-> {int(m.sum())} bunek, objem {np.sum(w)*1e6:.3f} mL")
    S = {"t": []}
    for key, *_ in FIELDS: S[key] = []
    for i, t in enumerate(times):
        r.set_active_time_value(t)
        cd = find_internal(r.read()).cell_data
        U = np.asarray(cd["U"], float)
        vals = {"U_mag": np.linalg.norm(U, axis=1),
                "p_Pa": np.asarray(cd["p"], float).ravel()*RHO,
                "k": np.asarray(cd["k"], float).ravel() if "k" in cd else None,
                "omega": np.asarray(cd["omega"], float).ravel() if "omega" in cd else None}
        S["t"].append(t)
        for key, *_ in FIELDS:
            v = vals.get(key)
            S[key].append(wmean(v[m], w) if v is not None else np.nan)
        if (i+1) % 5 == 0 or i == len(times)-1:
            print(f"  t={t:.3f} ({i+1}/{len(times)})")
    return {k: np.asarray(v) for k, v in S.items()}

def main():
    OUTDIR.mkdir(parents=True, exist_ok=True)
    R = {name: process(name, cfg) for name, cfg in CASES.items()}
    for name in CASES:
        S = R[name]; cols = ["t"] + [k for k, *_ in FIELDS if not np.all(np.isnan(S[k]))]
        with open(OUTDIR/f"roi_transition_{name}.csv", "w") as f:
            f.write(",".join(cols)+"\n")
            for i in range(len(S["t"])):
                f.write(",".join(f"{S[c][i]:.6g}" for c in cols)+"\n")
        print(f"  -> roi_transition_{name}.csv")
    flds = [f for f in FIELDS if not all(np.all(np.isnan(R[n][f[0]])) for n in CASES)]
    n = len(flds); fig, axes = plt.subplots(1, n, figsize=(4.6*n, 3.8))
    axes = np.atleast_1d(axes)
    for a, (key, label, unit, logy) in zip(axes, flds):
        for name, cfg in CASES.items():
            a.plot(R[name]["t"], R[name][key], color=cfg["color"], lw=2, label=name)
        if logy: a.set_yscale("log")
        a.set_title(label, fontsize=11, fontweight="bold")
        a.set_xlabel("time [s]"); a.set_ylabel(f"{label} [{unit}]", fontsize=9)
        a.grid(True, alpha=0.3); a.legend(fontsize=9)
        a.spines["top"].set_visible(False); a.spines["right"].set_visible(False)
    fig.suptitle(f"Thoracic/abdominal transition ROI (±{HALF_THK*1000:.0f} mm) — volumetric waveforms, PRE vs POST",
                 fontsize=13, fontweight="bold")
    plt.tight_layout()
    for ext2, kw in [("png", dict(dpi=300)), ("pdf", {})]:
        plt.savefig(OUTDIR/f"roi_transition_waveforms.{ext2}", **kw, bbox_inches="tight", facecolor="white")
    plt.close()
    print("\n  -> roi_transition_waveforms.png / .pdf")

if __name__ == "__main__":
    main()
