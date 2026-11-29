#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""aorta_waveforms_pyvista.py - TAA waveforms pres cyklus, PYVISTA (WSL). U/p(Pa)/WSS(Pa)/Q per-outlet."""
import argparse, os, csv, numpy as np, pyvista as pv
RHO = 1060.0
def find_block(mb, name):
    if isinstance(mb, pv.MultiBlock):
        for i in range(mb.n_blocks):
            if mb.get_block_name(i) == name and mb[i] is not None: return mb[i]
        for i in range(mb.n_blocks):
            r = find_block(mb[i], name)
            if r is not None: return r
    return None
def leaf_patches(mb):
    out = {}; b = find_block(mb, "boundary")
    if isinstance(b, pv.MultiBlock):
        for i in range(b.n_blocks):
            if b[i] is not None: out[b.get_block_name(i)] = b[i]
    return out
def cell_arr(m, name):
    if name in m.cell_data: return np.asarray(m.cell_data[name])
    if name in m.point_data: return np.asarray(m.point_data_to_cell_data().cell_data[name])
    return None
def wq(v, w, q):
    v = np.asarray(v, float); w = np.asarray(w, float)
    ok = np.isfinite(v) & np.isfinite(w) & (w > 0); v, w = v[ok], w[ok]
    if v.size == 0: return np.nan
    i = np.argsort(v); v, w = v[i], w[i]; c = np.cumsum(w) - 0.5 * w; c /= np.sum(w)
    return float(np.interp(q, c, v))
def wmean(v, w):
    v = np.asarray(v, float); w = np.asarray(w, float); ok = np.isfinite(v) & np.isfinite(w) & (w > 0)
    return float(np.sum(v[ok] * w[ok]) / np.sum(w[ok])) if ok.any() else np.nan
def patch_Q(patch):
    try:
        s = patch.extract_surface() if not isinstance(patch, pv.PolyData) else patch
        s = s.compute_normals(cell_normals=True, point_normals=False, auto_orient_normals=False, inplace=False)
        s = s.compute_cell_sizes(length=False, area=True, volume=False)
        U = cell_arr(s, "U")
        if U is None or U.ndim != 2: return np.nan
        n = np.asarray(s.cell_data["Normals"], float); A = np.asarray(s.cell_data["Area"], float)
        return abs(np.nansum(np.sum(U * n, axis=1) * A)) * 1e6
    except Exception: return np.nan
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--case", required=True); ap.add_argument("--out", required=True)
    ap.add_argument("--flip", action="store_true")
    ap.add_argument("--t-start", type=float, default=None); ap.add_argument("--t-end", type=float, default=None)
    a = ap.parse_args()
    r = pv.OpenFOAMReader(os.path.join(a.case, "case.foam")); r.cell_to_point_creation = False
    try: r.enable_all_patch_arrays()
    except Exception: pass
    times = [t for t in r.time_values]
    if a.t_start is not None: times = [t for t in times if t >= a.t_start - 1e-9]
    if a.t_end is not None: times = [t for t in times if t <= a.t_end + 1e-9]
    if not times: raise SystemExit("Zadne casy v okne.")
    r.set_active_time_value(times[0]); data = r.read()
    internal = find_block(data, "internalMesh"); patches = leaf_patches(data); names = list(patches.keys())
    walls = [n for n in names if "lumen" in n.lower() or "wall" in n.lower()]
    inlets = [n for n in names if "inlet" in n.lower()]
    outlets = [n for n in names if n not in walls and n not in inlets and "default" not in n.lower()]
    b = internal.bounds; up = int(np.argmax([b[1]-b[0], b[3]-b[2], b[5]-b[4]])); zsp = 0.5*(b[2*up]+b[2*up+1])
    print(f"osa={'XYZ'[up]} split={zsp:.4f} wall={walls} inlet={inlets} outlet={outlets} casu={len(times)}")
    rows = []
    for t in times:
        r.set_active_time_value(t); d = r.read(); iv = find_block(d, "internalMesh"); pch = leaf_patches(d)
        row = {"t": round(float(t), 4)}
        vol = np.asarray(iv.compute_cell_sizes(length=False, area=False, volume=True).cell_data["Volume"], float)
        axis = np.asarray(iv.cell_centers().points, float)[:, up]; thor = axis >= zsp if not a.flip else axis < zsp
        U = np.linalg.norm(cell_arr(iv, "U"), axis=1); P = cell_arr(iv, "p").ravel() * RHO
        for reg, msk in (("all", np.ones_like(thor)), ("thor", thor), ("abd", ~thor)):
            row[f"U_{reg}"] = round(wmean(U[msk], vol[msk]), 5); row[f"pPa_{reg}"] = round(wmean(P[msk], vol[msk]), 1)
        row["Upeak_thor"] = round(wq(U[thor], vol[thor], 0.95), 5); row["Upeak_abd"] = round(wq(U[~thor], vol[~thor], 0.95), 5)
        wall_meshes = [pch[n] for n in walls if n in pch]
        if wall_meshes:
            wm = wall_meshes[0] if len(wall_meshes) == 1 else pv.merge(wall_meshes)
            wm = wm.compute_cell_sizes(length=False, area=True, volume=False); A = np.asarray(wm.cell_data["Area"], float)
            Wc = cell_arr(wm, "wallShearStress")
            if Wc is not None:
                Wmag = (np.linalg.norm(Wc, axis=1) if Wc.ndim == 2 else np.abs(Wc)) * RHO
                tw = np.asarray(wm.cell_centers().points, float)[:, up]; tw = tw >= zsp if not a.flip else tw < zsp
                for reg, msk in (("all", np.ones_like(tw)), ("thor", tw), ("abd", ~tw)):
                    row[f"WSS_{reg}"] = round(wmean(Wmag[msk], A[msk]), 5)
        for n in inlets: row["Q_inlet"] = round(patch_Q(pch[n]), 3)
        for n in outlets: row[("Q_outlet_"+n.lower().replace("outlet_","").replace("outlet","").strip("_"))] = round(patch_Q(pch[n]), 3)
        rows.append(row)
        print("t=%.3f U_all=%.4g pPa_all=%.5g WSS_all=%s Qin=%s" % (t, row.get("U_all", float('nan')), row.get("pPa_all", float('nan')), row.get("WSS_all","-"), row.get("Q_inlet","-")))
    keys = ["t","U_all","U_thor","U_abd","Upeak_thor","Upeak_abd","pPa_all","pPa_thor","pPa_abd","WSS_all","WSS_thor","WSS_abd","Q_inlet"] + [("Q_outlet_"+n.lower().replace("outlet_","").replace("outlet","").strip("_")) for n in outlets]
    os.makedirs(os.path.dirname(a.out), exist_ok=True)
    with open(a.out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys); w.writeheader()
        for rr in rows: w.writerow({k: rr.get(k, "") for k in keys})
    print("HOTOVO ->", a.out, "| radku:", len(rows))
if __name__ == "__main__": main()
