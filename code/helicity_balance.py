#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
helicity_balance.py  (TAA, ParaView-free / pyvista)

Objemova bilance PRAVOTOCIVE vs LEVOTOCIVE helicity pres srdecni cyklus.
Helicita h = U . vorticity  (m/s^2). Znamenko = smysl rotace kolem smeru toku:
  h > 0  pravotocivy helix (fyziologicky, ochranny)
  h < 0  levotocivy
LNH = h / (|U| |vorticity|) = cos(uhel) v [-1,1]  (nezavisle na velikosti).

Klicova otazka: obnovi stentgraft jednoznacny pravotocivy helix (POST),
nebo vak drzi bidirekcionalni (rozpadly) helix (PRE)?

Vystup:
  <out>_helicity.csv   per-timestep: cas, obj. podil h>0, |h|-vazeny podil,
                       cyklovy prumer LNH, median |LNH|
  souhrn na stdout

Run:
  python3 helicity_balance.py --case /mnt/d/TAA_CFD/cases/IT4_PRE_v2/TAA_PRE_complete \
          --t-start 1.0 --t-end 2.0 --out helicity_PRE
  (a stejne pro POST -> helicity_POST, pak se porovna)

Zavislosti: numpy, pyvista.
"""
import argparse, os, numpy as np, pyvista as pv

EPS = 1e-12

def find_internal(block):
    if isinstance(block, pv.MultiBlock):
        for i in range(block.n_blocks):
            if block.get_block_name(i) == "internalMesh" and block[i] is not None:
                return block[i]
            if isinstance(block[i], pv.MultiBlock):
                r = find_internal(block[i])
                if r is not None:
                    return r
    return None

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--case", required=True, help="cesta k OpenFOAM case (obsahuje case.foam)")
    ap.add_argument("--t-start", type=float, required=True)
    ap.add_argument("--t-end", type=float, required=True)
    ap.add_argument("--stride", type=int, default=1, help="kazdy N-ty casovy krok")
    ap.add_argument("--out", default="helicity", help="prefix vystupu")
    a = ap.parse_args()

    foam = os.path.join(a.case, "case.foam")
    if not os.path.exists(foam):
        open(foam, "a").close()
    r = pv.OpenFOAMReader(foam); r.cell_to_point_creation = False
    times = sorted(t for t in r.time_values if a.t_start-1e-6 <= t <= a.t_end+1e-6)[::a.stride]
    if not times:
        raise SystemExit(f"Zadne casy v [{a.t_start},{a.t_end}]. Dostupne: {r.time_values}")
    print(f"[1] {a.case}\n    casu: {len(times)} ({times[0]} .. {times[-1]})", flush=True)

    # objem bunek z posledniho kroku (sit se v case nemeni)
    r.set_active_time_value(times[-1])
    mesh = find_internal(r.read())
    vol = np.asarray(mesh.compute_cell_sizes(length=False, area=False, volume=True)
                     .cell_data["Volume"], float)
    Vtot = float(vol.sum())
    print(f"    bunek: {mesh.n_cells}, objem lumen {Vtot*1e6:.1f} mL", flush=True)

    rows = []
    # akumulace pro cyklovy prumer LNH (objemove i casove vazeny)
    dt = np.gradient(np.array(times)) if len(times) > 1 else np.array([1.0])
    lnh_time_accum = np.zeros(mesh.n_cells)
    wsum = 0.0
    for i, t in enumerate(times):
        r.set_active_time_value(t)
        cd = find_internal(r.read()).cell_data
        U = np.asarray(cd["U"], float)
        if "vorticity" in cd:
            W = np.asarray(cd["vorticity"], float)
        else:
            raise SystemExit("Pole 'vorticity' chybi. Spust: postProcess -func vorticity -time "
                             f"{int(a.t_start)}:{int(a.t_end)}")
        h = np.einsum("ij,ij->i", U, W)                       # helicita
        magU = np.linalg.norm(U, axis=1); magW = np.linalg.norm(W, axis=1)
        lnh = h / (magU*magW + EPS)                           # normovana, [-1,1]

        pos = h > 0
        frac_pos_vol = float(vol[pos].sum() / Vtot)           # obj. podil pravotocive
        # |h|-vazeny podil pravotocive (silne viry vazi vic)
        ah = np.abs(h)*vol
        frac_pos_wt = float(ah[pos].sum() / (ah.sum() + EPS))
        lnh_mean_vol = float(np.sum(lnh*vol) / Vtot)          # obj. prumer LNH (smer prevazuje)
        lnh_absmed = float(np.median(np.abs(lnh)))            # organizovanost (blizko 1 = silny sroub)
        rows.append((t, frac_pos_vol, frac_pos_wt, lnh_mean_vol, lnh_absmed))

        lnh_time_accum += lnh*vol*dt[i]; wsum += dt[i]
        print(f"    t={t:.3f}  h>0 {100*frac_pos_vol:5.1f}%  |h|-vaz {100*frac_pos_wt:5.1f}%  "
              f"<LNH>={lnh_mean_vol:+.3f}  med|LNH|={lnh_absmed:.3f}", flush=True)

    out_csv = f"{a.out}_helicity.csv"
    with open(out_csv, "w") as f:
        f.write("# helicita h = U . vorticity ; LNH = h/(|U||vorticity|)\n")
        f.write(f"# case={a.case} cycle=[{a.t_start},{a.t_end}] Nt={len(times)} lumen_mL={Vtot*1e6:.3f}\n")
        f.write("time,frac_righthanded_vol,frac_righthanded_hweighted,LNH_mean_vol,LNH_absmedian\n")
        for r_ in rows:
            f.write("%.6g,%.6g,%.6g,%.6g,%.6g\n" % r_)

    R = np.array([x[1] for x in rows])
    print(f"\n[SOUHRN] cyklovy prumer: pravotocivy obj. podil {100*R.mean():.1f} %  "
          f"(min {100*R.min():.1f} / max {100*R.max():.1f})")
    print(f"         <LNH> objemove-casove vazene = {float(lnh_time_accum.sum()/(Vtot*wsum)):+.3f}")
    print(f"  -> blizko 50 % a <LNH>~0 = BIDIREKCIONALNI (rozpadly helix)")
    print(f"  -> vychyleny k jednomu znamenku = ORGANIZOVANY helix")
    print(f"HOTOVO -> {out_csv}")

if __name__ == "__main__":
    main()
