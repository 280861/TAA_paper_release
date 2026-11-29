#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
wss_battery.py  -  WSS-derived hemodynamic metric battery for OpenFOAM aorta cases.

Replikuje baterii z posteru "From Redundant Metrics to New Insight"
(Brzobohaty, Gajdosik, Prochazka, IT4I) a aplikuje ji na hrudni aortu (PRE/POST TAA).

Pocita z casove rozliseneho WSS VEKTORU na stene za POSLEDNI srdecni cyklus:
  Klasicke      : TAWSS, OSI, RRT, ECAP
  Smerove       : transWSS, CFI, WSS angle (disperze), DCI
  Temporalni    : TSVI, HFR
  Globalni POD  : POD E1, POD reff, POD entropy, POD m1..m5 mag
  Lokalni ST-POD: POD E1/reff/entropy localST + kombinovany HI.DCI.POD index

Vystup:
  <out>.vtp        - per-point/Cell pole pro ParaView (vsechny metriky)
  <out>_summary.json / .csv - globalni skalary (E1, reff, entropy, prumery)

POUZITI (az dobehne 3-cyklovy beh + reconstructPar):
  python wss_battery.py --case /cesta/TAA_case_01 --t-start 2.0 --t-end 3.0 \
         --patches lumen_patch0 lumen_patch1 --out wss_POST
  (a stejne pro PRE -> wss_PRE, pak se porovna)

Zavislosti: numpy, scipy, pyvista  (pip install numpy scipy pyvista)

POZNAMKY / co doladit na realnych datech:
  * --fc (HFR cutoff [Hz]) zvol dle posteru; default 5*fundamental (=5 Hz pri T=1 s).
  * --t-start/--t-end = posledni cely cyklus (u 3 cyklu T=1 s tedy 2.0..3.0).
  * TSVI pouziva povrchovou divergenci jednotkoveho WSS pole (pyVista gradient);
    poster pouziva lokalni least-squares operator -> drobne odlisne, oznaceno NOTE.
  * Lokalni ST-POD je vypocetne narocny (POD v okoli kazdeho bodu). Pro velke steny
    pouzij --st-downsample nebo --st-radius rozumne (default 3 mm).
"""

import argparse, json, sys, time
import numpy as np

EPS = 1e-30

# =============================================================================
#  CAST A: ciste-numpy metriky (UNIT-TESTOVATELNE bez pyVisty)
#  Vstup wss: ndarray (Nt, Nf, 3) = WSS vektor v case x stena-bod x slozka
#         w : ndarray (Nt,) casove vahy (suma = 1), trapezoidalni pres cyklus
# =============================================================================

def time_weights(times):
    """Trapezoidalni vahy pres cyklus, normalizovane na sumu 1."""
    t = np.asarray(times, float)
    if t.size == 1:
        return np.array([1.0])
    w = np.zeros_like(t)
    dt = np.diff(t)
    w[:-1] += dt / 2.0
    w[1:]  += dt / 2.0
    return w / w.sum()

def classical_metrics(wss, w):
    """TAWSS, OSI, RRT, ECAP + mean vektor. wss:(Nt,Nf,3), w:(Nt,)."""
    mag = np.linalg.norm(wss, axis=2)                  # (Nt,Nf)
    tawss = np.einsum('t,tf->f', w, mag)               # mean |tau|
    mean_vec = np.einsum('t,tfc->fc', w, wss)          # (Nf,3)
    mean_mag = np.linalg.norm(mean_vec, axis=1)        # |mean tau|
    osi = 0.5 * (1.0 - mean_mag / (tawss + EPS))
    osi = np.clip(osi, 0.0, 0.5)
    rrt = 1.0 / ((1.0 - 2.0 * osi) * tawss + EPS)
    ecap = osi / (tawss + EPS)
    return dict(TAWSS=tawss, OSI=osi, RRT=rrt, ECAP=ecap,
                mean_vec=mean_vec, mean_mag=mean_mag, mag=mag)

def directional_metrics(wss, w, mag, mean_vec, mean_mag):
    """transWSS, CFI, WSS angle (disperze, deg), DCI."""
    ehat = mean_vec / (mean_mag[:, None] + EPS)        # (Nf,3) mean smer
    q = np.einsum('tfc,fc->tf', wss, ehat)             # slozka podel mean smeru
    m_perp = np.sqrt(np.maximum(mag**2 - q**2, 0.0))   # pricna velikost
    transwss = np.einsum('t,tf->f', w, m_perp)
    cos_th = np.clip(q / (mag + EPS), -1.0, 1.0)
    theta = np.arccos(cos_th)                          # (Nt,Nf)
    theta_bar = np.einsum('t,tf->f', w, theta)
    wss_angle = np.sqrt(np.einsum('t,tf->f', w, (theta - theta_bar[None, :])**2))
    wss_angle_deg = np.degrees(wss_angle)
    cfi = np.einsum('t,tf->f', w, np.abs(np.sin(theta)))
    # DCI: singularni hodnoty matice jednotkovych smeru U (3 x Nt) per bod
    u = wss / (mag[:, :, None] + EPS)                  # (Nt,Nf,3) jednotkove
    M = np.einsum('tfi,tfj->fij', u, u)                # (Nf,3,3) = U U^T
    eig = np.linalg.eigvalsh(M)                        # vzestupne (Nf,3)
    s1 = np.sqrt(np.maximum(eig[:, 2], 0.0))           # sigma1
    s2 = np.sqrt(np.maximum(eig[:, 1], 0.0))           # sigma2
    dci = np.clip(1.0 - s2 / (s1 + EPS), 0.0, 1.0)
    return dict(transWSS=transwss, CFI=cfi,
                WSSangle=wss_angle, WSSangle_deg=wss_angle_deg, DCI=dci)

def hfr_metric(mag, w, dt, fc):
    """High-Frequency Ratio: podil spektralni energie |tau| nad cutoff fc [Hz]."""
    x = mag - np.average(mag, axis=0, weights=w)[None, :]   # mean-centered (Nt,Nf)
    X = np.fft.rfft(x, axis=0)
    P = np.abs(X)**2                                        # (Nf_freq, Nf)
    freqs = np.fft.rfftfreq(mag.shape[0], d=dt)
    hi = freqs >= fc
    hfr = P[hi, :].sum(axis=0) / (P.sum(axis=0) + EPS)
    return hfr

def global_pod(wss, n_modes_out=5):
    """Globalni POD WSS vektoroveho pole (metoda snapshotu).
    Vraci skalary E1/reff/entropy a spatialni magnitudy modu 1..n_modes_out."""
    Nt, Nf, _ = wss.shape
    X = wss.reshape(Nt, 3 * Nf).T                      # (3Nf, Nt) snapshoty ve sloupcich
    Xc = X - X.mean(axis=1, keepdims=True)             # mean-centrovani v case
    C = Xc.T @ Xc                                      # (Nt,Nt) covariance snapshotu
    lam, V = np.linalg.eigh(C)                         # vzestupne
    idx = np.argsort(lam)[::-1]
    lam = np.clip(lam[idx], 0.0, None); V = V[:, idx]
    p = lam / (lam.sum() + EPS)                        # energeticke frakce
    pnz = p[p > 1e-15]
    H = -np.sum(pnz * np.log(pnz))
    Nm = len(pnz)
    pod = dict(POD_E1=float(p[0]),
               POD_reff=float(np.exp(H)),
               POD_entropy=float(H / np.log(Nm)) if Nm > 1 else 0.0,
               energy_fractions=p[:10].tolist())
    # spatialni magnitudy modu
    mode_mag = {}
    for i in range(min(n_modes_out, Nt)):
        if lam[i] <= EPS:
            mode_mag[f'POD_m{i+1}_mag'] = np.zeros(Nf); continue
        phi = (Xc @ V[:, i]) / np.sqrt(lam[i] + EPS)   # (3Nf,)
        mode_mag[f'POD_m{i+1}_mag'] = np.linalg.norm(phi.reshape(Nf, 3), axis=1)
    return pod, mode_mag

def _local_pod_scalars(Xp):
    """POD na lokalnim okne Xp:(3*Nneigh, Nt) -> (E1, reff, entropy_norm)."""
    Xc = Xp - Xp.mean(axis=1, keepdims=True)
    C = Xc.T @ Xc
    lam = np.clip(np.linalg.eigvalsh(C), 0.0, None)[::-1]
    s = lam.sum()
    if s <= EPS:
        return 0.0, 1.0, 0.0
    p = lam / s; pnz = p[p > 1e-15]
    H = -np.sum(pnz * np.log(pnz)); Nm = len(pnz)
    return float(p[0]), float(np.exp(H)), float(H / (np.log(Nm) + EPS) if Nm > 1 else 0.0)

def local_st_pod(wss, centers, radius, dci, downsample=1, sigma=None, log=print):
    """Lokalni spatio-temporal POD v geodetickem (zde euklidovskem) okoli kazdeho
    stena-bodu s Gaussovskym vazenim. Vraci E1/reff/entropy localST + HI.DCI.POD."""
    from scipy.spatial import cKDTree
    Nt, Nf, _ = wss.shape
    if sigma is None:
        sigma = radius / 2.0
    tree = cKDTree(centers)
    e1 = np.zeros(Nf); reff = np.ones(Nf); ent = np.zeros(Nf)
    idx_eval = np.arange(0, Nf, max(1, int(downsample)))
    t0 = time.time()
    for n, i in enumerate(idx_eval):
        nb = tree.query_ball_point(centers[i], radius)
        if len(nb) < 2:
            e1[i] = 1.0; continue
        d = np.linalg.norm(centers[nb] - centers[i], axis=1)
        g = np.exp(-(d**2) / (2.0 * sigma**2 + EPS))           # Gauss vahy
        Xp = (wss[:, nb, :] * g[None, :, None]).reshape(Nt, 3 * len(nb)).T
        e1[i], reff[i], ent[i] = _local_pod_scalars(Xp)
        if n % 5000 == 0 and n > 0:
            el = time.time() - t0
            log(f"    local ST-POD {n}/{len(idx_eval)}  ({el:.0f}s, ~{el/n*len(idx_eval):.0f}s celkem)")
    if downsample > 1:   # nearest-fill pro nevyhodnocene body
        miss = np.setdiff1d(np.arange(Nf), idx_eval)
        if miss.size:
            _, j = cKDTree(centers[idx_eval]).query(centers[miss])
            e1[miss] = e1[idx_eval][j]; reff[miss] = reff[idx_eval][j]; ent[miss] = ent[idx_eval][j]
    hi_dci_pod = (1.0 - dci) * (1.0 - e1) * ent
    return dict(POD_E1_localST=e1, POD_reff_localST=reff,
                POD_entropy_localST=ent, HI_DCI_POD=hi_dci_pod)

# =============================================================================
#  CAST B: I/O pres pyVista (OpenFOAM reader) + driver
# =============================================================================

def read_wss_series(case_dir, patches, t_start, t_end, field="wallShearStress", log=print):
    """Nacte WSS vektor na zadanych stena-patchich pro casy v [t_start,t_end].
    Vraci wss:(Nt,Nf,3), times:(Nt,), centers:(Nf,3), areas:(Nf,), surf(pyvista)."""
    import pyvista as pv, os
    foam = os.path.join(case_dir, "case.foam")
    if not os.path.exists(foam):
        open(foam, "a").close()                         # prazdny .foam staci readeru
    r = pv.OpenFOAMReader(foam)
    r.set_active_time_point(0)
    times = np.array([t for t in r.time_values if t_start - 1e-9 <= t <= t_end + 1e-9])
    if times.size == 0:
        raise SystemExit(f"Zadne casy v [{t_start},{t_end}]. Dostupne: {r.time_values}")
    log(f"  casu v okne: {times.size}  ({times[0]} .. {times[-1]})")
    r.cell_to_point_creation = False
    series, surf0 = [], None
    for k, t in enumerate(times):
        r.set_active_time_value(float(t))
        ds = r.read()
        bnd = ds["boundary"]
        blocks = [bnd[p] for p in patches if p in bnd.keys()]
        if not blocks:
            raise SystemExit(f"Patche {patches} nenalezeny. K dispozici: {list(bnd.keys())}")
        surf = blocks[0].merge(blocks[1:]) if len(blocks) > 1 else blocks[0]
        if field not in surf.cell_data:
            raise SystemExit(f"Pole '{field}' neni na stene. cell_data: {list(surf.cell_data)}")
        series.append(np.asarray(surf.cell_data[field])[:, :3])
        if surf0 is None:
            surf0 = surf
    wss = np.stack(series, axis=0)                       # (Nt,Nf,3)
    cc = surf0.cell_centers().points
    areas = surf0.compute_cell_sizes(length=False, volume=False).cell_data["Area"]
    return wss, times, np.asarray(cc), np.asarray(areas), surf0

def compute_tsvi(case_dir, patches, times, t_start, t_end, w, field="wallShearStress", log=print):
    """TSVI = casova std povrchove divergence jednotkoveho WSS pole.
    NOTE: pyVista compute_derivative (3D) ~ aproximace posterova LSQ operatoru."""
    import pyvista as pv, os
    r = pv.OpenFOAMReader(os.path.join(case_dir, "case.foam"))
    div = []
    for t in times:
        r.set_active_time_value(float(t))
        bnd = r.read()["boundary"]
        blocks = [bnd[p] for p in patches if p in bnd.keys()]
        surf = blocks[0].merge(blocks[1:]) if len(blocks) > 1 else blocks[0]
        s = surf.ctp()
        v = np.asarray(s.point_data[field])[:, :3]
        s["uWSS"] = v / (np.linalg.norm(v, axis=1, keepdims=True) + 1e-20)
        d = s.compute_derivative(scalars="uWSS", divergence=True)
        div.append(np.asarray(d.point_data["divergence"]).ravel())
    div = np.stack(div, axis=0)
    div_bar = np.einsum('t,tf->f', w, div)
    tsvi_pts = np.sqrt(np.einsum('t,tf->f', w, (div - div_bar[None, :])**2))
    return tsvi_pts   # per-point (na surf0  pred prevodem pomoci ptc pokud treba)


def main():
    ap = argparse.ArgumentParser(description="WSS metric battery (OpenFOAM aorta)")
    ap.add_argument("--case", required=True, help="cesta k OpenFOAM case (obsahuje case.foam / casy)")
    ap.add_argument("--t-start", type=float, required=True, help="zacatek posledniho cyklu [s] (napr. 2.0)")
    ap.add_argument("--t-end", type=float, required=True, help="konec posledniho cyklu [s] (napr. 3.0)")
    ap.add_argument("--patches", nargs="+", default=["lumen_patch0", "lumen_patch1"])
    ap.add_argument("--fc", type=float, default=5.0, help="HFR cutoff [Hz] (default 5)")
    ap.add_argument("--st-radius", type=float, default=0.003, help="okoli lokalniho ST-POD [m] (default 3 mm)")
    ap.add_argument("--st-downsample", type=int, default=1, help="vyhodnotit kazdy N-ty bod (zrychleni)")
    ap.add_argument("--no-localpod", action="store_true", help="vynechat lokalni ST-POD (rychle)")
    ap.add_argument("--no-tsvi", action="store_true", help="vynechat TSVI (rychle)")
    ap.add_argument("--out", default="wss_battery", help="prefix vystupu")
    a = ap.parse_args()

    log = lambda *m: print(*m, flush=True)
    log(f"[1] Nacitam WSS serii z {a.case} ...")
    wss, times, centers, areas, surf = read_wss_series(a.case, a.patches, a.t_start, a.t_end, log=log)
    w = time_weights(times)
    dt = float(np.mean(np.diff(times))) if times.size > 1 else 1.0
    Nt, Nf, _ = wss.shape
    log(f"    Nt={Nt}, sten-bodu={Nf}, dt~{dt:.4g}s")

    log("[2] Klasicke metriky ...")
    cls = classical_metrics(wss, w)
    log("[3] Smerove metriky ...")
    dirn = directional_metrics(wss, w, cls["mag"], cls["mean_vec"], cls["mean_mag"])
    log("[4] HFR ...")
    hfr = hfr_metric(cls["mag"], w, dt, a.fc)
    log("[5] Globalni POD ...")
    pod_scalars, mode_mag = global_pod(wss)

    fields = dict(TAWSS=cls["TAWSS"], OSI=cls["OSI"], RRT=cls["RRT"], ECAP=cls["ECAP"],
                  transWSS=dirn["transWSS"], CFI=dirn["CFI"],
                  WSSangle_deg=dirn["WSSangle_deg"], DCI=dirn["DCI"], HFR=hfr)
    fields.update(mode_mag)

    if not a.no_tsvi:
        log("[6] TSVI (povrchova divergence) ...")
        try:
            fields["TSVI"] = compute_tsvi(a.case, a.patches, times, a.t_start, a.t_end, w, log=log)
        except Exception as e:
            log(f"    TSVI preskoceno ({e})")

    if not a.no_localpod:
        log("[7] Lokalni ST-POD (muze trvat) ...")
        loc = local_st_pod(wss, centers, a.st_radius, dirn["DCI"],
                           downsample=a.st_downsample, log=log)
        fields.update(loc)

    # --- vystup VTP (cell data na stene) ---
    log("[8] Zapisuji vystupy ...")
    for name, arr in fields.items():
        if arr.shape[0] == surf.n_cells:
            surf.cell_data[name] = arr
        else:                                  # TSVI je per-point
            surf.point_data[name] = arr
    out_vtp = f"{a.out}.vtp"
    surf.save(out_vtp)

    # --- globalni souhrn (skalary + area-vazene prumery poli) ---
    aw = areas / (areas.sum() + EPS)
    summary = dict(case=a.case, cycle=[a.t_start, a.t_end], Nt=Nt, n_faces=int(Nf),
                   fc_Hz=a.fc, **pod_scalars)
    for name, arr in fields.items():
        if arr.shape[0] == Nf:
            summary[f"{name}_areaMean"] = float(np.sum(aw * arr))
            summary[f"{name}_max"] = float(np.max(arr))
    # nizko-WSS plocha (LSA): podil plochy s TAWSS < 10% prumeru
    thr = 0.1 * summary["TAWSS_areaMean"]
    summary["LSA_frac"] = float(np.sum(areas[cls["TAWSS"] < thr]) / (areas.sum() + EPS))

    with open(f"{a.out}_summary.json", "w") as f:
        json.dump(summary, f, indent=2, ensure_ascii=False)
    with open(f"{a.out}_summary.csv", "w") as f:
        for k, v in summary.items():
            f.write(f"{k},{v}\n")

    log(f"HOTOVO -> {out_vtp}  +  {a.out}_summary.json/.csv")
    log(f"  POD E1={pod_scalars['POD_E1']:.3f}  reff={pod_scalars['POD_reff']:.2f}  "
        f"entropy={pod_scalars['POD_entropy']:.3f}  LSA={summary['LSA_frac']*100:.1f}%")


if __name__ == "__main__":
    main()
