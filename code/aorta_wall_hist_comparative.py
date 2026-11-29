#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""aorta_wall_hist_comparative.py - Master 59: 4 grouped COMPARATIVE wall histograms PRE vs POST."""
import argparse, os, numpy as np, pyvista as pv
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
RHO = 1060.0; PRE_C, POST_C = "#c0522b", "#1f6aa5"
GROUPS = {
 "Primary WSS": [("TAWSS",["TAWSS"],"Pa","x"),("transWSS",["transWSS"],"Pa","x"),("OSI",["OSI"],"-","")],
 "Thrombogenic": [("RRT",["RRT"],"Pa^-1","d"),("ECAP",["ECAP"],"Pa^-1","d"),("CFI",["CFI"],"-",""),("WSS angle",["WSSangle_deg"],"deg","")],
 "Topological": [("DCI",["DCI"],"-",""),("TSVI",["TSVI"],"1/s",""),("HFR",["HFR"],"-",""),("HI.DCI.POD",["HI_DCI_POD"],"-","")],
 "POD": [("POD E1",["POD_E1_localST"],"-",""),("POD r_eff",["POD_reff_localST"],"-",""),("POD entropy",["POD_entropy_localST"],"-",""),("POD m1",["POD_m1_mag"],"Pa","x"),("POD m2",["POD_m2_mag"],"Pa","x"),("POD m3",["POD_m3_mag"],"Pa","x"),("POD m4",["POD_m4_mag"],"Pa","x"),("POD m5",["POD_m5_mag"],"Pa","x")],
}
def fac(f): return RHO if f=="x" else (1.0/RHO if f=="d" else 1.0)
def load(vtp):
    m = pv.read(vtp)
    if isinstance(m, pv.MultiBlock): m = m.combine()
    m = m.compute_cell_sizes(length=False, area=True, volume=False)
    d = {k: np.asarray(m.cell_data[k]) for k in m.cell_data.keys()}
    for k in m.point_data.keys():
        if k not in d: d[k] = np.asarray(m.point_data_to_cell_data().cell_data[k])
    return d, np.asarray(m.cell_data["Area"], float)
def get(d, cands, factor):
    low = {k.lower(): k for k in d}
    for c in cands:
        nm = c if c in d else low.get(c.lower())
        if nm is not None:
            v = np.asarray(d[nm], float)
            if v.ndim > 1: v = np.linalg.norm(v, axis=1)
            return v * fac(factor)
    return None
def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--pre", required=True); ap.add_argument("--post", required=True); ap.add_argument("--out", required=True)
    a = ap.parse_args(); os.makedirs(a.out, exist_ok=True)
    dpre, apre = load(a.pre); dpost, apost = load(a.post)
    for cat, mets in GROUPS.items():
        nc = min(4, len(mets)); nr = int(np.ceil(len(mets)/nc))
        fig, axs = plt.subplots(nr, nc, figsize=(3.6*nc, 3.0*nr)); axs = np.atleast_1d(axs).ravel()
        for ax, (label, cands, unit, f) in zip(axs, mets):
            vp = get(dpre, cands, f); vq = get(dpost, cands, f)
            if vp is None or vq is None:
                ax.text(0.5, 0.5, label+"\n(chybi)", ha="center", va="center"); ax.axis("off"); continue
            mp = np.isfinite(vp); mq = np.isfinite(vq); allv = np.concatenate([vp[mp], vq[mq]])
            if allv.size == 0: ax.axis("off"); continue
            rng = np.nanpercentile(allv, [1, 99])
            if rng[0] == rng[1]: rng = [float(np.nanmin(allv)), float(np.nanmax(allv)) + 1e-9]
            edges = np.linspace(rng[0], rng[1], 41)
            ax.hist(vp[mp], bins=edges, weights=apre[mp], density=True, alpha=0.5, color=PRE_C, label="PRE")
            ax.hist(vq[mq], bins=edges, weights=apost[mq], density=True, alpha=0.5, color=POST_C, label="POST")
            ax.set_title(f"{label} [{unit}]", fontsize=9); ax.legend(fontsize=7); ax.grid(alpha=0.3)
        for ax in axs[len(mets):]: ax.axis("off")
        fig.suptitle(f"Comparative wall histograms - {cat} (PRE vs POST, area-weighted, [1,99] bins)", fontsize=12, fontweight="bold")
        fig.tight_layout(rect=[0, 0, 1, 0.96])
        base = os.path.join(a.out, "hist_comparative_" + cat.replace(" ", "").replace("/", ""))
        fig.savefig(base + ".png", dpi=140, bbox_inches="tight", facecolor="white")
        fig.savefig(base + ".pdf", bbox_inches="tight", facecolor="white")
        fig.savefig(base + ".tiff", dpi=600, bbox_inches="tight", facecolor="white", pil_kwargs={"compression": "tiff_lzw"})
        plt.close(fig); print("OK ->", base, "(.png / .pdf / .tiff 600dpi LZW)")
    print("HOTOVO - 4 komparativni panely ->", a.out)
if __name__ == "__main__": main()
