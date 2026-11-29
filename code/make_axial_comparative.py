#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Komparativni axialni profil wall metrik PRE vs POST (median + P25-P75 pas).
Cte dva axial_profile.csv (z aorta_axial_profile.py), zarovnano na dz=0 (thoracic/abdominal prechod).
Run: python3 make_axial_comparative.py <PRE_axial.csv> <POST_axial.csv> <OUTDIR>
"""
import sys, csv, os
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

PRE_C, POST_C = "#C55A11", "#1F6FB2"
# metrika -> (popisek, jednotka, log_y)
PANELS = [("TAWSS","TAWSS","Pa",True), ("OSI","OSI","–",False),
          ("RRT","RRT","Pa⁻¹",True), ("ECAP","ECAP","Pa⁻¹",True),
          ("transWSS","transWSS","Pa",True), ("TSVI","TSVI","1/s",True)]

def load(path):
    d = {}
    for r in csv.DictReader(open(path)):
        d.setdefault(r["metric"], []).append((float(r["z_mm"]), float(r["p25"]), float(r["p50"]), float(r["p75"])))
    for k in d: d[k] = np.array(sorted(d[k]))
    return d

def main():
    pre = load(sys.argv[1]); post = load(sys.argv[2]); out = sys.argv[3]; os.makedirs(out, exist_ok=True)
    fig, axs = plt.subplots(2, 3, figsize=(15, 8)); axs = axs.ravel()
    for ax, (key, lab, unit, logy) in zip(axs, PANELS):
        for D, c, nm in [(pre, PRE_C, "PRE (native)"), (post, POST_C, "POST (stent-graft)")]:
            if key not in D: continue
            a = D[key]; z, p25, p50, p75 = a[:,0], a[:,1], a[:,2], a[:,3]
            ax.plot(z, p50, color=c, lw=2, label=nm, zorder=3)
            ax.fill_between(z, p25, p75, color=c, alpha=0.16, lw=0, zorder=1)
        ax.axvline(0, color="#444", ls="--", lw=1, alpha=0.7)  # thoracic/abdominal prechod
        if logy: ax.set_yscale("log")
        ax.set_title(f"{lab} [{unit}]", fontsize=12, fontweight="bold")
        ax.set_xlabel("distance from thoracic/abdominal transition  [mm]", fontsize=9)
        ax.grid(True, alpha=0.3); ax.legend(fontsize=8, loc="best")
        ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
        ax.text(0.02, 0.96, "← thoracic   abdominal →", transform=ax.transAxes, fontsize=7.5, color="#888", va="top")
    fig.suptitle("Axial hemodynamic profiles — PRE (native) vs POST (stent-graft)   ·   median + P25–P75, area-weighted, dz=0 at transition",
                 fontsize=13, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.97])
    base = os.path.join(out, "axial_profile_comparative")
    for ext, dpi, kw in [("png", 200, {}), ("pdf", None, {}), ("tiff", 600, {"pil_kwargs": {"compression": "tiff_lzw"}})]:
        fig.savefig(base + "." + ext, dpi=(dpi or 200), bbox_inches="tight", facecolor="white", **kw)
    plt.close(); print("HOTOVO ->", base + ".{png,pdf,tiff}")

if __name__ == "__main__":
    main()
