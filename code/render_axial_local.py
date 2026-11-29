#!/usr/bin/env python3
"""Axial ROI figures (hero + supplement + dispersion) from local axial_profile.csv (PRE, POST).
SAME-patient paired comparison (pre-op native vs post stent-graft).
Run (from dir with axial_PRE/ and axial_POST/):  python3 render_axial_local.py [PRE_csv] [POST_csv]
"""
import csv, sys, os, shutil
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from PIL import Image

IN_PRE  = sys.argv[1] if len(sys.argv) > 1 else "axial_PRE/axial_profile.csv"
IN_POST = sys.argv[2] if len(sys.argv) > 2 else "axial_POST/axial_profile.csv"
OUTDIR  = "/mnt/d/TAA_CFD/cases/Paper_TAA_CFD/06_ROI_analysis"
ROI = 30.0; XLIM = 130.0
os.makedirs(OUTDIR, exist_ok=True)
PRE_C, POST_C = "#C55A11", "#1F6FB2"

def load(fn):
    d = {}
    for r in csv.DictReader(open(fn)):
        if r["mean"] == "": continue
        d.setdefault(r["metric"], []).append((float(r["z_mm"]), float(r["mean"]), float(r["p25"]), float(r["p50"]), float(r["p75"])))
    return {k: np.array(sorted(v)) for k, v in d.items()}
PRE, POST = load(IN_PRE), load(IN_POST)

def save(fig, base):
    for e, kw in [("png", dict(dpi=300)), ("pdf", {}), ("tiff", dict(dpi=600, pil_kwargs={"compression":"tiff_lzw"}))]:
        fig.savefig(f"{base}.{e}", **kw)
    plt.close(fig)
    im = Image.open(f"{base}.tiff").convert("RGBA"); bg = Image.new("RGB", im.size, (255,255,255))
    bg.paste(im, mask=im.split()[3]); bg.save(f"{base}.tiff", dpi=(600,600), compression="tiff_lzw")

def band(ax, key, logy):
    for cn, D, c in [("PRE (native, pre-op)", PRE, PRE_C), ("POST (stent-graft)", POST, POST_C)]:
        a = D[key]; s = np.abs(a[:,0]) <= XLIM
        ax.fill_between(a[s,0], a[s,2], a[s,4], color=c, alpha=0.15, linewidth=0)
        ax.plot(a[s,0], a[s,1], color=c, lw=2.2, label=cn)
    ax.axvspan(-ROI, ROI, color="#000000", alpha=0.06, zorder=0); ax.axvline(0, color="#555", ls="--", lw=1.3)
    if logy: ax.set_yscale("log")
    ax.set_xlim(-XLIM, XLIM); ax.grid(True, color="#E8E8E8", lw=0.6); ax.set_axisbelow(True); ax.legend(fontsize=8, loc="best")

at = lambda a, z0: float(np.interp(z0, a[:,0], a[:,1]))
# --- junction gradient CSV ---
HERO = [("TAWSS","Pa"),("OSI","-"),("RRT","Pa^-1"),("ECAP","Pa^-1"),("transWSS","Pa"),("TSVI","m^-1"),("CFI","-"),("WSSangle_deg","deg"),("DCI","-"),("HFR","-")]
with open(f"{OUTDIR}/junction_gradient.csv","w",newline="") as gf:
    gw=csv.writer(gf); gw.writerow(["metric","unit","case","val_-30","val_+30","jump","grad_per_mm","ROI_mean"])
    for key,unit in HERO:
        for cn,D in [("PRE",PRE),("POST",POST)]:
            if key not in D: continue
            a=D[key]; vlo,vhi=at(a,-ROI),at(a,ROI); rm=float(np.mean(a[np.abs(a[:,0])<=ROI][:,1]))
            gw.writerow([key,unit,cn,f"{vlo:.6g}",f"{vhi:.6g}",f"{vhi-vlo:.6g}",f"{(vhi-vlo)/(2*ROI):.6g}",f"{rm:.6g}"])

# --- HERO ---
fig, ax = plt.subplots(2, 2, figsize=(12.5, 8.5))
fig.suptitle("Axial hemodynamic profile — same patient, pre-op (PRE) vs post stent-graft (POST)", fontsize=14, fontweight="bold", y=0.985)
for a,(key,disp,unit,logy) in zip(ax.ravel(), [("TAWSS","TAWSS","Pa",False),("OSI","OSI","–",False),("RRT","RRT","Pa⁻¹",True),("ECAP","ECAP","Pa⁻¹",True)]):
    band(a, key, logy); a.set_title(f"{disp}  [{unit}]", fontsize=12, fontweight="bold")
    a.set_xlabel("distance from transition [mm] (− thoracic/graft | + abdominal)", fontsize=9); a.set_ylabel(f"{disp} [{unit}]", fontsize=10)
save(fig, f"{OUTDIR}/Axial_profile_PRE_POST")

# --- SUPPLEMENT ---
fig, ax = plt.subplots(2, 3, figsize=(15.5, 8.6))
fig.suptitle("Supplement — axial profiles, same patient (PRE vs POST)", fontsize=14, fontweight="bold", y=0.985)
for a,(key,disp,unit,logy,ylim) in zip(ax.ravel(), [("transWSS","transWSS","Pa",True,None),("TSVI","TSVI","m⁻¹",True,(20,400)),("CFI","CFI","–",False,None),("WSSangle_deg","WSS angle","deg",False,None),("DCI","DCI","–",False,None),("HFR","HFR","–",False,None)]):
    band(a, key, logy)
    if ylim: a.set_ylim(*ylim)
    a.set_title(f"{disp}  [{unit}]", fontsize=12, fontweight="bold")
    a.set_xlabel("distance from transition [mm]", fontsize=8.5); a.set_ylabel(f"{disp} [{unit}]", fontsize=9.5)
save(fig, f"{OUTDIR}/Axial_profile_SUPPLEMENT_PRE_POST")

# --- DISPERSION ---
def disp(a):
    with np.errstate(divide='ignore',invalid='ignore'):
        return a[:,0], np.where(a[:,3]>0,(a[:,4]-a[:,2])/a[:,3],np.nan)
fig, ax = plt.subplots(2, 2, figsize=(12.5, 8.5))
fig.suptitle("Local flow homogeneity — relative dispersion (P75−P25)/median, same patient (PRE vs POST)", fontsize=13, fontweight="bold", y=0.985)
for a,(key,disp_n) in zip(ax.ravel(), [("TAWSS","TAWSS"),("OSI","OSI"),("RRT","RRT"),("ECAP","ECAP")]):
    for cn,D,c in [("PRE (native, pre-op)",PRE,PRE_C),("POST (stent-graft)",POST,POST_C)]:
        z,dv=disp(D[key]); s=np.abs(z)<=XLIM; a.plot(z[s],dv[s],color=c,lw=2.2,label=cn)
    a.axvspan(-ROI,ROI,color="#000000",alpha=0.06,zorder=0); a.axvline(0,color="#555",ls="--",lw=1.3)
    a.set_title(f"{disp_n} — relative dispersion [–]", fontsize=11.5, fontweight="bold")
    a.set_xlabel("distance from transition [mm]", fontsize=8.5); a.set_ylabel("(P75−P25)/median", fontsize=9.5)
    a.set_xlim(-XLIM,XLIM); a.set_ylim(bottom=0); a.grid(True,color="#E8E8E8",lw=0.6); a.set_axisbelow(True); a.legend(fontsize=8.5,loc="best")
save(fig, f"{OUTDIR}/Axial_dispersion_PRE_POST")

for src,dst in [(IN_PRE,"axial_profile_PRE.csv"),(IN_POST,"axial_profile_POST.csv")]:
    try: shutil.copy(src, f"{OUTDIR}/{dst}")
    except Exception as ex: print("copy warn:", ex)
print("HOTOVO ->", OUTDIR, "(hero + supplement + dispersion + junction_gradient.csv)")
