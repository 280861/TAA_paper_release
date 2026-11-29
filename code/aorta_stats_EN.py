#!/usr/bin/env python
# aorta_stats_EN.py - ENG verze
import sys, os, csv, numpy as np, vtk
try: from vtkmodules.util.numpy_support import vtk_to_numpy
except Exception: from vtk.util.numpy_support import vtk_to_numpy
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

VTP=sys.argv[1]; OUT=sys.argv[2] if len(sys.argv)>2 else "out_stats"
LABEL=""; SPLIT=None; FLIP=False
args=sys.argv[3:]; i=0
while i < len(args):
    a=args[i]
    if a=="--flip": FLIP=True
    elif a=="--label": i+=1; LABEL=args[i]
    else:
        try: SPLIT=float(a)
        except: pass
    i+=1
PFX = (LABEL+"_") if LABEL else ""
TAG = f"{LABEL} \u2014 " if LABEL else ""
os.makedirs(OUT,exist_ok=True)

rd=vtk.vtkXMLPolyDataReader(); rd.SetFileName(VTP); rd.Update(); poly0=rd.GetOutput()
if poly0 is None or poly0.GetNumberOfPolys()==0:
    g=vtk.vtkDataSetSurfaceFilter(); g.SetInputData(poly0); g.Update(); poly0=g.GetOutput()
tf=vtk.vtkTriangleFilter(); tf.SetInputData(poly0); tf.Update(); poly=tf.GetOutput()
pts=vtk_to_numpy(poly.GetPoints().GetData())
polys=vtk_to_numpy(poly.GetPolys().GetData()).reshape(-1,4)[:,1:4]
tri=pts[polys]
area=0.5*np.linalg.norm(np.cross(tri[:,1]-tri[:,0],tri[:,2]-tri[:,0]),axis=1)
cent=tri.mean(axis=1)
ext=pts.max(0)-pts.min(0); up=int(np.argmax(ext)); axn="XYZ"[up]
lo,hi=pts[:,up].min(),pts[:,up].max()
if SPLIT is None: SPLIT=0.5*(lo+hi)
print(f"long axis = {axn}, range {lo:.4f}..{hi:.4f}, split @ {SPLIT:.4f}  ({poly.GetNumberOfCells()} cells)")
upper = cent[:,up] >= SPLIT
thoracic = (~upper) if FLIP else upper
masks={"thoracic":thoracic,"abdominal":~thoracic}
for k,m in masks.items(): print(f"  {k}: {int(m.sum())} cells, area {area[m].sum():.4e}")

cd=poly.GetCellData(); pdd=poly.GetPointData()
def cell_vals(name):
    a=cd.GetArray(name)
    if a is not None:
        v=vtk_to_numpy(a); return np.linalg.norm(v,axis=1) if v.ndim>1 else v
    a=pdd.GetArray(name)
    if a is not None:
        v=vtk_to_numpy(a)
        if v.ndim>1: v=np.linalg.norm(v,axis=1)
        return v[polys].mean(axis=1)
    return None
names=[]
for da in (cd,pdd):
    for i in range(da.GetNumberOfArrays()):
        nm=da.GetArrayName(i)
        if nm and nm not in names and nm not in ("cellID","pointID","Region","Ids","Normals"): names.append(nm)
def wquant(v,w,qs):
    o=np.argsort(v); v=v[o]; w=w[o]; cw=np.cumsum(w)-0.5*w; cw/=w.sum(); return np.interp(qs,cw,v)
def wmean(v,w): return np.sum(v*w)/np.sum(w)
def wstd(v,w):
    mu=wmean(v,w); return np.sqrt(np.sum(w*(v-mu)**2)/np.sum(w))

rows=[]; dist={}
for nm in names:
    v=cell_vals(nm)
    if v is None or v.size!=area.size: continue
    fin=np.isfinite(v); dist[nm]={}
    for reg,m in masks.items():
        mm=m&fin
        if mm.sum()<5: continue
        vv=v[mm]; ww=area[mm]; p=wquant(vv,ww,[0.05,0.25,0.5,0.75,0.95])
        rows.append([nm,reg,vv.min(),vv.max(),wmean(vv,ww),wstd(vv,ww),p[0],p[1],p[2],p[3],p[4],p[3]-p[1]])
        dist[nm][reg]=(vv,ww,p)
with open(os.path.join(OUT,f"{PFX}stats_thoracic_vs_abdominal_EN.csv"),"w",newline="") as f:
    w=csv.writer(f); w.writerow(["metric","region","min","max","mean_w","SD_w","P5","P25","median","P75","P95","IQR"])
    for r in rows: w.writerow([r[0],r[1]]+["%.6g"%x for x in r[2:]])
print("CSV:",len(rows),"rows")

COL={"thoracic":"#c0392b","abdominal":"#2471a3"}

# --- U peak (volumetric, systole) loaded from volume_stats_EN.py output ---
# Wall U/nut are identically zero (no-slip) and misleading in a boxplot panel,
# so they are dropped here and replaced by the physiological volumetric U peak.
def load_U_peak():
    vcsv=os.path.join(OUT,f"{PFX}volumetrics_thoracic_vs_abdominal_EN.csv")
    if not os.path.exists(vcsv): return None
    peak={}
    with open(vcsv,newline="") as f:
        in_peak=False
        for r in csv.reader(f):
            if not r: continue
            if r[0]=="metric_peak": in_peak=True; continue
            if in_peak and r[0]=="velocity_U_peak":
                reg=r[1]; p95=float(r[2]); p99=float(r[3]); mx=float(r[4])
                peak[reg]=(p95,p99,mx)
    return peak if len(peak)==2 else None
U_peak=load_U_peak()

# drop wall U / nut (flat zero under no-slip) from the boxplot grid
DROP_WALL={"U","nut"}
mets=[nm for nm in names if nm in dist and len(dist[nm])==2 and nm not in DROP_WALL]
n_extra = 1 if U_peak is not None else 0
ncol=4; nrow=int(np.ceil((len(mets)+n_extra)/ncol))
fig,axs=plt.subplots(nrow,ncol,figsize=(4*ncol,3*nrow)); axs=np.atleast_1d(axs).ravel()
for ax,nm in zip(axs,mets):
    for i,reg in enumerate(("thoracic","abdominal")):
        vv,ww,p=dist[nm][reg]; x=i+1
        ax.add_patch(plt.Rectangle((x-0.28,p[1]),0.56,p[3]-p[1],facecolor=COL[reg],alpha=0.45,edgecolor=COL[reg],lw=1.5))
        ax.plot([x-0.28,x+0.28],[p[2],p[2]],color=COL[reg],lw=2)
        ax.plot([x,x],[p[0],p[1]],color=COL[reg],lw=1); ax.plot([x,x],[p[3],p[4]],color=COL[reg],lw=1)
        ax.plot([x-0.14,x+0.14],[p[0],p[0]],color=COL[reg],lw=1); ax.plot([x-0.14,x+0.14],[p[4],p[4]],color=COL[reg],lw=1)
    ax.set_xticks([1,2]); ax.set_xticklabels(["Thoracic","Abdominal"],fontsize=8); ax.set_title(nm,fontsize=9); ax.grid(axis="y",alpha=0.3)
# --- U peak panel (volumetric, systole frame) : P95 dot + P95->P99 bar ---
if U_peak is not None:
    ax=axs[len(mets)]
    for i,reg in enumerate(("thoracic","abdominal")):
        p95,p99,mx=U_peak[reg]; x=i+1
        ax.plot([x,x],[p95,p99],color=COL[reg],lw=3,solid_capstyle="round")
        ax.plot([x],[p95],marker="o",color=COL[reg],ms=7)
        ax.plot([x-0.12,x+0.12],[p99,p99],color=COL[reg],lw=1.5)
        ax.annotate(f"max {mx:.2g}",(x,p99),xytext=(0,6),textcoords="offset points",
                    ha="center",fontsize=6,color=COL[reg],alpha=0.8)
    ax.set_xlim(0.5,2.5); ax.set_xticks([1,2]); ax.set_xticklabels(["Thoracic","Abdominal"],fontsize=8)
    ax.set_title("U peak  [m/s]  (volumetric, systole)",fontsize=9); ax.grid(axis="y",alpha=0.3)
    ax.set_ylabel("|U|  P95 \u25cf  \u2014 P99",fontsize=7)
    used=len(mets)+1
else:
    used=len(mets)
for ax in axs[used:]: ax.axis("off")
_thz="stent-graft" if LABEL.upper()=="POST" else ("aneurysm" if LABEL.upper()=="PRE" else "thoracic")
fig.suptitle(f"{TAG}WSS metrics: Thoracic ({_thz}) vs Abdominal (native)  |  box=P25-P75, line=median, whiskers=P5-P95",fontsize=11)
fig.tight_layout(rect=[0,0,1,0.97])
_bpb=os.path.join(OUT,f"{PFX}boxplots_EN")
fig.savefig(_bpb+".png",dpi=130)
fig.savefig(_bpb+".pdf")
fig.savefig(_bpb+".tiff",dpi=600,pil_kwargs={"compression":"tiff_lzw"})
plt.close(fig); print(f"{PFX}boxplots_EN .png/.pdf/.tiff600")

for nm in mets:
    fig,ax=plt.subplots(figsize=(6,4))
    allv=np.concatenate([dist[nm][r][0] for r in ("thoracic","abdominal")]); rng=np.nanpercentile(allv,[1,99])
    for reg in ("thoracic","abdominal"):
        vv,ww,_=dist[nm][reg]; ax.hist(vv,bins=40,range=tuple(rng),weights=ww,density=True,alpha=0.5,color=COL[reg],label=reg.capitalize())
    ax.set_title(f"{TAG}{nm}"); ax.set_xlabel(nm); ax.set_ylabel("Area-weighted density"); ax.legend(); ax.grid(alpha=0.3)
    fig.tight_layout(); fig.savefig(os.path.join(OUT,f"{PFX}hist_{nm}_EN.png"),dpi=120); plt.close(fig)
print("DONE ->",OUT)
