#!/usr/bin/env python3
# make_waveforms_panel.py v3 - handles both case formats
import sys, csv
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

CSV=sys.argv[1]; OUT=sys.argv[2]; LABEL=sys.argv[3] if len(sys.argv)>3 else "PRE"
CASE=sys.argv[4] if len(sys.argv)>4 else "case_02"
rows=list(csv.DictReader(open(CSV)))
hdr=rows[0].keys()
def col(name):
    return np.array([float(r[name]) if r.get(name,"") not in ("","nan",None) else np.nan for r in rows])
t=col("t")

if "Q_inlet" in hdr:
    INLET="Q_inlet"
    OUTS=[(c, c.replace("Q_outlet_","").upper()) for c in hdr if c.startswith("Q_outlet_")]
else:
    INLET="Q_in_mLs"
    OUTS=[(c, c.replace("Q_o","outlet ").replace("_mLs","")) for c in hdr if c.startswith("Q_o")]

has_peak="Upeak_thor" in hdr

fig,axs=plt.subplots(2,3,figsize=(18,9))
fig.suptitle(f"TAA aorta {LABEL} ({CASE}) \u2014 hemodynamic waveforms (t = {t[0]:.2f}\u2013{t[-1]:.1f} s)",
             fontsize=15,fontweight="bold")

ax=axs[0,0]
ax.plot(t,np.abs(col(INLET)),"k-",lw=2.2,label="inlet (|inflow|)")
cols=plt.cm.tab10(np.linspace(0,1,max(len(OUTS),2)))
sumo=np.zeros_like(t)
for (c,lab),cc in zip(OUTS,cols):
    q=col(c); sumo=sumo+np.nan_to_num(q); ax.plot(t,q,lw=1.5,color=cc,label=lab)
ax.plot(t,sumo,"--",color="grey",lw=1.5,label="\u03a3 outlets")
ax.set_title("(A) Flow rate Q \u2014 inlet vs outlets",fontweight="bold")
ax.set_xlabel("time [s]"); ax.set_ylabel("Q [mL/s]"); ax.legend(fontsize=8,ncol=2); ax.grid(alpha=0.3)

ax=axs[0,1]
ax.plot(t,col("pPa_all"),"k-",lw=2.2,label="overall")
ax.plot(t,col("pPa_thor"),color="#c0392b",lw=1.8,label="thoracic")
ax.plot(t,col("pPa_abd"),color="#2471a3",lw=1.8,label="abdominal")
pk=np.nanmax(col("pPa_all"))
ax.text(0.02,0.95,f"systolic peak \u2248 {pk:.0f} Pa ({pk/133.32:.0f} mmHg)",
        transform=ax.transAxes,fontsize=9,color="#555",va="top")
ax.set_title("(B) Pressure p(t) \u2014 absolute",fontweight="bold")
ax.set_xlabel("time [s]"); ax.set_ylabel("p [Pa]"); ax.legend(fontsize=9); ax.grid(alpha=0.3)

ax=axs[0,2]
ax.plot(t,col("U_all"),"k-",lw=2.2,label="overall (mean)")
ax.plot(t,col("U_thor"),color="#c0392b",lw=1.6,label="thoracic (mean)")
ax.plot(t,col("U_abd"),color="#2471a3",lw=1.6,label="abdominal (mean)")
if has_peak:
    ax.plot(t,col("Upeak_thor"),color="#c0392b",lw=1.4,ls="--",label="thoracic (peak P95)")
    ax.plot(t,col("Upeak_abd"),color="#2471a3",lw=1.4,ls="--",label="abdominal (peak P95)")
ax.set_title("(C) Velocity |U|(t) \u2014 mean"+(" + peak" if has_peak else ""),fontweight="bold")
ax.set_xlabel("time [s]"); ax.set_ylabel("|U| [m/s]"); ax.legend(fontsize=7); ax.grid(alpha=0.3)

ax=axs[1,0]
ax.plot(t,col("WSS_all"),"k-",lw=2.2,label="overall")
ax.plot(t,col("WSS_thor"),color="#c0392b",lw=1.6,label="thoracic")
ax.plot(t,col("WSS_abd"),color="#2471a3",lw=1.6,label="abdominal")
ax.legend(fontsize=8)
ax.set_title("(D) Wall shear stress (wall-avg) [Pa]",fontweight="bold")
ax.set_xlabel("time [s]"); ax.set_ylabel("WSS [Pa]"); ax.grid(alpha=0.3)

ax=axs[1,1]
dp=col("pPa_thor")-col("pPa_abd")
ax.fill_between(t,dp,0,where=(dp>=0),color="#c0392b",alpha=0.25,interpolate=True,label="thoracic leads")
ax.fill_between(t,dp,0,where=(dp<0),color="#2471a3",alpha=0.25,interpolate=True,label="abdominal leads")
ax.plot(t,dp,color="#16a085",lw=2.2); ax.axhline(0,color="k",lw=0.8)
t_sys=t[np.nanargmax(col("pPa_all"))]
ax.axvline(t_sys,color="grey",ls=":",lw=1)
ax.text(t_sys,np.nanmax(dp)*0.88," systole",fontsize=8,color="grey")
ax.text(0.02,0.04,f"\u0394p range: {np.nanmin(dp):.1f}..{np.nanmax(dp):.1f} Pa  (viscous drop; sign flip = wave phase shift)",
        transform=ax.transAxes,fontsize=8,color="#555",va="bottom")
ax.set_title("(E) Pressure gradient (thoracic \u2212 abdominal) & wave propagation",fontweight="bold")
ax.set_xlabel("time [s]"); ax.set_ylabel("\u0394p [Pa]"); ax.legend(fontsize=8,loc="upper right"); ax.grid(alpha=0.3)

ax=axs[1,2]
qin=np.abs(col(INLET))
ax.plot(t,qin,"k-",lw=2.2,label="|inlet|")
ax.plot(t,sumo,"--",color="orange",lw=1.8,label="\u03a3 outlets")
err=np.nanmean(np.abs(qin-sumo)/np.where(qin!=0,qin,np.nan))*100
ax.text(0.02,0.95,f"mean rel. err: {err:.1f}%",transform=ax.transAxes,fontsize=9,color="#555",va="top")
ax.set_title("(F) Mass conservation (|inlet| vs \u03a3 outlets)",fontweight="bold")
ax.set_xlabel("time [s]"); ax.set_ylabel("|Q| [mL/s]"); ax.legend(fontsize=9); ax.grid(alpha=0.3)

fig.tight_layout(rect=[0,0,1,0.96])
import os as _os
_b=_os.path.splitext(OUT)[0]
fig.savefig(_b+".png",dpi=140,bbox_inches="tight",facecolor="white")
fig.savefig(_b+".pdf",bbox_inches="tight",facecolor="white")
fig.savefig(_b+".tiff",dpi=600,bbox_inches="tight",facecolor="white",pil_kwargs={"compression":"tiff_lzw"})
print(_b+" .png/.pdf/.tiff600")
print("OK ->",OUT)
