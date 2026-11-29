#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""aorta_figure_ranges.py - sdilene colorbar rozsahy pro HEAD-TO-HEAD figury PRE vs POST.
WALL metriky z stats CSV (= Table 01), sloučeno oba case+zony. VOLUME/okamzita pole z case.foam.
Vystup: vmin/vmax v kinematickych jedn. (ParaView case.foam) i Pa (paper) + basis + symetrie."""
import argparse, csv, os, numpy as np
RHO = 1060.0
WALL = [("TAWSS",RHO,"Pa"),("wallShearStress",RHO,"Pa"),("transWSS",RHO,"Pa"),
    ("OSI",1,"-"),("RRT",1/RHO,"Pa^-1"),("ECAP",1/RHO,"Pa^-1"),("CFI",1,"-"),
    ("WSSangle_deg",1,"deg"),("DCI",1,"-"),("HFR",1,"-"),("TSVI",1,"1/s"),("HI_DCI_POD",1,"-"),
    ("POD_E1_localST",1,"-"),("POD_reff_localST",1,"-"),("POD_entropy_localST",1,"-"),
    ("POD_m1_mag",RHO,"Pa"),("POD_m2_mag",RHO,"Pa"),("POD_m3_mag",RHO,"Pa"),("POD_m4_mag",RHO,"Pa"),("POD_m5_mag",RHO,"Pa")]
VOL = [("U",1,"m/s",False),("p",RHO,"Pa",True),("vorticity",1,"1/s",False),("Q",1,"1/s^2",True),
    ("Lambda2",1,"1/s^2",True),("enstrophy",1,"1/s^2",False),("k",1,"m^2/s^2",False),
    ("omega",1,"1/s",False),("nut",1,"m^2/s",False)]
def wq(v,w,q):
    v=np.asarray(v,float); w=np.asarray(w,float); ok=np.isfinite(v)&np.isfinite(w)&(w>0); v,w=v[ok],w[ok]
    if v.size==0: return np.nan
    i=np.argsort(v); v,w=v[i],w[i]; c=np.cumsum(w)-0.5*w; c/=w.sum(); return float(np.interp(q,c,v))
def wall_agg(csvs):
    agg={}
    for fn in csvs:
        with open(fn) as f:
            for r in csv.DictReader(f):
                a=agg.setdefault(r["metric"],{"min":[],"max":[],"P5":[],"P95":[]})
                for k in ("min","max","P5","P95"):
                    try: a[k].append(float(r[k]))
                    except Exception: pass
    return agg
def read_foam(foam,t,fields):
    import pyvista as pv
    r=pv.OpenFOAMReader(foam); tv=list(r.time_values)
    tt=min(tv,key=lambda x:abs(x-t)) if tv else None
    if tt is not None: r.set_active_time_value(tt)
    d=r.read()
    def find(mb,name):
        if isinstance(mb,pv.MultiBlock):
            for i in range(mb.n_blocks):
                if mb.get_block_name(i)==name and mb[i] is not None: return mb[i]
            for i in range(mb.n_blocks):
                x=find(mb[i],name)
                if x is not None: return x
        return None
    iv=find(d,"internalMesh"); iv=iv.compute_cell_sizes(length=False,area=False,volume=True)
    vol=np.asarray(iv.cell_data["Volume"],float); out={}
    for f in fields:
        a=None
        if f in iv.cell_data: a=np.asarray(iv.cell_data[f])
        elif f in iv.point_data: a=np.asarray(iv.point_data_to_cell_data().cell_data[f])
        if a is None: out[f]=None; continue
        v=np.linalg.norm(a,axis=1) if a.ndim>1 else a; out[f]=(v,vol)
    return out,tt
def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--pre-csv",required=True); ap.add_argument("--post-csv",required=True)
    ap.add_argument("--pre-foam",default=None); ap.add_argument("--post-foam",default=None)
    ap.add_argument("--time",type=float,default=1.3); ap.add_argument("--out",required=True)
    a=ap.parse_args(); rows=[]
    agg=wall_agg([a.pre_csv,a.post_csv])
    for name,fac,unit in WALL:
        if name not in agg or not agg[name]["P5"]: continue
        g=agg[name]; vmin=min(g["P5"]); vmax=max(g["P95"]); fmin=min(g["min"]); fmax=max(g["max"])
        rows.append((name,"wall(VTP)",unit,"P5-P95",round(vmin,6),round(vmax,6),
                     round(vmin*fac,6),round(vmax*fac,6),"no",f"full[min,max]=[{fmin:.4g},{fmax:.4g}] kin"))
    tinfo=" | volume PRESKOCEN"
    if a.pre_foam and a.post_foam:
        fields=[v[0] for v in VOL]; pre,tt1=read_foam(a.pre_foam,a.time,fields); post,tt2=read_foam(a.post_foam,a.time,fields)
        tinfo=f" | volume @ t~{tt1}"
        for name,fac,unit,signed in VOL:
            parts=[x for x in (pre.get(name),post.get(name)) if x is not None]
            if not parts: continue
            vv=np.concatenate([p[0] for p in parts]); ww=np.concatenate([p[1] for p in parts])
            lo=wq(vv,ww,0.01); hi=wq(vv,ww,0.99)
            if signed: m=max(abs(lo),abs(hi)); lo,hi=-m,m
            rows.append((name,"volume(foam)",unit,"P1-P99",round(lo,6),round(hi,6),
                         round(lo*fac,6),round(hi*fac,6),"yes" if signed else "no","symetricky kolem 0" if signed else ""))
    with open(a.out,"w",newline="") as f:
        w=csv.writer(f); w.writerow(["field","scope","unit_paper","basis","vmin_paraview_kin","vmax_paraview_kin","vmin_paper_Pa","vmax_paper_Pa","symmetric","note"])
        for r in rows: w.writerow(r)
    print("HOTOVO ->",a.out,"| radku:",len(rows),tinfo)
    print("  wall:",sum(1 for r in rows if r[1].startswith("wall")),"| volume:",sum(1 for r in rows if r[1].startswith("volume")))
if __name__=="__main__": main()
