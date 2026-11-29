#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Prepocet wall metrik z kinematickych jednotek na fyzikalni Pa.
Prida do VTP nova pole s priponou _Pa (nebo _Pa-1) se spravnym faktorem.
Puvodni kinematicka pole ZUSTAVAJI (kompatibilita s boxploty/tabulkami).

Faktory (rho = 1060 kg/m3), overeno z wss_battery.py:
  x1060 (napeti):        TAWSS, WSS_mag/wallShearStress, transWSS, POD_m1..m5_mag
  /1060 (1/napeti):      RRT, ECAP
  beze zmeny:            OSI, CFI, WSSangle, DCI, HFR, HI.DCI.POD, TSVI, POD E1/reff/entropy

Pouziti:
  python3 convert_wss_to_Pa.py wss_POST.vtp wss_PRE.vtp
  (vytvori wss_POST_Pa.vtp, wss_PRE_Pa.vtp)
"""
import sys, numpy as np, pyvista as pv

RHO = 1060.0

# klicova slova pro rozpoznani metrik (case-insensitive substring match)
MULT = ["tawss", "wallshearstress", "wss_mag", "wssmag", "transwss",
        "pod_m1", "pod_m2", "pod_m3", "pod_m4", "pod_m5"]   # x RHO
DIV  = ["rrt", "ecap"]                                       # / RHO
# vse ostatni (OSI, CFI, WSSangle, DCI, HFR, HI, TSVI, POD_E1/reff/entropy) = beze zmeny

def classify(name):
    n = name.lower()
    # pozor: "wssangle" nesmi spadnout pod "wss_mag"; osetreno tim ze angle neni v MULT
    for k in DIV:
        if k in n: return "div"
    for k in MULT:
        if k in n: return "mult"
    return "keep"

def convert_vtp(path):
    m = pv.read(path)
    print(f"\n═══ {path} ═══")
    changed = []
    # projdi point i cell data
    for store, label in [(m.point_data, "POINT"), (m.cell_data, "CELL")]:
        for name in list(store.keys()):
            cls = classify(name)
            if cls == "keep":
                continue
            a = np.asarray(store[name], dtype=float)
            if cls == "mult":
                newname = f"{name}_Pa"
                store[newname] = a * RHO
                changed.append(f"  [{label}] {name} x{RHO:.0f} -> {newname}")
            elif cls == "div":
                newname = f"{name}_Pa-1"
                store[newname] = a / RHO
                changed.append(f"  [{label}] {name} /{RHO:.0f} -> {newname}")
    if changed:
        print("\n".join(changed))
    else:
        print("  (zadna pole k prevodu - zkontroluj nazvy)")
    out = path.replace(".vtp", "_Pa.vtp")
    m.save(out)
    print(f"  ULOZENO: {out}")
    return out

if __name__ == "__main__":
    if len(sys.argv) < 2:
        print("Pouziti: python3 convert_wss_to_Pa.py soubor1.vtp [soubor2.vtp ...]")
        sys.exit(1)
    for f in sys.argv[1:]:
        convert_vtp(f)
    print("\nHOTOVO. Puvodni kinematicka pole zustala, pridana _Pa verze.")
