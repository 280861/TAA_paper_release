#!/usr/bin/env python
# -*- coding: utf-8 -*-
# render_wall_glossy.py - GLOSSY state na AKTIVNI zdroj + RenderView (ParaView, Windows GUI).
# Spust: Tools -> Python Shell -> Run Script. PBR lesk, log (WSS-rodina), FIXNI rozsah, PLYNULA mapa.
# Head-to-head: vyber PRE zdroj -> Run; vyber POST zdroj -> Run (stejny FIELD => identicke).
from paraview.simple import *
# ============================ CONFIG ============================
FIELD     = "TAWSS_Pa"
PRESET    = "Fast"       # standardni mapa; "" = nechat stavajici
ROUGHNESS = 0.4          # 0.4 = lesk / 0.5+ = matnejsi
RAYTRACE  = False        # True JEN na finalni export (jinak nejde ovladat!)
SPP       = 8
AUTO      = True   # True = pouzij prave obarvene pole (jedno tlacitko na POST i vsechny metriky)
RANGES = {
    "TAWSS_Pa": (0.145, 7.082, True), "wallShearStress_Pa": (0.055, 4.851, True),
    "transWSS_Pa": (0.0133, 0.740, True), "OSI": (0.006, 0.404, False),
    "RRT_Pa": (0.144, 21.55, True), "ECAP_Pa": (0.00103, 2.044, True),
    "CFI": (0.060, 0.729, False), "WSSangle_deg": (14.17, 67.15, False),
    "DCI": (0.169, 0.907, False), "HFR": (0.026, 0.245, False),
    "TSVI": (0.956, 373.7, True), "HI_DCI_POD": (1e-6, 0.0452, True),
    "POD_E1_localST": (0.692, 0.998, False), "POD_reff_localST": (1.013, 2.335, False),
    "POD_entropy_localST": (0.0034, 0.217, False),
    "POD_m1_mag_Pa": (0.085, 6.677, False), "POD_m2_mag_Pa": (0.329, 4.322, False),
    "POD_m3_mag_Pa": (0.027, 5.751, False), "POD_m4_mag_Pa": (0.039, 5.558, False),
    "POD_m5_mag_Pa": (0.017, 5.533, False),
    "POD_m1_mag": (8e-5, 0.0063, False), "POD_m2_mag": (0.00031, 0.00408, False), "POD_m3_mag": (2.5e-5, 0.00543, False), "POD_m4_mag": (3.6e-5, 0.00524, False), "POD_m5_mag": (1.6e-5, 0.00522, False),
}
# ===============================================================
def _set(o, **k):
    for a, v in k.items():
        try: setattr(o, a, v)
        except Exception: pass
src = GetActiveSource()
if src is None:
    print("!! Neni aktivni zdroj - klikni na wss_*_localST_Pa.vtp v Pipeline Browseru.")
else:
    view = GetActiveViewOrCreate("RenderView")
    disp = GetDisplayProperties(src, view); Show(src, view)
    if AUTO:
        try:
            _can = disp.ColorArrayName
            _nm = _can[1] if hasattr(_can, "__getitem__") and len(_can) > 1 else None
            if _nm: FIELD = _nm
        except Exception: pass
    _set(disp, Representation="Surface", Interpolation="PBR",
         Metallic=0.0, Roughness=ROUGHNESS, Ambient=0.10, Diffuse=0.90,
         InterpolateScalarsBeforeMapping=1)
    di = src.GetDataInformation(); assoc = "POINTS"
    try:
        if di.GetCellDataInformation().GetArrayInformation(FIELD) is not None: assoc = "CELLS"
    except Exception: pass
    ColorBy(disp, (assoc, FIELD))
    vmin, vmax, log = RANGES.get(FIELD, (None, None, False))
    lut = GetColorTransferFunction(FIELD)
    _set(lut, Discretize=0)
    if vmin is not None:
        lut.RescaleTransferFunction(vmin, vmax)
        if log and vmin > 0:
            _set(lut, UseLogScale=1)
            try: lut.MapControlPointsToLogSpace()
            except Exception: pass
        else:
            _set(lut, UseLogScale=0)
            try: lut.MapControlPointsToLinearSpace()
            except Exception: pass
    if PRESET:
        try: lut.ApplyPreset(PRESET, True)
        except Exception: pass
    disp.SetScalarBarVisibility(view, True)
    _set(view, Background=[1, 1, 1], UseColorPaletteForBackground=0, OrientationAxesVisibility=0)
    _set(view, UseSSAO=1, UseSSAODefaultPresets=1)
    _set(view, EnableRayTracing=1 if RAYTRACE else 0)
    if RAYTRACE:
        _set(view, BackEnd="OSPRay pathtracer", SamplesPerPixel=SPP, Denoise=1, Shadows=1)
    Render()
    print("OK glossy | %s (%s) | log=%s | [%s, %s] | rough=%s | preset=%s | raytrace=%s"
          % (FIELD, assoc, log, vmin, vmax, ROUGHNESS, PRESET, RAYTRACE))
