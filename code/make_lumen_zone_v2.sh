#!/usr/bin/env bash
# ============================================================================
#  TAA — cellZone "lumen" (v2)
#  OPRAVA v1: lumen.stl je OTEVRENA trubka -> inside/outside nelze urcit (vybralo 921 bunek).
#             Nejdriv slouci lumen.stl + inlet.stl + outlet_*.stl do UZAVRENEHO povrchu.
#
#  Pouziti:  bash make_lumen_zone_v2.sh <case_dir>
# ============================================================================
set -eo pipefail
CASE="${1:?zadej cestu k case}"
cd "$CASE"
TS=constant/triSurface
[ -f $TS/lumen.stl ] || { echo "!! chybi $TS/lumen.stl"; exit 1; }

echo "== 1) slucuji STL do uzavreneho povrchu"
python3 - <<'PY'
import glob, pyvista as pv, numpy as np
parts = ["constant/triSurface/lumen.stl"] + sorted(
    glob.glob("constant/triSurface/inlet.stl") + glob.glob("constant/triSurface/outlet_*.stl"))
print("   dily:", [p.split('/')[-1] for p in parts])
m = pv.read(parts[0]).triangulate()
for p in parts[1:]:
    m = m.merge(pv.read(p).triangulate())
m = m.clean(tolerance=1e-6).triangulate()
print("   sloucено: %d trojuhelniku, plocha %.1f cm2, objem %.1f mL" % (
      m.n_cells, m.area*1e4, abs(m.volume)*1e6))
op = m.n_open_edges if hasattr(m, "n_open_edges") else -1
print("   otevrenych hran:", op, "(0 = uzavreny povrch)")
m.save("constant/triSurface/lumen_closed.stl")
print("   -> constant/triSurface/lumen_closed.stl")
PY

echo "== 2) bounding box -> outsidePoint"
read -r X Y Z <<< "$(python3 - <<'PY'
import pyvista as pv
r = pv.OpenFOAMReader("case.foam"); r.set_active_time_value(r.time_values[-1])
b = r.read()
m = [b[i] for i in range(b.n_blocks) if b.get_block_name(i)=="internalMesh"][0]
bb = m.bounds
print(bb[0]+0.003, bb[2]+0.003, bb[4]+0.003)
PY
)"
echo "   outsidePoint = ($X $Y $Z)"

echo "== 3) topoSetDict"
cat > system/topoSetDict <<TSD
FoamFile { version 2.0; format ascii; class dictionary; object topoSetDict; }
actions
(
    {
        name    lumenCells;  type cellSet;  action new;
        source  surfaceToCell;
        file            "constant/triSurface/lumen_closed.stl";
        outsidePoints   (($X $Y $Z));
        includeCut      true;
        includeInside   true;
        includeOutside  false;
        nearDistance    -1;
        curvature       -100;
        useSurfaceOrientation false;
    }
    {
        name    lumen;  type cellZoneSet;  action new;
        source  setToCellZone;
        set     lumenCells;
    }
);
TSD

echo "== 4) topoSet"
topoSet 2>&1 | grep -E "cellSet|cellZoneSet|now size|Marked|End"

echo
echo "== KONTROLA"
echo "   Ocekavane: PRE ~2-4 mil. bunek, POST ~1-2 mil."
echo "   Kdyz vyjde par set/tisic -> outsidePoint nebo STL je spatne."
strings constant/polyMesh/cellZones | grep "names" | head -1
