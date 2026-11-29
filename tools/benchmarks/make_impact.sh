#!/bin/bash
# Build an axisymmetric droplet-impact case: a liquid titanium drop hits a rigid wall at 300 K.
# Settings are those of the mesh-study case (cases/fsLIFT_332mJ_Ti_meshStudy) with the laser, phase change,
# recoil, vapour pocket, gravity and breakup diagnostics switched off, as in make_drop.sh. Only the flow
# remains: inertia, viscosity, surface tension and the wall contact angle.
#   make_impact.sh <dir> <dr nm> <dy nm> <contact angle deg> [v0 m/s] [D um] [domain radius um]
# Drop: diameter D (default 0.22 um, the jet diameter of the LIFT runs), speed v0 towards the wall
# (default 495 m/s, the tip speed at impact in the rigid-receiver run), centre 0.2 um above the wall.
# Domain: r = 0..0.6 um (default), y = 0..0.5 um, cells dr x dy. On cells as coarse as the LIFT meshes the
# drop is smeared over the first cell layer and reaches r = 0.6 um, so use a radius of 2 um there.
# The wall (patch substrate, y = 0) is no-slip at 300 K; its contact angle is set with
# constantAlphaContactAngle (measured through the metal). Top (donor) and side (right) are open to 1e5 Pa,
# as in the mesh-study case.
# Run with run_impact.sh: to 2 ns written every 0.05 ns, then to 6 ns written every 0.2 ns; analyse with
# impact_analyze.py.
set -e
D=$1; DR=$2; DY=$3; TH=$4; V0=${5:-495}; DD=${6:-0.22}; LR=${7:-0.6}
SRC=$(cd "$(dirname "$0")/../../cases/fsLIFT_332mJ_Ti_meshStudy" && pwd)
LY=0.5; YC=0.2
rm -rf "${D:?}"; mkdir -p $D/system
cp -r $SRC/0.orig $SRC/constant $D/; rm -rf $D/constant/polyMesh
for f in controlDict fvSchemes fvSolution decomposeParDict; do cp $SRC/system/$f $D/system/; done
python3 - "$D" "$LR" "$LY" "$DR" "$DY" <<'PY'
import sys, math
D, LR, LY, dr, dy = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5])
NR = max(1, round(LR*1000/dr)); NY = max(1, round(LY*1000/dy))
LR = NR*dr/1000; LY = NY*dy/1000          # whole cells
th = math.radians(2.5); x = LR*math.cos(th); z = LR*math.sin(th)
V = f"""FoamFile {{ version 2.0; format ascii; class dictionary; object blockMeshDict; }}
scale 1e-6;
vertices
(
    (0 0 0)     ({x} 0 {z})     ({x} 0 {-z})
    (0 {LY} 0)  ({x} {LY} {z})  ({x} {LY} {-z})
);
blocks ( hex (0 1 2 0 3 4 5 3) ({NR} 1 {NY}) simpleGrading (1 1 1) );
edges ();
boundary
(
    front     {{ type wedge; faces ((0 3 4 1)); }}
    back      {{ type wedge; faces ((0 2 5 3)); }}
    right     {{ type patch; faces ((1 4 5 2)); }}
    axis      {{ type empty; faces ((0 3 3 0)); }}
    substrate {{ type wall;  faces ((0 1 2 0)); }}
    donor     {{ type patch; faces ((3 5 4 3)); }}
);
"""
open(D+'/system/blockMeshDict', 'w').write(V)
open(D+'/cells.txt', 'w').write(f"{NR} {NY} {LR} {LY}\n")
PY
cd $D
printf 'FoamFile { version 2.0; format ascii; class dictionary; location "constant"; object fvOptions; }\n// impact benchmark: substrate constraints removed (no receiver zone in this mesh)\n' > constant/fvOptions
sed -i 's/^value .*/value           (0 0 0);   \/\/ benchmark: no gravity/' constant/g
sed -i 's/^pulseEnergy .*/pulseEnergy              1e-30;   \/\/ benchmark: laser off/' constant/laserProperties
sed -i -E 's/^(\s*tEnd\s*)\(5e-8\);.*/\1(1e-30);   \/\/ benchmark: phase change off/' system/controlDict
sed -i -E 's/^(\s*momentumAccommodationCoeff\s*)[0-9.]+;.*/\1 0;   \/\/ benchmark: recoil off/' system/controlDict
sed -i -E 's/^(\s*enable(PhaseExplosion|PlasmaModel|DropletBreakup)\s*)true;/\1false;/' system/controlDict
sed -i -E '/confinedVapourPocket/,/\}/ s/^(\s*enabled\s+)true;/\1false;   \/\/ benchmark: vapour pocket off/' system/controlDict
sed -i -E 's/^(\s*momentumBudget\s+)true;/\1false;/' system/fvSolution
DTMAX=$(python3 -c "print('%.3g' % min(2.5e-12, 0.25*min($DR,$DY)*1e-9/$V0))")
sed -i -E "s/^startFrom .*/startFrom       latestTime;/; s/^endTime .*/endTime         2e-9;/; s/^maxDeltaT .*/maxDeltaT       $DTMAX;/; s/^writeInterval .*/writeInterval   5e-11;/; s/^writeCompression .*/writeCompression on;/" system/controlDict
# wall: contact angle on alpha.metal (the gradient of the volume fraction is set from theta0)
python3 - 0.orig/alpha.metal "$TH" <<'PY'
import re, sys
p, th = sys.argv[1], sys.argv[2]
s = open(p).read()
new = f"substrate\n    {{\n        type            constantAlphaContactAngle;\n        theta0          {th};\n        limit           gradient;\n        value           uniform 0;\n    }}"
s2, n = re.subn(r"substrate\s*\{[^}]*\}", new, s, count=1)
assert n == 1, "no substrate entry in alpha.metal"
open(p, 'w').write(s2)
PY
grep -q "^stopAt" system/controlDict || { echo "no stopAt line in controlDict"; exit 3; }
source /usr/lib/openfoam/openfoam2406/etc/bashrc >/dev/null 2>&1 || true
blockMesh > log.blockMesh 2>&1
rm -rf 0 && cp -r 0.orig 0
# initial drop: sphere of diameter DD centred at y = YC on the axis. alpha.metal is the exact volume
# fraction of each cell inside the sphere (40 x 40 sub-samples per cell, weighted by r for the wedge), so the
# metal volume is that of the sphere on any mesh. Every cell with alpha > 0.01 moves at -v0 along y, so all
# the metal starts at v0; the gas starts at rest.
python3 - "$DD" "$YC" "$V0" <<'PY'
import re, sys
import numpy as np
DD, YC, v0 = float(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3])
NR, NY, LR, LY = open('cells.txt').read().split(); NR, NY = int(NR), int(NY); LR, LY = float(LR), float(LY)
dr, dy, R, yc = LR/NR, LY/NY, DD/2, YC
n = 40; f = (np.arange(n) + 0.5)/n
a = np.zeros((NY, NR))
for j in range(NY):
    y0 = j*dy
    if y0 > yc + R or y0 + dy < yc - R: continue
    for i in range(NR):
        r0 = i*dr
        if r0 > R: break
        rr = r0 + f*dr; yy = y0 + f*dy
        Rg, Yg = np.meshgrid(rr, yy)
        inside = (Rg**2 + (Yg - yc)**2) <= R*R
        a[j, i] = (inside*Rg).sum()/Rg.sum()
A = a.ravel()                      # blockMesh order: r fastest, then y
V = (A*np.tile((np.arange(NR) + 0.5)*dr*dr, NY)*dy).sum()*2*np.pi   # full circle, um^3
print("drop volume on the mesh %.6g um^3, sphere %.6g um^3 (%+.3f %%)" % (V, np.pi*DD**3/6, 100*(V/(np.pi*DD**3/6) - 1)))
def put(name, values, vector=False):
    p = '0/' + name; s = open(p).read()
    body = '\n'.join(('(0 %.6g 0)' % v) if vector else ('%.9g' % v) for v in values)
    kind = 'vector' if vector else 'scalar'
    new = 'internalField   nonuniform List<%s>\n%d\n(\n%s\n);' % (kind, len(values), body)
    s2, k = re.subn(r'internalField\s+uniform[^;]*;', lambda m: new, s, count=1)
    assert k == 1, p
    open(p, 'w').write(s2)
put('alpha.metal', A); put('alpha.air', 1 - A); put('U', np.where(A > 0.01, -v0, 0.0), vector=True)
PY
touch case.foam
echo "built $D: $(cat cells.txt | awk '{print $1" x "$2" cells, r 0-"$3" um, y 0-"$4" um"}'), dr=$DR nm, dy=$DY nm, theta=$TH deg, v0=$V0 m/s, D=$DD um, maxDeltaT=$DTMAX s"
