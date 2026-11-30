#!/bin/bash
# Build a 1-D column for a fluence sweep (threshold test, docs/VALIDATION.md §10 step 2).
#   make_threshold.sh <dir> <pulseEnergy J> [wavelength m] [pulse FWHM s] [absorptionCoeff 1/m] [reflectivity]
# Geometry, mesh and initial fields: cases/column1D_laser_TTM (receiver 0-8 um, gap, 71.4 nm Ti film at
# y = 20.0-20.0714 um in 32 cells of 2.23 nm, glass-side gas above; one 0.25 x 0.25 um column at the beam
# centre, so the fluence is the peak fluence to within 0.7 %).
# Physics and numerics: those of the mesh-study case (cases/fsLIFT_332mJ_Ti_meshStudy, released settings:
# first-principles-level coupling, Sommerfeld C_e, trapped-vapour pocket, no pressure clamp), with
#   - the pocket's maxRadius raised to 30 um: the pocket bins by distance from the y axis through the
#     origin, and the column sits at r = 25.5 um;
#   - the momentum-budget diagnostic off;
#   - the column's probes instead of the axis line;
#   - fields written in ASCII.
# Defaults of the optional arguments are those of the mesh-study case (343 nm, 214 fs, Ti at 343 nm).
# Run with run_threshold.sh; analyse with threshold_analyze.py.
set -e
D=$1; E=$2; WL=${3:-343e-9}; TP=${4:-214e-15}; AC=${5:-1.03469e8}; RF=${6:-0.42832}
ROOT=$(cd "$(dirname "$0")/../.." && pwd)
COL=$ROOT/cases/column1D_laser_TTM; MS=$ROOT/cases/fsLIFT_332mJ_Ti_meshStudy
rm -rf "${D:?}"; mkdir -p $D
cp -r $COL/0.orig $COL/constant $COL/system $D/
for f in controlDict fvSolution fvSchemes; do cp $MS/system/$f $D/system/; done
for f in thermophysicalProperties thermophysicalProperties.metal thermophysicalProperties.air transportProperties; do
  cp $MS/constant/$f $D/constant/; done
python3 - "$D" "$COL/system/controlDict" <<'PY'
import re, sys
D, colCD = sys.argv[1], sys.argv[2]
p = D + '/system/controlDict'; s = open(p).read()
col = open(colCD).read()
def block(text, name):   # text of "name { ... }" with balanced braces
    i = re.search(r'\n\s*' + name + r'\s*\{', text).start()
    j = text.index('{', i); n = 0
    for k in range(j, len(text)):
        n += {'{': 1, '}': -1}.get(text[k], 0)
        if n == 0: return text[i:k + 1]
    raise SystemExit('unbalanced ' + name)
s = s.replace(block(s, 'functions'), '\n' + block(col, 'functions').lstrip('\n'))
s, n = re.subn(r'(\n\s*maxRadius\s+)[0-9.eE+-]+;', r'\g<1>3e-5;   // threshold column at r = 25.5 um', s); assert n == 1
for k, v in [('startFrom', 'latestTime'), ('endTime', '2e-12'), ('maxDeltaT', '1e-14'), ('writeInterval', '1e-12'),
             ('writeFormat', 'ascii'), ('writeCompression', 'off')]:
    s, n = re.subn(r'\n' + k + r'\s+[^;]*;', '\n%-15s %s;' % (k, v), s); assert n == 1, k
open(p, 'w').write(s)
p = D + '/system/fvSolution'; s = open(p).read()
s, n = re.subn(r'(\n\s*momentumBudget\s+)true;', r'\1false;', s); assert n == 1
open(p, 'w').write(s)
PY
# Mesh: the film and short gas columns only, open at both ends. The model's gas is incompressible, so in 1-D a
# closed bottom (the column's receiver) holds the film in place, and every metre of gas column moves rigidly
# with the film and adds its mass. Here: gas 18.0-19.5002 um (80 cells graded to the film), 19.5002-20.0 um
# (224 uniform cells of 2.23 nm, room for 0.5 um of travel at the film's cell size), the film (32 cells),
# gas 20.0714-21.0714 um (120 cells graded away from the film). Moving gas: 3 um x 1.1614 kg/m3, about 1.1 %
# of the film's mass per area (71.4 nm x 4506 kg/m3).
python3 - "$D" <<'PY'
import re, sys
D = sys.argv[1]
d = 71.4e-3 / 32                       # film cell [um]
y = [18.0, 20.0 - 224 * d, 20.0, 20.0714, 21.0714]
def ring(yv): return '    (24.875 %.6f 4.875) (25.125 %.6f 4.875) (25.125 %.6f 5.125) (24.875 %.6f 5.125)' % ((yv,) * 4)
V = '\n'.join(ring(v) for v in y)
blocks = [(80, 1 / 29.02), (224, 1), (32, 1), (120, 9.30)]
B = '\n'.join('    hex (%d %d %d %d %d %d %d %d) (1 1 %d) simpleGrading (1 1 %.6g)' %
              (4*k, 4*k+3, 4*k+2, 4*k+1, 4*k+4, 4*k+7, 4*k+6, 4*k+5, n, g) for k, (n, g) in enumerate(blocks))
def side(a): return '(' + ' '.join('(%s)' % ' '.join(str(4*k + i) for i in a) for k in range(len(blocks))) + ')'
txt = f"""FoamFile {{ version 2.0; format ascii; class dictionary; object blockMeshDict; }}
// threshold column (tools/benchmarks/make_threshold.sh): no receiver, open at both ends
scale 1e-6;
vertices
(
{V}
);
blocks
(
{B}
);
edges ();
boundary
(
    left      {{ type symmetryPlane; faces {side((0, 3, 7, 4))}; }}
    right     {{ type symmetryPlane; faces {side((1, 5, 6, 2))}; }}
    front     {{ type symmetryPlane; faces {side((0, 4, 5, 1))}; }}
    back      {{ type symmetryPlane; faces {side((3, 2, 6, 7))}; }}
    substrate {{ type patch; faces ((0 3 2 1)); }}   // bottom: open (no receiver)
    donor     {{ type patch; faces (({4*len(blocks)} {4*len(blocks)+1} {4*len(blocks)+2} {4*len(blocks)+3})); }}
);
mergePatchPairs ();
"""
open(D + '/system/blockMeshDict', 'w').write(txt)
# bottom boundary conditions: the same as the open top (donor) in every field
import glob
def entry(s, name):
    m = re.search(r'\n(\s*)' + name + r'\s*\{', s)
    if not m: return None
    j = s.index('{', m.start()); n = 0
    for k in range(j, len(s)):
        n += {'{': 1, '}': -1}.get(s[k], 0)
        if n == 0: return s[m.start():k + 1]
for f in glob.glob(D + '/0.orig/*'):
    s = open(f).read()
    sub, don = entry(s, 'substrate'), entry(s, 'donor')
    if sub is None or don is None: continue
    s = s.replace(sub, don.replace('donor', 'substrate', 1))
    open(f, 'w').write(s)
PY
L=$D/constant/laserProperties
sed -i -E "s/^pulseEnergy .*/pulseEnergy              $E;/; s/^pulseWidth .*/pulseWidth               $TP;/; \
s/^absorptionCoeff .*/absorptionCoeff          $AC;/; s/^reflectivity .*/reflectivity        $RF;/; \
s/^wavelength .*/wavelength               $WL;/" $L
for k in pulseEnergy pulseWidth absorptionCoeff reflectivity wavelength; do grep -q "^$k .*" $L || { echo "no $k in laserProperties"; exit 3; }; done
touch $D/case.foam
echo "built $D: pulseEnergy $E J, wavelength $WL m, FWHM $TP s, absorption $AC 1/m, R $RF"
