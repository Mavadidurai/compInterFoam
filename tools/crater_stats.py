"""Crater dug by the jet into the liquid receiver (y < 8 um) of a run with the model's liquid receiver.

    xvfb-run -a pvpython tools/crater_stats.py <decomposed case> <out.csv> [t_min_ns]

The receiver is liquid titanium in the model (no solid phase), so a jet that lands on it digs a crater.
This measures the crater the same way as INVESTIGATION_LOG section 15 did for run A. Columns
(lengths in um, full-circle volumes in um^3, x 72 for the 5 deg wedge):
  t_ns            time [ns]
  depth_um        8 um minus the lowest cell centre with y < 8 um and alpha.metal < 0.5 (crater depth;
                  0 when no receiver cell has been emptied)
  r_crater_um     largest radius of an emptied receiver cell (alpha < 0.5, y < 8 um)
  V_void_um3      gas volume in the receiver, sum of (1 - alpha) V for y < 8 um
  rim_um          highest cell centre with alpha > 0.5, r > r_crater and y < 10 um, minus 8 um (raised rim;
                  while the crater is narrower than the jet, before about 21 ns on mesh C, this is the jet
                  itself; later, metal of the jet that has spread past r_crater counts)
  v_axis_ms       alpha-weighted speed towards the receiver of the metal with r < 0.5 um, 8 < y < 9 um
  p_max_MPa       largest p in the receiver within 1 um of its top
"""
import os, sys
import numpy as np
from paraview.simple import OpenFOAMReader, MergeBlocks, CellCenters, CellSize, servermanager
from vtk.util.numpy_support import vtk_to_numpy as v2n
case, out = sys.argv[1:3]
tmin = float(sys.argv[3]) if len(sys.argv) > 3 else 0.0
r = OpenFOAMReader(FileName=os.path.join(case, 'case.foam'))
r.MeshRegions = ['internalMesh']; r.CaseType = 'Decomposed Case'; r.CellArrays = ['alpha.metal', 'U', 'p']
r.UpdatePipelineInformation()
times = [t for t in r.TimestepValues if t * 1e9 >= tmin - 1e-6]
cc = CellCenters(Input=CellSize(Input=MergeBlocks(Input=r)))
rows = []
for t in times:
    cc.UpdatePipeline(t); d = servermanager.Fetch(cc)
    X = v2n(d.GetPoints().GetData()); P = d.GetPointData()
    a = v2n(P.GetArray('alpha.metal')); U = v2n(P.GetArray('U')); V = v2n(P.GetArray('Volume')); p = v2n(P.GetArray('p'))
    rr = np.hypot(X[:, 0], X[:, 2]); y = X[:, 1]
    rec = y < 8.0e-6
    em = rec & (a < 0.5)
    depth = 8.0 - y[em].min() * 1e6 if em.any() else 0.0
    rc = rr[em].max() if em.any() else 0.0
    rim_m = (a > 0.5) & (rr > rc) & (y > 8.0e-6) & (y < 10.0e-6)
    ax = (rr < 0.5e-6) & (y > 8.0e-6) & (y < 9.0e-6)
    w = a * V * ax
    rows.append((t * 1e9, depth, rc * 1e6, ((1 - a) * V)[rec].sum() * 72 * 1e18,
                 y[rim_m].max() * 1e6 - 8.0 if rim_m.any() else np.nan,
                 -(w * U[:, 1]).sum() / w.sum() if w.sum() > 0 else np.nan,
                 p[rec & (y > 7.0e-6)].max() * 1e-6))
    print('%.3f ns depth %.3f r %.3f V_void %.4f rim %.3f v_axis %.0f p_max %.0f MPa' % rows[-1], flush=True)
np.savetxt(out, np.array(rows), delimiter=',', comments='', fmt='%.6g',
           header='t_ns,depth_um,r_crater_um,V_void_um3,rim_um,v_axis_ms,p_max_MPa')
