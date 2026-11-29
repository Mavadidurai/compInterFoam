"""Spreading of a drop on the wall, per written time, for a case built by make_impact.sh.

    xvfb-run -a pvpython tools/benchmarks/impact_analyze.py <case> <out.csv> [D_um] [v0_ms]

Lengths in um, full-circle volumes in um^3 (x 72 for the 5 deg wedge). The wall is y = 0.
  t_ns        time [ns];  t_star = t v0 / D is added from the contact time t0 (first write with metal in the
              first cell layer), t_star = (t - t0) v0 / D
  V_um3       metal volume, sum of alpha V
  r_cl_um     contact-line radius: outer edge of the outermost cell of the first cell layer with alpha > 0.5
  r_max_um    lamella radius: outer edge of the outermost cell anywhere with alpha > 0.5
  r_film_um   outer edge of the outermost column whose metal per area, h(r) = sum over the column of
              alpha dy, is above 2 nm; this sees a film thinner than half a cell, which alpha > 0.5 misses
  h0_nm       metal per area on the axis (the column next to the axis): the film thickness at the centre
  H_um        highest cell centre with alpha > 0.5 (drop height)
  amax_wall   largest alpha in the first cell layer
  amax_all    largest alpha anywhere (1 for a resolved drop; below 0.5 means alpha > 0.5 shows no metal at all)
  V_vis_um3   metal volume in cells with alpha > 0.5 (what a picture drawn at alpha = 0.5 shows)
  p_wall_MPa  largest pressure on the first cell layer minus 0.1 MPa (ambient)
  v_up_ms     largest upward speed of metal (alpha > 0.5): rebound
  Ek_fJ       kinetic energy of the metal, sum of 0.5 rho alpha |U|^2 V, in 1e-15 J
  v_cm_ms     speed of the metal's centre of mass towards the wall, -sum(alpha U_y V) / sum(alpha V)
"""
import os, sys
import numpy as np
from paraview.simple import OpenFOAMReader, MergeBlocks, CellCenters, CellSize, servermanager
from vtk.util.numpy_support import vtk_to_numpy as v2n
case, out = sys.argv[1:3]
DD = float(sys.argv[3]) if len(sys.argv) > 3 else 0.22
V0 = float(sys.argv[4]) if len(sys.argv) > 4 else 495.0
NR, NY, LR, LY = open(os.path.join(case, 'cells.txt')).read().split()
dr = float(LR) / int(NR) * 1e-6; dy = float(LY) / int(NY) * 1e-6
rho = 4506.0
fn = os.path.join(case, 'case.foam')
if not os.path.exists(fn): open(fn, 'w').close()
r = OpenFOAMReader(FileName=fn)
r.MeshRegions = ['internalMesh']; r.CaseType = 'Reconstructed Case'; r.SkipZeroTime = 0; r.CellArrays = ['alpha.metal', 'U', 'p']
r.UpdatePipelineInformation()
times = list(r.TimestepValues)
cc = CellCenters(Input=CellSize(Input=MergeBlocks(Input=r)))
rows = []
for t in times:
    cc.UpdatePipeline(t); d = servermanager.Fetch(cc)
    X = v2n(d.GetPoints().GetData()); P = d.GetPointData()
    a = v2n(P.GetArray('alpha.metal')); U = v2n(P.GetArray('U')); V = v2n(P.GetArray('Volume')); p = v2n(P.GetArray('p'))
    rr = np.hypot(X[:, 0], X[:, 2]); y = X[:, 1]
    ir = np.floor(rr / dr + 1e-6).astype(int)
    L1 = y < dy
    m = a > 0.5
    w1 = m & L1
    h = np.bincount(ir, weights=a * dy, minlength=int(NR))          # metal per area of each column [m]
    film = np.nonzero(h > 2e-9)[0]
    rows.append((t * 1e9,
                 (a * V).sum() * 72e18,
                 (ir[w1].max() + 1) * dr * 1e6 if w1.any() else 0.0,
                 (ir[m].max() + 1) * dr * 1e6 if m.any() else 0.0,
                 (film.max() + 1) * dr * 1e6 if film.size else 0.0,
                 h[0] * 1e9,
                 y[m].max() * 1e6 if m.any() else np.nan,
                 a[L1].max(), a.max(),
                 (a * V)[m].sum() * 72e18,
                 p[L1].max() * 1e-6 - 0.1,
                 U[m, 1].max() if m.any() else np.nan,
                 (0.5 * rho * a * (U ** 2).sum(axis=1) * V).sum() * 72 * 1e15,
                 -(a * U[:, 1] * V).sum() / (a * V).sum()))
    print('%.3f ns V %.5f r_cl %.3f r_max %.3f r_film %.3f h0 %.1f nm H %.3f amax_wall %.2f amax %.2f '
          'V_vis %.5f p_wall %.0f v_up %.0f Ek %.3f v_cm %.1f' % rows[-1], flush=True)
A = np.array(rows)
c = np.nonzero(A[:, 7] > 0.5)[0]
t0 = A[c[0], 0] if c.size else np.nan
ts = (A[:, 0] - t0) * 1e-9 * V0 / (DD * 1e-6)
A = np.column_stack([A[:, :1], ts, A[:, 1:]])
np.savetxt(out, A, delimiter=',', comments='', fmt='%.6g',
           header='t_ns,t_star,V_um3,r_cl_um,r_max_um,r_film_um,h0_nm,H_um,amax_wall,amax_all,V_vis_um3,'
                  'p_wall_MPa,v_up_ms,Ek_fJ,v_cm_ms')
