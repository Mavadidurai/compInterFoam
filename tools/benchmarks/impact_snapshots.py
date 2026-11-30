"""Sections through the drop on the wall at fixed t*, one row per case, drawn cell by cell.

    xvfb-run -a pvpython tools/benchmarks/impact_snapshots.py <csv dir> <out.png> <case>[=label] ...

<csv dir> holds <case>.csv from impact_analyze.py (for the contact time); the case directories are its
siblings' parent: <csv dir>/../<case>. The colour is the metal fraction alpha of each cell (white 0, dark
blue 1), so the cell size is visible; the black line is alpha = 0.5, i.e. what a picture of the metal
surface shows. Columns: t* = 0, 1, 2, 4, 8 (t* = (t - t_contact) v0 / D, nearest write).
"""
import os, sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from paraview.simple import OpenFOAMReader, MergeBlocks, CellCenters, servermanager
from vtk.util.numpy_support import vtk_to_numpy as v2n

cdir, out = sys.argv[1:3]
cases = [(c.split('=')[0], c.split('=')[1] if '=' in c else c) for c in sys.argv[3:]]
TS = [0, 1, 2, 4, 8]
TXT, TXT2 = '#191919', '#666666'
cmap = LinearSegmentedColormap.from_list('metal', ['#ffffff', '#84b9f3', '#257de0', '#0f4a96'])
fig, axs = plt.subplots(len(cases), len(TS), figsize=(2.3 * len(TS), 0.8 * len(cases) + 0.55), dpi=200, squeeze=False)
for row, (c, lab) in enumerate(cases):
    A = np.genfromtxt(os.path.join(cdir, c + '.csv'), delimiter=',', names=True)
    case = os.path.join(cdir, '..', c)
    NR, NY, LR, LY = open(os.path.join(case, 'cells.txt')).read().split(); NR, NY = int(NR), int(NY)
    LR, LY = float(LR), float(LY)
    fn = os.path.join(case, 'case.foam')
    if not os.path.exists(fn): open(fn, 'w').close()
    r = OpenFOAMReader(FileName=fn); r.MeshRegions = ['internalMesh']; r.CellArrays = ['alpha.metal']
    r.UpdatePipelineInformation()
    tv = np.array(r.TimestepValues)
    cc = CellCenters(Input=MergeBlocks(Input=r))
    for col, ts in enumerate(TS):
        ax = axs[row, col]
        i = np.nanargmin(np.abs(A['t_star'] - ts)); t = A['t_ns'][i] * 1e-9
        t = tv[np.argmin(np.abs(tv - t))]
        cc.UpdatePipeline(t); d = servermanager.Fetch(cc)
        X = v2n(d.GetPoints().GetData()); a = v2n(d.GetPointData().GetArray('alpha.metal'))
        rr = np.hypot(X[:, 0], X[:, 2]); y = X[:, 1]
        ir = np.clip((rr / (LR * 1e-6) * NR).astype(int), 0, NR - 1); iy = np.clip((y / (LY * 1e-6) * NY).astype(int), 0, NY - 1)
        g = np.zeros((NY, NR)); g[iy, ir] = a
        re = np.linspace(0, LR, NR + 1); ye = np.linspace(0, LY, NY + 1)
        G = np.hstack([g[:, ::-1], g]); RE = np.concatenate([-re[::-1], re[1:]])
        ax.pcolormesh(RE, ye, G, cmap=cmap, vmin=0, vmax=1, shading='flat', rasterized=True)
        rc = 0.5 * (RE[1:] + RE[:-1]); yc = 0.5 * (ye[1:] + ye[:-1])
        if G.max() > 0.5:
            ax.contour(rc, yc, G, levels=[0.5], colors=TXT, linewidths=0.8)
        ax.axhline(0, color=TXT, lw=1.5)
        ax.set_xlim(-0.45, 0.45); ax.set_ylim(-0.01, 0.25); ax.set_aspect('equal')
        ax.set_xticks([]); ax.set_yticks([])
        for s in ax.spines.values(): s.set_visible(False)
        ax.text(0.98, 0.95, 'max α %.2f' % G.max(), transform=ax.transAxes, ha='right', va='top', fontsize=6.5,
                color=TXT2)
        if row == 0:
            ax.set_title('t* = %g  (%.2f ns)' % (ts, t * 1e9), fontsize=8, color=TXT)
        if col == 0:
            ax.text(-0.04, 0.5, lab, transform=ax.transAxes, ha='right', va='center', fontsize=7.5, color=TXT)
fig.suptitle('Metal fraction per cell (white 0, dark blue 1); black line α = 0.5; wall at the bottom; 0.9 µm wide',
             x=0.01, ha='left', fontsize=9, color=TXT)
fig.subplots_adjust(left=0.13, right=0.995, bottom=0.02, top=1 - 0.5 / (0.8 * len(cases) + 0.55), wspace=0.04, hspace=0.12)
fig.savefig(out); print('wrote', out)
