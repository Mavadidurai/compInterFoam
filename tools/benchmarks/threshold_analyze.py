"""Thresholds from a fluence sweep of 1-D columns (run_threshold.sh), docs/VALIDATION.md §10 step 2.

    python3 tools/benchmarks/threshold_analyze.py <runs dir> <out.csv> [t_speed_ps, default 300]

One row per case F<F0>, F0 in mJ/cm2 before the glass. Columns:
  F0_mJcm2           peak fluence before the glass
  Ffilm_mJcm2        peak fluence on the film, 0.87545 F0
  Fabs_mJcm2         fluence absorbed by the metal, from the integral of "Metal-absorbed power" in the logs
  Tl_surf_max_K      largest lattice temperature at the glass-side probe (1.1 nm inside the film), all steps
  Tl_max_K           largest lattice temperature of the metal in the donor film (y > 10 um) at any write
  t_melt_ps          first write at which a film cell is above the melting temperature (1941 K), or nan
  n_melt_cells       largest number of film cells (2.23 nm each) above 1941 K at any write
  v_film_ms          speed of the donor film's centre of mass away from the glass (-y) at the write nearest to
                     t_speed_ps (alpha-weighted, y > 10 um)
  t_v_ps             that write time
  dV_film            relative change of the donor film's metal volume to that write (evaporation)
  max_gap_nm         largest separation between the glass-side surface of the film at t = 0 (20.0714 um) and the
                     highest film cell with alpha > 0.5, i.e. how far the film's back surface has moved
The model has no latent heat of melting, so "melting" here means that the lattice reaches 1941 K.
"""
import os, re, sys, glob
import numpy as np

TM = 1941.0
runs, out = sys.argv[1:3]
TV = float(sys.argv[3]) if len(sys.argv) > 3 else 300.0
DY_FILM = 71.4e-9 / 32


def field(path, vector=False):
    s = open(path).read()
    m = re.search(r'internalField\s+nonuniform\s+List<\w+>\s*(\d+)\s*\((.*?)\n\)\s*;', s, re.S)
    if not m:
        raise ValueError('no nonuniform internalField in ' + path)
    body = m.group(2)
    if vector:
        return np.array([[float(x) for x in t.split()] for t in re.findall(r'\(([^()]*)\)', body)])
    return np.array([float(x) for x in body.split()])


def cell_y(case):
    """Cell-centre y from the block mesh: the column is one cell wide, cells ordered along y."""
    pts = field_points(os.path.join(case, 'constant', 'polyMesh', 'points'))
    ys = np.unique(np.round(pts[:, 1], 15))
    return 0.5 * (ys[1:] + ys[:-1]), np.diff(ys)


def field_points(path):
    s = open(path).read()
    m = re.search(r'\n(\d+)\s*\n\((.*)\n\)', s, re.S)
    return np.array([[float(x) for x in t.split()] for t in re.findall(r'\(([^()]*)\)', m.group(2))])


def absorbed(case):
    E = 0.0
    for lg in sorted(glob.glob(os.path.join(case, 'log.stage*'))):
        dt = None
        for l in open(lg):
            m = re.match(r'^deltaT = (\S+)', l)
            if m: dt = float(m.group(1))
            m = re.search(r'Metal-absorbed power: (\S+) W', l)
            if m and dt: E += float(m.group(1)) * dt
    return E / (0.25e-6) ** 2  # J/m2


def probe_max(case):
    vals = []
    for f in glob.glob(os.path.join(case, 'postProcessing', 'filmProbes', '*', 'Tl')):
        for l in open(f):
            if l.startswith('#') or not l.strip(): continue
            vals.append(float(l.split()[1]))
    return max(vals) if vals else np.nan


rows = []
for case in sorted(glob.glob(os.path.join(runs, 'F*')), key=lambda c: float(os.path.basename(c)[1:])):
    if not os.path.isdir(os.path.join(case, 'constant', 'polyMesh')): continue
    F0 = float(os.path.basename(case)[1:])
    y, dy = cell_y(case)
    film = y > 10e-6
    times = sorted([d for d in os.listdir(case) if re.match(r'^[0-9.eE+-]+$', d) and d != '0'], key=float)
    a0 = field(os.path.join(case, '0', 'alpha.metal'))
    V0 = (a0 * dy)[film].sum()
    Tlmax, tmelt, nmelt, gap = 0.0, np.nan, 0, 0.0
    best = None
    for t in times:
        tp = os.path.join(case, t)
        if not os.path.exists(os.path.join(tp, 'Tl')): continue
        a = field(os.path.join(tp, 'alpha.metal')); Tl = field(os.path.join(tp, 'Tl'))
        m = film & (a > 0.5)
        if m.any():
            Tlmax = max(Tlmax, Tl[m].max())
            nm = int((Tl[m] > TM).sum()); nmelt = max(nmelt, nm)
            if nm and np.isnan(tmelt): tmelt = float(t) * 1e12
            gap = max(gap, (y[m].max() + dy[m][-1] / 2 - 20.0714e-6) * -1e9)
        if best is None or abs(float(t) * 1e12 - TV) < abs(float(best) * 1e12 - TV): best = t
    tp = os.path.join(case, best)
    a = field(os.path.join(tp, 'alpha.metal')); U = field(os.path.join(tp, 'U'), vector=True)
    w = (a * dy)[film]
    v = -(w * U[film, 1]).sum() / w.sum()
    rows.append((F0, 0.87545 * F0, absorbed(case) / 10, probe_max(case), Tlmax, tmelt, nmelt, v,
                 float(best) * 1e12, w.sum() / V0 - 1, gap))
    print('F0 %6.1f mJ/cm2: absorbed %6.2f mJ/cm2, Tl_surf_max %7.0f K, Tl_max %7.0f K, melt from %s ps, '
          'cells > Tm %2d, v_film %6.1f m/s at %.0f ps, dV %+.2e, back surface moved %.1f nm' %
          (rows[-1][0], rows[-1][2], rows[-1][3], rows[-1][4], rows[-1][5], rows[-1][6], v, rows[-1][8],
           rows[-1][9], gap), flush=True)
np.savetxt(out, np.array(rows), delimiter=',', comments='', fmt='%.6g',
           header='F0_mJcm2,Ffilm_mJcm2,Fabs_mJcm2,Tl_surf_max_K,Tl_max_K,t_melt_ps,n_melt_cells,v_film_ms,t_v_ps,'
                  'dV_film,max_gap_nm')
print('wrote', out)
