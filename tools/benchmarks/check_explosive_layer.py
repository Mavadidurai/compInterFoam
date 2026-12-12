"""Check the explosive layer marked by the solver (explosiveBoiling, written as the field explosiveLayer).

    python3 tools/benchmarks/check_explosive_layer.py <case> [--Tspin K]
    python3 tools/benchmarks/check_explosive_layer.py <case> --compare <other case> [--time T]

Fields and mesh must be written in ASCII. A decomposed case must be reconstructed first (reconstructPar).

Check mode (one case). At every written time t > 0 that holds alpha.metal:
  - explosiveLayer must exist (a missing field is a failure);
  - every marked cell (explosiveLayer > 0.5) has alpha.metal > 0.5 and Tl > T_spin;
  - cells are grouped into columns of equal radial coordinate r (the distance from the axis along
    confinedVapourDirection, which points towards the glass). In each column, a "metal piece" is a run of
    consecutive cells with alpha.metal > 0.5 above filmMinHeight; its first cell on the glass side is the
    piece's glass-side surface. In each piece the marked cells must
      * start at the glass-side surface,
      * be contiguous,
      * so that no marked cell lies below (away from the glass) an unmarked metal cell of the piece;
  - seed: a glass-side surface cell with alpha.metal > 0.5 and Tl > T_spin is marked (a layer exists while the
    surface is above T_spin);
  - flood fill complete: no cell with alpha.metal > 0.5 and Tl > T_spin that is unmarked lies next to a marked cell
    of its column.
  No marked cell lies in metal at or below filmMinHeight (the receiver).
  T_spin is explosiveBoiling.Tspinodal of the case's system/controlDict (default 8082 K), or --Tspin.
  confinedVapourDirection and confinedVapourPocket.filmMinHeight are read from the same controlDict
  (defaults (0 1 0) and no limit), as the solver does.

Compare mode (two cases, e.g. a serial run and a reconstructed parallel run of the same case). The explosiveLayer
fields are compared cell by cell at the time --time, or at the latest time that both cases hold. Fails if any cell
differs, if the meshes differ in size, or if the layer is empty at the compared time (an empty layer compares
equal for any code and proves nothing).

Exit status 0 when every check passes, 1 otherwise.
"""
import argparse
import os
import re
import sys

import numpy as np


# ---------------------------------------------------------------- reading
def _strip_comments(s):
    s = re.sub(r'/\*.*?\*/', '', s, flags=re.S)
    return re.sub(r'//[^\n]*', '', s)


def _header_format(s):
    m = re.search(r'\bformat\s+(\w+)\s*;', s)
    return m.group(1) if m else 'ascii'


def read_scalar_field(path, n_cells=None):
    """internalField of an ASCII volScalarField as a numpy array (uniform fields need n_cells)."""
    s = open(path, 'rb').read().decode('latin-1')
    if _header_format(s) != 'ascii':
        raise SystemExit('%s is not ASCII (write with writeFormat ascii)' % path)
    m = re.search(r'internalField\s+nonuniform\s+List<scalar>\s*(\d+)\s*\((.*?)\)\s*;', s, re.S)
    if m:
        v = np.array(m.group(2).split(), dtype=float)
        if len(v) != int(m.group(1)):
            raise SystemExit('%s: %d values, header says %s' % (path, len(v), m.group(1)))
        return v
    m = re.search(r'internalField\s+uniform\s+(\S+)\s*;', s)
    if m:
        if n_cells is None:
            raise SystemExit('%s is uniform and the number of cells is unknown' % path)
        return np.full(n_cells, float(m.group(1)))
    raise SystemExit('cannot read internalField of %s' % path)


def n_cells_of(case):
    s = open(os.path.join(case, 'constant', 'polyMesh', 'owner'), 'rb').read(4000).decode('latin-1')
    m = re.search(r'nCells:\s*(\d+)', s)
    if not m:
        raise SystemExit('no nCells note in %s/constant/polyMesh/owner' % case)
    return int(m.group(1))


def _list_body(path):
    s = open(path, 'rb').read().decode('latin-1')
    if _header_format(s) != 'ascii':
        raise SystemExit('%s is not ASCII (write the mesh with writeFormat ascii)' % path)
    s = _strip_comments(s)
    s = s[s.index('}', s.index('FoamFile')) + 1:]
    m = re.search(r'(\d+)\s*\(', s)
    return int(m.group(1)), s[m.end():s.rindex(')')]


def cell_centres(case):
    """Approximate cell centres: the mean of the cell's face centres (face centre = mean of its points)."""
    pm = os.path.join(case, 'constant', 'polyMesh')
    n_p, body = _list_body(os.path.join(pm, 'points'))
    pts = np.array([t.split() for t in re.findall(r'\(([^()]*)\)', body)], dtype=float)
    if len(pts) != n_p:
        raise SystemExit('read %d of %d points' % (len(pts), n_p))
    n_f, body = _list_body(os.path.join(pm, 'faces'))
    faces = re.findall(r'\d+\s*\(([^()]*)\)', body)
    if len(faces) != n_f:
        raise SystemExit('read %d of %d faces' % (len(faces), n_f))
    fc = np.array([pts[[int(i) for i in f.split()]].mean(axis=0) for f in faces])
    n_o, body = _list_body(os.path.join(pm, 'owner'))
    own = np.array(body.split(), dtype=int)
    n_n, body = _list_body(os.path.join(pm, 'neighbour'))
    nei = np.array(body.split(), dtype=int)
    nc = n_cells_of(case)
    s = np.zeros((nc, 3)); k = np.zeros(nc)
    np.add.at(s, own, fc); np.add.at(k, own, 1)
    np.add.at(s, nei, fc[:len(nei)]); np.add.at(k, nei, 1)
    return s / k[:, None]


def control_settings(case):
    s = _strip_comments(open(os.path.join(case, 'system', 'controlDict')).read())
    Tspin, d, hmin = 8082.0, np.array([0.0, 1.0, 0.0]), -np.inf
    m = re.search(r'\bexplosiveBoiling\s*\{([^{}]*)\}', s)
    if m:
        mm = re.search(r'\bTspinodal\s+([^;\s]+)\s*;', m.group(1))
        if mm: Tspin = float(mm.group(1))
    m = re.search(r'\bconfinedVapourDirection\s*\(([^)]*)\)', s)
    if m:
        d = np.array(m.group(1).split(), dtype=float)
    m = re.search(r'\bfilmMinHeight\s+([^;\s]+)\s*;', s)
    if m:
        hmin = float(m.group(1))
    return Tspin, d / np.linalg.norm(d), hmin


def times_of(case):
    out = []
    for d in os.listdir(case):
        try:
            t = float(d)
        except ValueError:
            continue
        if t > 0 and os.path.isdir(os.path.join(case, d)):
            out.append((t, d))
    return sorted(out)


# ---------------------------------------------------------------- check mode
def check(case, Tspin_arg):
    Tspin, d, hmin = control_settings(case)
    if Tspin_arg is not None:
        Tspin = Tspin_arg
    times = [(t, n) for t, n in times_of(case) if os.path.isfile(os.path.join(case, n, 'alpha.metal'))]
    if not times:
        print('FAIL: no written time with alpha.metal in %s' % case)
        return 1
    nc = n_cells_of(case)
    C = cell_centres(case)
    h = C @ d                                   # height towards the glass
    rvec = C - np.outer(h, d)
    r = np.linalg.norm(rvec, axis=1)
    # columns: equal r to 1e-9 of the largest radius (structured meshes give identical r per column)
    scale = max(r.max(), 1e-30)
    key = np.round(r / scale * 1e9).astype(np.int64)
    cols = {}
    for i in np.lexsort((-h, key)):             # per column, ordered from the glass side down
        cols.setdefault(key[i], []).append(i)
    cols = [np.array(v) for v in cols.values()]
    print('case %s: %d cells, %d columns, T_spin %.1f K, direction %s, filmMinHeight %g'
          % (case, nc, len(cols), Tspin, d, hmin))
    fails = 0
    for t, name in times:
        f = os.path.join(case, name, 'explosiveLayer')
        if not os.path.isfile(f):
            print('t = %-10s FAIL: no field explosiveLayer' % name)
            fails += 1
            continue
        L = read_scalar_field(f, nc) > 0.5
        a = read_scalar_field(os.path.join(case, name, 'alpha.metal'), nc)
        Tl = read_scalar_field(os.path.join(case, name, 'Tl'), nc)
        metal = (a > 0.5) & (h > hmin)
        cand = metal & (Tl > Tspin)
        bad = []
        n_bad_state = int((L & ~((a > 0.5) & (Tl > Tspin))).sum())
        if n_bad_state:
            bad.append('%d marked cells with alpha <= 0.5 or Tl <= T_spin' % n_bad_state)
        n_recv = int((L & ~(h > hmin)).sum())
        if n_recv:
            bad.append('%d marked cells at or below filmMinHeight' % n_recv)
        n_start = n_gap = n_seed = n_fill = 0
        Tsurf = []
        for col in cols:
            m, Lc, cc = metal[col], L[col], cand[col]
            k = 0
            while k < len(col):
                if not m[k]:
                    k += 1; continue
                j = k
                while j < len(col) and m[j]: j += 1
                piece = Lc[k:j]                 # one metal piece, glass side first
                Tsurf.append(Tl[col[k]])
                if piece.any():
                    first = int(np.argmax(piece))
                    last = len(piece) - 1 - int(np.argmax(piece[::-1]))
                    if first != 0: n_start += 1
                    if not piece[first:last + 1].all(): n_gap += 1
                if cc[k] and not Lc[k]: n_seed += 1
                k = j
            # flood fill complete along the column (neighbours in the column, any piece)
            nb = np.zeros(len(col), bool)
            nb[1:] |= Lc[:-1]; nb[:-1] |= Lc[1:]
            n_fill += int((nb & cc & ~Lc).sum())
        if n_start: bad.append('%d metal pieces whose marked cells do not start at the glass-side surface' % n_start)
        if n_gap: bad.append('%d metal pieces with non-contiguous marked cells (marked below unmarked metal)'
                             % n_gap)
        if n_seed: bad.append('%d glass-side surface cells above T_spin not marked' % n_seed)
        if n_fill: bad.append('%d unmarked cells above T_spin next to a marked cell' % n_fill)
        n_mark = int(L.sum())
        Ts = max(Tsurf) if Tsurf else float('nan')
        depth = ''
        if n_mark and len(cols) == 1:
            depth = ', marked cell centres span %.2f nm' % ((h[L].max() - h[L].min()) * 1e9)
        print('t = %-10s %s: %d marked cells%s, hottest glass-side surface %.0f K, max Tl %.0f K'
              % (name, 'FAIL' if bad else 'ok  ', n_mark, depth, Ts, Tl[metal].max() if metal.any() else 0))
        for b in bad:
            print('    ' + b)
        fails += bool(bad)
    print('%s: %d of %d written times fail' % ('FAIL' if fails else 'PASS', fails, len(times)))
    return 1 if fails else 0


# ---------------------------------------------------------------- compare mode
def compare(case, other, time):
    if time is None:
        common = set(n for _, n in times_of(case)) & set(n for _, n in times_of(other))
        common = [n for n in common
                  if os.path.isfile(os.path.join(case, n, 'explosiveLayer'))
                  and os.path.isfile(os.path.join(other, n, 'explosiveLayer'))]
        if not common:
            print('FAIL: no time with explosiveLayer in both %s and %s' % (case, other))
            return 1
        time = max(common, key=float)
    n1, n2 = n_cells_of(case), n_cells_of(other)
    if n1 != n2:
        print('FAIL: %d cells in %s, %d in %s' % (n1, case, n2, other))
        return 1
    L1 = read_scalar_field(os.path.join(case, time, 'explosiveLayer'), n1)
    L2 = read_scalar_field(os.path.join(other, time, 'explosiveLayer'), n2)
    ndiff = int((L1 != L2).sum())
    m1, m2 = int((L1 > 0.5).sum()), int((L2 > 0.5).sum())
    print('t = %s: %d cells compared, marked %d (%s) and %d (%s), %d cells differ'
          % (time, n1, m1, case, m2, other, ndiff))
    if ndiff:
        print('FAIL: %d differing cells' % ndiff)
        return 1
    if m1 == 0:
        print('FAIL: the layer is empty at t = %s; the comparison proves nothing' % time)
        return 1
    print('PASS')
    return 0


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('case')
    ap.add_argument('--Tspin', type=float, default=None)
    ap.add_argument('--compare', metavar='OTHER')
    ap.add_argument('--time', default=None, help='time directory name to compare (compare mode)')
    a = ap.parse_args()
    if a.compare:
        return compare(a.case, a.compare, a.time)
    return check(a.case, a.Tspin)


if __name__ == '__main__':
    sys.exit(main())
