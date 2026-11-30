"""Mass and energy balance of the explosive-boiling conversion (explosiveBoiling, plan Task 6).

    python3 tools/benchmarks/check_explosive_balance.py <case>

The solver logs one line per time step while explosiveBoiling is enabled:

    explosiveBoiling: t = <t>  converted = <kg>  latent = <J>  pocketGain = <kg>  dt = <s>

  converted   metal mass taken out of the layer in the step, sum of m_dot V dt over the marked cells, with
              m_dot = min(1/tau, 1/dt) alpha rho_metal (the field explosiveBoilingMassSource);
  latent      latent heat removed from the lattice in the step, sum of L(T_l) m_dot V dt, with the Watson form
              L(T) = L_b ((T_c - T)/(T_c - T_b))^0.38 (0 for T >= T_c);
  pocketGain  converted mass added to the trapped-vapour pocket in the step.

Checks:
  1. mass: |sum converted - sum pocketGain| / sum converted < 1e-6 over all logged steps;
  2. energy: at every written time t > 0 whose explosiveBoilingMassSource is non-zero, the logged latent of the step
     that ends at t equals dt * sum_i L(T_l,i) m_dot_i V_i recomputed from the written fields (Tl,
     explosiveBoilingMassSource, cell volumes from the ASCII polyMesh), within 1 %. L_b (phaseChangeCoeffs hf),
     T_b (Tvap) and T_c (Tcritical) are read from the case's system/controlDict.
     [The solver evaluates L with the T_l of the last outer iteration before the final lattice solve; the written
     T_l is the result of that solve. The two differ by the change of the last outer iteration only.]
  The check fails when there is no log line, when no metal was converted, or when no written time holds a
  non-zero mass source (a balance of nothing proves nothing).

Logs read: <case>/log.stage* (the parts log.stageN.partK of an interrupted run before log.stageN). A step that
appears in two logs (repeated after a restart) is counted once, with its last value.
Fields and mesh must be written in ASCII; a decomposed case must be reconstructed first.

Exit status 0 when every check passes, 1 otherwise.
"""
import glob
import os
import re
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, '..'))
from check_explosive_layer import (_list_body, _strip_comments, n_cells_of, read_scalar_field,  # noqa: E402
                                   times_of)
from closures.near_critical import latent_heat_watson  # noqa: E402

LINE = re.compile(r'^explosiveBoiling: t = (\S+)\s+converted = (\S+) kg\s+latent = (\S+) J\s+'
                  r'pocketGain = (\S+) kg\s+dt = (\S+) s')


def log_files(case):
    """log.stage* files in run order: for each stage its .partK files (K ascending), then the stage log."""
    stages = sorted({re.sub(r'\.part\d+$', '', os.path.basename(f))
                     for f in glob.glob(os.path.join(case, 'log.stage*'))})
    out = []
    for st in stages:
        parts = glob.glob(os.path.join(case, st + '.part*'))
        out += sorted(parts, key=lambda f: int(f.rsplit('part', 1)[1]))
        if os.path.isfile(os.path.join(case, st)):
            out.append(os.path.join(case, st))
    return out


def read_log_lines(case):
    steps = {}
    for f in log_files(case):
        for line in open(f, errors='replace'):
            m = LINE.match(line)
            if m:
                t, c, lat, g, dt = (float(x) for x in m.groups())
                steps[m.group(1)] = (t, c, lat, g, dt)
    return sorted(steps.values())


def cell_volumes(case):
    """Cell volumes from the ASCII polyMesh (divergence theorem with fan-triangulated faces)."""
    pm = os.path.join(case, 'constant', 'polyMesh')
    n_p, body = _list_body(os.path.join(pm, 'points'))
    pts = np.array([t.split() for t in re.findall(r'\(([^()]*)\)', body)], dtype=float)
    n_f, body = _list_body(os.path.join(pm, 'faces'))
    faces = [[int(i) for i in f.split()] for f in re.findall(r'\d+\s*\(([^()]*)\)', body)]
    if len(pts) != n_p or len(faces) != n_f:
        raise SystemExit('cannot read the polyMesh of %s' % case)
    _, body = _list_body(os.path.join(pm, 'owner'))
    own = np.array(body.split(), dtype=int)
    _, body = _list_body(os.path.join(pm, 'neighbour'))
    nei = np.array(body.split(), dtype=int)
    contrib = np.empty(n_f)
    for k, f in enumerate(faces):
        p = pts[f]
        c = p.mean(axis=0)
        q = np.roll(p, -1, axis=0)
        tri_c = (p + q + c) / 3.0
        tri_s = 0.5 * np.cross(p - c, q - c)
        contrib[k] = np.sum(np.einsum('ij,ij->i', tri_c, tri_s)) / 3.0
    V = np.zeros(n_cells_of(case))
    np.add.at(V, own, contrib)
    np.add.at(V, nei, -contrib[:len(nei)])
    return V


def phase_change_constants(case):
    s = _strip_comments(open(os.path.join(case, 'system', 'controlDict')).read())
    m = re.search(r'\bphaseChangeCoeffs\s*\{([^{}]*)\}', s)
    if not m:
        raise SystemExit('no phaseChangeCoeffs in %s/system/controlDict' % case)
    body = m.group(1)

    def value(key):
        mm = re.search(r'\b' + key + r'\b([^;]*);', body)
        if not mm:
            raise SystemExit('phaseChangeCoeffs has no %s' % key)
        return float(mm.group(1).split()[-1])   # "[dims] value" or "value"
    return value('hf'), value('Tvap'), value('Tcritical')


def main():
    if len(sys.argv) != 2:
        raise SystemExit(__doc__)
    case = sys.argv[1]
    fails = 0

    steps = read_log_lines(case)
    if not steps:
        print('FAIL: no "explosiveBoiling: t = ... converted = ..." lines in %s/log.stage*' % case)
        return 1
    conv = sum(s[1] for s in steps)
    gain = sum(s[3] for s in steps)
    lat = sum(s[2] for s in steps)
    print('%d steps logged: converted %.9g kg, pocketGain %.9g kg, latent %.9g J' % (len(steps), conv, gain, lat))
    if conv <= 0:
        print('FAIL: no metal was converted')
        fails += 1
    else:
        rel = abs(conv - gain) / conv
        ok = rel < 1e-6
        fails += not ok
        print('%s: mass |converted - pocketGain|/converted = %.3g (limit 1e-6)' % ('ok  ' if ok else 'FAIL', rel))

    Lb, Tb, Tc = phase_change_constants(case)
    V = None
    by_t = [(s[0], s) for s in steps]
    n_cmp = 0
    for t, d in times_of(case):
        path = os.path.join(case, d, 'explosiveBoilingMassSource')
        if not os.path.isfile(path):
            continue
        n = n_cells_of(case)
        S = read_scalar_field(path, n)
        if not np.any(S > 0):
            continue
        match = [s for tt, s in by_t if abs(tt - t) <= 1e-9 * t]
        if not match:
            print('t = %-10s FAIL: mass source written but no log line for this step' % d)
            fails += 1
            continue
        _, c, latent_log, _, dt = match[-1]
        if V is None:
            V = cell_volumes(case)
        Tl = read_scalar_field(os.path.join(case, d, 'Tl'), n)
        L = np.array([latent_heat_watson(T, Lb, Tb, Tc) for T in Tl])
        latent_re = dt * np.sum(L * S * V)
        conv_re = dt * np.sum(S * V)
        n_cmp += 1
        if latent_log == 0 and latent_re == 0:
            ok, rel = True, 0.0
        else:
            rel = abs(latent_re - latent_log) / max(abs(latent_log), abs(latent_re))
            ok = rel < 0.01
        fails += not ok
        print('t = %-10s %s: latent logged %.6g J, recomputed %.6g J (rel. diff %.2g); converted logged %.6g kg,'
              ' recomputed %.6g kg; %d cells, T_l %.0f-%.0f K'
              % (d, 'ok  ' if ok else 'FAIL', latent_log, latent_re, rel, c, conv_re, np.count_nonzero(S > 0),
                 Tl[S > 0].min(), Tl[S > 0].max()))
    if n_cmp == 0:
        print('FAIL: no written time holds a non-zero explosiveBoilingMassSource')
        fails += 1
    print('%s: %d check(s) failed' % ('PASS' if fails == 0 else 'FAIL', fails))
    return 1 if fails else 0


if __name__ == '__main__':
    sys.exit(main())
