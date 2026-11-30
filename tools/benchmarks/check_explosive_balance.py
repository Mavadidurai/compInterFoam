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
  3. energy limit: no converted cell ends a step below T_spin - 1 K because of the conversion.
     - Written fields: at every written time t > 0 with a non-zero mass source, a cell with m_dot > 0 fails if
           T_l < T_spin - 1 K   and   T_l + dT_lat >= T_spin - 1 K,
       where dT_lat = L(T_l) m_dot dt / (C_l alpha) is the drop of T_l that the latent heat of the step caused (the
       lattice equation removes alpha C_l dT_l per unit cell volume; alpha and T_l are the written values, which
       are those of the final lattice solve). A cell that is below T_spin - 1 K for other reasons (conduction,
       electron-phonon exchange) and would be below it without the latent heat too is not counted.
     - Log, direct test (fails): if the balance lines carry "latent drop beyond superheat = n" (the solver's test
       dT_lat > T_l,0 - T_spin + 1 K, with T_l,0 the lattice temperature at the start of the step, i.e. the
       conversion alone took the cell more than 1 K below T_spin), n must be 0 in every step.
     - Log, end-state count (WARN, does not fail): "cooled below Tspinodal = n" is the written-field test above
       applied by the solver to every step. It also counts a cell whose superheat the conversion used and which
       other terms of the step (conduction, electron-phonon exchange) then cooled below T_spin - 1 K. The
       written-field test cannot tell the two apart (T_l,0 is not written); it is the test that detects the
       uncapped conversion of the Task-6 commit 055fbc8.
     C_l is twoTemperatureProperties Cl of the case's controlDict (or --Cl), T_spin explosiveBoiling.Tspinodal.
  The check fails when there is no log line, when no metal was converted, or when no written time holds a
  non-zero mass source (a balance of nothing proves nothing).

Compare mode (--compare <other case> [--rtol R] [--first N] [--only q1,q2], e.g. a serial and a decomposed run of
the same case, both with logs in <case>/log.stage*): the converted, latent and pocketGain values of every step logged
in both cases (matched by t to 1e-9) must agree to R (default 1e-10) relative to the larger of the two; 0 and 0
agree. --first N compares only the first N steps; --only restricts the pass/fail test to the listed quantities (the
others are still printed). Fails if a step is logged in only one case, or if no step converts metal.
Parallel check (plan Task 6, review): restart a serial and a hand-decomposed run (3 processors, the layer across
both processor boundaries) from the same written state and compare the first step:
    check_explosive_balance.py <serial> --compare <parallel> --first 1 --only converted,pocketGain
(converted and pocketGain of the first step depend only on the start state; the latent heat also depends on the
lattice solve of the step, which is not decomposition-independent in the base solver).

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
from check_explosive_layer import (_list_body, _strip_comments, control_settings, n_cells_of,  # noqa: E402
                                   read_scalar_field, times_of)
from closures.near_critical import latent_heat_watson  # noqa: E402

LINE = re.compile(r'^explosiveBoiling: t = (\S+)\s+converted = (\S+) kg\s+latent = (\S+) J\s+'
                  r'pocketGain = (\S+) kg\s+dt = (\S+) s')
COOLED = re.compile(r'cooled below Tspinodal = (\d+)')
BEYOND = re.compile(r'latent drop beyond superheat = (\d+)')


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
    """(t, converted, latent, pocketGain, dt, cooled, beyond) per logged step; None for a count the line lacks."""
    steps = {}
    for f in log_files(case):
        for line in open(f, errors='replace'):
            m = LINE.match(line)
            if m:
                t, c, lat, g, dt = (float(x) for x in m.groups())
                mc = COOLED.search(line)
                mb = BEYOND.search(line)
                steps[m.group(1)] = (t, c, lat, g, dt, int(mc.group(1)) if mc else None,
                                     int(mb.group(1)) if mb else None)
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


def lattice_heat_capacity(case):
    s = _strip_comments(open(os.path.join(case, 'system', 'controlDict')).read())
    m = re.search(r'\n\s*Cl\s+(?:\[[^\]]*\]\s*)?([0-9.eE+-]+)\s*;', s)
    if not m:
        raise SystemExit('no Cl entry in %s/system/controlDict (give --Cl)' % case)
    return float(m.group(1))


def compare(case, other, rtol, first=None, only=('converted', 'latent', 'pocketGain')):
    a = {round(s[0], 21): s for s in read_log_lines(case)}
    b = {round(s[0], 21): s for s in read_log_lines(other)}

    def key_match(t, keys):
        return [k for k in keys if abs(k - t) <= 1e-9 * t]
    fails, worst, n, nconv = 0, [0.0, 0.0, 0.0], 0, 0
    names = ('converted', 'latent', 'pocketGain')
    items = sorted(a.items())
    if first is not None:
        items = items[:first]
        b = {k: v for k, v in b.items() if k <= items[-1][0] * (1 + 1e-9)}
    for t, sa in items:
        k = key_match(t, b)
        if not k:
            print('t = %.9g FAIL: logged in %s only' % (t, case))
            fails += 1
            continue
        sb = b[k[0]]
        n += 1
        nconv += sa[1] > 0
        for j, (va, vb) in enumerate(zip(sa[1:4], sb[1:4])):
            rel = 0.0 if va == vb else abs(va - vb) / max(abs(va), abs(vb))
            worst[j] = max(worst[j], rel)
            tested = names[j] in only
            if rel > rtol or not tested:
                fails += rel > rtol and tested
                print('t = %.9g %s: %s %.12g vs %.12g (rel. diff %.3g)'
                      % (t, ('FAIL' if rel > rtol else 'ok  ') if tested else 'info', names[j], va, vb, rel))
    for t in b:
        if not key_match(t, dict(items)):
            print('t = %.9g FAIL: logged in %s only' % (t, other))
            fails += 1
    if nconv == 0:
        print('FAIL: no compared step converts metal')
        fails += 1
    print('%d steps compared (%d converting); largest relative differences: converted %.3g, latent %.3g, '
          'pocketGain %.3g (limit %g)' % (n, nconv, worst[0], worst[1], worst[2], rtol))
    print('%s: %d check(s) failed' % ('PASS' if fails == 0 else 'FAIL', fails))
    return 1 if fails else 0


def main():
    args = sys.argv[1:]
    if '--compare' in args:
        opts, rest, j = {}, [], 0
        while j < len(args):
            if args[j] in ('--compare', '--rtol', '--first', '--only'):
                opts[args[j]] = args[j + 1]
                j += 2
            else:
                rest.append(args[j])
                j += 1
        if len(rest) != 1:
            raise SystemExit(__doc__)
        return compare(rest[0], opts['--compare'], float(opts.get('--rtol', 1e-10)),
                       int(opts['--first']) if '--first' in opts else None,
                       tuple(opts['--only'].split(',')) if '--only' in opts else
                       ('converted', 'latent', 'pocketGain'))
    Cl = None
    if '--Cl' in args:
        i = args.index('--Cl')
        Cl = float(args[i + 1])
        args = args[:i] + args[i + 2:]
    if len(args) != 1:
        raise SystemExit(__doc__)
    case = args[0]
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

    cooled = [s for s in steps if s[5] is not None]
    if cooled:
        bad = [s for s in cooled if s[5] > 0]
        print('%s: energy limit (log, end state): %d of %d steps have converted cells below T_spin - 1 K at the end'
              ' of the step that would be above it without the latent heat%s'
              % ('ok  ' if not bad else 'WARN', len(bad), len(cooled),
                 '' if not bad else ' (t = %s)' % ', '.join('%.6g' % b[0] for b in bad[:5])))
    else:
        print('note: the log lines have no "cooled below Tspinodal" count; written fields only')
    beyond = [s for s in steps if s[6] is not None]
    if beyond:
        bad = [s for s in beyond if s[6] > 0]
        fails += len(bad) > 0
        print('%s: energy limit (log, direct): %d of %d steps have a latent drop beyond the start-of-step superheat'
              ' + 1 K%s' % ('ok  ' if not bad else 'FAIL', len(bad), len(beyond),
                            '' if not bad else ' (first t = %.6g)' % bad[0][0]))

    Lb, Tb, Tc = phase_change_constants(case)
    Tspin = control_settings(case)[0]
    if Cl is None:
        Cl = lattice_heat_capacity(case)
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
        _, c, latent_log, _, dt, _, _ = match[-1]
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
        # energy limit: converted cells pushed below T_spin - 1 K by their latent heat
        alpha = read_scalar_field(os.path.join(case, d, 'alpha.metal'), n)
        conv = np.where(S > 0)[0]
        dT = L[conv] * S[conv] * dt / (Cl * np.maximum(alpha[conv], 1e-300))
        low = conv[(Tl[conv] < Tspin - 1) & (Tl[conv] + dT >= Tspin - 1)]
        if len(low):
            fails += 1
            i = low[np.argmin(Tl[low])]
            j = list(conv).index(i)
            print('t = %-10s FAIL: %d converted cell(s) cooled below T_spin - 1 K by the conversion, e.g. cell %d:'
                  ' T_l %.0f K, latent drop %.0f K, alpha %.3f' % (d, len(low), i, Tl[i], dT[j], alpha[i]))
    if n_cmp == 0:
        print('FAIL: no written time holds a non-zero explosiveBoilingMassSource')
        fails += 1
    print('%s: %d check(s) failed' % ('PASS' if fails == 0 else 'FAIL', fails))
    return 1 if fails else 0


if __name__ == '__main__':
    sys.exit(main())
