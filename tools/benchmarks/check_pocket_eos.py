"""Real-gas (van der Waals) pressure of the trapped-vapour pocket and the mass it keeps (plan Task 7).

    python3 tools/benchmarks/check_pocket_eos.py <case>

The case must use confinedVapourPocket { pocketEOS vanDerWaals; }. With it the solver logs one line each time the
pocket state advances (15 digits). That is once per time step, and also at the intermediate times of the alpha
sub-cycles (the pocket advances by the time elapsed since its last update), so a time step can have two lines:

    vapourPocketEOS: t = <t>  [bin <b>: m_b = <kg>  V_b = <m3>  T_v = <K>  rho_v = <kg/m3>  limited = <0|1>
                     p_vdW = <Pa>  p = <Pa>] ...  limited bins = <n>  m_total = <kg>  m_start = <kg>
                     evaporated = <kg>  converted = <kg>  beyond maxRadius: evaporated = <kg>  converted = <kg>

  [bin ...]   the bin of the largest mass and bin 0 (the axis; the brief's p(0)), if they hold vapour. In uniform
              mode one record "[pocket: ...]" for the single pocket.
  m_b, V_b    vapour mass and volume of the bin, V_b = A_b (h0 + d_b) + m_b/rho_metal;
  T_v         its vapour temperature (flux-weighted lattice temperature, not limited);
  rho_v       min(m_b/V_b, 0.99/b), the density the pressure uses; limited = 1 when 0.99/b acts;
  p_vdW       the van der Waals pressure  p = rho_v R_s T_v/(1 - b rho_v) - a rho_v^2,
              a = 27 R_s^2 T_c^2/(64 p_c), b = R_s T_c/(8 p_c)  (src/nearCriticalClosure.H);
  p           the pressure applied (p_vdW, or recoilMax if clampRecoil is on and p_vdW exceeds it);
  m_total     sum of the stored vapour mass of all bins after the inflow of this update;
  m_start     the same before it;
  evaporated  mass evaporated into the bins in this update (sum over bins of the glass-side evaporation);
  converted   explosive-boiling (converted) mass added to the bins in this update;
  beyond maxRadius   evaporated / converted mass of cells at or beyond maxRadius in this update: it belongs to no
              bin and never enters the pocket (local mode; 0 in uniform mode).

Checks:
  1. EOS: for every logged bin with m_b > 0, p_vdW recomputed from m_b, V_b and T_v with
     tools/closures/near_critical.vdw_pressure (rho limited to 0.99/b as above, R_s = phaseChangeCoeffs
     gasConstant, T_c = Tcritical, p_c = pcritical of the case's controlDict) agrees with the logged p_vdW to a
     relative error < 1e-6, and the logged rho_v and limited flag agree with the recomputed ones.
  2. Limiter warning: each log file (one run of the solver) holds exactly one line
     "pocketEOS vanDerWaals: ... limited to 0.99/b" if any of its pocket lines has limited bins, none otherwise.
  3. No NaN or Inf: no token nan / inf (any case, optional sign) in the logs or in any file of the written time
     directories (fields and uniform/).
  4. Mass retention (relative error < 1e-6 against m_total):
     a. with explosiveBoiling on, at the end of every time step n (its explosiveBoiling balance line),
            m_total = m_total,0 + sum evaporated + sum_{j<=n} pocketGain_j + sum restart differences,
        with m_total of the last pocket line before the balance line and the evaporated mass of all pocket lines
        so far; the pocketGain of each balance line must equal the converted mass of the pocket lines of its step
        (to 1e-10: pocketGain is logged with 12 digits);
     b. at every pocket line, the same with the pocket lines' own converted mass in place of pocketGain
        (also when explosiveBoiling is off).
     m_total,0 is m_start of the first pocket line. A restart difference is m_start of the first pocket line of a
     log minus m_total of the last earlier pocket line (the vapour state read back on the restart against the
     state the earlier run had when it wrote it). Each restart difference must be within RESTART_RTOL (1e-7)
     relative to the larger of the two masses: the state is written in ASCII with writePrecision digits (8 in
     these cases, rounding <= 5e-9 per bin). A larger difference (a state that was not restored, truncated or
     altered) fails as "restart loss", with the log, the time and the masses. Any mass the pocket loses by another
     mechanism (the saturation reset of pocketEOS idealSaturated, for instance) fails a or b. The mass of cells
     beyond maxRadius, which never enters the pocket, is reported by name.
The check fails when there is no vapourPocketEOS line or no line with vapour.

Logs read: <case>/log.stage* in run order (the parts log.stageN.partK before log.stageN). A log that restarts
drops the events of the earlier logs that it repeats (see read_events).

Exit status 0 when every check passes, 1 otherwise.
"""
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, '..'))
from check_explosive_balance import LINE as EXPL_LINE, log_files  # noqa: E402
from check_explosive_layer import _strip_comments, times_of  # noqa: E402
from closures.near_critical import vdw_constants, vdw_pressure  # noqa: E402

NUM = r'([-+0-9.eEnaNifINF]+)'
EOS = re.compile(r'^vapourPocketEOS: t = (\S+)')
REC = re.compile(r'\[(?:bin (\d+)|pocket):\s*m_b = ' + NUM + r' kg\s+V_b = ' + NUM + r' m3\s+T_v = ' + NUM +
                 r' K\s+rho_v = ' + NUM + r' kg/m3\s+limited = (\d)\s+p_vdW = ' + NUM + r' Pa\s+p = ' + NUM +
                 r' Pa\]')
FIELDS = {k: re.compile(k + r' = ' + NUM) for k in ('limited bins', 'm_total', 'm_start')}
STEP = re.compile(r'\bevaporated = ' + NUM + r' kg\s+converted = ' + NUM + r' kg\s+beyond maxRadius: evaporated = '
                  + NUM + r' kg\s+converted = ' + NUM + r' kg')
WARN = re.compile(r'pocketEOS vanDerWaals: .*limited to 0\.99/b')
NANINF = re.compile(r'(?<![A-Za-z_])[-+]?(nan|inf|infinity)(?![A-Za-z_])', re.I)
EOS_RTOL = 1e-6
MASS_RTOL = 1e-6
RHO_LIMIT = 0.99   # rho_v <= 0.99/b
# pocketGain is logged with 12 digits, the pocket lines with 15: the sum over the pocket lines of a step and the
# logged pocketGain differ by the 12-digit rounding (up to 5e-12 relative; 4.5e-12 measured)
GAIN_RTOL = 1e-10
# restart: the vapour state is written in ASCII at writePrecision (8 here), i.e. rounded to <= 5e-9 per bin;
# measured 4.4e-9 (local, 1 ps), 1.5e-8 (local, overfill) and 2.2e-8 (uniform) of the pocket mass
RESTART_RTOL = 1e-7


def case_constants(case):
    s = _strip_comments(open(os.path.join(case, 'system', 'controlDict')).read())
    m = re.search(r'\bphaseChangeCoeffs\s*\{([^{}]*)\}', s)
    if not m:
        raise SystemExit('no phaseChangeCoeffs in %s/system/controlDict' % case)

    def value(key):
        mm = re.search(r'\b' + key + r'\b([^;]*);', m.group(1))
        if not mm:
            raise SystemExit('phaseChangeCoeffs has no %s' % key)
        return float(mm.group(1).split()[-1])   # "[dims] value" or "value"
    mp = re.search(r'\bconfinedVapourPocket\s*\{([^{}]*)\}', s)
    eos = re.search(r'\bpocketEOS\s+(\w+)\s*;', mp.group(1)) if mp else None
    me = re.search(r'\bexplosiveBoiling\s*\{([^{}]*)\}', s)
    expl = bool(me and re.search(r'\benabled\s+(true|on|yes|1)\s*;', me.group(1)))
    return value('gasConstant'), value('Tcritical'), value('pcritical'), eos.group(1) if eos else None, expl


def read_events(case):
    """Events of all logs in run order: ('eos', t, file index, records, fields) for a vapourPocketEOS line,
    ('eb', t, file index, pocketGain) for an explosiveBoiling balance line; records =
    [(bin, m, V, T, rho, limited, p_vdW, p)]. Also the warning count and the number of lines with limited bins
    per log file.
    A log that starts with a restart and repeats steps of the earlier logs (an interrupted run, continued from
    its last write: earlier events at or after its first line exist) drops the repeated events: those after the
    latest earlier vapourPocketEOS line before its first line whose m_total equals the m_start of its first line
    (the state it was restarted from, to RESTART_RTOL). Without repeated events nothing is dropped, so a
    restart state that differs from the earlier run's state is never matched away (check 4 then fails on it)."""
    events, warnings, limited_per_file = [], [], []
    files = log_files(case)
    for k, f in enumerate(files):
        nw, nlim, ev = 0, 0, []
        for line in open(f, errors='replace'):
            if WARN.search(line):
                nw += 1
            m = EXPL_LINE.match(line)
            if m:
                ev.append(('eb', float(m.group(1)), k, float(m.group(4))))
                continue
            m = EOS.match(line)
            if not m:
                continue
            recs = [(int(r[0]) if r[0] else -1,) + tuple(float(x) for x in r[1:5]) + (int(r[5]),) +
                    tuple(float(x) for x in r[6:8]) for r in REC.findall(line)]
            fl = {k2: float(rx.search(line).group(1)) for k2, rx in FIELDS.items()}
            st = STEP.search(line)
            fl['evaporated'], fl['converted'], fl['beyond evaporated'], fl['beyond converted'] = \
                (float(x) for x in st.groups())
            nlim += fl['limited bins'] > 0
            ev.append(('eos', float(m.group(1)), k, recs, fl))
        first = next((e for e in ev if e[0] == 'eos'), None)
        repeated = first is not None and any(e[1] >= first[1] * (1 - 1e-9) for e in events)
        if repeated:
            m_start = first[4]['m_start']
            keep = len(events)
            for n in range(len(events) - 1, -1, -1):
                e = events[n]
                if e[0] == 'eos' and e[1] < first[1] * (1 - 1e-9) and \
                        abs(e[4]['m_total'] - m_start) <= RESTART_RTOL * max(abs(m_start), abs(e[4]['m_total'])):
                    keep = n + 1
                    while keep < len(events) and events[keep][0] == 'eb' and events[keep][1] <= e[1] * (1 + 1e-9):
                        keep += 1   # the balance line of the step that ends at the restart time
                    break
            if keep < len(events):
                print('note: %s restarts at t = %.9g; %d events of earlier logs after the restart state are dropped'
                      ' (repeated)' % (os.path.basename(f), first[1], len(events) - keep))
            else:
                print('note: %s repeats earlier steps but no earlier pocket line before t = %.9g holds its restart'
                      ' state (m_start %.12g kg); nothing dropped' % (os.path.basename(f), first[1], m_start))
            del events[keep:]
        events += ev
        warnings.append(nw)
        limited_per_file.append(nlim)
    return events, files, warnings, limited_per_file


def nan_inf(case, files):
    hits = []
    for f in files:
        for n, line in enumerate(open(f, errors='replace'), 1):
            if NANINF.search(line):
                hits.append('%s:%d: %s' % (f, n, line.strip()[:120]))
    nfiles = 0
    for _, d in times_of(case):
        for root, _, names in os.walk(os.path.join(case, d)):
            for name in names:
                p = os.path.join(root, name)
                s = open(p, 'rb').read().decode('latin-1')
                nfiles += 1
                if '\0' in s:
                    hits.append('%s: binary file, cannot be checked (write in ASCII)' % p)
                    continue
                s = _strip_comments(s)
                m = NANINF.search(s)
                if m:
                    hits.append('%s: "%s"' % (p, s[max(0, m.start() - 40):m.end() + 40].replace('\n', ' ')))
    return hits, nfiles


def main():
    args = sys.argv[1:]
    if len(args) != 1:
        raise SystemExit(__doc__)
    case = args[0]
    fails = 0
    Rs, Tc, pc, eos, expl = case_constants(case)
    a, b = vdw_constants(Tc, pc, Rs)
    rho_max = RHO_LIMIT / b
    print('case %s: pocketEOS %s, explosiveBoiling %s; R_s %g J/(kg K), T_c %g K, p_c %g Pa -> a %.6g Pa m6/kg2,'
          ' b %.6g m3/kg, 0.99/b = %.6g kg/m3' % (case, eos, 'on' if expl else 'off', Rs, Tc, pc, a, b, rho_max))
    if eos != 'vanDerWaals':
        print('FAIL: the case does not set confinedVapourPocket.pocketEOS vanDerWaals')
        fails += 1

    events, files, warnings, limited_per_file = read_events(case)
    steps = [e for e in events if e[0] == 'eos']
    if not steps:
        print('FAIL: no "vapourPocketEOS: t = ..." lines in %s/log.stage*' % case)
        print('FAIL: %d check(s) failed' % (fails + 1))
        return 1

    # 1. EOS
    worst, n_rec, n_lim, worst_at = 0.0, 0, 0, None
    bad_flag = 0
    for _, t, _, recs, _ in steps:
        for (bn, m, V, T, rho_log, lim_log, p_log, p_app) in recs:
            if m <= 0:
                continue
            n_rec += 1
            rho = m / V
            lim = rho > rho_max
            rho_u = min(rho, rho_max)
            p_re = vdw_pressure(rho_u, T, Tc, pc, Rs)
            rel = abs(p_re - p_log) / max(abs(p_re), abs(p_log), 1e-300)
            if rel > worst:
                worst, worst_at = rel, (t, bn, m, V, T, p_log, p_re)
            n_lim += lim
            if int(lim) != lim_log or abs(rho_u - rho_log) > 1e-9 * rho_u:
                bad_flag += 1
                if bad_flag <= 5:
                    print('t = %.9g bin %d FAIL: logged rho_v %.15g limited %d, recomputed %.15g limited %d'
                          % (t, bn, rho_log, lim_log, rho_u, lim))
    if n_rec == 0:
        print('FAIL: no logged bin holds vapour')
        fails += 1
    else:
        ok = worst < EOS_RTOL and bad_flag == 0
        fails += not ok
        print('%s: EOS: %d bin records in %d pocket lines, largest relative error of p_vdW %.3g (limit %g)%s; '
              '%d records with rho_v limited to 0.99/b; %d rho/flag mismatches'
              % ('ok  ' if ok else 'FAIL', n_rec, len(steps), worst, EOS_RTOL,
                 '' if worst_at is None else ' at t = %.9g, bin %d (m_b %.6g kg, V_b %.6g m3, T_v %.6g K: logged'
                 ' %.12g Pa, recomputed %.12g Pa)' % worst_at, n_lim, bad_flag))

    # 2. limiter warning, once per run
    for f, nw, nl in zip(files, warnings, limited_per_file):
        ok = nw == (1 if nl else 0)
        fails += not ok
        print('%s: limiter warning: %s: %d warning line(s), %d pocket line(s) with limited bins'
              % ('ok  ' if ok else 'FAIL', os.path.basename(f), nw, nl))

    # 3. NaN / Inf
    hits, nfiles = nan_inf(case, files)
    fails += len(hits) > 0
    print('%s: NaN/Inf: %d hit(s) in %d log file(s) and %d written file(s)%s'
          % ('ok  ' if not hits else 'FAIL', len(hits), len(files), nfiles,
             '' if not hits else ':\n    ' + '\n    '.join(hits[:10])))

    # 4. mass retention, over the events in run order
    m0 = steps[0][4]['m_start']
    s_evap = s_conv = s_gain = s_restart = s_bevap = s_bconv = since = 0.0
    worst_line = worst_step = worst_gain = 0.0
    worst_line_at = worst_step_at = None
    n_eb, n_restart = 0, 0
    last, prev_file = None, None
    for e in events:
        if e[0] == 'eos':
            _, t, k, _, fl = e
            if last is not None and k != prev_file:
                d = fl['m_start'] - last[4]['m_total']
                ref = max(abs(fl['m_start']), abs(last[4]['m_total']))
                rel = 0.0 if d == 0 else abs(d) / ref
                ok_r = rel <= RESTART_RTOL
                fails += not ok_r
                print('%s: restart %s at t = %.9g: m_start %.12g kg against m_total %.12g kg of the last earlier'
                      ' pocket line (t = %.9g): %s %.3g kg, rel. %.3g (limit %g)'
                      % ('ok  ' if ok_r else 'FAIL', os.path.basename(files[k]), t, fl['m_start'],
                         last[4]['m_total'], last[1], 'difference' if ok_r else 'RESTART LOSS', d, rel,
                         RESTART_RTOL))
                s_restart += d
                n_restart += 1
            s_evap += fl['evaporated']
            s_conv += fl['converted']
            since += fl['converted']
            s_bevap += fl['beyond evaporated']
            s_bconv += fl['beyond converted']
            # every pocket line (also at alpha sub-cycle times): inflow of the pocket lines
            expect = m0 + s_evap + s_conv + s_restart
            if fl['m_total'] > 0 or expect > 0:
                rel = abs(fl['m_total'] - expect) / max(abs(fl['m_total']), abs(expect))
                if rel > worst_line:
                    worst_line, worst_line_at = rel, (t, fl['m_total'], expect)
            last, prev_file = e, k
        else:
            # balance line at the end of a time step: pocketGain of the step = converted of the pocket lines
            # since the previous balance line; then the ruling's form, with sum pocketGain
            _, t, k, g = e
            n_eb += 1
            rel = 0.0 if g == since else abs(g - since) / max(abs(g), abs(since))
            worst_gain = max(worst_gain, rel)
            s_gain += g
            since = 0.0
            if last is not None:
                fl = last[4]
                expect = m0 + s_evap + s_gain + s_restart
                if fl['m_total'] > 0 or expect > 0:
                    rel = abs(fl['m_total'] - expect) / max(abs(fl['m_total']), abs(expect))
                    if rel > worst_step:
                        worst_step, worst_step_at = rel, (t, fl['m_total'], expect)
    m_end = steps[-1][4]['m_total']
    if expl:
        ok_g = n_eb > 0 and worst_gain <= GAIN_RTOL
        fails += not ok_g
        print('%s: mass: pocketGain of each of %d explosiveBoiling balance lines = converted of the pocket lines of'
              ' that step (largest rel. diff %.3g, limit %g)'
              % ('ok  ' if ok_g else 'FAIL', n_eb, worst_gain, GAIN_RTOL))
        ok = worst_step < MASS_RTOL
        fails += not ok
        print('%s: mass retention at the end of each of %d steps: m_total = m_total,0 + sum evaporated + sum'
              ' pocketGain + restart differences, largest rel. error %.3g (limit %g)%s'
              % ('ok  ' if ok else 'FAIL', n_eb, worst_step, MASS_RTOL,
                 '' if worst_step_at is None else ' at t = %.9g (m_total %.12g kg, expected %.12g kg)'
                 % worst_step_at))
    ok = worst_line < MASS_RTOL
    fails += not ok
    print('%s: mass retention at each of %d pocket lines: m_total = m_total,0 + sum evaporated + sum converted +'
          ' restart differences, largest rel. error %.3g (limit %g)%s'
          % ('ok  ' if ok else 'FAIL', len(steps), worst_line, MASS_RTOL,
             '' if worst_line_at is None else ' at t = %.9g (m_total %.12g kg, expected %.12g kg)' % worst_line_at))
    if m_end <= 0:
        print('FAIL: mass: the pocket holds no vapour at the end')
        fails += 1
    print('      at t = %.9g: m_total %.9g kg; m_total,0 %.9g, evaporated %.9g, pocketGain %.9g (converted of the'
          ' pocket lines %.9g), restart differences %.3g kg (%d restart(s); vapour state written in ASCII at'
          ' writePrecision)' % (steps[-1][1], m_end, m0, s_evap, s_gain, s_conv, s_restart, n_restart))
    if s_evap + s_conv > 0:
        print('      m_total / (m_total,0 + evaporated + converted) = %.12g'
              % (m_end / (m0 + s_evap + s_conv)))
    print('      not in the pocket (cells at or beyond maxRadius, belong to no bin): evaporated %.6g kg, converted'
          ' %.6g kg' % (s_bevap, s_bconv))
    print('%s: %d check(s) failed' % ('PASS' if fails == 0 else 'FAIL', fails))
    return 1 if fails else 0


if __name__ == '__main__':
    sys.exit(main())
