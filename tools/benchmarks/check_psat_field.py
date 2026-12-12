"""Check the solver's saturation pressure under saturationModel criticalEndpoint against the Python reference.

    python3 tools/benchmarks/check_psat_field.py <case> <Tc K> <pc Pa>

The case must be run with phaseChangeCoeffs { saturationModel criticalEndpoint; Tcritical <Tc>; pcritical <pc>;
writeSaturationPressure true; } and fields written in ASCII (make_threshold.sh does this). For every written time
and every cell with phaseChangeSaturationPressure > 0, the written value is compared with

    p_sat_endpoint(min(Tl, Tc), Tc, pc)        (tools/closures/near_critical.py, T_b = 3560 K, p_b = 101325 Pa)

where Tl is the lattice temperature written at the same time. The solver evaluates p_sat from the Tl of the end of
the step (mixture.correct() after the temperature solve), so the written fields are consistent with each other.
Exit status 1 if the largest relative error is above 1e-6, or if no written time holds the field.
"""
import os, re, sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'closures'))
from near_critical import p_sat_endpoint  # noqa: E402

TOL = 1e-6


def internal_field(path):
    """Values of a scalar volField's internalField (ASCII, uniform or nonuniform), or None."""
    s = open(path).read()
    m = re.search(r'internalField\s+nonuniform\s+List<scalar>\s*(\d+)\s*\((.*?)\)\s*;', s, re.S)
    if m:
        vals = [float(x) for x in m.group(2).split()]
        assert len(vals) == int(m.group(1)), path
        return vals
    m = re.search(r'internalField\s+uniform\s+(\S+)\s*;', s)
    if m:
        return float(m.group(1))
    return None


def main():
    case, Tc, pc = sys.argv[1], float(sys.argv[2]), float(sys.argv[3])
    times = []
    for d in os.listdir(case):
        try:
            t = float(d)
        except ValueError:
            continue
        if t > 0 and os.path.isdir(os.path.join(case, d)):
            times.append((t, d))
    times.sort()
    worst, worst_at, n_times, n_cells = 0.0, None, 0, 0
    for t, d in times:
        fp = os.path.join(case, d, 'phaseChangeSaturationPressure')
        ft = os.path.join(case, d, 'Tl')
        if not os.path.isfile(fp):
            continue
        ps, Tl = internal_field(fp), internal_field(ft)
        if ps is None or Tl is None:
            raise SystemExit('cannot read %s or %s (binary format?)' % (fp, ft))
        n_times += 1
        if not isinstance(ps, list):
            if ps > 0:
                raise SystemExit('%s: uniform p_sat %g > 0 is not expected' % (fp, ps))
            continue
        if not isinstance(Tl, list):
            Tl = [Tl] * len(ps)
        err_t, n_t = 0.0, 0
        for i, (p, T) in enumerate(zip(ps, Tl)):
            if p <= 0:
                continue
            ref = p_sat_endpoint(min(T, Tc), Tc, pc)
            e = abs(p / ref - 1)
            n_t += 1
            if e > err_t:
                err_t = e
            if e > worst:
                worst, worst_at = e, (d, i, T, p, ref)
        n_cells += n_t
        print('t = %-10s cells with p_sat > 0: %3d   max rel. error %.3e' % (d, n_t, err_t))
    if n_times == 0:
        print('FAIL: no written time holds phaseChangeSaturationPressure in %s' % case)
        return 1
    if n_cells == 0:
        print('FAIL: phaseChangeSaturationPressure is 0 in every written cell of %s' % case)
        return 1
    print('%d times, %d cell values; largest relative error %.3e' % (n_times, n_cells, worst))
    if worst_at:
        print('  at t = %s, cell %d: Tl = %.8g K, p_sat = %.8g Pa, reference %.8g Pa' % worst_at)
    if worst > TOL:
        print('FAIL: largest relative error %.3e > %g' % (worst, TOL))
        return 1
    print('PASS (tolerance %g)' % TOL)
    return 0


if __name__ == '__main__':
    sys.exit(main())
