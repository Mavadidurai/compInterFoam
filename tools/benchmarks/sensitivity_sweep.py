"""One-at-a-time sensitivity of the 1-D launch to the uncertain inputs (docs/VALIDATION.md §10, after step 2).

    python3 tools/benchmarks/sensitivity_sweep.py <runs dir> [end time s, default 1e-9] [processes, default 4]

Builds one 1-D column per variant with make_threshold.sh (the mesh-study case's physics and numerics, at the beam
centre), changes one input, and runs it with run_threshold.sh at the variant's fluence. Directories:
<runs dir>/<variant>/F<F0>. A finished variant is skipped, so the script can be rerun after an interruption.
Analyse each variant directory with threshold_analyze.py, or all at once with sensitivity_table.py.
"""
import os, re, subprocess, sys
from concurrent.futures import ThreadPoolExecutor

B = os.path.dirname(os.path.abspath(__file__))


def sub(key, value):
    """Set '<key> <value>;' in system/controlDict (one occurrence)."""
    return ('system/controlDict', r'(\n\s*' + key + r'\s+)[^;\n]+;', r'\g<1>' + value + ';')


def endpoint(pc):
    """saturationModel criticalEndpoint in phaseChangeCoeffs (T_c = 8980 K, p_c in Pa)."""
    return ('system/controlDict', r'(\nphaseChangeCoeffs\s*\{)',
            r'\g<1>\n    saturationModel     criticalEndpoint;   // sensitivity variant\n    Tcritical           8980;\n'
            r'    pcritical           ' + pc + ';')


G_LIN = ('system/controlDict', r'(\(\s*(?:[1-9]\d{3,})\s+)2\.5e18(\s*\))', r'\g<1>3.7e18\2')   # every G entry >= 1000 K
CE_CAP = ('system/controlDict', r'\n\s*Ce\s*\{[^{}]*\{?[^{}]*\}?[^{}]*\}',
          '\n    Ce\n    {\n        type table;   // 318 Te up to 7201.6 K, then 2.29e6 (peak of the first-principles C_e,'
          ' Hobmaier et al. 2026)\n        values ((200 63600) (7201.6 2.29e6) (50000 2.29e6));\n    }')

# name: (F0 mJ/cm2, [edits], what it tests)
VARIANTS = {
    'base':        (332, [], 'mesh-study inputs'),
    'Tcap8980':    (332, [sub('maxPhysicalTemperature', '8980')], 'closure cap at T_c'),
    'Tcap15000':   (332, [sub('maxPhysicalTemperature', '15000')], 'closure cap 15,000 K'),
    'Tcap30000':   (332, [sub('maxPhysicalTemperature', '30000')], 'closure cap 30,000 K (about no cap)'),
    'beta0.09':    (332, [sub('evaporationCoeff', '0.09')], 'evaporation coefficient / 2'),
    'beta0.36':    (332, [sub('evaporationCoeff', '0.36')], 'evaporation coefficient x 2'),
    'beta1.0':     (332, [sub('evaporationCoeff', '1.0')], 'evaporation coefficient 1'),
    'h0_0.3nm':    (332, [sub('minThickness', '0.3e-9')], 'initial pocket gap 0.3 nm'),
    'h0_3nm':      (332, [sub('minThickness', '3e-9')], 'initial pocket gap 3 nm'),
    'h0_10nm':     (332, [sub('minThickness', '10e-9')], 'initial pocket gap 10 nm'),
    'Ce_cap':      (332, [CE_CAP], 'C_e capped at 2.29 MJ/(m3 K)'),
    'G_Lin':       (332, [G_LIN], 'G cap 3.7e18 (Lin et al. 2008 level)'),
    'ke0x2':       (332, [sub('ke0', '37.8')], 'Drude k_e0 x 2'),
    'endpoint_pc0.36': (332, [endpoint('3.59313e8')], 'critical endpoint, p_c 0.36 GPa'),
    'endpoint_pc0.72': (332, [endpoint('7.18626e8')], 'critical endpoint, p_c 0.72 GPa'),
    'endpoint_pc1.44': (332, [endpoint('1.43725e9')], 'critical endpoint, p_c 1.44 GPa'),
    'F-10pc':      (299, [], 'fluence -10 %'),
    'F+10pc':      (365, [], 'fluence +10 %'),
}


def run(name, runs, END):
    F, edits, _ = VARIANTS[name]
    d = os.path.join(runs, name); c = os.path.join(d, 'F%d' % F)
    if os.path.exists(os.path.join(c, 'status')) and 'done' in open(os.path.join(c, 'status')).read():
        return name, 'done before'
    if not os.path.isdir(os.path.join(c, 'constant')):
        E = 0.87545 * F * 10 * 3.141592653589793 * (3e-6) ** 2 / 2
        subprocess.run(['bash', os.path.join(B, 'make_threshold.sh'), c, '%.6g' % E], check=True,
                       stdout=subprocess.DEVNULL)
        for f, pat, rep in edits:
            p = os.path.join(c, f); s = open(p).read()
            s2, n = re.subn(pat, rep, s)
            if n == 0: raise SystemExit('%s: no match for %s in %s' % (name, pat, f))
            open(p, 'w').write(s2)
        open(os.path.join(d, 'variant.txt'), 'w').write('%s\nF0 %d mJ/cm2\n%s\n' % (VARIANTS[name][2], F, edits))
    r = subprocess.run(['bash', os.path.join(B, 'run_threshold.sh'), d, END, str(F)],
                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    return name, 'exit %d' % r.returncode


if __name__ == '__main__':
    runs = os.path.abspath(sys.argv[1])
    END = sys.argv[2] if len(sys.argv) > 2 else '1e-9'
    NP = int(sys.argv[3]) if len(sys.argv) > 3 else 4
    os.makedirs(runs, exist_ok=True)
    with ThreadPoolExecutor(NP) as ex:
        for name, msg in ex.map(lambda n: run(n, runs, END), VARIANTS):
            print(name, msg, flush=True)
