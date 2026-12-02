"""Table and figure of the one-at-a-time sensitivity sweep (sensitivity_sweep.py).

    python3 tools/benchmarks/sensitivity_table.py <runs dir> <out.csv> <out.png>

For every variant directory it runs threshold_analyze.py at 0.3 ns and at 1 ns (the nearest writes, 302 and
997 ps) and reports the film speed, the largest lattice temperature and the evaporated metal, each against the
base variant. The figure shows the change of the speed at about 1 ns, largest first.
"""
import os, subprocess, sys, tempfile
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

B = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, B)
from sensitivity_sweep import VARIANTS

runs, out_csv, out_png = sys.argv[1:4]


def analyse(d, t_ps):
    with tempfile.NamedTemporaryFile(suffix='.csv') as f:
        subprocess.run([sys.executable, os.path.join(B, 'threshold_analyze.py'), d, f.name, str(t_ps)], check=True,
                       stdout=subprocess.DEVNULL)
        return np.genfromtxt(f.name, delimiter=',', names=True)


rows = []
for name, (F, _, what) in VARIANTS.items():
    d = os.path.join(runs, name)
    st = os.path.join(d, 'F%d' % F, 'status')
    if not (os.path.exists(st) and 'done' in open(st).read()):
        print('skip', name, '(not finished)'); continue
    a, b = analyse(d, 300), analyse(d, 1000)
    rows.append((name, what, F, float(a['v_film_ms']), float(b['v_film_ms']), float(b['t_v_ps']),
                 float(a['Tl_surf_max_K']), -float(b['dV_film'])))
base = next(r for r in rows if r[0] == 'base')
with open(out_csv, 'w') as f:
    f.write('variant,changed,F0_mJcm2,v_0.3ns_ms,v_1ns_ms,t_1ns_ps,dv_1ns_pct,Tl_surf_max_K,evaporated_1ns\n')
    for r in rows:
        dv = 100 * (r[4] / base[4] - 1)
        f.write('%s,"%s",%d,%.1f,%.1f,%.0f,%+.1f,%.0f,%.4f\n' % (r[0], r[1], r[2], r[3], r[4], r[5], dv, r[6], r[7]))
        print('%-10s %-45s v(0.3 ns) %6.1f  v(1 ns) %6.1f m/s (%+6.1f %%)  Tl_max %6.0f K  evaporated %.2f %%' %
              (r[0], r[1], r[3], r[4], dv, r[6], 100 * r[7]))
print('wrote', out_csv)

TXT, TXT2, GRID, BLUE = '#191919', '#666666', '#e6e6e6', '#257de0'
var = [r for r in rows if r[0] != 'base']
var.sort(key=lambda r: abs(r[4] - base[4]))
fig, ax = plt.subplots(figsize=(8, 0.32 * len(var) + 1.4), dpi=200)
y = np.arange(len(var))
dv = np.array([100 * (r[4] / base[4] - 1) for r in var])
ax.barh(y, dv, color=BLUE, height=0.6)
ax.axvline(0, color=TXT2, lw=0.8)
ax.set_yticks(y); ax.set_yticklabels([r[1] for r in var], fontsize=8, color=TXT)
for yi, v in zip(y, dv):
    ax.text(v + (1 if v >= 0 else -1) * 1.2, yi, '%+.1f %%' % v, va='center', ha='left' if v >= 0 else 'right',
            fontsize=7.5, color=TXT)
lim = max(abs(dv).max() * 1.3, 5)
ax.set_xlim(-lim, lim)
ax.set_xlabel('change of the film speed at about 1 ns against the base case [%]', color=TXT)
for s in ('top', 'right'): ax.spines[s].set_visible(False)
ax.grid(True, axis='x', color=GRID, lw=0.6); ax.set_axisbelow(True)
ax.set_title('1-D launch at 332 mJ/cm²: one input changed at a time (base %.0f m/s at %.0f ps)' % (base[4], base[5]),
             loc='left', color=TXT, fontsize=10)
fig.tight_layout()
fig.savefig(out_png); print('wrote', out_png)
