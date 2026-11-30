"""Figure and thresholds of the fluence sweep (threshold_analyze.py CSV).

    python3 tools/benchmarks/plot_threshold.py <sweep.csv> <out.png>

(a) largest lattice temperature at the glass-side surface against the peak fluence before the glass F0,
    with the melting (1941 K) and boiling (3560 K at 1 atm) temperatures, 0.9 T_c = 8082 K (the onset of phase
    explosion used by Hobmaier et al. 2026, T_c = 8980 K; the model has no phase explosion) and the 10,000 K cap
    of the evaporation closures; the fluences where the curve crosses them are interpolated linearly in log F0.
    The model has no latent heat of melting: "melting" means that the lattice reaches 1941 K.
(b) speed of the film's centre of mass at the write nearest 300 ps (302 ps) against F0, with a straight line
    through F0 >= 160 mJ/cm2 and the 2-D mesh-study value near the axis (389.5 m/s at 315 ps, 332 mJ/cm2, finest
    mesh) for comparison.
"""
import sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

src, out = sys.argv[1:3]
A = np.genfromtxt(src, delimiter=',', names=True)
A = A[np.argsort(A['F0_mJcm2'])]
F, T, v = A['F0_mJcm2'], A['Tl_surf_max_K'], A['v_film_ms']
TXT, TXT2, GRID, BLUE, ORANGE = '#191919', '#666666', '#e6e6e6', '#257de0', '#f47230'


def crossing(x, y, level):
    i = np.nonzero((y[:-1] < level) & (y[1:] >= level))[0]
    if not i.size: return np.nan
    i = i[0]
    lx = np.log(x[i]) + (level - y[i]) / (y[i + 1] - y[i]) * (np.log(x[i + 1]) - np.log(x[i]))
    return float(np.exp(lx))


LEVELS = [('melting, 1941 K', 1941), ('boiling at 1 atm, 3560 K', 3560),
          ('0.9 T_c, 8082 K', 8082), ('closure cap, 10,000 K', 1e4)]
th = {name: crossing(F, T, lev) for name, lev in LEVELS}
for k, x in th.items():
    print('F0 at which the glass-side surface reaches %s: %.1f mJ/cm2 (on the film %.1f, absorbed %.1f)' %
          (k, x, 0.87545 * x, np.interp(x, F, A['Fabs_mJcm2'])))

plt.rcParams.update({'font.size': 9, 'axes.edgecolor': TXT2, 'axes.labelcolor': TXT, 'xtick.color': TXT2,
                     'ytick.color': TXT2, 'axes.spines.top': False, 'axes.spines.right': False})
fig, ax = plt.subplots(1, 2, figsize=(10, 4), dpi=200)
a = ax[0]
a.plot(F, T, color=BLUE, lw=2, marker='o', ms=4)
for (k, x), (_, lev) in zip(th.items(), LEVELS):
    a.axhline(lev, color=TXT2, lw=0.8, ls='--')
    # the curve rises to the right, so below a line its right side is clear and above it its left side is;
    # crossings near the left edge get the label bottom right, the others top left
    low = x < 100
    a.text(F[-1] if low else F[0], lev * (0.97 if low else 1.03), k + ('' if np.isnan(x) else ': %.0f mJ/cm²' % x),
           color=TXT2, fontsize=7, ha='right' if low else 'left', va='top' if low else 'bottom')
a.set_xscale('log'); a.set_yscale('log')
a.set_xlabel('peak fluence before the glass F0 [mJ/cm²]'); a.set_ylabel('largest lattice temperature [K]')
a.set_title('(a) Glass-side surface of the film', loc='left', color=TXT, fontsize=10)
a.grid(True, which='both', color=GRID, lw=0.6); a.set_axisbelow(True)
a = ax[1]
ok = v > 0.05
a.plot(F[ok], v[ok], color=BLUE, lw=2, marker='o', ms=4, label='1-D column, at 302 ps')
fit = F >= 160
p = np.polyfit(F[fit], v[fit], 1); F0fit = -p[1] / p[0]
xx = np.linspace((10 - p[1]) / p[0], F.max(), 50)   # drawn above 10 m/s
a.plot(xx, np.polyval(p, xx), color=TXT2, lw=1, ls='--', label='straight line through 160–500: v = 0 at %.0f mJ/cm²' % F0fit)
print('straight line through F0 >= 160: slope %.3f m/s per mJ/cm2, v = 0 at F0 = %.1f mJ/cm2' % (p[0], F0fit))
a.plot([332], [389.5], 's', color=ORANGE, ms=7, label='2-D mesh study, near the axis, 315 ps')
a.set_xscale('log'); a.set_yscale('log'); a.set_ylim(0.05, 1000)
a.set_xlabel('peak fluence before the glass F0 [mJ/cm²]'); a.set_ylabel('film speed away from the glass [m/s]')
a.set_title('(b) Speed of the film', loc='left', color=TXT, fontsize=10)
a.grid(True, which='both', color=GRID, lw=0.6); a.set_axisbelow(True)
a.legend(frameon=False, loc='lower right', fontsize=8)
fig.suptitle('71.4 nm Ti on glass, 343 nm, 214 fs, irradiated through the glass: 1-D fluence sweep with the solver',
             x=0.01, ha='left', color=TXT, fontsize=11)
fig.tight_layout(rect=(0, 0, 1, 0.94))
fig.savefig(out); print('wrote', out)
