"""Figure of the droplet-impact benchmark from the CSVs of impact_analyze.py.

    python3 tools/benchmarks/plot_impact.py <dir with <case>.csv> <out.png>

Expects d11_t90, d5.5_t90, d2.75_t90 (mesh series at 90 deg), d5.5_t60, d5.5_t140 (contact angle) and
liftA_t90, liftC_t90 (the cell sizes of the LIFT meshes L1 and C). A missing case is skipped.
The spread factor is beta = 2 r_cl / D, with D from the metal volume, D = (6 V / pi)^(1/3).
"""
import os, sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

d, out = sys.argv[1:3]
TXT, TXT2, GRID = '#191919', '#666666', '#e6e6e6'
BLUE = ['#84b9f3', '#257de0', '#0f4a96']          # ordinal ramp, coarse -> fine
CAT = ['#257de0', '#f47230', '#00b894']           # categorical slots 1-3
CORR = (1.86, 2.26)  # Pasandideh-Fard (1.86-1.94 for 140-60 deg) to Roisman / Laan (2.26)


def load(c):
    p = os.path.join(d, c + '.csv')
    if not os.path.exists(p):
        return None
    a = np.genfromtxt(p, delimiter=',', names=True)
    a = a[np.argsort(a['t_ns'])]
    D = (6 * a['V_um3'][0] / np.pi) ** (1 / 3)
    return a, D


plt.rcParams.update({'font.size': 9, 'axes.edgecolor': TXT2, 'axes.labelcolor': TXT, 'xtick.color': TXT2,
                     'ytick.color': TXT2, 'axes.spines.top': False, 'axes.spines.right': False})
fig, ax = plt.subplots(2, 2, figsize=(10, 7.2), dpi=200)


def style(a, title, ylabel):
    a.set_title(title, loc='left', color=TXT, fontsize=10)
    a.set_xlabel('t* = (t − t_contact) v₀ / D')
    a.set_ylabel(ylabel)
    a.grid(True, color=GRID, lw=0.6); a.set_axisbelow(True)
    a.set_xlim(-0.5, 12)


def label_end(a, x, y, s, c):
    i = np.nonzero(np.isfinite(y) & (x <= 11.5))[0]
    if i.size:
        a.annotate(s, (x[i[-1]], y[i[-1]]), xytext=(4, 0), textcoords='offset points', color=TXT,
                   fontsize=8, va='center')


def band(a):
    a.axhspan(*CORR, color='#efefef', zorder=0)
    a.text(11.8, CORR[1] + 0.03, 'β_max, correlations', ha='right', va='bottom', color=TXT2, fontsize=8)


# (a) mesh series at 90 deg
a = ax[0, 0]; band(a)
for c, col, lab in [('d11_t90', BLUE[0], 'D/Δ = 20'), ('d5.5_t90', BLUE[1], 'D/Δ = 40'), ('d2.75_t90', BLUE[2], 'D/Δ = 80')]:
    r = load(c)
    if r is None: continue
    A, D = r
    a.plot(A['t_star'], 2 * A['r_cl_um'] / D, color=col, lw=2, label=lab)
style(a, '(a) Spreading, three meshes, θ = 90°', 'β = 2 r_contact line / D')
a.legend(frameon=False, loc='lower right', fontsize=8)

# (b) contact angle at D/dx = 40
a = ax[0, 1]; band(a)
for c, col, lab in [('d5.5_t60', CAT[0], 'θ = 60°'), ('d5.5_t90', CAT[1], 'θ = 90°'), ('d5.5_t140', CAT[2], 'θ = 140°')]:
    r = load(c)
    if r is None: continue
    A, D = r
    a.plot(A['t_star'], 2 * A['r_cl_um'] / D, color=col, lw=2, label=lab)
    label_end(a, A['t_star'], 2 * A['r_cl_um'] / D, lab, col)
style(a, '(b) Spreading, three contact angles, D/Δ = 40', 'β = 2 r_contact line / D')
a.legend(frameon=False, loc='lower right', fontsize=8)

# (c) metal drawn at alpha >= 0.5, as a fraction of all metal
a = ax[1, 0]
for c, col, lab in [('d5.5_t90', CAT[0], 'resolved (5.5 nm cells)'), ('liftC_t90', CAT[2], 'cells of mesh C (49 × 15 nm)'),
                    ('liftA_t90', CAT[1], 'cells of mesh L1 (49 × 71 nm)')]:
    r = load(c)
    if r is None: continue
    A, D = r
    a.plot(A['t_star'], A['V_vis_um3'] / A['V_um3'], color=col, lw=2, label=lab)
style(a, '(c) Share of the metal a picture at α ≥ 0.5 shows, θ = 90°', 'metal in cells with α > 0.5 / all metal')
a.set_ylim(0, 1.05)
a.legend(frameon=False, loc='lower left', fontsize=8)

# (d) film thickness at the centre
a = ax[1, 1]
for c, col, lab in [('d2.75_t90', BLUE[2], 'D/Δ = 80'), ('d5.5_t90', BLUE[1], 'D/Δ = 40'), ('d11_t90', BLUE[0], 'D/Δ = 20'),
                    ('liftA_t90', CAT[1], 'cells of mesh L1')]:
    r = load(c)
    if r is None: continue
    A, D = r
    a.plot(A['t_star'], A['h0_nm'], color=col, lw=2, label=lab)
a.axhline(71, color=TXT2, lw=1, ls='--'); a.text(11.8, 73, 'one L1 cell (71 nm)', ha='right', va='bottom', color=TXT2, fontsize=8)
style(a, '(d) Metal per area on the axis (film thickness at the centre)', 'h(0) [nm]')
a.set_yscale('log'); a.set_ylim(5, 300)
a.legend(frameon=False, loc='lower left', fontsize=8)

fig.suptitle('Liquid Ti drop, D = 0.22 µm, v₀ = 495 m/s, on a rigid wall (We = 151, Re = 209)', x=0.01, ha='left',
             color=TXT, fontsize=11)
fig.tight_layout(rect=(0, 0, 1, 0.97))
fig.savefig(out); print('wrote', out)
