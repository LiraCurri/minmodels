"""Figure 2(a) of the paper: schematic cross-section of the surface xi1 = xi2 = 0 at fixed t3 (not to scale).

The cusp t5^2 = -t4^3/2, its two branches (xi5 > 0: imaginary attracting directions; xi5 < 0: real ones) and the cusp line xi4 = xi5 = 0.
The two rates are the genuine-miss rates of Algorithm A on the two halves in the sample with H <= 5
(results/final_paper_numbers.json: surface_xi5_pos 84/1542 = 5.4%, surface_xi5_neg 469/1523 = 31%).
Usage: python3 code/ml/fig_surface_section.py [output.pdf]
"""
import sys, json, os
import numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt

out = sys.argv[1] if len(sys.argv) > 1 else 'fig_surface_section.pdf'
pos, neg = '4.3', '29'                                   # defaults: the published run
num = os.path.join(os.path.dirname(__file__), '..', '..', 'results', 'final_paper_numbers.json')
if os.path.exists(num):                                  # read the rates from the result set when it is present
    P = json.load(open(num))
    pos = f"{100 * P['surface_xi5_pos']['genuine'] / P['surface_xi5_pos']['points']:.1f}"
    neg = f"{100 * P['surface_xi5_neg']['genuine'] / P['surface_xi5_neg']['points']:.0f}"

plt.rcParams.update({'font.size': 8, 'font.family': 'serif', 'font.serif': ['cmr10'], 'mathtext.fontset': 'cm',
                     'axes.unicode_minus': False, 'pdf.fonttype': 42, 'axes.formatter.use_mathtext': True})
G, R, K = '#1b9e77', '#d95f02', '#6f6f6f'
fig, ax = plt.subplots(figsize=(4.3, 3.3))
x = -np.linspace(0, 1.45, 200); y = (-x) ** 1.5 / np.sqrt(2)            # t5 = +- sqrt(-t4^3 / 2)
dx, dy = 0.55, 0.28                                                     # a second slice, further along t3
ax.plot(x + dx, y + dy, color=G, lw=1, alpha=0.3); ax.plot(x + dx, -y + dy, color=R, lw=1, alpha=0.3)
ax.plot(x, y, color=G, lw=2.2); ax.plot(x, -y, color=R, lw=2.2)
ax.plot([-0.18, dx + 0.18], [-0.18 * dy / dx, dy + 0.18 * dy / dx], ls='--', color=K, lw=1.2)
ax.plot([0], [0], 'o', color=K, ms=5, zorder=5); ax.plot([dx], [dy], 'o', color=K, ms=4, alpha=0.35, zorder=5)
ax.text(dx + 0.2, dy + 0.12, r'$t_3$', color=K, fontsize=9)
ax.annotate('', xy=(-1.38, -1.62), xytext=(-1.75, -1.62), arrowprops=dict(arrowstyle='->', color=K, lw=0.8))
ax.annotate('', xy=(-1.75, -1.25), xytext=(-1.75, -1.62), arrowprops=dict(arrowstyle='->', color=K, lw=0.8))
ax.text(-1.34, -1.67, r'$t_4$', color=K, fontsize=9); ax.text(-1.82, -1.17, r'$t_5$', color=K, fontsize=9)
lab = dict(fontsize=8.5, va='center')
ax.annotate(r'$\xi_5>0$: imaginary attracting directions' + '\n' + rf'${pos}\%$ genuine misses', xy=(-0.8, 0.51), xytext=(0.2, 0.95),
            arrowprops=dict(arrowstyle='-', color=K, lw=0.6, ls=':'), color=G, **lab)
ax.annotate(r'$\xi_4=\xi_5=0$: multiplicity four' + '\n' + 'no genuine miss', xy=(0.03, 0.0), xytext=(0.45, -0.35),
            arrowprops=dict(arrowstyle='-', color=K, lw=0.6, ls=':'), color='k', **lab)
ax.annotate(r'$\xi_5<0$: real attracting directions' + '\n' + rf'${neg}\%$ genuine misses', xy=(-0.8, -0.51), xytext=(0.2, -1.05),
            arrowprops=dict(arrowstyle='-', color=K, lw=0.6, ls=':'), color=R, **lab)
ax.set_xlim(-1.9, 2.4); ax.set_ylim(-1.8, 1.4); ax.set_aspect('equal'); ax.axis('off')
fig.savefig(out, bbox_inches='tight'); print('written', out, '| rates', pos, neg)
