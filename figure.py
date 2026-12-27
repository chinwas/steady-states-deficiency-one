"""Draws figure.png: where the ring network comes to rest.  Needs numpy, scipy and matplotlib.   python figure.py"""
import json
import logging
import os

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import solve_ivp

from verify import complex_

logging.getLogger('matplotlib.font_manager').setLevel(logging.ERROR)
HERE = os.path.dirname(os.path.abspath(__file__))
data = json.load(open(os.path.join(HERE, 'ring.json'), encoding='utf-8'))
index = {s: i for i, s in enumerate(data['species'])}
R = [(np.array(complex_(a, index)), np.array(complex_(b, index)), float(k)) for a, b, k in data['reactions']]
BLUE, ORANGE, INK, SOFT, GRID, AXIS, PALE = '#257de0', '#f47230', '#191919', '#666666', '#e7e7e7', '#c2c2c2', '#b9bec4'
RAMP = {2.05: '#a9cdf5', 2.2: '#7fb3ee', 2.5: '#257de0', 3.0: '#1b5fae', 5.0: '#123f75'}
plt.rcParams.update({'font.family': ['Segoe UI', 'DejaVu Sans', 'sans-serif'], 'font.size': 11, 'text.color': INK, 'axes.labelcolor': SOFT, 'xtick.color': SOFT, 'ytick.color': SOFT, 'axes.edgecolor': AXIS, 'axes.linewidth': 1})


def field(_, x):
    return sum(k * np.prod(x ** a) * (b - a) for a, b, k in R)


def curve(k, total=9.0, n=720):
    """the steady states for the ratio k of the constants: p(k-p) q(k-q) = 1 with p = B/A, q = C/B"""
    t, m = 2 * np.pi * np.arange(n + 1) / n, 2 * np.log(k * k / 4)
    lo, hi = np.zeros(n + 1), np.full(n + 1, 40.0)
    for _ in range(100):
        r = (lo + hi) / 2
        inside = 2 * np.logaddexp(r * np.cos(t), -r * np.cos(t)) + 2 * np.logaddexp(r * np.sin(t), -r * np.sin(t)) - 4 * np.log(2) < m
        lo, hi = np.where(inside, r, lo), np.where(inside, hi, r)
    p, q = k / 2 * (1 + np.tanh(lo * np.cos(t))), k / 2 * (1 + np.tanh(lo * np.sin(t)))
    x = np.stack([np.ones(n + 1), p, p * q, p * q * (k - p)])
    return total * x / x.sum(0)


def bare(ax, r):
    ax.spines[['top', 'right']].set_visible(False), ax.tick_params(length=0), ax.grid(True, color=GRID, lw=1), ax.set_axisbelow(True)
    ax.set_xlim(-r, r), ax.set_ylim(-r, r), ax.set_aspect('equal'), ax.set_xlabel('A − C'), ax.set_ylabel('B − D')


fig = plt.figure(figsize=(13, 7.2), dpi=120, facecolor='white')
fig.text(.02, .955, 'Deficiency one, and still a whole ring of resting states', fontsize=19, fontweight='semibold', va='center')
fig.text(.02, .907, 'Four substances with the total A + B + C + D = 9. Forward constants 5, backward constants 2.', fontsize=12.5, color=SOFT, va='center')
ax = fig.add_axes((.05, .09, .44, .69))
rng = np.random.default_rng(4)
for _ in range(36):
    s = solve_ivp(field, (0, 5), 9 * rng.dirichlet(np.ones(4) * 1.1), method='LSODA', rtol=1e-10, atol=1e-12, t_eval=np.r_[0, np.geomspace(1e-6, 5, 500)])
    X, Y = s.y[0] - s.y[2], s.y[1] - s.y[3]
    ax.plot(X, Y, color=PALE, lw=1.3, zorder=2, solid_capstyle='round')
    ax.plot(X[0], Y[0], 'o', ms=4.5, color=PALE, zorder=3, mew=0)
    ax.plot(X[-1], Y[-1], 'o', ms=8, color=ORANGE, mec='white', mew=1.6, zorder=6)
c = curve(2.5)
ax.plot(c[0] - c[2], c[1] - c[3], color=BLUE, lw=2.4, zorder=5)
bare(ax, 8), ax.set_xticks(range(-8, 9, 4)), ax.set_yticks(range(-8, 9, 4))
ax.set_title('36 random starts', loc='left', fontsize=13, fontweight='semibold', pad=26)
ax.plot([], [], 'o', ms=4.5, color=PALE, label='start'), ax.plot([], [], 'o', ms=8, color=ORANGE, mec='white', label='end'), ax.plot([], [], color=BLUE, lw=2.4, label='steady states')
ax.legend(loc='lower left', bbox_to_anchor=(-.012, 1.0), ncol=3, frameon=False, fontsize=11, labelcolor=SOFT, handletextpad=.5, columnspacing=1.4, borderaxespad=0)

ax = fig.add_axes((.545, .09, .44, .69))
for k, color in RAMP.items():
    c = curve(k)
    X, Y = c[0] - c[2], c[1] - c[3]
    ax.plot(X, Y, color=color, lw=2.2, zorder=4)
    i = np.argmin(np.abs(np.arctan2(Y, X) - np.pi / 4))
    ax.annotate(f'{k:g}', (X[i], Y[i]), xytext=(4, 3), textcoords='offset points', fontsize=11.5, color=INK, zorder=7, bbox=dict(boxstyle='round,pad=.12', fc='white', ec='none', alpha=.85))
ax.plot(0, 0, 'o', ms=7, mfc='white', mec=SOFT, mew=1.6, zorder=6), ax.text(0, -1.5, 'centre', ha='center', va='center', fontsize=11, color=SOFT)
bare(ax, 8), ax.set_xticks(range(-8, 9, 4)), ax.set_yticks(range(-8, 9, 4))
ax.set_title('The ring for other ratios k = forward / backward constant', loc='left', fontsize=13, fontweight='semibold', pad=26)
ax.text(0, 1.018, 'Up to k = 2 only the centre is at rest. Above 2 the ring opens.', transform=ax.transAxes, fontsize=11, color=SOFT, va='bottom')
fig.savefig(os.path.join(HERE, 'figure.png'), dpi=120)
