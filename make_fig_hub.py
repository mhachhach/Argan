"""Fig. 6: regional residue hub. (a) NPV vs collection scale; (b) Monte Carlo NPV of the pyrolysis hub."""
import os, json
import numpy as np
import matplotlib.pyplot as plt
from make_figures import C, MM, save, m
import extensions as X   # reuses hub_mc and helpers (runs the extension analyses)

caps = np.array([3000, 5000, 7500, 10000, 15000, 20000, 25000, 30000, 40000, 50000, 60000])
def line(cfg, **kw):
    return np.array([m.evaluate(X.with_(capacity_tpy=int(c), **kw), cfg, hub=True)['tea']['NPV'] for c in caps]) / 1e6
fig, (a, b) = plt.subplots(1, 2, figsize=(174 * MM, 68 * MM), gridspec_kw=dict(width_ratios=[1.45, 1]))
a.axhline(0, color=C['ink2'], lw=0.8)
a.plot(caps / 1000, line('oil+pyro', cdr_price=150, biochar_price=1.0), color=C['green'], marker='o', ms=3, lw=1.5,
       label='Pyrolysis, CDR 150 + biochar 1.0')
a.plot(caps / 1000, line('oil+pyro', cdr_price=150), color=C['aqua'], marker='o', ms=3, lw=1.5, label='Pyrolysis, CDR USD 150/t')
a.plot(caps / 1000, line('oil+pyro'), color=C['blue'], marker='o', ms=3, lw=1.5, label='Pyrolysis, base prices')
a.plot(caps / 1000, line('oil+AD'), color=C['orange'], marker='s', ms=3, lw=1.2, ls='--', label='AD/CHP')
a.plot(caps / 1000, line('oil+sap'), color=C['magenta'], marker='^', ms=3, lw=1.2, ls='--', label='Saponin extraction')
a.set_xlabel('Residues collected (kt dried-fruit equivalent per year)')
a.set_ylabel('NPV of the hub (M USD, 10 %)')
a.set_title('(a) Stand-alone residue hub')
a.set_ylim(-60, 78); a.legend(fontsize=6.2, loc='upper left', ncol=2, handlelength=1.6, columnspacing=1.0)
top = a.secondary_xaxis('top', functions=(lambda x: x / 160 * 100, lambda y: y * 160 / 100))
top.set_xlabel('Share of national fruit (%)', fontsize=7)
mc = X.ext['hub_pyro_mc']
ks = ['20000', '30000', '50000']
for i, k in enumerate(ks):
    s = mc[k]
    b.plot([i, i], [s['p5'] / 1e6, s['p95'] / 1e6], color=C['aqua'], lw=6, solid_capstyle='butt', alpha=0.55)
    b.plot([i - 0.18, i + 0.18], [s['p50'] / 1e6] * 2, color=C['ink'], lw=1.5)
    b.text(i, s['p95'] / 1e6 + 1.0, f"P(NPV>0)\n{s['prob_pos']*100:.0f} %", ha='center', va='bottom', fontsize=6.5)
b.axhline(0, color=C['ink2'], lw=0.8)
b.set_xticks(range(3)); b.set_xticklabels([f'{int(k)//1000} kt' for k in ks])
b.set_xlim(-0.6, 2.6); b.set_ylim(min(mc[k]['p5'] for k in ks) / 1e6 - 3, max(mc[k]['p95'] for k in ks) / 1e6 + 11)
b.set_ylabel('NPV (M USD)'); b.set_xlabel('Pyrolysis hub scale')
b.set_title('(b) Uncertainty, pyrolysis hub with CDR')
fig.tight_layout()
save(fig, 'Fig6_hub')
