"""Table-of-contents graphic for RSC Sustainability (8 cm x 4 cm)."""
import json, os
import numpy as np, matplotlib.pyplot as plt
from make_figures import C, MM, m
import extensions as X
R = json.load(open(os.path.join(m.OUT, 'results.json'))); B = R['base']
fig, (a, b) = plt.subplots(1, 2, figsize=(80 * MM, 40 * MM), gridspec_kw=dict(width_ratios=[1, 1.35]))
a.axhspan(42, 59, color=C['ink2'], alpha=0.15, lw=0, zorder=1)
a.text(0.5, 50.5, 'export\nprices', ha='center', va='center', fontsize=4.2, color=C['ink2'])
v = [B['oil_only']['tea']['MSP'], B['integrated']['tea']['MSP']]
a.bar([0, 1], v, color=[C['blue'], C['orange']], width=0.5, zorder=3)
for i, x in enumerate(v): a.text(i, x + 2, f'{x:.0f}', ha='center', fontsize=5.5)
a.set_xticks([0, 1]); a.set_xticklabels(['Oil\nonly', 'Whole-fruit\nbiorefinery'], fontsize=5)
a.set_ylim(0, 100); a.set_ylabel('Break-even oil price\n(USD/kg)', fontsize=5.5); a.tick_params(labelsize=5)
caps = np.array([3000, 7500, 15000, 25000, 40000, 60000])
y = np.array([m.evaluate(X.with_(capacity_tpy=int(c), cdr_price=150, biochar_price=1.0), 'oil+pyro', hub=True)['tea']['NPV'] for c in caps]) / 1e6
y2 = np.array([m.evaluate(X.with_(capacity_tpy=int(c)), 'oil+sap', hub=True)['tea']['NPV'] for c in caps]) / 1e6
b.axhline(0, color=C['ink2'], lw=0.6)
b.plot(caps / 1000, y, color=C['green'], lw=1.4, marker='o', ms=2)
b.plot(caps / 1000, y2, color=C['magenta'], lw=1.0, ls='--')
b.text(2, 36, 'Shell-pyrolysis hub\n+ biochar + C credits', ha='left', va='top', fontsize=4.8, color=C['green'])
b.text(30, -9, 'Saponin hub', ha='left', va='bottom', fontsize=4.8, color=C['magenta'])
b.set_xlabel('Residues collected (kt fruit/yr)', fontsize=5.5); b.set_ylabel('NPV (M USD)', fontsize=5.5); b.tick_params(labelsize=5)
fig.tight_layout(pad=0.3)
fig.savefig(os.path.join(m.OUT, 'TOC_graphic.png'), dpi=600); fig.savefig(os.path.join(m.OUT, 'TOC_graphic.pdf')); print('saved TOC')
