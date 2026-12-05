"""Figures for the revised manuscript. Sized for print (double column 174 mm,
single column 85 mm), fonts >= 8 pt at final size, 600 dpi PNG + vector PDF."""
import os, json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
import argan_model as m

OUT = m.OUT
R = json.load(open(os.path.join(OUT, 'results.json')))
MC = pd.read_csv(os.path.join(OUT, 'monte_carlo.csv'))
MM = 1 / 25.4
C = dict(blue='#2a78d6', orange='#eb6834', aqua='#1baf7a', yellow='#eda100', magenta='#e87ba4',
         green='#008300', violet='#4a3aa7', red='#e34948', grey='#8a8985', ink='#0b0b0b', ink2='#52514e',
         grid='#e4e3de')
SERIES = [C['blue'], C['orange'], C['aqua'], C['yellow'], C['magenta'], C['green'], C['violet'], C['red']]
plt.rcParams.update({
    'font.family': 'DejaVu Sans', 'font.size': 8, 'axes.labelsize': 8, 'axes.titlesize': 8.5,
    'xtick.labelsize': 7.5, 'ytick.labelsize': 7.5, 'legend.fontsize': 7.5,
    'axes.spines.top': False, 'axes.spines.right': False, 'axes.edgecolor': C['ink2'],
    'axes.linewidth': 0.6, 'xtick.color': C['ink2'], 'ytick.color': C['ink2'],
    'axes.labelcolor': C['ink'], 'text.color': C['ink'], 'axes.grid': True, 'grid.color': C['grid'],
    'grid.linewidth': 0.5, 'axes.axisbelow': True, 'legend.frameon': False,
    'axes.titleweight': 'bold', 'axes.titlelocation': 'left', 'savefig.dpi': 600,
})
def save(fig, name):
    fig.savefig(os.path.join(OUT, name + '.png'), bbox_inches='tight', facecolor='white')
    fig.savefig(os.path.join(OUT, name + '.pdf'), bbox_inches='tight', facecolor='white')
    plt.close(fig); print('saved', name)

B = R['base']; I = B['integrated']
LABEL = {'oil_only': 'Oil only\n(ref.)', 'oil+sap': 'Oil +\nsaponin', 'oil+AD': 'Oil +\nAD/CHP',
         'oil+pyro': 'Oil +\npyrolysis', 'integrated': 'Integr-\nated'}
ORDER = ['oil_only', 'oil+sap', 'oil+AD', 'oil+pyro', 'integrated']
PNAME = {'oil_price': 'Oil price', 'fruit_price': 'Fruit price', 'FCI_factor': 'Capital cost (FCI)',
         'kernel_frac': 'Kernel fraction', 'crack_cost': 'Kernel extraction cost', 'kernel_oil': 'Kernel oil content',
         'oil_recovery': 'Oil recovery', 'kernel_saponin': 'Saponin content', 'sap_price': 'Saponin price',
         'biochar_price': 'Biochar price', 'biooil_price': 'Bio-oil price', 'elec_price': 'Electricity price',
         'BMP_factor': 'Pulp biodegradability', 'CH4_leak_AD': 'CH$_4$ leakage (digester)',
         'CH4_slip_CHP': 'CH$_4$ slip (engine)', 'solvent_loss': 'Ethanol loss per pass',
         'EF_EtOH': 'Ethanol EF', 'EF_grid': 'Grid EF', 'transport_km': 'Haul distance',
         'pyro_w': 'Pyrolysis product split', 'EtOH_price': 'Ethanol price'}

# ─── Fig 1: block flow diagram with base-case flows ──────────────────────────
def fig1():
    p = I['prod']; e = I['energy']; fd = I['fd']
    fig, ax = plt.subplots(figsize=(174 * MM, 118 * MM))
    ax.set_xlim(0, 174); ax.set_ylim(0, 118); ax.axis('off')
    def box(x, y, w, h, title, sub='', col=C['blue']):
        ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle='round,pad=0,rounding_size=1.5',
                                    fc='white', ec=col, lw=1.1))
        ax.text(x + w / 2, y + h / 2 + (2.2 if sub else 0), title, ha='center', va='center', fontsize=7, weight='bold', linespacing=1.1)
        if sub:
            ax.text(x + w / 2, y + h / 2 - 3.2, sub, ha='center', va='center', fontsize=6.2, color=C['ink2'])
    def arrow(x1, y1, x2, y2, col=C['ink2'], rad=0.0):
        ax.annotate('', xy=(x2, y2), xytext=(x1, y1),
                    arrowprops=dict(arrowstyle='-|>', color=col, lw=0.9, shrinkA=0, shrinkB=0, mutation_scale=7,
                                    connectionstyle=f'arc3,rad={rad}'))
    def lab(x, y, t, ha='center', va='bottom', col=C['ink'], fs=6.3):
        ax.text(x, y, t, ha=ha, va=va, fontsize=fs, color=col, linespacing=1.15)
    # feed & fractionation
    box(1, 52, 25, 16, 'Dried fruit', f"{fd['F']:.0f} kg/h", C['grey'])
    box(32, 50, 28, 20, 'Depulping\n+ cracking', '(cooperatives)', C['grey'])
    arrow(26, 60, 33, 60)
    # kernel train (top)
    yk = 92; h = 16
    box(70, yk, 26, h, 'Screw press', 'P101', C['blue'])
    box(104, yk, 26, h, 'Oil filter', 'F101', C['blue'])
    box(70, yk - 30, 26, h, 'Ethanol\nextraction', 'E101, 60 °C', C['blue'])
    box(104, yk - 30, 26, h, 'Solvent\nrecovery', 'E102 + D101', C['blue'])
    box(138, yk - 30, 20, h, 'Dryer', 'S101', C['blue'])
    arrow(60, 66, 70, yk + 8); lab(63, 80, f"kernels\n{fd['K']:.1f}", ha='right')
    arrow(96, yk + 8, 104, yk + 8)
    arrow(130, yk + 8, 158, yk + 8); lab(144, yk + 9, f"argan oil {p['oil']:.1f}")
    arrow(83, yk, 83, yk - 14); lab(84.5, yk - 8, 'press cake', ha='left', va='center')
    arrow(96, yk - 22, 104, yk - 22)
    arrow(130, yk - 22, 138, yk - 22)
    arrow(148, yk - 30, 148, yk - 38)
    lab(149.5, yk - 35, f"saponin extract {p['sap_powder']:.2f}", ha='left', va='center')
    arrow(112, yk - 30, 88, yk - 30, col=C['blue'], rad=-0.5)
    lab(100, yk - 38, f"solvent recycle {p['solvent_circ']:.0f}\nEtOH make-up {p['EtOH_makeup']:.1f}", col=C['blue'], va='top', fs=6)
    arrow(125, yk - 30, 125, yk - 38, col=C['ink2']); lab(126.5, yk - 35, f"meal {p['meal']:.1f}", ha='left', va='center', col=C['ink2'])
    # pulp train (middle)
    yp = 30
    box(70, yp, 30, h, 'High-solids AD', f"R201, {I['units']['R201']['Volume m3']:.0f} m³", C['aqua'])
    box(112, yp, 26, h, 'CHP engine', 'G201', C['aqua'])
    arrow(60, 58, 70, yp + 8); lab(63, 44, f"pulp\n{fd['Pm']:.0f}", ha='right')
    arrow(100, yp + 8, 112, yp + 8); lab(106, yp + 9, f"CH$_4$\n{p['CH4']:.1f}")
    arrow(138, yp + 12, 158, yp + 12); lab(150, yp + 13, f"{e['export_kW']:.0f} kWe export")
    arrow(138, yp + 4, 158, yp + 4); lab(150, yp + 3, f"{e['chp_heat_kW']:.0f} kWth heat", va='top')
    arrow(85, yp, 85, yp - 7); lab(87, yp - 5, f"solid digestate {p['digestate']:.0f}", ha='left', va='center', col=C['ink2'])
    # shell train (bottom)
    ys = 3
    box(70, ys, 30, h, 'Rotary-kiln\npyrolysis', 'K301, 470–490 °C', C['orange'])
    arrow(46.5, 50, 70, ys + 8); lab(55, 24, f"shell\n{fd['S']:.0f}", ha='right')
    arrow(100, ys + 12, 158, ys + 12); lab(130, ys + 13, f"biochar {p['biochar']:.0f}")
    arrow(100, ys + 4, 158, ys + 4); lab(130, ys + 3, f"bio-oil {p['bio_oil']:.0f}", va='top')
    lab(1, 115, 'Base case, flows in kg/h (7,920 h/yr). Pyrolysis gas is burned in the kiln combustor; the LCA boundary is the factory gate.',
        ha='left', va='top', col=C['ink2'])
    save(fig, 'Fig1_block_flow_diagram')

# ─── Fig 2: scenario economics ───────────────────────────────────────────────
def fig2():
    fig, axs = plt.subplots(1, 2, figsize=(174 * MM, 82 * MM), gridspec_kw=dict(width_ratios=[1.3, 1]))
    ax = axs[0]
    x = np.arange(len(ORDER))
    comp = [('Fruit', lambda t: t['fruit_cost']), ('Kernel extraction', lambda t: t['crack_cost']),
            ('Other operating', lambda t: t['COMd'] - 0.18 * t['FCI'] - 1.23 * (t['fruit_cost'] + t['crack_cost']) + 0.23 * 0),
            ('Capital-related (0.18·FCI)', lambda t: 0.18 * t['FCI'])]
    cols = [C['grey'], C['yellow'], C['violet'], C['orange']]
    # Turton COM already includes 1.23 x raw materials; show fruit & extraction at 1.23 x
    comp[0] = ('Fruit (×1.23)', lambda t: 1.23 * t['fruit_cost'])
    comp[1] = ('Kernel extraction (×1.23)', lambda t: 1.23 * t['crack_cost'])
    comp[2] = ('Labour, utilities, other', lambda t: t['COMd'] - 0.18 * t['FCI'] - 1.23 * (t['fruit_cost'] + t['crack_cost']))
    w = 0.36
    bottom = np.zeros(len(ORDER))
    for (lab, f), c in zip(comp, cols):
        v = np.array([f(B[k]['tea']) for k in ORDER]) / 1e6
        ax.bar(x - w / 2 - 0.01, v, w, bottom=bottom, color=c, label=lab, edgecolor='white', lw=0.8)
        bottom += v
    rbot = np.zeros(len(ORDER))
    for lab, key, c in (('Argan oil', 'Argan oil', C['blue']), ('Co-products', None, C['aqua'])):
        v = np.array([(B[k]['tea']['rev'][key] if key else B[k]['tea']['REV'] - B[k]['tea']['rev']['Argan oil'])
                      for k in ORDER]) / 1e6
        ax.bar(x + w / 2 + 0.01, v, w, bottom=rbot, color=c, label=lab + ' revenue', edgecolor='white', lw=0.8)
        rbot += v
    ax.set_xticks(x); ax.set_xticklabels([LABEL[k] for k in ORDER])
    ax.set_ylabel('M USD/yr (base case)')
    ax.set_title('(a) Cost (left bar) vs revenue (right bar)')
    ax.legend(ncol=2, loc='upper left', bbox_to_anchor=(0, -0.25), fontsize=6.8)
    ax = axs[1]
    npv = [B[k]['tea']['NPV'] / 1e6 for k in ORDER]
    q = {k: None for k in ORDER}
    ax.bar(x, npv, 0.55, color=[C['blue'] if v >= 0 else C['red'] for v in npv], edgecolor='white')
    for xi, v, k in zip(x, npv, ORDER):
        ax.text(xi, v + (0.4 if v >= 0 else -0.4), f"{v:+.1f}\nMSP {B[k]['tea']['MSP']:.0f}",
                ha='center', va='bottom' if v >= 0 else 'top', fontsize=6.5)
    ax.axhline(0, color=C['ink2'], lw=0.6)
    ax.set_xticks(x); ax.set_xticklabels([LABEL[k] for k in ORDER])
    ax.set_ylabel('NPV at 10 % (M USD)')
    ax.set_ylim(min(min(npv), 0) - 3.5, max(max(npv), 0) + 3.5)
    ax.set_title('(b) NPV; MSP in USD/kg oil')
    fig.tight_layout()
    save(fig, 'Fig2_scenario_economics')

# ─── Fig 3: uncertainty — MC distributions and price map ─────────────────────
def fig3():
    fig, axs = plt.subplots(1, 2, figsize=(174 * MM, 72 * MM))
    ax = axs[0]
    bins = np.linspace(min(MC['NPV'].min(), MC['NPV_oil_only'].min()) / 1e6,
                       max(MC['NPV'].max(), MC['NPV_oil_only'].max()) / 1e6, 45)
    ax.hist(MC['NPV_oil_only'] / 1e6, bins=bins, color=C['blue'], alpha=0.75, label='Oil only (reference)', edgecolor='white', lw=0.4)
    ax.hist(MC['NPV'] / 1e6, bins=bins, color=C['orange'], alpha=0.75, label='Integrated biorefinery', edgecolor='white', lw=0.4)
    ax.axvline(0, color=C['ink'], lw=0.7)
    ax.set_xlabel('NPV at 10 % (M USD)'); ax.set_ylabel(f"Monte Carlo runs (n = {len(MC)})")
    ax.set_title('(a) NPV distributions, paired samples')
    ax.text(0.02, 0.98, f"P(NPV > 0): reference {R['prob_npv_pos_oil_only']*100:.0f} %\n"
            f"integrated {R['prob_npv_pos']*100:.0f} %\n"
            f"P(integrated > reference): {R['prob_dnpv_pos']*100:.0f} %",
            transform=ax.transAxes, ha='left', va='top', fontsize=6.8)
    ax.legend(loc='upper left', bbox_to_anchor=(0, 0.80), fontsize=6.8, frameon=True, framealpha=0.92, edgecolor='none')
    ax = axs[1]
    mp = R['npv_map']
    O, Fp = np.meshgrid(mp['oil'], mp['fruit']); Z = np.array(mp['npv']) / 1e6
    lim = np.ceil(np.abs(Z).max() / 5) * 5
    cs = ax.contourf(O, Fp, Z, levels=np.arange(-lim, lim + 0.1, 5), cmap='RdBu')
    ax.contour(O, Fp, Z, levels=[0], colors=C['ink'], linewidths=1.2)
    # break-even line for the oil-only reference plant
    ref = []
    for fp in mp['fruit']:
        p = dict(m.BASE); p['fruit_price'] = fp
        ref.append(m.evaluate(p, 'oil_only')['tea']['MSP'])
    ax.plot(ref, mp['fruit'], color=C['ink'], ls='--', lw=1.0)
    ax.text(ref[-2] - 1.5, mp['fruit'][-2], 'break-even,\noil only', ha='right', fontsize=6.5)
    ax.text(mp['oil'][-1] - 2, mp['fruit'][0] + 0.05, 'break-even,\nintegrated', fontsize=6.5, ha='right')
    ax.plot([m.BASE['oil_price']], [m.BASE['fruit_price']], 'o', ms=5, mfc='white', mec=C['ink'])
    ax.text(m.BASE['oil_price'] + 1.2, m.BASE['fruit_price'], 'base', fontsize=6.5, va='center')
    cb = fig.colorbar(cs, ax=ax, fraction=0.05, pad=0.02); cb.set_label('NPV integrated (M USD)')
    cb.ax.tick_params(labelsize=7)
    ax.set_xlabel('Argan oil price (USD/kg)'); ax.set_ylabel('Dried fruit price (USD/kg)')
    ax.set_title('(b) Integrated-plant NPV vs price drivers')
    ax.grid(False)
    fig.tight_layout()
    save(fig, 'Fig3_uncertainty')

# ─── Fig 4: global sensitivity (Spearman) ────────────────────────────────────
def fig4():
    fig, axs = plt.subplots(1, 3, figsize=(174 * MM, 68 * MM), sharex=True)
    for ax, (tgt, title) in zip(axs, (('NPV', '(a) NPV, integrated'), ('dNPV', '(b) NPV gain vs reference'),
                                     ('GWP_econ', '(c) GWP per kg oil'))):
        s = R['spearman'][tgt]
        top = sorted(s.items(), key=lambda kv: -abs(kv[1]))[:8][::-1]
        y = np.arange(len(top))
        ax.barh(y, [v for _, v in top], color=[C['blue'] if v > 0 else C['orange'] for _, v in top], height=0.6)
        ax.set_yticks(y); ax.set_yticklabels([PNAME.get(k, k) for k, _ in top], fontsize=7)
        ax.axvline(0, color=C['ink2'], lw=0.6)
        ax.set_xlim(-1, 1); ax.set_title(title)
        ax.set_xlabel('Spearman ρ')
    fig.tight_layout()
    save(fig, 'Fig4_global_sensitivity')

# ─── Fig 5: LCA ──────────────────────────────────────────────────────────────
def fig5():
    fig = plt.figure(figsize=(174 * MM, 140 * MM))
    gs = fig.add_gridspec(2, 2, height_ratios=[1, 1])
    axs = [fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1]), fig.add_subplot(gs[1, :])]
    ax = axs[0]
    cats = ['Fruit transport', 'Ethanol make-up', 'CH4 leakage & slip', 'Grid electricity', 'LPG backup heat', 'Process water']
    cols = [C['grey'], C['blue'], C['orange'], C['violet'], C['yellow'], C['aqua']]
    x = np.arange(len(ORDER)); bottom = np.zeros(len(ORDER))
    for c, col in zip(cats, cols):
        v = np.array([B[k]['lca']['gwp_contrib'][c] / m.BASE['capacity_tpy'] for k in ORDER])
        ax.bar(x, v, 0.6, bottom=bottom, color=col, edgecolor='white', lw=0.6, label=c.replace('CH4', 'CH$_4$'))
        bottom += v
    ax.set_xticks(x); ax.set_xticklabels([LABEL[k] for k in ORDER], fontsize=7)
    ax.set_ylabel('kg CO$_2$-eq per t fruit')
    ax.set_title('(a) GWP100 by source')
    ax.legend(fontsize=6.3, loc='upper left', ncol=2)
    ax.set_ylim(0, 115)
    ax = axs[1]
    l = I['lca']; l0 = B['oil_only']['lca']
    meth = ['Economic\nalloc.', 'Mass\nalloc.', 'All to\noil', 'System\nexpansion']
    keys = ['GWP_econ', 'GWP_mass', 'GWP_all_to_oil', 'GWP_sysexp']
    xi = np.arange(4); w = 0.36
    ax.bar(xi - w / 2, [l0[k] for k in keys], w, color=C['blue'], label='Oil only', edgecolor='white')
    ax.bar(xi + w / 2, [l[k] for k in keys], w, color=C['orange'], label='Integrated', edgecolor='white')
    lo, hi = R['mc_stats']['GWP_econ']['p5'], R['mc_stats']['GWP_econ']['p95']
    ax.errorbar([w / 2], [l['GWP_econ']], yerr=[[l['GWP_econ'] - lo], [hi - l['GWP_econ']]], color=C['ink'], capsize=2.5, lw=0.8)
    ax.axhline(0, color=C['ink2'], lw=0.6)
    ax.set_xticks(xi); ax.set_xticklabels(meth, fontsize=7)
    ax.set_ylabel('kg CO$_2$-eq per kg argan oil')
    ax.set_title('(b) Multifunctionality treatment')
    ax.legend(fontsize=6.5, loc='upper right')
    ax = axs[2]
    e = pd.DataFrame(R['etoh_sensitivity'])
    ax.plot(e['loss'] * 100, e['GWP_econ'], color=C['blue'], lw=1.5, marker='o', ms=3.5, label='Economic allocation')
    ax.plot(e['loss'] * 100, e['GWP_all_to_oil'], color=C['orange'], lw=1.5, marker='s', ms=3.5, label='All burden to oil')
    ax.set_xscale('log'); ax.set_xticks([1, 3, 10, 30, 100]); ax.set_xticklabels(['1', '3', '10', '30', '100'])
    ax.axvspan(1, 10, color=C['grid'], alpha=0.6, lw=0)
    ax.text(3.1, 12.5, 'typical industrial range', fontsize=6.8, ha='center', va='top')
    ax.set_xlabel('Ethanol lost per pass (%)'); ax.set_ylabel('kg CO$_2$-eq per kg argan oil')
    ax.set_title('(c) Solvent-recovery sensitivity')
    ax.annotate('no recovery\n(earlier version)', xy=(100, e['GWP_all_to_oil'].iloc[-1]), xytext=(22, e['GWP_all_to_oil'].iloc[-1] * 0.95),
                fontsize=6.3, arrowprops=dict(arrowstyle='-', lw=0.6, color=C['ink2']))
    ax.legend(fontsize=7, loc='upper left', bbox_to_anchor=(0, 0.75))
    fig.tight_layout()
    save(fig, 'Fig5_LCA')

# ─── Fig 6: scale ────────────────────────────────────────────────────────────
def fig6():
    cap = pd.DataFrame(R['capacity'])
    fig, ax = plt.subplots(figsize=(85 * MM, 62 * MM))
    ax.plot(cap['capacity'] / 1000, cap['MSP'], color=C['orange'], marker='o', ms=4, lw=1.5, label='Integrated biorefinery')
    ref = []
    for c in cap['capacity']:
        p = dict(m.BASE); p['capacity_tpy'] = c
        ref.append(m.evaluate(p, 'oil_only')['tea']['MSP'])
    ax.plot(cap['capacity'] / 1000, ref, color=C['blue'], marker='s', ms=4, lw=1.5, label='Oil only (reference)')
    ax.axhspan(42, 59, color=C['grid'], alpha=0.8, lw=0)
    ax.text(5.2, 43, 'export unit values 2022–24', ha='left', va='bottom', fontsize=6.5, color=C['ink2'])
    ax.set_xlabel('Plant capacity (kt dried fruit/yr)'); ax.set_ylabel('Minimum oil selling price (USD/kg)')
    ax.set_xticks(cap['capacity'] / 1000)
    ax.legend(fontsize=6.8, loc='center right')
    fig.tight_layout()
    save(fig, 'Fig6_scale')

if __name__ == '__main__':
    fig1(); fig2(); fig3(); fig4(); fig5(); fig6()
