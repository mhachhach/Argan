"""Process flow diagram (ISO 10628-style symbols) of the integrated argan biorefinery.
Stream numbers in diamonds match Table S2. Writes out/FigS1_PFD.png/.pdf and out/pfd_streams.csv."""
import os, json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyBboxPatch, Circle, Polygon, Ellipse
import pandas as pd
import argan_model as m

OUT = m.OUT
st = pd.read_csv(os.path.join(OUT, 'stream_table.csv')).set_index('Stream')
R = json.load(open(os.path.join(OUT, 'results.json')))
I = R['base']['integrated']; e = I['energy']
INK, GREY = '#0b0b0b', '#52514e'
BLUE, AQUA, ORANGE, RED = '#2a78d6', '#1baf7a', '#eb6834', '#e34948'
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 6})

W, Hh = 180, 128
fig = plt.figure(figsize=(174 / 25.4, 174 / 25.4 * Hh / W))
ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, W); ax.set_ylim(-8, Hh - 8); ax.axis('off'); ax.set_aspect('equal')
LW = 0.8

def tag(x, y, t, sub=None, col=INK):
    ax.text(x, y, t, ha='center', va='top', fontsize=5.8, weight='bold', color=col)
    if sub: ax.text(x, y - 2.4, sub, ha='center', va='top', fontsize=5, color=GREY)

def line(pts, col=INK, lw=LW, ls='-', arrow=True):
    xs, ys = zip(*pts)
    ax.plot(xs, ys, color=col, lw=lw, ls=ls, solid_capstyle='butt', zorder=2)
    if arrow:
        (x0, y0), (x1, y1) = pts[-2], pts[-1]
        ax.annotate('', xy=(x1, y1), xytext=(x0 + (x1 - x0) * 0.6, y0 + (y1 - y0) * 0.6),
                    arrowprops=dict(arrowstyle='-|>', color=col, lw=lw, mutation_scale=6, shrinkA=0, shrinkB=0), zorder=3)

NUM = {}
def num(n, x, y, sid=None):
    ax.add_patch(Polygon([(x, y + 1.9), (x + 1.9, y), (x, y - 1.9), (x - 1.9, y)], closed=True, fc='white', ec=INK, lw=0.5, zorder=5))
    ax.text(x, y, str(n), ha='center', va='center', fontsize=4.6, zorder=6)
    if sid: NUM[n] = sid

def vessel(x, y, w, h, col, dome=False, agitator=False, trays=0):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle=f'round,pad=0,rounding_size={min(w, h) * 0.35}', fc='white', ec=col, lw=1.0, zorder=4))
    if agitator:
        ax.plot([x + w / 2, x + w / 2], [y + h, y + h * 0.3], color=col, lw=0.6, zorder=5)
        ax.plot([x + w / 2 - w * 0.22, x + w / 2 + w * 0.22], [y + h * 0.3] * 2, color=col, lw=1.0, zorder=5)
        ax.add_patch(Circle((x + w / 2, y + h + 1.2), 1.2, fc='white', ec=col, lw=0.6, zorder=5))
        ax.text(x + w / 2, y + h + 1.2, 'M', ha='center', va='center', fontsize=3.8, color=col, zorder=6)
    for k in range(trays):
        yy = y + h * (k + 1) / (trays + 1)
        ax.plot([x + 0.6, x + w - 0.6], [yy, yy], color=col, lw=0.4, ls=(0, (2, 1)), zorder=5)

def exchanger(x, y, r, col):
    ax.add_patch(Circle((x, y), r, fc='white', ec=col, lw=1.0, zorder=4))
    t = np.linspace(-r * 0.8, r * 0.8, 6)
    ax.plot(t + x, [y + (0.5 * r if i % 2 else -0.5 * r) for i in range(6)], color=col, lw=0.6, zorder=5)

# ── feed ────────────────────────────────────────────────────────────────────
ax.add_patch(Polygon([(2, 66), (12, 66), (10, 58), (4, 58)], fc='white', ec=GREY, lw=1.0))
tag(7, 57, 'T-001', 'fruit store')
ax.add_patch(Rectangle((16, 52), 16, 16, fc='white', ec=GREY, lw=0.8, ls=(0, (3, 1.5))))
ax.text(24, 62, 'Depulping\n+ cracking', ha='center', va='center', fontsize=5.5, weight='bold')
ax.text(24, 55.5, 'contracted\n(cooperatives)', ha='center', va='center', fontsize=4.8, color=GREY)
line([(12, 62), (16, 62)]); num(1, 14, 64.2, 'dried fruit')

# ── kernel train (blue) ────────────────────────────────────────────────────
yk = 104
ax.add_patch(Rectangle((44, yk), 16, 8, fc='white', ec=BLUE, lw=1.0, zorder=4))
xs = np.linspace(46, 58, 25); ax.plot(xs, yk + 4 + 2 * np.sin((xs - 46) * 2.1), color=BLUE, lw=0.5, zorder=5)
tag(52, yk - 0.8, 'P-101', 'screw press')
ax.add_patch(Rectangle((70, yk), 10, 8, fc='white', ec=BLUE, lw=1.0, zorder=4))
ax.plot([70, 80], [yk, yk + 8], color=BLUE, lw=0.5, zorder=5)
tag(75, yk - 0.8, 'F-101', 'filter')
line([(32, 66), (38, 66), (38, yk + 4), (44, yk + 4)], BLUE); num(2, 38, 86, 'kernels')
line([(60, yk + 4), (70, yk + 4)], BLUE); num(3, 65, yk + 4, 'crude_oil')
line([(80, yk + 4), (172, yk + 4)], BLUE); num(4, 150, yk + 4, 'argan_oil')
ax.text(173, yk + 4, 'ARGAN OIL', va='center', fontsize=5.2, weight='bold')
line([(75, yk), (75, yk - 5)], GREY); num(5, 77.5, yk - 3.5, 'filter_water')
# extractor
vessel(50, 72, 16, 18, BLUE, agitator=True)
tag(58, 71, 'E-101', 'extractor, 60 °C')
line([(54, yk), (54, 90)], BLUE); num(6, 54, 97, 'press_cake')
# solvent recycle header y=98 into E-101
line([(90, 98), (63, 98), (63, 90)], BLUE); num(8, 71, 98, 'solvent')
line([(84, 102.5), (84, 98)], BLUE, arrow=True); num(7, 86.4, 101, 'EtOH_makeup')
ax.text(84, 103.2, 'EtOH make-up', ha='center', va='bottom', fontsize=4.8)
# column + condenser
vessel(90, 64, 8, 28, BLUE, trays=5)
tag(94, 63, 'E-102', 'evaporator +\nrectifier')
exchanger(94, 98 + 0.0, 2.6, BLUE)
ax.text(97.5, 100.5, 'C-101', fontsize=5, weight='bold')
line([(94, 92), (94, 95.4)], BLUE, arrow=False)
line([(91.4, 98), (90, 98)], BLUE, arrow=False)
num(9, 94, 93.7, 'overhead')
line([(66, 84), (90, 84)], BLUE); num(10, 78, 84, 'extract')
# desolventiser
vessel(52, 55, 12, 11, BLUE, trays=2)
tag(58, 54.2, 'D-101', 'desolventiser')
line([(58, 72), (58, 66)], BLUE); num(11, 58, 69, 'spent_cake')
line([(64, 63), (84, 63), (84, 96)], BLUE)
ax.plot([84, 84], [96, 98], color=BLUE, lw=LW)
num(12, 74, 63, 'cake_vapour')
line([(52, 58), (44, 58), (44, 50)], GREY); num(13, 48, 58, 'meal')
ax.text(44, 49.3, 'meal (feed)', ha='center', va='top', fontsize=4.8)
# dryer
ax.add_patch(Polygon([(112, 84), (122, 84), (122, 76), (117, 70), (112, 76)], fc='white', ec=BLUE, lw=1.0, zorder=4))
tag(117, 69.2, 'S-101', 'dryer')
line([(94, 64), (94, 60), (108, 60), (108, 80), (112, 80)], BLUE); num(14, 101, 60, 'sap_concentrate')
line([(117, 70), (117, 64), (172, 64)], BLUE); num(15, 150, 64, 'saponin_powder')
ax.text(173, 64, 'SAPONIN\nEXTRACT', va='center', fontsize=5.2, weight='bold')
line([(122, 82), (128, 82), (128, 88)], GREY); num(16, 128, 85, 'dryer_vapour')
ax.text(128, 88.7, 'vent', ha='center', va='bottom', fontsize=4.8)
line([(88, 63), (88, 48)], GREY, arrow=False); ax.plot([88, 88], [48, 48])

# ── pulp train (aqua) ─────────────────────────────────────────────────────
vessel(62, 26, 18, 16, AQUA, agitator=True)
ax.add_patch(Ellipse((71, 42), 18, 6, fc='white', ec=AQUA, lw=1.0, zorder=3))
tag(71, 25.2, 'R-201', 'digester, 37 °C')
line([(32, 56), (40, 56), (40, 34), (62, 34)], AQUA); num(17, 40, 45, 'pulp')
line([(56, 48), (66, 48), (66, 44.8)], AQUA); num(18, 56, 48, 'AD_dilution')
ax.text(54.5, 48, 'water +\nliquor', ha='right', va='center', fontsize=4.8)
# CHP
ax.add_patch(Rectangle((100, 32), 14, 10, fc='white', ec=AQUA, lw=1.0, zorder=4))
ax.add_patch(Circle((107, 37), 3, fc='white', ec=AQUA, lw=0.7, zorder=5)); ax.text(107, 37, 'G', ha='center', va='center', fontsize=6, color=AQUA, zorder=6)
tag(107, 31.2, 'G-201', 'gas engine CHP')
line([(71, 45), (71, 47.5), (90, 47.5), (90, 40), (100, 40)], AQUA); num(19, 80, 47.5, 'biogas')
line([(107, 42), (107, 50)], GREY); num(20, 107, 46, 'flue'); ax.text(107, 50.6, 'stack', ha='center', va='bottom', fontsize=4.8)
line([(114, 38), (172, 38)], INK, ls=(0, (3, 1.5)))
ax.text(173, 38, f'POWER\n{e["export_kW"]:.0f} kWe export', va='center', fontsize=5.0, weight='bold')
line([(114, 34), (132, 34), (132, 56)], RED, ls=(0, (3, 1.5)))
ax.text(133, 52, f'CHP heat {e["chp_heat_kW"]:.0f} kWth\nto E-101, D-101, E-102,\nS-101, R-201', va='center', fontsize=4.8, color=RED)
# digestate press
ax.add_patch(Rectangle((84, 22), 10, 6, fc='white', ec=AQUA, lw=1.0, zorder=4))
xs = np.linspace(85, 93, 15); ax.plot(xs, 25 + 1.5 * np.sin((xs - 85) * 2.4), color=AQUA, lw=0.5, zorder=5)
tag(89, 21.2, 'S-201', 'screw press')
line([(80, 28), (82, 28), (82, 25), (84, 25)], AQUA); num(21, 81, 30.5, 'digestate')
line([(94, 25), (172, 25)], AQUA); num(22, 150, 25, 'solid_digestate')
ax.text(173, 25, 'SOLID\nDIGESTATE', va='center', fontsize=5.2, weight='bold')
line([(89, 28), (89, 30.5), (96, 30.5)], GREY); num(23, 93, 30.5, 'liquor')
ax.text(96.5, 30.5, 'liquor (70 % to 18)', va='center', fontsize=4.6, color=GREY)

# ── shell train (orange) ──────────────────────────────────────────────────
ax.add_patch(Circle((40, 8), 3.4, fc='white', ec=ORANGE, lw=1.0, zorder=4))
ax.plot([37.6, 42.4], [5.6, 10.4], color=ORANGE, lw=0.6, zorder=5); ax.plot([37.6, 42.4], [10.4, 5.6], color=ORANGE, lw=0.6, zorder=5)
tag(40, 4, 'M-301', 'mill')
line([(24, 52), (24, 8), (36.6, 8)], ORANGE); num(24, 24, 20, 'shell')
ax.add_patch(Polygon([(52, 11.5), (80, 13.5), (80, 5.5), (52, 3.5)], fc='white', ec=ORANGE, lw=1.0, zorder=4))
for xx in (58, 66, 74): ax.plot([xx, xx], [3.5 + (xx - 52) / 14, 11.5 + (xx - 52) / 14], color=ORANGE, lw=0.4, zorder=5)
tag(66, 2.6, 'K-301', 'rotary kiln, 470–490 °C')
line([(43.4, 8), (52, 8)], ORANGE); num(25, 47.5, 8, 'ground_shell')
# combustor above kiln
ax.add_patch(Rectangle((60, 16), 12, 5, fc='white', ec=ORANGE, lw=1.0, zorder=4))
ax.add_patch(Polygon([(64.5, 16.8), (66, 20), (67.5, 16.8)], fc=ORANGE, ec=ORANGE, lw=0.4, zorder=5))
ax.text(58.5, 18.5, 'B-301', ha='right', va='center', fontsize=5.8, weight='bold')
line([(66, 16), (66, 12.7)], RED, ls=(0, (3, 1.5)))
line([(60, 20), (56, 20), (56, 23)], GREY); ax.text(56, 23.6, 'flue', ha='center', va='bottom', fontsize=4.8)
# condenser
exchanger(92, 12, 2.6, ORANGE)
ax.text(95, 15, 'C-301', fontsize=5, weight='bold')
line([(80, 12), (89.4, 12)], ORANGE); num(26, 85, 12, 'pyro vapours')
line([(92, 14.6), (92, 18.5), (72, 18.5)], ORANGE); num(27, 84, 18.5, 'pyro_gas')
line([(92, 9.4), (92, 7), (172, 7)], ORANGE); num(28, 150, 7, 'bio_oil')
ax.text(173, 7, 'BIO-OIL', va='center', fontsize=5.2, weight='bold')
line([(80, 6), (82, 6), (82, 0), (172, 0)], ORANGE); num(29, 150, 0, 'biochar')
ax.text(173, 0, 'BIOCHAR', va='center', fontsize=5.2, weight='bold')

# frame + title block
ax.add_patch(Rectangle((0.5, -7.5), W - 1, Hh - 1, fc='none', ec=INK, lw=0.6))
ax.text(1.5, Hh - 9.5, 'Integrated argan biorefinery — PFD, 3,000 t/yr dried fruit (base case). Stream numbers refer to Table S2.',
        fontsize=5.5, va='top', weight='bold')
ax.text(1.5, -6.5, 'Solid lines: process streams (blue kernel train, green pulp train, orange shell train); dashed black: electricity; dashed red: heat. '
        'Dashed box: contracted outside battery limits.', fontsize=4.6, va='bottom', color=GREY)
fig.savefig(os.path.join(OUT, 'FigS1_PFD.png'), dpi=600, facecolor='white')
fig.savefig(os.path.join(OUT, 'FigS1_PFD.pdf'), facecolor='white')

# numbered stream table
rows = []
F = I['fd']['F']
for n in sorted(NUM):
    sid = NUM[n]
    if sid == 'dried fruit':
        rows.append(dict(No=n, Stream='Dried fruit', **{'Flow (kg/h)': round(F, 1), 'T (C)': 25, 'Main components (wt%)': 'kernel 6 %, pulp 42 %, shell 52 %'}))
    elif sid == 'pyro vapours':
        fl = st.loc['bio_oil', 'Flow (kg/h)'] + st.loc['pyro_gas', 'Flow (kg/h)']
        rows.append(dict(No=n, Stream='Pyrolysis vapours', **{'Flow (kg/h)': round(fl, 1), 'T (C)': 480, 'Main components (wt%)': 'condensable bio-oil + non-condensable gas'}))
    else:
        r = st.loc[sid]
        rows.append(dict(No=n, Stream=sid.replace('_', ' '), **{'Flow (kg/h)': r['Flow (kg/h)'], 'T (C)': r['T (C)'], 'Main components (wt%)': r['Main components (wt%)']}))
pd.DataFrame(rows).to_csv(os.path.join(OUT, 'pfd_streams.csv'), index=False)
print('saved PFD with', len(rows), 'streams')
