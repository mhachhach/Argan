"""Extension analyses for the Biomass and Bioenergy version:
 (1) break-even thresholds for each by-product train against the oil-only reference,
 (2) certified biochar carbon-removal credits,
 (3) a regional residue hub that buys the residues of many cooperatives.
Writes out/extensions.json. Run after argan_model.py."""
import os, json
from scipy.optimize import brentq
import argan_model as m

B = dict(m.BASE)
def npv(p, cfg, hub=False): return m.evaluate(p, cfg, hub=hub)['tea']['NPV']
def dnpv(p, cfg): return npv(p, cfg) - npv(p, 'oil_only')
def with_(**kw): q = dict(B); q.update(kw); return q

def solve(f, lo, hi):
    try: return brentq(f, lo, hi)
    except ValueError: return None

ext = {}
# (1) thresholds at 3,000 t/yr
ext['thresholds'] = dict(
    sap_price=solve(lambda x: dnpv(with_(sap_price=x), 'oil+sap'), 1, 1e5),
    elec_price_AD=solve(lambda x: dnpv(with_(elec_price=x), 'oil+AD'), 0.01, 5),
    biochar_price_pyro=solve(lambda x: dnpv(with_(biochar_price=x), 'oil+pyro'), 0.01, 20),
    biochar_price_pyro_cdr150=solve(lambda x: dnpv(with_(biochar_price=x, cdr_price=150), 'oil+pyro'), 0.0, 20),
    cdr_price_pyro=solve(lambda x: dnpv(with_(cdr_price=x), 'oil+pyro'), 0, 1e4),
)
# (2) CDR credits at 3,000 t/yr
ext['cdr'] = {str(c): dict(dNPV_pyro=dnpv(with_(cdr_price=c), 'oil+pyro'),
                           dNPV_int=dnpv(with_(cdr_price=c), 'integrated'),
                           credits_t=m.evaluate(with_(cdr_price=c), 'oil+pyro')['lca']['biochar_C_storage_t'])
              for c in (0, 75, 150, 300)}
# (3) regional hub, capacities in t/yr of fruit whose residues are collected
caps = [3000, 10000, 20000, 30000, 50000]
hub = {}
for cfg in ('oil+sap', 'oil+AD', 'oil+pyro', 'integrated'):
    rows = []
    for c in caps:
        for scen, kw in (('base', {}), ('cdr150', dict(cdr_price=150)), ('char1_cdr150', dict(cdr_price=150, biochar_price=1.0))):
            if scen != 'base' and cfg not in ('oil+pyro', 'integrated'): continue
            r = m.evaluate(with_(capacity_tpy=c, **kw), cfg, hub=True)
            t = r['tea']
            rows.append(dict(capacity=c, scen=scen, FCI=t['FCI'], TCI=t['TCI'], REV=t['REV'], COMd=t['COMd'],
                             NPV=t['NPV'], IRR=t['IRR'] if t['IRR'] == t['IRR'] else None,
                             rev=t['rev'], CRM=t['CRM']))
    hub[cfg] = rows
ext['hub'] = hub
# hub break-even scale for pyrolysis (base biochar price, with and without CDR)
def hub_npv(c, **kw): return npv(with_(capacity_tpy=c, **kw), 'oil+pyro', hub=True)
ext['hub_pyro_breakeven_capacity'] = dict(
    base=solve(lambda c: hub_npv(c), 1000, 160000),
    cdr150=solve(lambda c: hub_npv(c, cdr_price=150), 1000, 160000))
json.dump(m.jsonable(ext), open(os.path.join(m.OUT, 'extensions.json'), 'w'), indent=1)
print(json.dumps(m.jsonable({k: v for k, v in ext.items() if k != 'hub'}), indent=1))
for cfg, rows in hub.items():
    for r in rows:
        print(f"{cfg:11s} {r['capacity']:6d} {r['scen']:13s} FCI={r['FCI']/1e6:5.2f} REV={r['REV']/1e6:5.2f} COM={r['COMd']/1e6:5.2f} NPV={r['NPV']/1e6:7.2f} IRR={r['IRR']}")

# (4) Monte Carlo on the pyrolysis hub (same parameter distributions; CDR price 50-150-250)
import numpy as np
def hub_mc(cap, n=1000, seed=7):
    rng = np.random.default_rng(seed); out = []
    for _ in range(n):
        p = dict(B)
        for k, (lo, mode, hi) in m.UNCERTAIN.items():
            p[k] = rng.uniform(lo, hi) if k == 'pyro_w' else (rng.triangular(lo, mode, hi) if hi > lo else mode)
        p['capacity_tpy'] = cap; p['cdr_price'] = rng.triangular(50, 150, 250)
        out.append(npv(p, 'oil+pyro', hub=True))
    a = np.array(out)
    return dict(p5=float(np.percentile(a, 5)), p50=float(np.median(a)), p95=float(np.percentile(a, 95)), prob_pos=float((a > 0).mean()))
ext['hub_pyro_mc'] = {str(c): hub_mc(c) for c in (20000, 30000, 50000)}
json.dump(m.jsonable(ext), open(os.path.join(m.OUT, 'extensions.json'), 'w'), indent=1)
print(json.dumps(ext['hub_pyro_mc'], indent=1))
r = m.evaluate(with_(capacity_tpy=50000, cdr_price=150), 'oil+pyro', hub=True)
print({k: round(v/1e6,3) for k, v in r['tea']['rev'].items()}, 'CRM', r['tea']['CRM']/1e6, 'COL', r['tea']['COL']/1e6, 'FCI', r['tea']['FCI']/1e6)
print('shell t/yr', r['fd']['S']*7920/1000, 'biochar t/yr', r['prod']['biochar']*7920/1000, 'CO2 t', r['lca']['biochar_C_storage_t'])
print(r['energy']['import_kW'], r['energy']['export_kW'], r['energy']['lpg_kW'])
ext['hub_pyro_breakeven_capacity']['char1_cdr150'] = solve(lambda c: hub_npv(c, cdr_price=150, biochar_price=1.0), 3000, 160000)
ext['hub_pyro_breakeven_capacity']['char1'] = solve(lambda c: hub_npv(c, biochar_price=1.0), 3000, 160000)
r50 = m.evaluate(with_(capacity_tpy=50000, cdr_price=150), 'oil+pyro', hub=True)
ext['hub50_detail'] = dict(shell_t=r50['fd']['S'] * 7920 / 1000, biochar_t=r50['prod']['biochar'] * 7920 / 1000,
                           co2_t=r50['lca']['biochar_C_storage_t'], FCI=r50['tea']['FCI'], TCI=r50['tea']['TCI'],
                           NPV=r50['tea']['NPV'], IRR=r50['tea']['IRR'], rev=r50['tea']['rev'], COMd=r50['tea']['COMd'])
json.dump(m.jsonable(ext), open(os.path.join(m.OUT, 'extensions.json'), 'w'), indent=1)
print(ext['hub_pyro_breakeven_capacity'])

# (5) Robustness of the hub and the pyrolysis train (added for the RSC Sustainability version)
# 5a capital-cost threshold for a cheaper (low-tech) pyrolysis train at 3,000 t/yr
ext['pyro_capex_threshold'] = dict(
    base=solve(lambda x: dnpv(with_(pyro_capex_mult=x), 'oil+pyro'), 0.0, 1.0),
    cdr150=solve(lambda x: dnpv(with_(pyro_capex_mult=x, cdr_price=150), 'oil+pyro'), 0.0, 1.0),
    cdr150_char1=solve(lambda x: dnpv(with_(pyro_capex_mult=x, cdr_price=150, biochar_price=1.0), 'oil+pyro'), 0.0, 1.0))
# 5b hub break-even scale under less favourable capital scaling
def hub_be(**kw):
    return solve(lambda c: npv(with_(capacity_tpy=c, **kw), 'oil+pyro', hub=True), 3000, 400000)
ext['hub_scaling_sensitivity'] = {
    name: dict(cdr150=hub_be(cdr_price=150, **kw), char1_cdr150=hub_be(cdr_price=150, biochar_price=1.0, **kw))
    for name, kw in (('exp0.6', {}), ('exp0.7', dict(kiln_exp=0.7)), ('max1000', dict(kiln_max_kgph=1000.0)))}
# 5c carbon balance of a 50 kt/yr pyrolysis hub, including the fuel the shells no longer provide
r = m.evaluate(with_(capacity_tpy=50000, cdr_price=150), 'oil+pyro', hub=True)
H = 7920; S_t = r['fd']['S'] * H / 1000
removal = r['lca']['biochar_C_storage_t']
grid = r['energy']['import_kW'] * H * B['EF_grid'] / 1000
lpg = r['energy']['lpg_kW'] * 3.6 * H * B['EF_LPG'] / 1000
haul = S_t * B['hub_haul_km'] * 0.144 / 1000
ops = grid + lpg + haul
net_per_kg_shell = (removal - ops) / S_t            # t CO2 per t shell = kg/kg
lpg_threshold_MJ = net_per_kg_shell / B['EF_LPG']   # MJ LPG per kg shell that would cancel the net removal
ext['hub_carbon'] = dict(shell_t=S_t, removal_t=removal, grid_t=grid, lpg_t=lpg, haul_t=haul, ops_t=ops,
                         removal_per_kg_shell=removal / S_t, net_per_kg_shell=net_per_kg_shell,
                         lpg_threshold_MJ_per_kg=lpg_threshold_MJ, lpg_threshold_kg_per_kg=lpg_threshold_MJ / 47.3)
json.dump(m.jsonable(ext), open(os.path.join(m.OUT, 'extensions.json'), 'w'), indent=1)
print(json.dumps(m.jsonable({k: ext[k] for k in ('pyro_capex_threshold', 'hub_scaling_sensitivity', 'hub_carbon')}), indent=1))
