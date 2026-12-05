"""
Integrated argan (Argania spinosa) biorefinery — BioSTEAM process model, TEA and LCA
Revision 2 (resubmission). Author: M. Hachhach et al.

What changed versus argan_FINAL.py (see CHANGES.md for the full list):
  * Fruit fractionation corrected to 6 / 42 / 52 wt% kernel / pulp / shell (dried fruit;
    Hallouch et al. 2025, J. Agric. Food Res. 20, 101770). The old 15/75/10 split
    overstated oil output ~2.5x.
  * Ethanol solvent loop closed with a real BioSTEAM recycle (desolventiser + solvent
    recovery evaporator); make-up = losses. OPEX and LCA now use the same make-up flow.
  * Pyrolysis gas burned in the kiln combustor (not in the gas engine); CHP runs on
    biogas only. Explicit site heat and power balance; deficits met by bio-oil, then LPG.
  * AD modelled from pulp composition (Buswell theoretical yields x biodegradability),
    high-solids digester at 25 % TS; no biogas upgrading (biogas is burned raw in CHP).
  * TEA: Turton cost-of-manufacture (COM_d = 0.18 FCI + 2.73 COL + 1.23(CUT+CWT+CRM)),
    Lang 3.63 (solid-fluid), CIT 20 % (Morocco 2026), 10-yr depreciation, ramp-up,
    seasonal feedstock inventory in working capital, contracted kernel extraction cost.
  * LCA: explicit inventory, CH4 leakage/slip, four multifunctionality treatments,
    system-level functional unit (1 t fruit) in addition to 1 kg oil.
  * Uncertainty: Monte Carlo over literature ranges + Spearman rank correlations,
    scenario comparison against an oil-only reference plant.

Run:  python argan_model.py            (writes ./out/)
"""
import os, json, warnings, copy
import numpy as np
import pandas as pd
from scipy.optimize import brentq
from scipy.stats import spearmanr
import biosteam as bst
import thermosteam as tmo

warnings.filterwarnings('ignore')
OUT = os.environ.get('OUT_DIR', os.path.join(os.path.dirname(os.path.abspath(__file__)), 'out'))
os.makedirs(OUT, exist_ok=True)

# ════════════════════════════════════════════════════════════════════════════
# 1. PARAMETERS — single source of truth (base, low, high, source/note)
#    Triangular distributions (low, mode=base, high) in the Monte Carlo.
# ════════════════════════════════════════════════════════════════════════════
P = {
 # --- capacity and operation
 'capacity_tpy':      (3000, None, None, 'Design basis; ~2 % of dried fruit processed nationally (see text)'),
 'hours':             (7920, None, None, '330 d/yr continuous operation from stored dried fruit'),
 # --- feedstock fractionation (dried fruit, wt%)
 'kernel_frac':       (0.060, 0.035, 0.070, 'Hallouch et al. 2025: ~6 kg kernel/100 kg dried fruit; low end ~60 kg fruit/L oil (press reports)'),
 'pulp_share_rest':   (0.447, None, None, 'Pulp : shell = 43 : 52.6 (Hallouch et al. 2025) of non-kernel mass'),
 # --- kernel
 'kernel_oil':        (0.50, 0.48, 0.55, 'Kernel oil content; 6 kg kernel -> 3 L oil (Hallouch 2025) implies ~0.50 at 92 % recovery'),
 'kernel_protein':    (0.22, None, None, 'Press cake 36-48 % protein (Hallouch 2025 Table 1)'),
 'kernel_saponin':    (0.0025, 0.0020, 0.0030, 'Measured 4.56-4.71 mg/g press cake (Lakram 2019; El Kaourat 2025) x cake 54 % of kernel'),
 'kernel_sugars':     (0.05, None, None, 'Soluble carbohydrate, assumption'),
 'kernel_water':      (0.05, None, None, 'Hallouch 2025 (press cake moisture 6-7 %)'),
 'kernel_ash':        (0.03, None, None, 'Press cake ash 4-5 % (Hallouch 2025)'),
 'oil_recovery':      (0.92, 0.88, 0.95, 'Screw-press recovery; consistent with 6 kg kernel -> 2.74 kg oil'),
 # --- saponin extraction
 'LS_ratio':          (10.0, None, None, 'Solvent:cake mass ratio (aqueous ethanol extraction of press cake)'),
 'EtOH_wt':           (0.44, None, None, 'Aqueous ethanol 50 % v/v (= 44 wt%), highest saponin extraction (Taarji 2018; Henry 2013)'),
 'sap_recovery':      (0.85, 0.70, 0.95, 'Saponin extraction recovery, ASSUMPTION (no argan data)'),
 'sugar_coextract':   (0.80, None, None, 'Co-extracted soluble carbohydrate fraction (sets product purity)'),
 'solvent_loss':      (0.03, 0.01, 0.10, 'EtOH fraction lost per pass in each recovery step (desolventiser, evaporator); make-up = losses'),
 'cake_solvent_hold': (1.0, None, None, 'kg solvent retained per kg spent cake before desolventiser'),
 # --- pulp composition (dried pulp, wt%) — Hallouch 2025 Table 1; FAO (sugars)
 'pulp_water':        (0.12, None, None, 'Moisture 8.5-14.3 %'),
 'pulp_ash':          (0.055, None, None, 'Ash 4.1-7 %'),
 'pulp_lipid':        (0.07, None, None, 'Oil 6.4-8.2 %'),
 'pulp_protein':      (0.065, None, None, 'Protein 5-7.8 %'),
 'pulp_cellulose':    (0.194, None, None, 'Cellulose 19.35 %'),
 'pulp_hemi':         (0.068, None, None, 'Hemicellulose 6.75 %'),
 'pulp_lignin':       (0.032, None, None, 'Lignin 3.17 %'),
 'pulp_sugars':       (0.25, None, None, 'Soluble sugars ~20 % fresh basis (FAO/Morton) -> ~25 % dried'),
 # remainder = extractives (tannins, phenolics, latex)
 # --- anaerobic digestion
 'AD_TS':             (0.25, None, None, 'High-solids digestion at 25 % TS'),
 'AD_HRT_d':          (25.0, None, None, 'Hydraulic retention time'),
 'AD_liquor_recycle': (0.70, None, None, 'Share of dilution water supplied by recycled digestate liquor'),
 'BMP_factor':        (1.00, 0.70, 1.15, 'Multiplier on composition-based biodegradability (no measured argan-pulp BMP exists)'),
 'CH4_leak_AD':       (0.020, 0.005, 0.050, 'CH4 lost from digester + digestate storage; measured plants avg 2.4 % (Scheutz & Fredenslund 2019)'),
 'CH4_slip_CHP':      (0.015, 0.005, 0.030, 'Unburned CH4 fraction in gas-engine exhaust'),
 'CHP_eta_e':         (0.36, None, None, 'Small gas engine electrical efficiency (LHV)'),
 'CHP_eta_h':         (0.44, None, None, 'Recoverable heat (LHV)'),
 # --- shell pyrolysis
 'pyro_w':            (0.0, 0.0, 1.0, 'Weight between El Kourdi et al. 2024 (w=0) and Afailal 2024 (w=1) product splits'),
 'shell_water':       (0.075, None, None, 'Nutshell moisture 6.5-8.7 % (Hallouch 2025)'),
 'shell_ash':         (0.025, None, None, 'Nutshell ash 0.2-3.2 %'),
 'pyro_heat_MJkg':    (1.30, 0.50, 2.00, 'Enthalpy for pyrolysis incl. sensible heat, dry basis: 0.78-1.64 (Daugaard & Brown 2003); 0.47-1.12 DSC, 2.0-2.7 heat balance (Li et al. 2025)'),
 'rm_overhead':       (1.23, None, None, 'Turton multiplier on raw materials/utilities (general expenses scale with COM); 1.00 in sensitivity'),
 'pyro_gas_LHV':      (8.0, None, None, 'MJ/kg; CH4 8 / CO 28 / H2 1 / CO2 63 wt% (ASSUMPTION)'),
 'bio_oil_LHV':       (16.0, None, None, 'MJ/kg wet bio-oil (ASSUMPTION)'),
 # --- prices (2026 USD)
 'oil_price':         (50.0, 30.0, 80.0, 'Export unit values USD 42-59/kg 2022-24 (Tridge); crude export EUR 22-25/L (2025)'),
 'fruit_price':       (1.00, 0.35, 1.50, 'Dried fruit 2 MAD/kg pre-2020, 10-12 MAD/kg 2021-24 after droughts (press)'),
 'crack_cost':        (3.0, 2.0, 5.0, 'Contracted manual kernel extraction, USD/kg kernel (~20-50 MAD/kg reported)'),
 'sap_price':         (35.0, 15.0, 80.0, 'USD/kg saponin content, crude extract — ASSUMPTION, no market price found'),
 'biochar_price':     (0.50, 0.20, 1.20, 'USD/kg; wholesale 0.90-2.78, break-even 0.22-0.28 (Nematian et al. 2021) — conservative'),
 'biooil_price':      (0.12, 0.05, 0.20, 'USD/kg, low-grade fuel substitute'),
 'elec_price':        (0.08, 0.07, 0.11, 'USD/kWh ONEE medium-voltage energy charge'),
 'demand_charge':     (50.0, None, None, 'USD/kVA/yr ONEE MV demand charge (~494 MAD/kVA/yr)'),
 'digestate_price':   (0.010, None, None, 'USD/kg solid digestate (25 % TS)'),
 'cake_price':        (0.25, None, None, 'USD/kg desolventised press cake as feed ingredient'),
 'pulp_feed_price':   (0.05, None, None, 'USD/kg pulp sold as fodder (reference plant)'),
 'shell_fuel_price':  (0.05, None, None, 'USD/kg shell sold as fuel; B2B listings up to 0.55 MAD/kg'),
 'EtOH_price':        (1.00, 0.80, 1.40, 'USD/kg industrial ethanol'),
 'LPG_price':         (0.035, None, None, 'USD/MJ backup heat'),
 'water_price':       (0.001, None, None, 'USD/kg'),
 'wage_month':        (620.0, None, None, 'Loaded wage, USD/month (MAD 5,000 + 26 % CNSS)'),
 # --- economics
 'FCI_factor':        (1.00, 0.70, 1.50, 'AACE Class 5 accuracy range on FCI'),
 'lang':              (3.63, None, None, 'Lang factor, solid-fluid plant (Lang 1948, as given in Turton et al. 2009)'),
 'installed_factor':  (1.30, None, None, 'Indirects/contingency on installed-cost packages (AD, CHP)'),
 'CEPCI_2026':        (810.5, None, None, 'CEPCI 2025 annual average (Chem. Eng., Apr 2026)'),
 'CEPCI_2001':        (394.3, None, None, 'CEPCI 2001 annual average (Turton base year)'),
 'discount':          (0.10, None, None, 'Real discount rate'),
 'tax':               (0.20, None, None, 'Moroccan CIT from 1 Jan 2026 (profit < MAD 100 M)'),
 'life':              (20, None, None, 'Operating years'),
 'depr_years':        (10, None, None, 'Straight-line depreciation'),
 'rampup':            (0.70, None, None, 'Capacity utilisation in first operating year'),
 'inventory_months':  (6, None, None, 'Seasonal fruit harvest -> stored feedstock in working capital'),
 # --- LCA emission factors (kg CO2-eq)
 'EF_grid':           (0.551, 0.45, 0.70, 'per kWh, Moroccan grid, IFI harmonised combined margin; lifecycle (Ember) 0.602'),
 'EF_EtOH':           (1.52, 1.25, 2.07, 'per kg ethanol, within range of Munoz et al. 2013 (fossil 1.30)'),
 'EF_tkm':            (0.144, None, None, 'per t.km, lorry 16-32 t (45 g diesel/t.km x 3.195)'),
 'EF_water':          (0.00034, None, None, 'per kg tap water'),
 'EF_LPG':            (0.075, None, None, 'per MJ LPG: combustion 0.0632 (IPCC 2006) + upstream'),
 'GWP_CH4':           (27.0, None, None, 'IPCC AR6 GWP100, non-fossil CH4'),
 'transport_km':      (100.0, 50.0, 200.0, 'Average fruit haul, km'),
 # --- extension scenarios (do not affect the base case)
 'cdr_price':         (0.0, None, None, 'USD/t CO2 for certified biochar carbon removal; scenario 150 (S&P Global, Oct 2025)'),
 'hub_haul_km':       (50.0, None, None, 'Extra residue haul to a regional hub, km'),
 'hub_haul_cost':     (0.10, None, None, 'USD/t.km residue trucking'),
 'hub_staff_core':    (3, None, None, 'Reception/weighing/storage staff at a residue hub (no oil line)'),
 'kiln_exp':          (0.6, None, None, 'Scaling exponent for shell mill and kiln (sensitivity 0.7)'),
 'kiln_max_kgph':     (1e9, None, None, 'Largest single kiln, kg/h shell; above it kilns are numbered up (sensitivity 1,000)'),
 'pyro_capex_mult':   (1.0, None, None, 'Multiplier on pyrolysis-train equipment cost (low-tech kiln threshold)'),
}
BASE = {k: v[0] for k, v in P.items()}
UNCERTAIN = {k: (v[1], v[0], v[2]) for k, v in P.items() if v[1] is not None}

# ════════════════════════════════════════════════════════════════════════════
# 2. CHEMICALS
# ════════════════════════════════════════════════════════════════════════════
_cell = tmo.Chemical('Cellulose')
_trio = tmo.Chemical('Triolein')

def _pseudo(ID, MW, phase, like):
    c = tmo.Chemical(ID, search_db=False, MW=MW, phase=phase, Hf=0.0)
    c.copy_models_from(like, ['V', 'Cn', 'mu', 'kappa'] if phase == 'l' else ['V', 'Cn', 'kappa'])
    c.Tb = 800.0
    return c

chems = tmo.Chemicals([
    'Water', 'Ethanol', 'Methane', 'CO2', 'CO', 'H2',
    tmo.Chemical('Triolein'), tmo.Chemical('Glucose'), tmo.Chemical('Cellulose'),
    _pseudo('Hemicellulose', 132.1, 's', _cell), _pseudo('Lignin', 180.0, 's', _cell),
    _pseudo('Protein', 22.0, 's', _cell), _pseudo('Ash', 60.0, 's', _cell),
    _pseudo('Extractives', 180.0, 's', _cell), _pseudo('Saponin', 956.6, 's', _cell),
    _pseudo('Biochar', 12.0, 's', _cell),
    _pseudo('PulpLipid', 885.4, 'l', _trio), _pseudo('BioOil', 150.0, 'l', _trio),
])
for c in chems:
    if c.ID in ('Triolein',):
        c.at_state('l')
    if c.ID in ('Glucose', 'Cellulose'):
        c.at_state('s')
tmo.settings.set_thermo(chems, cache=True)

# ════════════════════════════════════════════════════════════════════════════
# 3. UNIT OPERATIONS  (each stores design results used by TEA and LCA)
# ════════════════════════════════════════════════════════════════════════════
class ScrewPress(bst.Unit):
    """Cold screw press (expeller). Oil recovery eta; 120 kWh/t kernel."""
    _N_ins = 1; _N_outs = 2
    eta = 0.92
    def _run(self):
        k, = self.ins; oil, cake = self.outs
        cake.copy_like(k)
        oil.empty()
        oil.imass['Triolein'] = k.imass['Triolein'] * self.eta
        oil.imass['Water'] = k.imass['Water'] * 0.10
        cake.imass['Triolein'] -= oil.imass['Triolein']
        cake.imass['Water'] -= oil.imass['Water']
    def _design(self):
        self.design_results['Power kW'] = self.ins[0].F_mass * 0.120

class OilFilter(bst.Unit):
    """Polishing filter; removes water and fines from crude oil."""
    _N_ins = 1; _N_outs = 2
    def _run(self):
        c, = self.ins; oil, res = self.outs
        oil.copy_like(c); res.empty()
        res.imass['Water'] = c.imass['Water'] * 0.9
        oil.imass['Water'] -= res.imass['Water']
    def _design(self):
        self.design_results['Power kW'] = 0.5

class SolidLiquidExtractor(bst.Unit):
    """Stirred aqueous-ethanol extraction of press cake at 60 C.
    Spent cake leaves wet with solvent (cake_hold kg/kg solids)."""
    _N_ins = 2; _N_outs = 2
    sap_rec = 0.85; sug_rec = 0.80; hold = 1.0
    def _run(self):
        cake, solv = self.ins; ext, spent = self.outs
        spent.copy_like(cake); ext.empty()
        for cid, rec in (('Saponin', self.sap_rec), ('Glucose', self.sug_rec)):
            ext.imass[cid] = cake.imass[cid] * rec
            spent.imass[cid] -= ext.imass[cid]
        solids = spent.F_mass - spent.imass['Water']
        tot_solv = solv.imass['Ethanol'] + solv.imass['Water'] + cake.imass['Water']
        retained = min(self.hold * solids, 0.9 * tot_solv)
        f_ret = retained / tot_solv if tot_solv else 0
        spent.imass['Ethanol'] = solv.imass['Ethanol'] * f_ret
        spent.imass['Water'] = (solv.imass['Water'] + cake.imass['Water']) * f_ret
        ext.imass['Ethanol'] = solv.imass['Ethanol'] * (1 - f_ret)
        ext.imass['Water'] = (solv.imass['Water'] + cake.imass['Water']) * (1 - f_ret)
        ext.T = spent.T = 333.15
    def _design(self):
        cake, solv = self.ins
        V = (cake.F_mass + solv.F_mass) / 900 * 1.0 * 1.5   # 1 h residence, 50 % headroom
        self.design_results['Volume m3'] = V
        self.design_results['Power kW'] = 0.5 * V + 1.0
        self.design_results['Heat kW'] = solv.F_mass * 3.0 * 35 / 3600   # heat solvent 25->60 C

class Desolventiser(bst.Unit):
    """Steam desolventiser-toaster: recovers solvent from spent cake.
    loss_frac of the EtOH entering stays with the cake / vents."""
    _N_ins = 1; _N_outs = 2
    loss_frac = 0.01
    def _run(self):
        s, = self.ins; cake, vap = self.outs
        cake.copy_like(s); vap.empty()
        vap.imass['Ethanol'] = s.imass['Ethanol'] * (1 - self.loss_frac)
        solids = s.F_mass - s.imass['Water'] - s.imass['Ethanol']
        w_keep = 0.10 * solids                                  # 10 % moisture meal
        vap.imass['Water'] = max(s.imass['Water'] - w_keep, 0)
        cake.imass['Ethanol'] -= vap.imass['Ethanol']
        cake.imass['Water'] -= vap.imass['Water']
    def _design(self):
        v = self.outs[1]
        latent = v.imass['Ethanol'] * 0.846 + v.imass['Water'] * 2.26   # MJ/h
        self.design_results['Heat kW'] = latent / 3.6 / 0.85
        self.design_results['Power kW'] = 1.5
        self.design_results['Condenser kW'] = latent / 3.6

class SolventRecovery(bst.Unit):
    """Double-effect evaporator + rectifying section. Recovers aqueous ethanol
    overhead for recycle; bottoms = saponin-rich concentrate (30 wt% solids)."""
    _N_ins = 1; _N_outs = 2
    loss_frac = 0.02; economy = 1.7
    def _run(self):
        e, = self.ins; conc, rec = self.outs
        conc.empty(); rec.empty()
        solids = e.imass['Saponin'] + e.imass['Glucose']
        conc.imass['Saponin'] = e.imass['Saponin']; conc.imass['Glucose'] = e.imass['Glucose']
        conc.imass['Water'] = min(solids / 0.30 - solids, e.imass['Water'])
        conc.imass['Ethanol'] = e.imass['Ethanol'] * self.loss_frac   # lost (vents + bottoms)
        rec.imass['Ethanol'] = e.imass['Ethanol'] - conc.imass['Ethanol']
        rec.imass['Water'] = e.imass['Water'] - conc.imass['Water']
    def _design(self):
        r = self.outs[1]
        latent = r.imass['Ethanol'] * 0.846 + r.imass['Water'] * 2.26
        self.design_results['Heat kW'] = latent / 3.6 / self.economy * 1.15   # +15 % reflux/sensible
        self.design_results['Power kW'] = 2.0
        self.design_results['Condenser kW'] = latent / 3.6 / self.economy
        self.design_results['Evap kg/h'] = r.F_mass

class ConcentrateDryer(bst.Unit):
    """Vacuum/spray dryer: concentrate -> powder (5 % moisture); EtOH traces vented."""
    _N_ins = 1; _N_outs = 2
    def _run(self):
        c, = self.ins; pwd, vap = self.outs
        pwd.copy_like(c); vap.empty()
        solids = c.imass['Saponin'] + c.imass['Glucose']
        keep = 0.05 / 0.95 * solids
        vap.imass['Water'] = max(c.imass['Water'] - keep, 0)
        vap.imass['Ethanol'] = c.imass['Ethanol']
        pwd.imass['Water'] -= vap.imass['Water']; pwd.imass['Ethanol'] = 0
    def _design(self):
        v = self.outs[1]
        self.design_results['Heat kW'] = (v.imass['Water'] * 2.26 + v.imass['Ethanol'] * 0.85) / 3.6 / 0.60
        self.design_results['Power kW'] = 1.5
        self.design_results['Water kg/h'] = v.imass['Water']

class HighSolidsAD(bst.Unit):
    """Mesophilic high-solids digester (37 C, 25 % TS). Methane from Buswell
    theoretical yields x component biodegradability x BMP_factor."""
    _N_ins = 2; _N_outs = 2
    # Nm3 CH4/kg (theoretical), biodegradability, CH4 vol fraction of biogas
    Y = {'Glucose': (0.373, 0.90, 0.50), 'Cellulose': (0.415, 0.60, 0.50),
         'Hemicellulose': (0.415, 0.50, 0.50), 'Protein': (0.496, 0.60, 0.55),
         'PulpLipid': (1.014, 0.60, 0.70), 'Extractives': (0.415, 0.20, 0.50)}
    BMP_factor = 1.0; HRT = 25.0; leak = 0.01
    def _run(self):
        pulp, water = self.ins; bg, dg = self.outs
        dg.mix_from([pulp, water]); bg.empty()
        ch4 = co2 = degraded = 0.0; self._VS = 0.0
        for cid, (y, bd, x) in self.Y.items():
            m = pulp.imass[cid]; self._VS += m
            d = m * min(bd * self.BMP_factor, 0.98)
            n_ch4 = d * y
            ch4 += n_ch4 * 0.717
            co2 += n_ch4 * (1 - x) / x * 1.977
            degraded += d
            dg.imass[cid] -= d
        self._VS += pulp.imass['Lignin']
        self._CH4_produced = ch4
        bg.imass['Methane'] = ch4 * (1 - self.leak)
        bg.imass['CO2'] = co2
        dg.imass['Water'] -= (ch4 + co2 - degraded)     # hydrolysis water consumed
        bg.T = dg.T = 310.15
    def _design(self):
        V = sum(s.F_mass for s in self.ins) / 1000 * 24 * self.HRT * 1.2
        self.design_results['Volume m3'] = V
        self.design_results['Power kW'] = 0.005 * V + 6.0     # mixing + feeding + pumps
        feed = sum(s.F_mass for s in self.ins)
        self.design_results['Heat kW'] = feed * 4.0 * 17 / 3600 * 1.25   # 20->37 C + 25 % losses
        self.design_results['Specific CH4 Nm3/kgVS'] = self._CH4_produced / 0.717 / self._VS

class DigestatePress(bst.Unit):
    """Screw press: solid digestate at 25 % TS; liquor partly recycled as dilution water."""
    _N_ins = 1; _N_outs = 2
    def _run(self):
        d, = self.ins; sol, liq = self.outs
        sol.copy_like(d); liq.empty()
        solids = d.F_mass - d.imass['Water']
        w_sol = solids / 0.25 - solids
        liq.imass['Water'] = max(d.imass['Water'] - w_sol, 0)
        sol.imass['Water'] -= liq.imass['Water']
    def _design(self):
        self.design_results['Power kW'] = 2.0

class CHPEngine(bst.Unit):
    """Gas-engine CHP on raw biogas (after H2S scrubbing)."""
    _N_ins = 1; _N_outs = 1
    eta_e = 0.36; eta_h = 0.44; slip = 0.015; LHV = 50.0   # MJ/kg CH4
    def _run(self):
        g, = self.ins; f, = self.outs
        burned = g.imass['Methane'] * (1 - self.slip)
        fuel_kW = g.imass['Methane'] * self.LHV / 3.6
        self.fuel_kW = fuel_kW
        self.power_kW = fuel_kW * self.eta_e
        self.heat_kW = fuel_kW * self.eta_h
        f.empty()
        f.imass['CO2'] = g.imass['CO2'] + burned * 44 / 16
        f.imass['Water'] = burned * 36 / 16
        f.imass['Methane'] = g.imass['Methane'] * self.slip
    def _design(self):
        self.design_results['Electric kW'] = self.power_kW
        self.design_results['Heat kW'] = self.heat_kW
        self.design_results['Power kW'] = 0.04 * self.power_kW   # parasitic

class ShellMill(bst.Unit):
    _N_ins = 1; _N_outs = 1
    def _run(self):
        self.outs[0].copy_like(self.ins[0])
    def _design(self):
        self.design_results['Power kW'] = self.ins[0].F_mass * 0.030

class RotaryKilnPyrolysis(bst.Unit):
    """Slow pyrolysis at 470-490 C. Product split (dry feed basis) interpolated between
    El Kourdi et al. 2024 (w=0) and Afailal et al. 2024 (w=1). Pyrolysis gas is burned in
    the kiln combustor (eta 0.75) to supply the reaction heat."""
    _N_ins = 1; _N_outs = 3
    w = 0.0; q_MJkg = 1.30; gas_LHV = 8.0
    SPLIT_A = (0.3799, 0.2545, 0.3656)   # char, oil, gas
    SPLIT_B = (0.31, 0.53, 0.16)
    def _run(self):
        s, = self.ins; bc, bo, gas = self.outs
        for o in self.outs: o.empty()
        w = self.w
        ybc, ybo, yg = [(1 - w) * a + w * b for a, b in zip(self.SPLIT_A, self.SPLIT_B)]
        dry = s.F_mass - s.imass['Water']; ash = s.imass['Ash']
        bc.imass['Ash'] = ash; bc.imass['Biochar'] = max(dry * ybc - ash, 0)
        bo.imass['BioOil'] = dry * ybo * 0.70
        bo.imass['Water'] = dry * ybo * 0.30 + s.imass['Water']
        g = dry * yg
        gas.imass['Methane'] = 0.08 * g; gas.imass['CO'] = 0.28 * g
        gas.imass['H2'] = 0.01 * g; gas.imass['CO2'] = 0.63 * g
        self._dry = dry; self._gas = g; self._split = (ybc, ybo, yg)
    def _design(self):
        need = (self._dry * self.q_MJkg + self.ins[0].imass['Water'] * 2.6) / 3.6    # kW
        avail = self._gas * self.gas_LHV / 3.6 * 0.75
        self.design_results['Heat demand kW'] = need
        self.design_results['Gas heat available kW'] = avail
        self.design_results['Heat kW'] = max(need - avail, 0)          # deficit to site
        self.design_results['Surplus heat kW'] = max(avail - need, 0)
        self.design_results['Power kW'] = self.ins[0].F_mass * 0.020 + 2.0
        self.design_results['Condenser kW'] = self.outs[1].F_mass * 1.2 / 3.6

# ════════════════════════════════════════════════════════════════════════════
# 4. FLOWSHEET BUILDER
# ════════════════════════════════════════════════════════════════════════════
def fractions(p):
    k = p['kernel_frac']; pulp = (1 - k) * p['pulp_share_rest']; shell = 1 - k - pulp
    return k, pulp, shell

CONFIGS = {'integrated': {'sap', 'ad', 'pyro'}, 'oil_only': set(), 'oil+sap': {'sap'},
           'oil+AD': {'ad'}, 'oil+pyro': {'pyro'}}
STAFF = {'core': 8, 'sap': 5, 'ad': 5, 'pyro': 6}

def build(p, config='integrated'):
    """config: key of CONFIGS (which by-product trains are added to the oil core)"""
    trains = CONFIGS[config]
    bst.main_flowsheet.clear()
    F = p['capacity_tpy'] * 1000 / p['hours']
    kf, pf, sf = fractions(p)
    K, Pm, S = F * kf, F * pf, F * sf
    kc = dict(Triolein=p['kernel_oil'], Protein=p['kernel_protein'], Saponin=p['kernel_saponin'],
              Glucose=p['kernel_sugars'], Water=p['kernel_water'], Ash=p['kernel_ash'])
    kc['Cellulose'] = 1 - sum(kc.values())
    kernel = bst.Stream('kernels', units='kg/hr', **{c: K * x for c, x in kc.items()})
    pc = dict(Water=p['pulp_water'], Ash=p['pulp_ash'], PulpLipid=p['pulp_lipid'], Protein=p['pulp_protein'],
              Cellulose=p['pulp_cellulose'], Hemicellulose=p['pulp_hemi'], Lignin=p['pulp_lignin'],
              Glucose=p['pulp_sugars'])
    pc['Extractives'] = 1 - sum(pc.values())
    pulp = bst.Stream('pulp', units='kg/hr', **{c: Pm * x for c, x in pc.items()})
    sc = dict(Water=p['shell_water'], Ash=p['shell_ash'])
    rest = 1 - sum(sc.values())
    sc.update(Cellulose=0.40 * rest, Hemicellulose=0.20 * rest, Lignin=0.33 * rest, Extractives=0.07 * rest)
    shell = bst.Stream('shell', units='kg/hr', **{c: S * x for c, x in sc.items()})

    U = {}
    U['P101'] = ScrewPress('P101', ins=kernel, outs=('crude_oil', 'press_cake')); U['P101'].eta = p['oil_recovery']
    U['F101'] = OilFilter('F101', ins=U['P101'] - 0, outs=('argan_oil', 'filter_water'))
    units = [U['P101'], U['F101']]

    if 'sap' in trains:
        makeup = bst.Stream('EtOH_makeup', units='kg/hr')
        recycle = bst.Stream('recovered_solvent', units='kg/hr')
        M101 = bst.Mixer('M101', ins=(makeup, recycle), outs='solvent')
        cake_in = U['P101'].outs[1]
        def adjust_makeup():
            tgt = p['LS_ratio'] * cake_in.F_mass
            e_t, w_t = tgt * p['EtOH_wt'], tgt * (1 - p['EtOH_wt'])
            makeup.imass['Ethanol'] = max(e_t - recycle.imass['Ethanol'], 0)
            makeup.imass['Water'] = max(w_t - recycle.imass['Water'], 0)
        M101.add_specification(adjust_makeup, run=True)
        E101 = SolidLiquidExtractor('E101', ins=(cake_in, M101 - 0), outs=('extract', 'spent_cake'))
        E101.sap_rec = p['sap_recovery']; E101.sug_rec = p['sugar_coextract']; E101.hold = p['cake_solvent_hold']
        D101 = Desolventiser('D101', ins=E101 - 1, outs=('meal', 'cake_vapour'))
        E102 = SolventRecovery('E102', ins=E101 - 0, outs=('sap_concentrate', 'overhead'))
        # split overall loss between desolventiser and recovery (1/3 : 2/3)
        D101.loss_frac = p['solvent_loss']
        E102.loss_frac = p['solvent_loss']
        M102 = bst.Mixer('M102', ins=(D101 - 1, E102 - 1), outs=recycle)
        S101 = ConcentrateDryer('S101', ins=E102 - 0, outs=('saponin_powder', 'dryer_vapour'))
        U.update(M101=M101, E101=E101, D101=D101, E102=E102, M102=M102, S101=S101)
        units += [M101, E101, D101, E102, M102, S101]

    if 'ad' in trains:
        dil = bst.Stream('AD_dilution', units='kg/hr')
        solids = pulp.F_mass - pulp.imass['Water']
        dil.imass['Water'] = solids / p['AD_TS'] - pulp.F_mass
        R201 = HighSolidsAD('R201', ins=(pulp, dil), outs=('biogas', 'digestate'))
        R201.BMP_factor = p['BMP_factor']; R201.HRT = p['AD_HRT_d']; R201.leak = p['CH4_leak_AD']
        S201 = DigestatePress('S201', ins=R201 - 1, outs=('solid_digestate', 'liquor'))
        G201 = CHPEngine('G201', ins=R201 - 0, outs='flue')
        G201.eta_e = p['CHP_eta_e']; G201.eta_h = p['CHP_eta_h']; G201.slip = p['CH4_slip_CHP']
        U.update(R201=R201, S201=S201, G201=G201)
        units += [R201, S201, G201]

    if 'pyro' in trains:
        M301 = ShellMill('M301', ins=shell, outs='ground_shell')
        K301 = RotaryKilnPyrolysis('K301', ins=M301 - 0, outs=('biochar', 'bio_oil', 'pyro_gas'))
        K301.w = p['pyro_w']; K301.q_MJkg = p['pyro_heat_MJkg']; K301.gas_LHV = p['pyro_gas_LHV']
        U.update(M301=M301, K301=K301)
        units += [M301, K301]

    sys = bst.System.from_units('argan', units)
    sys.set_tolerance(mol=1e-6, rmol=1e-6, maxiter=200)
    return sys, U, dict(F=F, K=K, Pm=Pm, S=S, kernel=kernel, pulp=pulp, shell=shell)

# ════════════════════════════════════════════════════════════════════════════
# 5. ENERGY BALANCE, TEA, LCA
# ════════════════════════════════════════════════════════════════════════════
def cepci(p):  # 2001 -> 2026
    return p['CEPCI_2026'] / p['CEPCI_2001']

def dr(U, key, item, default=0.0):
    return U[key].design_results.get(item, default) if key in U else default

def evaluate(p, config='integrated', hub=False):
    """hub=True: stand-alone regional residue plant. No oil line; it buys the residues of
    the trains present at their current outlet prices (fodder, fuel, feed) plus haulage."""
    sys, U, fd = build(p, config)
    sys.simulate()
    if 'M101' in U:   # converge the solvent recycle explicitly (fixed point on make-up)
        mk = bst.main_flowsheet.stream['EtOH_makeup']
        for _ in range(500):
            prev = mk.imass['Ethanol']
            sys.simulate()
            if abs(mk.imass['Ethanol'] - prev) < 1e-7:
                break
        lost = U['D101'].outs[0].imass['Ethanol'] + U['S101'].outs[1].imass['Ethanol']
        assert abs(lost - mk.imass['Ethanol']) < 1e-4 * max(1, lost), (lost, mk.imass['Ethanol'])
    for u in U.values():
        u._design()
    H = p['hours']
    oil = U['F101'].outs[0]; cake = U['P101'].outs[1]
    has_sap = 'E101' in U; has_ad = 'R201' in U; has_py = 'K301' in U

    # ---------- products (kg/h)
    prod = {'oil': oil.imass['Triolein']}
    if has_sap:
        pw = U['S101'].outs[0]
        prod['saponin'] = pw.imass['Saponin']; prod['sap_powder'] = pw.F_mass
        prod['meal'] = U['D101'].outs[0].F_mass
        makeup = bst.main_flowsheet.stream['EtOH_makeup']
        prod['EtOH_makeup'] = makeup.imass['Ethanol']; prod['solvent_water_makeup'] = makeup.imass['Water']
        prod['solvent_circ'] = U['M101'].outs[0].F_mass
        prod['EtOH_circ'] = U['M101'].outs[0].imass['Ethanol']
    else:
        prod['cake_feed'] = cake.F_mass
    if has_ad:
        prod['CH4'] = U['R201'].outs[0].imass['Methane']
        prod['CH4_produced'] = U['R201']._CH4_produced
        prod['digestate'] = U['S201'].outs[0].F_mass
        prod['liquor'] = U['S201'].outs[1].F_mass
        prod['AD_dilution'] = U['R201'].ins[1].F_mass
        prod['spec_CH4'] = dr(U, 'R201', 'Specific CH4 Nm3/kgVS')
    else:
        prod['pulp_feed'] = fd['Pm']
    if has_py:
        prod['biochar'] = U['K301'].outs[0].F_mass
        prod['bio_oil'] = U['K301'].outs[1].F_mass
        prod['pyro_gas'] = U['K301'].outs[2].F_mass
    else:
        prod['shell_fuel'] = fd['S']

    # ---------- heat & power balance (kW)
    power_dem = sum(u.design_results.get('Power kW', 0) for k_, u in U.items()
                    if not (hub and k_ in ('P101', 'F101'))) + 8.0   # + site services
    heat_dem = {k: dr(U, k, 'Heat kW') for k in ('E101', 'D101', 'E102', 'S101', 'R201', 'K301')}
    heat_dem = {k: v for k, v in heat_dem.items() if v > 0}
    Q_dem = sum(heat_dem.values())
    P_gen = U['G201'].power_kW if has_ad else 0.0
    Q_chp = U['G201'].heat_kW if has_ad else 0.0
    Q_pyro_surplus = dr(U, 'K301', 'Surplus heat kW')
    Q_avail = Q_chp + Q_pyro_surplus
    deficit = max(Q_dem - Q_avail, 0)
    bio_oil_burn = 0.0; lpg_kW = 0.0
    if deficit > 0 and has_py:
        max_bo = prod['bio_oil'] * p['bio_oil_LHV'] / 3.6 * 0.85
        used = min(deficit, max_bo)
        bio_oil_burn = used / 0.85 * 3.6 / p['bio_oil_LHV']   # kg/h
        deficit -= used
    lpg_kW = deficit / 0.90
    bio_oil_sold = prod.get('bio_oil', 0) - bio_oil_burn
    net_elec = P_gen - power_dem           # + export / - import
    export_kW = max(net_elec, 0); import_kW = max(-net_elec, 0)
    cond_kW = sum(u.design_results.get('Condenser kW', 0) for u in U.values())
    cooling_water = cond_kW * 3.6 / 2.4 * 1.2          # kg/h evaporative make-up
    fresh_water = (prod.get('AD_dilution', 0) * (1 - p['AD_liquor_recycle'])
                   + prod.get('solvent_water_makeup', 0) + cooling_water)
    energy = dict(power_demand_kW=power_dem, power_gen_kW=P_gen, export_kW=export_kW, import_kW=import_kW,
                  heat_demand_kW=Q_dem, heat_by_unit=heat_dem, chp_heat_kW=Q_chp,
                  pyro_surplus_kW=Q_pyro_surplus, bio_oil_burned=bio_oil_burn, lpg_kW=lpg_kW,
                  cooling_water=cooling_water, fresh_water=fresh_water,
                  chp_fuel_kW=(U['G201'].fuel_kW if has_ad else 0.0),
                  pyro_heat_demand_kW=dr(U, 'K301', 'Heat demand kW'),
                  pyro_gas_heat_kW=dr(U, 'K301', 'Gas heat available kW'))

    # ---------- capital cost
    cf = cepci(p); pce = {}; inst = {}
    Kh = fd['K']
    pce['Screw press'] = 85000 * (max(Kh, 5) / 500) ** 0.6 * cf
    pce['Oil filter & storage'] = 25000 * cf
    if has_sap:
        V = dr(U, 'E101', 'Volume m3')
        pce['Extraction vessel + agitator'] = (40000 * max(V, 0.5) ** 0.6 + 8000) * cf
        pce['Desolventiser'] = 60000 * (max(prod['meal'], 5) / 50) ** 0.6
        ld = dr(U, 'E102', 'Heat kW')
        pce['Solvent recovery (2-effect evap. + rectifier)'] = 120000 * (max(ld, 5) / 50) ** 0.6 * cf + 80000
        pce['Concentrate dryer'] = 70000 * (max(dr(U, 'S101', 'Water kg/h'), 2) / 20) ** 0.6
        pce['Solvent storage (ATEX)'] = 50000
    if has_ad:
        inst['Digester (installed)'] = 1000.0 * dr(U, 'R201', 'Volume m3')
        pce['Gas holder, H2S scrubber, flare'] = 120000 * (max(prod['CH4'], 2) / 20) ** 0.6
        pce['Digestate screw press'] = 40000
        inst['CHP gas engine (installed)'] = 800 * max(P_gen, 20) * cf
    if has_py:
        ke = p.get('kiln_exp', 0.6); nk = int(np.ceil(fd['S'] / p.get('kiln_max_kgph', 1e9)))
        pm = p.get('pyro_capex_mult', 1.0)
        pce['Shell mill & conveyors'] = 30000 * (max(fd['S'], 20) / 200) ** ke * pm
        pce['Rotary kiln + combustor'] = nk * 350000 * (max(fd['S'] / nk, 10) / 200) ** ke * cf * pm
        pce['Vapour condenser'] = nk * 80000 * cf * pm
        pce['Char silo & bio-oil tank'] = 30000 * cf * pm
    if lpg_kW > 1:
        pce['Backup LPG boiler'] = 40000 * (lpg_kW / 100) ** 0.6
    if hub:
        pce.pop('Screw press'); pce.pop('Oil filter & storage')
        pce['Residue reception & storage'] = 60000 * (max(fd['F'], 100) / 379) ** 0.6 * cf
    PCE = sum(pce.values()); INST = sum(inst.values())
    FCI = (PCE * p['lang'] + INST * p['installed_factor']) * p['FCI_factor']

    # ---------- operating cost (Turton COM_d)
    fruit_kgph = fd['F']
    if hub:
        res_kg = ((cake.F_mass if has_sap else 0) + (fd['Pm'] if has_ad else 0) + (fd['S'] if has_py else 0))
        res_cost = ((cake.F_mass * p['cake_price'] if has_sap else 0) + (fd['Pm'] * p['pulp_feed_price'] if has_ad else 0)
                    + (fd['S'] * p['shell_fuel_price'] if has_py else 0)) + res_kg / 1000 * p['hub_haul_km'] * p['hub_haul_cost']
        CRM = (res_cost + prod.get('EtOH_makeup', 0) * p['EtOH_price']) * H + (8000 if has_ad else 0) + 12000
        feed_cost_yr = res_cost * H
    else:
        CRM = (fruit_kgph * p['fruit_price'] + Kh * p['crack_cost']
               + prod.get('EtOH_makeup', 0) * p['EtOH_price']) * H + (8000 if has_ad else 0) + 12000
        feed_cost_yr = fruit_kgph * p['fruit_price'] * H
    CUT = (import_kW * p['elec_price'] + lpg_kW * 3.6 * p['LPG_price'] + fresh_water * p['water_price']) * H
    CUT += power_dem / 0.9 * p['demand_charge']   # contracted MV capacity (also needed as standby for CHP)
    CWT = prod.get('liquor', 0) * (1 - p['AD_liquor_recycle']) * H * 0.0005
    staff = (p.get('hub_staff_core', 3) if hub else STAFF['core']) + sum(STAFF[t] for t in CONFIGS[config])
    if hub:   # labour scales weakly with throughput (exponent 0.25 relative to 3,000 t/yr)
        staff *= max(p['capacity_tpy'] / 3000, 1) ** 0.25
    COL = staff * p['wage_month'] * 12
    COMd = 0.18 * FCI + 2.73 * COL + 1.23 * (CUT + CWT) + p['rm_overhead'] * CRM
    var_cost = 1.23 * (CUT + CWT) + p['rm_overhead'] * CRM      # scales with throughput in ramp-up year

    # ---------- revenue
    rev = {'Argan oil': 0.0 if hub else prod['oil'] * p['oil_price'] * H}
    if has_sap:
        rev['Saponin extract'] = prod['saponin'] * p['sap_price'] * H
        rev['Press meal (feed)'] = prod['meal'] * p['cake_price'] * H
    elif not hub:
        rev['Press cake (feed)'] = prod['cake_feed'] * p['cake_price'] * H
    if has_ad:
        rev['Solid digestate'] = prod['digestate'] * p['digestate_price'] * H
    elif not hub:
        rev['Pulp (fodder)'] = prod['pulp_feed'] * p['pulp_feed_price'] * H
    if has_py:
        rev['Biochar'] = prod['biochar'] * p['biochar_price'] * H
        rev['Bio-oil'] = max(bio_oil_sold, 0) * p['biooil_price'] * H
        if p.get('cdr_price', 0) > 0:
            rev['Biochar CDR credits'] = prod['biochar'] * H * 0.75 * 0.80 * 44 / 12 / 1000 * p['cdr_price']
    elif not hub:
        rev['Shell (fuel)'] = prod['shell_fuel'] * p['shell_fuel_price'] * H
    rev['Electricity export'] = export_kW * p['elec_price'] * H
    REV = sum(rev.values())

    # ---------- discounted cash flow
    WC = p['inventory_months'] / 12 * feed_cost_yr + COMd / 12
    def dcf(oil_price=None):
        R = REV if oil_price is None else REV - rev['Argan oil'] + prod['oil'] * oil_price * H
        cfs = [-0.6 * FCI, -0.4 * FCI - WC]
        cum_loss = 0.0
        for yr in range(1, p['life'] + 1):
            u = p['rampup'] if yr == 1 else 1.0
            ebitda = R * u - (COMd - var_cost * (1 - u))
            depr = FCI / p['depr_years'] if yr <= p['depr_years'] else 0.0
            taxable = ebitda - depr + cum_loss
            if taxable < 0:
                cum_loss = taxable; tax = 0.0
            else:
                cum_loss = 0.0; tax = taxable * p['tax']
            cf_ = ebitda - tax
            if yr == p['life']:
                cf_ += WC
            cfs.append(cf_)
        return cfs
    def npv(cfs, r=p['discount']):
        return sum(c / (1 + r) ** i for i, c in enumerate(cfs))
    cfs = dcf(); NPV = npv(cfs)
    try:
        IRR = brentq(lambda r: npv(cfs, r), -0.5, 5.0)
    except ValueError:
        IRR = float('nan')
    try:
        MSP = float('nan') if hub else brentq(lambda op: npv(dcf(op)), 0.0, 1000.0)
    except ValueError:
        MSP = float('nan')
    cum = np.cumsum(cfs); PBy = next((i - 1 for i, c in enumerate(cum) if c > 0 and i >= 2), float('nan'))
    tea = dict(PCE=PCE, INST=INST, FCI=FCI, WC=WC, TCI=FCI + WC, pce=pce, inst=inst,
               CRM=CRM, CUT=CUT, CWT=CWT, COL=COL, COMd=COMd, REV=REV, rev=rev,
               EBITDA=REV - COMd, NPV=NPV, IRR=IRR, MSP=MSP, payback_yr=PBy, cfs=cfs,
               fruit_cost=fruit_kgph * p['fruit_price'] * H, crack_cost=Kh * p['crack_cost'] * H,
               EtOH_cost=prod.get('EtOH_makeup', 0) * p['EtOH_price'] * H,
               cost_per_kg_oil=COMd / (prod['oil'] * H))

    # ---------- LCA inventory (per year) and GWP100
    tkm = p['capacity_tpy'] * p['transport_km']
    inv = {
        'Fruit transport (t.km)': tkm,
        'Grid electricity import (kWh)': import_kW * H,
        'Electricity export (kWh)': export_kW * H,
        'Ethanol make-up (kg)': prod.get('EtOH_makeup', 0) * H,
        'Fresh water (kg)': fresh_water * H,
        'LPG backup heat (MJ)': lpg_kW * 3.6 * H,
        'CH4 leaked, digester (kg)': (prod.get('CH4_produced', 0) - prod.get('CH4', 0)) * H,
        'CH4 slip, CHP (kg)': prod.get('CH4', 0) * p['CH4_slip_CHP'] * H,
    }
    gwp = {
        'Fruit transport': tkm * p['EF_tkm'],
        'Grid electricity': inv['Grid electricity import (kWh)'] * p['EF_grid'],
        'Ethanol make-up': inv['Ethanol make-up (kg)'] * p['EF_EtOH'],
        'Process water': inv['Fresh water (kg)'] * p['EF_water'],
        'LPG backup heat': inv['LPG backup heat (MJ)'] * p['EF_LPG'],
        'CH4 leakage & slip': (inv['CH4 leaked, digester (kg)'] + inv['CH4 slip, CHP (kg)']) * p['GWP_CH4'],
    }
    G_total = sum(gwp.values())
    credit_elec = inv['Electricity export (kWh)'] * p['EF_grid']
    oil_yr = prod['oil'] * H
    # multifunctionality treatments (burden per kg oil)
    econ_share = rev['Argan oil'] / REV
    mass_out = {'oil': oil_yr, 'saponin': prod.get('sap_powder', 0) * H, 'meal': prod.get('meal', prod.get('cake_feed', 0)) * H,
                'biochar': prod.get('biochar', 0) * H, 'bio_oil': max(bio_oil_sold, 0) * H,
                'digestate': prod.get('digestate', 0) * H, 'pulp': prod.get('pulp_feed', 0) * H,
                'shell': prod.get('shell_fuel', 0) * H}
    mass_share = oil_yr / sum(mass_out.values())
    lca = dict(inventory=inv, gwp_contrib=gwp, G_total=G_total, credit_elec=credit_elec,
               econ_share=econ_share, mass_share=mass_share,
               GWP_econ=G_total * econ_share / oil_yr,
               GWP_mass=G_total * mass_share / oil_yr,
               GWP_all_to_oil=G_total / oil_yr,
               GWP_sysexp=(G_total - credit_elec) / oil_yr,
               GWP_per_t_fruit=G_total / p['capacity_tpy'],
               GWP_per_t_fruit_net=(G_total - credit_elec) / p['capacity_tpy'],
               water_per_kg_oil_econ=fresh_water * H * econ_share / oil_yr,
               water_per_t_fruit=fresh_water * H / p['capacity_tpy'],
               biochar_C_storage_t=prod.get('biochar', 0) * H * 0.75 * 0.80 * 44 / 12 / 1000)
    return dict(p=p, config=config, prod=prod, energy=energy, tea=tea, lca=lca,
                fd={k: v for k, v in fd.items() if isinstance(v, float)},
                units={k: dict(v.design_results) for k, v in U.items()},
                streams=stream_table(U) if config == 'integrated' else None,
                pyro_split=getattr(U.get('K301'), '_split', None))

def stream_table(U):
    rows = []
    seen = set()
    for u in U.values():
        for s in list(u.ins) + list(u.outs):
            if s is None or s.ID in seen or s.F_mass <= 0:
                continue
            seen.add(s.ID)
            comp = {c: s.imass[c] for c in chems.IDs if s.imass[c] > 1e-6}
            main = ', '.join(f'{c} {m / s.F_mass * 100:.0f}%' for c, m in sorted(comp.items(), key=lambda x: -x[1])[:3])
            rows.append(dict(Stream=s.ID, **{'Flow (kg/h)': round(s.F_mass, 2), 'T (C)': round(s.T - 273.15, 0),
                             'Main components (wt%)': main}))
    return rows

# ════════════════════════════════════════════════════════════════════════════
# 6. MONTE CARLO + SENSITIVITY
# ════════════════════════════════════════════════════════════════════════════
def monte_carlo(n=1000, seed=42):
    rng = np.random.default_rng(seed)
    rows = []
    for i in range(n):
        p = dict(BASE)
        for k, (lo, mode, hi) in UNCERTAIN.items():
            if k == 'pyro_w':
                p[k] = rng.uniform(lo, hi)
            else:
                p[k] = rng.triangular(lo, mode, hi) if hi > lo else mode
        try:
            r = evaluate(p); r0 = evaluate(p, 'oil_only')
        except Exception as ex:
            continue
        rows.append({**{k: p[k] for k in UNCERTAIN}, 'NPV': r['tea']['NPV'], 'MSP': r['tea']['MSP'],
                     'NPV_oil_only': r0['tea']['NPV'], 'dNPV': r['tea']['NPV'] - r0['tea']['NPV'],
                     'MSP_oil_only': r0['tea']['MSP'], 'GWP_econ_oil_only': r0['lca']['GWP_econ'],
                     'IRR': r['tea']['IRR'], 'GWP_econ': r['lca']['GWP_econ'],
                     'GWP_all_to_oil': r['lca']['GWP_all_to_oil'],
                     'GWP_t_fruit': r['lca']['GWP_per_t_fruit']})
    return pd.DataFrame(rows)

def oat(base_res, keys):
    out = []
    for k in keys:
        lo, mode, hi = UNCERTAIN[k]
        vals = []
        for v in (lo, hi):
            p = dict(BASE); p[k] = v
            r = evaluate(p)
            vals.append((r['tea']['NPV'], r['lca']['GWP_econ']))
        out.append(dict(param=k, low=lo, high=hi, NPV_low=vals[0][0], NPV_high=vals[1][0],
                        GWP_low=vals[0][1], GWP_high=vals[1][1]))
    return pd.DataFrame(out)

# ════════════════════════════════════════════════════════════════════════════
# 7. MAIN
# ════════════════════════════════════════════════════════════════════════════
def jsonable(o):
    if isinstance(o, dict):
        return {str(k): jsonable(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [jsonable(v) for v in o]
    if isinstance(o, (np.floating, float)):
        return None if (isinstance(o, float) and np.isnan(o)) else float(o)
    if isinstance(o, (np.integer,)):
        return int(o)
    return o

if __name__ == '__main__':
    import sys as _s
    N_MC = int(os.environ.get('N_MC', 1000))
    res = {}
    for cfg in CONFIGS:
        res[cfg] = evaluate(dict(BASE), cfg)
        t = res[cfg]['tea']; l = res[cfg]['lca']
        print(f"{cfg:12s} NPV={t['NPV']/1e6:7.2f} M  IRR={t['IRR']*100 if t['IRR']==t['IRR'] else float('nan'):6.1f}%  "
              f"MSP={t['MSP']:6.1f} $/kg  FCI={t['FCI']/1e6:5.2f} M  REV={t['REV']/1e6:5.2f}  COM={t['COMd']/1e6:5.2f}  "
              f"GWP_econ={l['GWP_econ']:.3f}  GWP_all={l['GWP_all_to_oil']:.3f}")
    # solvent-recovery sensitivity (answers reviewer: loss 1 %..100 %)
    etoh = []
    for loss in (0.01, 0.03, 0.05, 0.10, 0.25, 0.50, 1.00):
        p = dict(BASE); p['solvent_loss'] = loss
        r = evaluate(p)
        etoh.append(dict(loss=loss, EtOH_makeup_kgph=r['prod']['EtOH_makeup'], GWP_econ=r['lca']['GWP_econ'],
                         GWP_all_to_oil=r['lca']['GWP_all_to_oil'], NPV=r['tea']['NPV'], MSP=r['tea']['MSP']))
    # capacity scenarios
    cap = []
    for c in (1000, 3000, 5000, 10000):
        p = dict(BASE); p['capacity_tpy'] = c
        r = evaluate(p)
        cap.append(dict(capacity=c, FCI=r['tea']['FCI'], NPV=r['tea']['NPV'], MSP=r['tea']['MSP'],
                        IRR=r['tea']['IRR'], GWP_econ=r['lca']['GWP_econ']))
    # 2-D map oil price x fruit price
    grid_oil = np.linspace(25, 100, 16); grid_fruit = np.linspace(0.3, 1.5, 13)
    npv_map = np.zeros((len(grid_fruit), len(grid_oil)))
    for i, fp in enumerate(grid_fruit):
        p = dict(BASE); p['fruit_price'] = fp
        r = evaluate(p)
        npv0 = r['tea']['NPV']
        for j, op in enumerate(grid_oil):
            p2 = dict(p); p2['oil_price'] = op
            npv_map[i, j] = evaluate(p2)['tea']['NPV']
    # saponin: break-even price for the saponin train, and upper-bound content scenario (4.2 % of cake)
    def dnpv_sap(price, sap=None):
        q = dict(BASE); q['sap_price'] = price
        if sap is not None: q['kernel_saponin'] = sap
        return evaluate(q, 'oil+sap')['tea']['NPV'] - evaluate(q, 'oil_only')['tea']['NPV']
    try:
        be_sap = brentq(lambda pr: dnpv_sap(pr), 1, 1e5)
    except ValueError:
        be_sap = float('nan')
    q = dict(BASE); r_s = evaluate(q)
    saponin = dict(breakeven_price=be_sap, extract_purity=r_s['prod']['saponin'] / r_s['prod']['sap_powder'])
    # pre-drought fruit price scenario
    q = dict(BASE); q['fruit_price'] = 0.20
    predrought = {c: dict(NPV=evaluate(q, c)['tea']['NPV'], MSP=evaluate(q, c)['tea']['MSP']) for c in CONFIGS}
    q = dict(BASE); q['rm_overhead'] = 1.0
    no_rm_overhead = {c: dict(NPV=evaluate(q, c)['tea']['NPV'], MSP=evaluate(q, c)['tea']['MSP']) for c in CONFIGS}
    oat_df = oat(res['integrated'], list(UNCERTAIN.keys()))
    mc = monte_carlo(N_MC)
    spear = {}
    for tgt in ('NPV', 'MSP', 'GWP_econ', 'dNPV'):
        spear[tgt] = {k: spearmanr(mc[k], mc[tgt]).correlation for k in UNCERTAIN}
    mc.to_csv(os.path.join(OUT, 'monte_carlo.csv'), index=False)
    pd.DataFrame(res['integrated']['streams']).to_csv(os.path.join(OUT, 'stream_table.csv'), index=False)
    oat_df.to_csv(os.path.join(OUT, 'oat.csv'), index=False)
    summary = dict(
        base={k: jsonable({kk: vv for kk, vv in v.items() if kk not in ('p',)}) for k, v in res.items()},
        etoh_sensitivity=etoh, capacity=cap, saponin=saponin, predrought=predrought, no_rm_overhead=no_rm_overhead,
        npv_map=dict(oil=grid_oil.tolist(), fruit=grid_fruit.tolist(), npv=npv_map.tolist()),
        spearman=spear,
        mc_stats={c: dict(p5=float(mc[c].quantile(.05)), p50=float(mc[c].median()), p95=float(mc[c].quantile(.95)),
                         mean=float(mc[c].mean())) for c in ('NPV', 'MSP', 'GWP_econ', 'GWP_all_to_oil', 'GWP_t_fruit',
                                                                 'NPV_oil_only', 'MSP_oil_only', 'dNPV', 'GWP_econ_oil_only')},
        prob_npv_pos=float((mc['NPV'] > 0).mean()), prob_npv_pos_oil_only=float((mc['NPV_oil_only'] > 0).mean()),
        prob_dnpv_pos=float((mc['dNPV'] > 0).mean()), n_mc=len(mc),
        params={k: dict(base=v[0], low=v[1], high=v[2], note=v[3]) for k, v in P.items()},
    )
    with open(os.path.join(OUT, 'results.json'), 'w') as f:
        json.dump(jsonable(summary), f, indent=1)
    print('MC n =', len(mc), ' P(NPV>0) =', summary['prob_npv_pos'])
    print(json.dumps(summary['mc_stats'], indent=1))
