"""Supplementary Information (.docx): full parameter table, streams, costs, inventories, sensitivities."""
import os, json
import pandas as pd
from docx_helpers import new_doc, para, table
import argan_model as m

OUT = m.OUT
R = json.load(open(os.path.join(OUT, 'results.json')))
B = R['base']; I = B['integrated']; H = m.BASE['hours']
d = new_doc()
para(d, '**Electronic Supplementary Information (ESI)**', align='center', size=14)
para(d, 'Does whole-fruit valorisation pay? Techno-economic analysis and carbon footprint of argan (§Argania spinosa§) biorefinery options, from integrated plants to a regional residue hub', align='center', size=11)
para(d, 'Mouad Hachhach', align='center', size=10)

d.add_heading('S1 Unit-model details', 2)
for txt in [
 '**Screw press (P-101) and filter (F-101).** Oil recovery 92 % of kernel oil; 10 % of kernel moisture leaves with the crude oil and 90 % of that is removed by the polishing filter. Press power 120 kWh/t kernel.',
 '**Extractor (E-101).** Stirred vessel at 60 °C, 1 h residence time, 50 % headroom. Solvent 50 % v/v ethanol (44 wt%) at a 10:1 solvent-to-cake mass ratio. Saponin recovery 85 % (70–95 %); 80 % of soluble carbohydrate is co-extracted, which sets extract purity. The spent cake retains 1 kg of solvent per kg of solids.',
 '**Desolventiser (D-101) and solvent recovery (E-102, C-101).** The desolventiser strips the retained solvent with steam and leaves a meal at 10 % moisture. The extract is concentrated in a double-effect evaporator (steam economy 1.7) with a rectifying section; reflux and sensible heat add 15 % to the evaporation duty. The bottoms are concentrated to 30 % solids. In each recovery step a fraction of the ethanol entering (3 %, range 1–10 %) is lost; fresh ethanol and water make up the solvent to the target ratio, and the recycle is converged to 10⁻⁷ kg/h.',
 '**Dryer (S-101).** Concentrate dried to 5 % moisture; thermal efficiency 0.60.',
 '**Digester (R-201).** Mesophilic (37 °C), 25 % total solids, 25-day hydraulic retention time, 20 % headroom. Methane = Σ(component mass × Buswell theoretical yield × biodegradability): soluble sugars 0.373 Nm³/kg × 0.9; cellulose 0.415 × 0.6; hemicellulose 0.415 × 0.5; protein 0.496 × 0.6; lipid 1.014 × 0.6; extractives 0.415 × 0.2; lignin 0. A global multiplier (0.70–1.15) covers the absence of a measured BMP. Heat demand covers warming the feed from 20 to 37 °C plus 25 % losses; mixing and pumping 0.005 kW/m³ + 6 kW. CH₄ leakage 2 % (0.5–5 %).',
 '**Digestate press (S-201).** Solid digestate at 25 % solids; 70 % of the liquor is recycled as dilution water.',
 '**Gas engine (G-201).** Electrical efficiency 36 %, recoverable heat 44 % (LHV), parasitic load 4 % of output, CH₄ slip 1.5 % (0.5–3 %).',
 '**Mill (M-301), kiln (K-301), burner (B-301), condenser (C-301).** Milling 30 kWh/t. Product split on a dry basis from El Kourdi et al. (2024) (biochar 37.99 %, bio-oil 25.45 %, gas 36.56 %), interpolated towards Afailal et al. (2024) (31/53/16 %) in the uncertainty analysis. Bio-oil contains 30 % water; gas composition CH₄ 8, CO 28, H₂ 1, CO₂ 63 wt% (LHV 8 MJ/kg). Enthalpy for pyrolysis 1.3 MJ/kg dry feed (0.5–2.0; Daugaard and Brown 2003; Li et al. 2025) plus evaporation of feed moisture; combustor efficiency 0.75.',
 '**Heat and power integration.** Heat demand is met from engine heat, then kiln surplus, then bio-oil (boiler efficiency 0.85), then LPG (0.90). Condenser duties set cooling-tower make-up (evaporation plus 20 % blowdown). Site services add 8 kW.',
]:
    para(d, txt, align='justify')

d.add_heading('Table S1 Full parameter set', 2)
rows = [[k, v['base'], '' if v['low'] is None else v['low'], '' if v['high'] is None else v['high'], v['note']] for k, v in R['params'].items()]
table(d, ['Parameter (code name)', 'Base', 'Low', 'High', 'Source / note'], rows, [36, 16, 14, 14, 80], size=7.5,
      note='Low/high define triangular distributions (mode = base) for the Monte Carlo analysis; pyro_w is sampled uniformly. Entries marked ASSUMPTION require primary data.')

d.add_heading('Fig. S1 Process flow diagram', 2)
from docx_helpers import figure
figure(d, os.path.join(OUT, 'FigS1_PFD.png'), '**Fig. S1** Process flow diagram of the integrated argan biorefinery (base case, 3,000 t/yr dried fruit). Equipment tags: P press, F filter, E extraction/evaporation, D desolventiser, C condenser, S separation/drying, R reactor, G generator, M mill, K kiln, B burner. Numbers in diamonds refer to Table S2.', width_mm=165)
d.add_heading('Table S2 Stream table, integrated biorefinery (base case)', 2)
st = pd.read_csv(os.path.join(OUT, 'pfd_streams.csv'))
table(d, list(st.columns), st.values.tolist(), [10, 34, 18, 13, 85], size=7.5,
      note='Stream numbers as in Fig. S1. Energy streams: electricity export and CHP heat are given in Table S4.')

d.add_heading('Table S3 Equipment costs, integrated biorefinery', 2)
t = I['tea']
rows = [[k, f'{v / 1e3:,.0f}', 'Lang 3.63'] for k, v in t['pce'].items()] + \
       [[k, f'{v / 1e3:,.0f}', 'installed × 1.3'] for k, v in t['inst'].items()]
rows.append(['**Fixed capital investment**', f'**{t["FCI"] / 1e3:,.0f}**', ''])
table(d, ['Item', 'Cost (k USD 2025)', 'Factor to FCI'], rows, [95, 35, 30], size=8,
      note='Reference costs scaled by the six-tenths rule; 2001 reference costs escalated by CEPCI 810.5/394.3 (2025 annual average). Class 5 estimate (−30/+50 %).')

d.add_heading('Table S4 Heat and power balance (kW), integrated biorefinery', 2)
e = I['energy']
rows = [['Gas-engine fuel input (CH₄, LHV)', f'{e["chp_fuel_kW"]:.0f}'], ['Electricity generated', f'{e["power_gen_kW"]:.0f}'],
        ['Electricity demand (site)', f'{e["power_demand_kW"]:.0f}'], ['Electricity exported', f'{e["export_kW"]:.0f}'],
        ['CHP heat available', f'{e["chp_heat_kW"]:.0f}'], ['Pyrolysis gas heat (combustor, 75 %)', f'{e["pyro_gas_heat_kW"]:.0f}'],
        ['Pyrolysis heat demand', f'{e["pyro_heat_demand_kW"]:.0f}']] + \
       [[f'Heat demand, {k}', f'{v:.1f}'] for k, v in e['heat_by_unit'].items()] + \
       [['Total heat demand (excl. kiln)', f'{e["heat_demand_kW"]:.0f}'], ['LPG backup', f'{e["lpg_kW"]:.0f}'],
        ['Bio-oil burned on site (kg/h)', f'{e["bio_oil_burned"]:.0f}'], ['Cooling-tower make-up (kg/h)', f'{e["cooling_water"]:.0f}'],
        ['Fresh water total (kg/h)', f'{e["fresh_water"]:.0f}']]
table(d, ['Item', 'Value'], rows, [110, 40], size=8,
      note='E101 extractor, D101 desolventiser, E102 solvent recovery, S101 dryer, R201 digester.')

d.add_heading('Table S5 Life cycle inventory and GWP100 of all configurations (per t dried fruit)', 2)
cfgs = ['oil_only', 'oil+sap', 'oil+AD', 'oil+pyro', 'integrated']
items = list(I['lca']['inventory'].keys())
rows = [[it] + [f'{B[c]["lca"]["inventory"][it] / 3000:,.2f}' for c in cfgs] for it in items]
rows += [['GWP before credits (kg CO₂-eq)'] + [f'{B[c]["lca"]["GWP_per_t_fruit"]:.1f}' for c in cfgs],
         ['GWP net of electricity credit'] + [f'{B[c]["lca"]["GWP_per_t_fruit_net"]:.1f}' for c in cfgs],
         ['Oil: economic allocation (kg/kg)'] + [f'{B[c]["lca"]["GWP_econ"]:.2f}' for c in cfgs],
         ['Oil: mass allocation'] + [f'{B[c]["lca"]["GWP_mass"]:.3f}' for c in cfgs],
         ['Oil: all burden to oil'] + [f'{B[c]["lca"]["GWP_all_to_oil"]:.2f}' for c in cfgs],
         ['Oil: system expansion'] + [f'{B[c]["lca"]["GWP_sysexp"]:.2f}' for c in cfgs],
         ['Economic share of oil (%)'] + [f'{B[c]["lca"]["econ_share"] * 100:.0f}' for c in cfgs]]
table(d, ['Flow', 'Oil only', 'Oil+sap.', 'Oil+AD', 'Oil+pyro.', 'Integrated'], rows, [56, 20, 20, 20, 20, 22], size=7.5)

d.add_heading('Table S6 One-at-a-time sensitivity (integrated biorefinery)', 2)
o = pd.read_csv(os.path.join(OUT, 'oat.csv'))
rows = [[r.param, r.low, r.high, f'{r.NPV_low / 1e6:.1f}', f'{r.NPV_high / 1e6:.1f}', f'{r.GWP_low:.2f}', f'{r.GWP_high:.2f}'] for r in o.itertuples()]
table(d, ['Parameter', 'Low', 'High', 'NPV@low (M USD)', 'NPV@high', 'GWP@low', 'GWP@high'], rows, [36, 16, 16, 24, 22, 22, 22], size=7.5,
      note='GWP in kg CO₂-eq/kg oil, economic allocation. Base NPV = ' + f'{I["tea"]["NPV"] / 1e6:.1f} M USD; base GWP = {I["lca"]["GWP_econ"]:.2f}.')

d.add_heading('Table S7 Ethanol-loss sensitivity', 2)
rows = [[f'{x["loss"] * 100:.0f}', f'{x["EtOH_makeup_kgph"]:.1f}', f'{x["GWP_econ"]:.2f}', f'{x["GWP_all_to_oil"]:.2f}', f'{x["NPV"] / 1e6:.1f}', f'{x["MSP"]:.1f}'] for x in R['etoh_sensitivity']]
table(d, ['Loss per step (%)', 'EtOH make-up (kg/h)', 'GWP econ.', 'GWP all-to-oil', 'NPV (M USD)', 'MSP (USD/kg)'], rows, [26, 28, 24, 26, 24, 24], size=8,
      note='100 % loss = no solvent recovery (single-pass solvent), the case reported in the earlier version of this work.')

d.add_heading('Table S8 Capacity scenarios', 2)
rows = []
for c in R['capacity']:
    p = dict(m.BASE); p['capacity_tpy'] = c['capacity']; r0 = m.evaluate(p, 'oil_only')
    rows.append([f'{c["capacity"]:,}', f'{c["FCI"] / 1e6:.1f}', f'{c["NPV"] / 1e6:.1f}', f'{c["MSP"]:.0f}', f'{r0["tea"]["NPV"] / 1e6:.1f}', f'{r0["tea"]["MSP"]:.0f}', f'{c["capacity"] / 160000 * 100:.1f}'])
table(d, ['Capacity (t/yr)', 'FCI integr.', 'NPV integr.', 'MSP integr.', 'NPV oil only', 'MSP oil only', 'Share of national fruit (%)'], rows, [24, 20, 20, 20, 22, 22, 32], size=8,
      note='M USD and USD/kg. National throughput ≈ 160,000 t dried fruit/yr (from 4,450 t oil/yr at 2.7 % oil yield).')

d.add_heading('Fig. S2 Minimum oil selling price versus capacity', 2)
figure(d, os.path.join(OUT, 'Fig6_scale.png'), '**Fig. S2** Minimum oil selling price versus plant capacity for the integrated and oil-only plants. The shaded band is the range of export unit values in 2022–2024.', width_mm=85)
d.add_heading('Table S9 Cost-convention sensitivity (general-expense multiplier on raw materials)', 2)
rows = [[c, f'{R["base"][c]["tea"]["NPV"] / 1e6:.1f}', f'{R["base"][c]["tea"]["MSP"]:.0f}', f'{R["no_rm_overhead"][c]["NPV"] / 1e6:.1f}', f'{R["no_rm_overhead"][c]["MSP"]:.0f}'] for c in ['oil_only', 'oil+sap', 'oil+AD', 'oil+pyro', 'integrated']]
table(d, ['Configuration', 'NPV, ×1.23 (M USD)', 'MSP, ×1.23', 'NPV, ×1.00 (M USD)', 'MSP, ×1.00'], rows, [40, 30, 25, 30, 25], size=8,
      note='Turton’s COM_d applies 1.23 to raw materials (general expenses proportional to COM). The ×1.00 case removes this overhead from raw materials only.')

d.add_heading('Table S10 Monte Carlo summary (n = ' + f'{R["n_mc"]:,})', 2)
lab = {'NPV': 'NPV integrated (M USD)', 'NPV_oil_only': 'NPV oil only (M USD)', 'dNPV': 'NPV difference (M USD)',
       'MSP': 'MSP integrated (USD/kg)', 'MSP_oil_only': 'MSP oil only (USD/kg)', 'GWP_econ': 'GWP oil, integrated (econ.)',
       'GWP_econ_oil_only': 'GWP oil, oil only (econ.)', 'GWP_all_to_oil': 'GWP oil, integrated (all to oil)', 'GWP_t_fruit': 'GWP per t fruit, integrated'}
rows = []
for k, name in lab.items():
    s = R['mc_stats'][k]; sc = 1e6 if 'NPV' in k else 1
    rows.append([name, f'{s["p5"] / sc:.1f}', f'{s["p50"] / sc:.1f}', f'{s["p95"] / sc:.1f}'])
rows.append(['P(NPV > 0) integrated / oil only', f'{R["prob_npv_pos"] * 100:.0f} %', f'{R["prob_npv_pos_oil_only"] * 100:.0f} %', ''])
rows.append(['P(integrated NPV > oil-only NPV)', f'{R["prob_dnpv_pos"] * 100:.0f} %', '', ''])
table(d, ['Output', 'P5', 'Median', 'P95'], rows, [80, 25, 25, 25], size=8)

X = json.load(open(os.path.join(OUT, 'extensions.json')))
d.add_heading('Table S11 Break-even thresholds against the oil-only reference (3,000 t/yr)', 2)
th = X['thresholds']
rows = [['Oil + saponin', 'Saponin price (USD/kg saponin)', f'{th["sap_price"]:,.0f}', '35'],
        ['Oil + AD/CHP', 'Electricity price (USD/kWh)', f'{th["elec_price_AD"]:.2f}', '0.08'],
        ['Oil + pyrolysis', 'Biochar price (USD/kg)', f'{th["biochar_price_pyro"]:.2f}', '0.50'],
        ['Oil + pyrolysis, credits USD 150/t', 'Biochar price (USD/kg)', f'{th["biochar_price_pyro_cdr150"]:.2f}', '0.50'],
        ['Oil + pyrolysis', 'Carbon-removal credit (USD/t CO₂)', f'{th["cdr_price_pyro"]:,.0f}', '0 (150 in scenario)']]
table(d, ['Configuration', 'Price solved for', 'Break-even', 'Base value'], rows, [45, 50, 25, 30], size=8,
      note='All other parameters at base values. Break-even means equal NPV to the oil-only reference.')
d.add_heading('Table S12 Stand-alone regional residue hub', 2)
lab = {'oil+sap': 'Saponin', 'oil+AD': 'AD/CHP', 'oil+pyro': 'Pyrolysis', 'integrated': 'All three trains'}
scn = {'base': 'base prices', 'cdr150': 'credits USD 150/t', 'char1_cdr150': 'credits + biochar USD 1.0/kg'}
rows = []
for cfg, rs in X['hub'].items():
    for r in rs:
        irr = '–' if r['IRR'] is None or r['IRR'] < 0 else f'{r["IRR"] * 100:.0f}'
        rows.append([f'{lab[cfg]}, {scn[r["scen"]]}', f'{r["capacity"]:,}', f'{r["FCI"] / 1e6:.1f}', f'{r["REV"] / 1e6:.2f}',
                     f'{r["COMd"] / 1e6:.2f}', f'{r["NPV"] / 1e6:+.1f}', irr])
table(d, ['Hub and price case', 'Fruit equiv. (t/yr)', 'FCI (M USD)', 'Revenue (M USD/yr)', 'COM (M USD/yr)', 'NPV (M USD)', 'IRR %'],
      rows, [55, 20, 17, 20, 20, 18, 12], size=7,
      note='The hub buys residues at their current outlet prices (pulp and shell USD 0.05/kg, press cake USD 0.25/kg) plus USD 0.10/t·km over 50 km; '
           'staff are 3 reception staff plus the train crews of Section 2.4, scaled by (capacity/3,000)^0.25. NPV at 10 %.')
d.add_heading('Table S13 Robustness of the pyrolysis results', 2)
def g2(x): return '–' if x is None else f'{float(f"{x:.2g}"):,.0f}'
hs = X['hub_scaling_sensitivity']; pt = X['pyro_capex_threshold']; hc = X['hub_carbon']
lab_s = {'exp0.6': 'Exponent 0.6 (base)', 'exp0.7': 'Exponent 0.7', 'max1000': 'Exponent 0.6, kilns ≤ 1 t/h numbered up'}
rows = [[f'Hub break-even scale: {lab_s[k]}', 'Fruit equivalent (t/yr)',
         g2(v['cdr150']) if v['cdr150'] else 'not reached', g2(v['char1_cdr150'])] for k, v in hs.items()]
rows += [['Pyrolysis train at 3,000 t/yr: equipment cost at which it matches the reference', 'Fraction of base estimate',
          f"{pt['cdr150'] * 100:.0f} %", f"{pt['cdr150_char1'] * 100:.0f} %"]]
table(d, ['Test', 'Result expressed as', 'Credits USD 150/t', 'Credits + biochar USD 1.0/kg'], rows, [70, 35, 25, 30], size=8,
      note=f"At base prices without credits, the train matches the reference only at {pt['base'] * 100:.0f} % of the base equipment cost. "
           "'Not reached' means no break-even below the national fruit supply (about 160,000 t/yr).")
d.add_heading('Table S14 Carbon balance of a 50,000 t/yr pyrolysis hub', 2)
rows = [['Shell processed', f"{hc['shell_t']:,.0f} t/yr"],
        ['CO₂ stored in biochar (75 % C, 80 % permanence)', f"{hc['removal_t']:,.0f} t/yr"],
        ['Grid electricity (EF 0.551 kg/kWh)', f"{hc['grid_t']:,.0f} t CO₂/yr"],
        ['Residue haulage (50 km, 0.144 kg CO₂/t·km)', f"{hc['haul_t']:,.0f} t CO₂/yr"],
        ['Net removal per kg of shell', f"{hc['net_per_kg_shell']:.2f} kg CO₂"],
        ['LPG per kg of shell that cancels the net removal', f"{hc['lpg_threshold_MJ_per_kg']:.1f} MJ ({hc['lpg_threshold_kg_per_kg']:.2f} kg)"]]
table(d, ['Item', 'Value'], rows, [100, 50], size=8,
      note='LPG emission factor 0.075 kg CO₂-eq/MJ and net calorific value 47.3 MJ/kg (IPCC 2006). The shells are assumed to be replaced as household fuel only in this threshold calculation.')
path = os.path.join(OUT, 'Argan_biorefinery_ESI_RSC_Sustainability.docx')
d.save(path); print('saved', path)
