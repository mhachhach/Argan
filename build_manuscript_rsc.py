"""Builds the revised manuscript (.docx) from out/results.json and the figures."""
import os, json
import pandas as pd
from docx.enum.text import WD_BREAK
import re
import docx_helpers as dh
from docx_helpers import new_doc, para, bullet, table, figure
import argan_model as m
_orig_add_runs = dh.add_runs
CITE_ORDER = {}
def _remap(text):
    def rep(mo):
        nums = [int(x) for x in re.split(r'\s*,\s*', mo.group(1))]
        new = sorted(CITE_ORDER.setdefault(n, len(CITE_ORDER) + 1) for n in nums)
        parts, i = [], 0
        while i < len(new):
            j = i
            while j + 1 < len(new) and new[j + 1] == new[j] + 1: j += 1
            parts.append(f'{new[i]}–{new[j]}' if j - i >= 2 else ','.join(str(x) for x in new[i:j + 1]))
            i = j + 1
        lab = ','.join(parts)
        pre = text[max(0, mo.start() - 2):mo.start()]
        if mo.group(0).startswith('ref') or mo.start() == 0 or pre in ('; ', '/ ') or text[max(0, mo.start() - 1):mo.start()] in ('/', ';'):
            return (' ' if mo.group(0)[0] == ' ' else '') + ('refs. ' if len(nums) > 1 else 'ref. ') + lab
        return '^{' + lab + '}'
    return re.sub(r'(?:ref\. ?| ?)\[(\d+(?:\s*,\s*\d+)*)\]', rep, text)
dh.add_runs = lambda p, text, size=None: _orig_add_runs(p, _remap(text), size)
add_runs = _orig_add_runs

OUT = m.OUT
R = json.load(open(os.path.join(OUT, 'results.json')))
B = R['base']; I = B['integrated']; O = B['oil_only']
MC = R['mc_stats']; SP = R['spearman']; H = m.BASE['hours']
cap = {c['capacity']: c for c in R['capacity']}
etoh = {round(e['loss'], 2): e for e in R['etoh_sensitivity']}
def M(x, d=1): return f'{x / 1e6:.{d}f}'
def f(x, d=1): return f'{x:,.{d}f}'
def g2(x): return f'{float(f"{x:.2g}"):,.0f}'
def pc(x, d=0): return f'{x * 100:.{d}f}'
p, e, t, l = I['prod'], I['energy'], I['tea'], I['lca']
t0, l0 = O['tea'], O['lca']
dnpv = {k: B[k]['tea']['NPV'] - t0['NPV'] for k in B}
oil_ty = p['oil'] * H / 1000
fd = I['fd']
SAP = R['saponin']; PD = R['predrought']; NRO = R['no_rm_overhead']
X = json.load(open(os.path.join(OUT, 'extensions.json'))); TH = X['thresholds']; HB = X['hub_pyro_breakeven_capacity']
PCT = X['pyro_capex_threshold']; HS = X['hub_scaling_sensitivity']; HC = X['hub_carbon']
_rob = [HS[k]['char1_cdr150'] for k in HS]; ROB_LO, ROB_HI = min(_rob), max(_rob)
HMC = X['hub_pyro_mc']; H50 = X['hub50_detail']; CDR = X['cdr']
NAT = 160000  # t/yr dried fruit processed nationally (Section 2.2)
leak_frac = (p['CH4_produced'] - p['CH4']) / p['CH4_produced'] + (p['CH4'] / p['CH4_produced']) * m.BASE['CH4_slip_CHP']
fruit_per_oil = 1 / (p['oil'] / fd['F'])
fruit_cost_per_kg_oil = fruit_per_oil * m.BASE['fruit_price']
def rank_after(target, exclude):
    return [k for k, _ in sorted(SP[target].items(), key=lambda kv: -abs(kv[1])) if k not in exclude]

d = new_doc()
# ── Title page ──────────────────────────────────────────────────────────────
para(d, '**Does whole-fruit valorisation pay? Techno-economic analysis and carbon footprint of argan (**§Argania spinosa§**) biorefinery options, from integrated plants to a regional residue hub**', align='center', size=15)
para(d, 'Mouad Hachhach^{1,2,*}', align='center')
para(d, '^{1} LMPEE Laboratory, ENSA Agadir, Ibn Zohr University, Agadir, Morocco; ^{2} Laboratory of Industrial Chemistry and Reaction Engineering, Åbo Akademi University, Turku, Finland', align='center', size=10)
para(d, '^{*} Corresponding author: m.hachhach@uiz.ac.ma', align='center', size=10)
para(d, '† Electronic supplementary information (ESI) available: unit-model details, process flow diagram and stream table, full parameter list, inventories of all configurations, sensitivity tables, break-even thresholds and hub results (Tables S1–S14, Fig. S1–S2).', align='left', size=9)

# ── Abstract ───────────────────────────────────────────────────────────────
d.add_heading('Abstract', 1)
para(d, (
 'Argan oil is pressed from the kernel, about 6 wt% of the dried fruit, while the pulp and nutshell go to low-value fodder and fuel. '
 'Whole-fruit biorefineries are often proposed to improve the economics and carbon footprint of argan oil, but the claim has not been tested. '
 'We modelled a 3,000 t/yr plant in BioSTEAM that adds saponin extraction from the press cake, anaerobic digestion of the pulp with combined heat and power, and slow pyrolysis of the shell to an oil-only line, '
 'and assessed each train by discounted cash flow, a cradle-to-gate carbon footprint and 2,000 paired Monte Carlo runs. '
 f'At an oil price of USD {m.BASE["oil_price"]:.0f}/kg and post-drought fruit prices, the minimum oil selling price is USD {t0["MSP"]:.0f}/kg for the oil-only plant and USD {t["MSP"]:.0f}/kg for the integrated plant, which never outperformed the reference. '
 f'Saponin extraction would need USD {SAP["breakeven_price"]:,.0f}/kg of saponin and digestion USD {TH["elec_price_AD"]:.2f}/kWh of electricity to break even, and both lose more money at larger scale. '
 f'Shell pyrolysis is the only route that can pay. A regional hub that buys shells from many cooperatives breaks even at {g2(ROB_LO)}–{g2(ROB_HI)} t/yr of fruit equivalent if biochar sells for USD 1.0/kg and carbon-removal credits for USD 150/t CO₂; '
 'with credits alone, the result depends on how kiln costs scale. '
 f'The oil footprint is {l["GWP_econ"]:.1f} kg CO₂-eq/kg with economic allocation, dominated by methane leakage. '
 'Argan residue valorisation should start with regional shell pyrolysis, not with integrated plants.'))

d.add_heading('Sustainability spotlight', 1)
para(d, ('Argan oil is a source of income for women’s cooperatives in rural Morocco, but the kernel is only 6 % of the fruit and the rest is burned or fed to livestock. '
 'Residue biorefineries are often said to help both income and climate. We test that claim with an open process model, a cost analysis and a carbon footprint. '
 'Adding extraction, biogas and pyrolysis to an oil plant raises costs and, through methane leakage, emissions. Only shell pyrolysis at regional scale, with a biochar market and certified carbon removal, can pay. '
 'By directing investment to the one residue route that can work, the study supports UN SDGs 7 (clean energy), 12 (responsible production) and 13 (climate action).'))

d.add_heading('1 Introduction', 1)
para(d, ('The argan tree (§Argania spinosa§ (L.) Skeels) is endemic to south-western Morocco, where the argan forest covers about 800,000 ha and supports the livelihoods of rural communities, '
 'largely through women’s cooperatives that extract argan oil [1, 2]. Morocco produces about 4,450 t of argan oil per year [2]. The oil comes from the kernel, which weighs about 6 kg per 100 kg of dried fruit; '
 'the same 100 kg of fruit leaves about 43 kg of pulp and 52.6 kg of nutshell [2]. At present these fractions have low-value outlets: dried pulp is fed to goats and sheep within the forest area [2, 3], '
 'the nutshell is burned as household fuel [2], and the press cake is used as feed despite its bitterness [2].'), indent=True)
para(d, ('Each residue has been studied on its own as a feedstock. Argan pulp has been converted to bioethanol with saccharification yields near 90 % [4]; argan shells, press cake and pulp have been pyrolysed to biochar, bio-oil and gas [5, 6, 9]; '
 'and ethanolic extracts of the press cake contain saponins with emulsifying activity [7, 8], at about 4.6–4.7 mg/g of cake [27, 28]. These studies motivate an integrated whole-fruit biorefinery, but they are laboratory studies of single fractions. '
 'None of them establishes whether adding these conversion trains to an oil plant improves its economics or its environmental footprint, and it is not obvious that it does. '
 'The by-products are abundant but of low unit value, the plant must be small because the fruit supply is dispersed and seasonal, and every extra train carries fixed capital and labour costs.'), indent=True)
para(d, ('This study asks four questions. (RQ1) At a regionally realistic scale, what are the mass and energy balances, costs and carbon footprint of an argan biorefinery that valorises the whole fruit? '
 '(RQ2) Relative to an oil-only reference plant, what does each valorisation train, namely saponin extraction, anaerobic digestion of the pulp and pyrolysis of the shell, add to or subtract from profitability and greenhouse-gas emissions? '
 '(RQ3) Which assumptions control these conclusions, and how robust are they to the large uncertainty in literature-derived data? '
 '(RQ4) Under what prices, scales and carbon markets could any train pay, either inside an oil plant or in a regional hub that collects the residues of many cooperatives? '
 'We test the working hypothesis, implicit in much of the by-product literature, that whole-fruit valorisation improves both the economics and the carbon footprint of argan oil. '
 'To answer these questions we built an open process model in BioSTEAM [11, 12], coupled it to a discounted-cash-flow analysis and a carbon footprint following ISO 14040/44 life cycle assessment rules [15, 16], and propagated parameter uncertainty by Monte Carlo simulation with rank-correlation sensitivity analysis.'), indent=True)

# ── 2 Methods ──────────────────────────────────────────────────────────────
d.add_heading('2 Methods', 1)
d.add_heading('2.1 Study design and scenarios', 2)
para(d, ('The study is a comparative, early-stage (conceptual) design. Five configurations share the same fruit supply and the same oil line (Fig. 1). '
 '**Oil only** is the reference: fruit is depulped and cracked, the kernels are cold-pressed, and the pulp, shell and press cake are sold to their current outlets as fodder, fuel and feed. '
 'Three **incremental** configurations each add one train to the reference, namely **oil + saponin** (ethanol extraction of the press cake), **oil + AD/CHP** (digestion of the pulp and a biogas engine) and **oil + pyrolysis** (slow pyrolysis of the shell). '
 'The **integrated** biorefinery combines all three and shares heat and power between them. '
 'Comparing each configuration with the reference isolates the contribution of each train and answers RQ2 directly. A stand-alone residue hub, described in Section 2.7, addresses RQ4.'), indent=True)
figure(d, os.path.join(OUT, 'Fig1_block_flow_diagram.png'),
       '**Fig. 1** Block flow diagram of the integrated biorefinery with base-case flows (kg/h). The oil-only reference comprises the depulping, cracking, press and filter steps; the pulp and shell are then sold as fodder and fuel.')

d.add_heading('2.2 Plant scale and feedstock basis', 2)
para(d, (f'The design capacity is 3,000 t/yr of sun-dried whole fruit ({f(fd["F"], 0)} kg/h over {f(H, 0)} h/yr). Three considerations set this value. '
 f'First, **feedstock availability**: national oil output of about 4,450 t/yr [2] and an oil yield of about 2.7 % of dried fruit (6 kg of kernel give 3 L of oil [2]) imply that roughly 160,000 t/yr of fruit is processed nationally, '
 f'so the plant would take about 2 % of it. This share can be secured through supply contracts with a few dozen cooperatives without diverting fruit from existing oil producers. '
 f'Second, **resource governance**: fruit collection is subject to customary usufruct rights, and a much larger single plant would concentrate demand on the forest; we therefore treat 10,000 t/yr as a stress test rather than as a design point. '
 f'Third, **technology scale**: at 3,000 t/yr each train falls within commercially available unit sizes, namely a {f(I["units"]["R201"]["Volume m3"], 0)} m³ digester, a {f(e["power_gen_kW"], 0)} kWe gas engine and a rotary kiln handling {f(fd["S"], 0)} kg/h. '
 f'The effect of scale (1,000–10,000 t/yr) is shown in Table 5 and Fig. S2. A hub that collects residues rather than fruit is a different case and is tested separately (Section 3.7).'), indent=True)
para(d, (f'The fruit is split into {pc(m.BASE["kernel_frac"])} wt% kernel, {pc(fd["Pm"] / fd["F"])} wt% pulp and {pc(fd["S"] / fd["F"])} wt% shell following Hallouch et al. [2]. '
 'The compositions of the pulp (moisture, ash, lipid, protein, cellulose, hemicellulose, lignin and soluble sugars) and of the shell and press cake are taken from the ranges compiled in ref. [2] and from ref. [10] (Table 1; full list in Table S1). '
 'Press reports cite a less favourable ratio of about 60 kg of fruit per litre of oil, so the kernel fraction is varied from 3.5 to 7 wt%. '
 'In line with current industry practice, the depulping and cracking steps are contracted to cooperatives at a piece rate per kilogram of kernel, and the pulp and shells are returned to the plant [22]. '
 'This keeps the most labour-intensive step with the women’s cooperatives. Mechanised cracking is discussed in Section 3.6.'), indent=True)

d.add_heading('2.3 Process model', 2)
para(d, ('The flowsheet was implemented in BioSTEAM 2.51 [11] with yield-based custom unit models. Argan oil is represented by triolein and solid fractions by pseudo-components. '
 'The process flow diagram with numbered streams is given in Fig. S1 and Table S2, and unit-model details in Section S1 of the ESI.† '
 'The model code was written with the help of a generative AI assistant (Claude, Anthropic); the author checked every unit against closed mass and energy balances and against the literature values cited below.'), indent=True)
para(d, (f'**Kernel train.** Kernels are cold-pressed with {pc(m.BASE["oil_recovery"])} % oil recovery, which gives {p["oil"] / fd["F"] * 100:.2f} % oil on fruit, consistent with about 3 L per 100 kg in industrial practice [2]. '
 'The press cake is extracted at 60 °C and a solvent-to-cake ratio of 10:1 with 50 % v/v ethanol, the solvent that extracts most saponins from argan cake [7, 43], in the range of conditions used elsewhere [28, 29]. '
 f'The saponin content follows the only two direct measurements on argan cake, 4.56 and 4.71 mg/g [27, 28]; the 85 % recovery is an assumption, varied from 70 to 95 %. '
 f'An evaporator–rectifier and a desolventiser recycle the solvent, so fresh ethanol only replaces losses ({pc(m.BASE["solvent_loss"])} % per recovery step, range 1–10 %). '
 f'The dried extract contains {pc(p["saponin"] / p["sap_powder"], 1)} % saponins, close to the 4.2 % measured in the same kind of extract [7].'), indent=True)
para(d, (f'**Pulp train.** Dried pulp (about 88 % solids) is digested in a mesophilic high-solids digester at 25 % solids and a 25-day retention time, with {pc(m.BASE["AD_liquor_recycle"])} % of the dilution water recycled as digestate liquor. '
 f'No methane potential has been measured for argan pulp, so the yield is computed from its composition (Buswell yields multiplied by component biodegradability [19]). '
 f'The result, {p["spec_CH4"]:.2f} Nm³ CH₄/kg VS, is close to that of olive pomace (0.284 Nm³/kg VS [40]) and is varied by −30/+15 %. The biogas fuels a gas engine (36 % electrical and 44 % thermal efficiency). '
 'Digestion was preferred to fermentation of the pulp to ethanol [4] because it converts all degradable fractions without enzymes and supplies the heat that the saponin train needs.'), indent=True)
para(d, ('**Shell train.** Milled shells are pyrolysed in a rotary kiln at 470–490 °C, with yields from the simulated optimum of El Kourdi et al. [5] (biochar 38 %, bio-oil 25 %, gas 37 %). '
 'The laboratory split of Afailal et al. [6] (biochar 28–34 %, bio-oil 51–55 %) bounds the uncertainty. '
 'The pyrolysis gas is burned in the kiln combustor to supply the enthalpy for pyrolysis, 1.3 MJ/kg of dry feed (range 0.5–2.0 [44, 45, 46]).'), indent=True)
para(d, ('**Energy integration.** Process heat comes first from the gas engine and then from the kiln surplus; any deficit is met by burning bio-oil and then LPG, which is charged in both the TEA and the LCA. Electricity is balanced against the grid.'), indent=True)

# Table 1
t1 = [
 ['Kernel / pulp / shell (wt% dried fruit)', f'{pc(m.BASE["kernel_frac"])} / {pc(fd["Pm"]/fd["F"])} / {pc(fd["S"]/fd["F"])}', 'kernel 3.5–7 %', '[2]; press reports'],
 ['Kernel oil content', '50 %', '48–55 %', '[2]'],
 ['Oil recovery, screw press', '92 %', '88–95 %', '[2] (consistency check)'],
 ['Saponin content of kernel (of cake)', '0.25 % (0.47 %)', '0.20–0.30 %', '[27, 28], measured'],
 ['Saponin extraction recovery', '85 %', '70–95 %', 'assumption'],
 ['Ethanol loss per recovery step', '3 %', '1–10 %', 'design assumption'],
 ['Pulp biodegradability multiplier', '1.00', '0.70–1.15', '[19], composition-based'],
 ['CH₄ leakage from digester / slip in engine', '2.0 % / 1.5 %', '0.5–5 % / 0.5–3 %', '[30, 31] / [26]'],
 ['Pyrolysis split (char/oil/gas)', '38 / 25 / 37 %', 'to 31 / 53 / 16 %', '[5], [6]'],
 ['Enthalpy for pyrolysis (MJ/kg dry shell)', '1.3', '0.5–2.0', '[45, 46]'],
 ['Argan oil price (USD/kg)', '50', '30–80', 'export unit values [20]'],
 ['Dried fruit price (USD/kg)', '1.00', '0.35–1.50', '[41] (press)'],
 ['Kernel extraction, contracted (USD/kg kernel)', '3.0', '2.0–5.0', '[22]'],
 ['Saponin price (USD/kg saponin)', '35', '15–80', 'assumption; break-even reported'],
 ['Biochar / bio-oil price (USD/kg)', '0.50 / 0.12', '0.20–1.20 / 0.05–0.20', '[35] / assumption'],
 ['Electricity energy charge (USD/kWh)', '0.08', '0.07–0.11', 'ONEE MV tariff [25]'],
 ['Capital cost accuracy (× FCI)', '1.00', '0.70–1.50', 'AACE Class 5 [14]'],
 ['Discount rate / tax / life', '10 % / 20 % / 20 yr', '–', '[21]'],
 ['Ethanol emission factor (kg CO₂-eq/kg)', '1.52', '1.25–2.07', '[32]'],
 ['Grid emission factor (kg CO₂-eq/kWh)', '0.551', '0.45–0.70', '[24]'],
 ['Fruit haul distance (km)', '100', '50–200', 'assumption'],
]
table(d, ['Parameter', 'Base', 'Range (triangular)', 'Source'], t1, [62, 30, 38, 30],
      caption='**Table 1** Key technical, economic and environmental parameters. Ranges are the triangular distributions used in the Monte Carlo analysis; Table S1 lists all parameters.',
      note='Prices marked “press” rest on grey literature; “assumption” marks values for which no source exists and which are therefore varied widely.')

d.add_heading('2.4 Techno-economic analysis', 2)
para(d, ('Purchased equipment costs are scaled from reference costs with the six-tenths rule and escalated from 2001 to 2025 with the Chemical Engineering Plant Cost Index (394.3 to 810.5, the 2025 annual average) [13, 23]; costs are therefore in 2025 USD. '
 'Fixed capital investment (FCI) is estimated with Lang’s factor of 3.63 for solid–fluid plants [13, 42]. The digester and gas engine, whose reference costs are installed costs, instead receive a factor of 1.3 for indirect costs and contingency. '
 'At this level of definition the estimate is AACE Class 5 [14], with an expected accuracy of roughly −30/+50 %, and this range is propagated as an FCI multiplier. '
 'The cost of manufacture (without depreciation) follows Turton et al. [13]: COM_{d} = 0.18 FCI + 2.73 C_{OL} + 1.23 (C_{UT} + C_{WT} + C_{RM}). '
 'Here the labour cost C_{OL} uses Moroccan wages (USD 620 per month including employer social contributions), with 8 staff for the oil line and 5–6 for each added train. '
 'The raw-material cost C_{RM} includes fruit, contracted kernel extraction, ethanol make-up and consumables. '
 'Utilities include the medium-voltage demand charge (about USD 50 per kVA per year) on the contracted capacity, which the CHP plant also needs as standby.'), indent=True)
para(d, (f'The discounted cash flow assumes a 2-year construction period (60/40 % of FCI), 70 % utilisation in the first operating year and 20 years of operation. Depreciation is straight-line over 10 years with tax-loss carry-forward, '
 f'and the Moroccan corporate income tax rate is 20 %, which applies from 2026 to taxable profits below MAD 100 million [21]. The discount rate is 10 % (real). '
 f'The fruit price is set at USD 1.0/kg, reflecting the rise from about 2 to 10–12 MAD/kg after the post-2020 droughts [41], with a pre-drought case of USD 0.20/kg for comparison. '
 f'Because the fruit is harvested seasonally, working capital includes six months of fruit inventory plus one month of operating costs. '
 f'The main indicators are the net present value (NPV) and the **minimum oil selling price** (MSP), the oil price at which NPV is zero with all co-products sold at their base prices. '
 f'The MSP is more informative than the NPV at a single assumed price because oil prices vary widely.'), indent=True)

d.add_heading('2.5 Carbon footprint', 2)
para(d, ('**Goal and scope.** The LCA compares the carbon footprint of argan oil produced in the reference and biorefinery configurations, to identify hotspots and to test whether by-product valorisation lowers the footprint of the oil. '
 'It is attributional and cradle-to-gate (fruit collection to factory gate). Two functional units are used: **1 kg of argan oil**, for comparison with other vegetable oils, and **1 t of dried fruit processed**. '
 'The second is a system-level unit that requires no allocation and so exposes the absolute burden of each configuration. '
 'The only impact category is climate change, GWP100 (IPCC AR6 [17]), with non-fossil methane at 27.0 kg CO₂-eq/kg; biogenic CO₂ is treated as neutral. '
 'The study is therefore a carbon footprint in the sense of ISO 14067, built with ISO 14040/44 procedures; other impact categories are outside its scope.'), indent=True)
para(d, ('**System boundary and data.** The system includes fruit haulage, all plant operations, purchased electricity or LPG, ethanol make-up, process and cooling water, methane leakage from the digester and methane slip from the engine. '
 'Tree cultivation carries no burden, because the fruit is collected by hand from a rain-fed, unmanaged forest. Capital goods, consumables below 1 % of mass and the transport of products beyond the gate are excluded. '
 'Foreground flows come from the process model. Background emission factors come from the IFI harmonised grid dataset [24], a published ethanol LCA [32], IPCC combustion factors [34] and ecoinvent 3.9 [18] (Table 2). '
 'For data quality we distinguish three categories: flows computed from mass and energy balances (high reliability given the model), literature-based yields (medium) and assumed emission rates and factors (low). '
 'All medium- and low-quality inputs are varied in the uncertainty analysis.'), indent=True)
inv = l['inventory']
t2 = [
 ['Fruit haulage (lorry 16–32 t)', f'{f(inv["Fruit transport (t.km)"] / 3000, 0)} t·km', '0.144 kg/t·km', 'calculated (medium)', f'{l["gwp_contrib"]["Fruit transport"] / 3000:.1f}'],
 ['Ethanol make-up', f'{f(inv["Ethanol make-up (kg)"] / 3000, 2)} kg', '1.52 kg/kg', 'model (high); EF medium', f'{l["gwp_contrib"]["Ethanol make-up"] / 3000:.1f}'],
 ['Fresh water (dilution, cooling, solvent)', f'{f(inv["Fresh water (kg)"] / 3000, 0)} kg', '0.00034 kg/kg', 'model (high)', f'{l["gwp_contrib"]["Process water"] / 3000:.2f}'],
 ['Grid electricity imported', f'{f(inv["Grid electricity import (kWh)"] / 3000, 0)} kWh', '0.551 kg/kWh', 'model (high)', f'{l["gwp_contrib"]["Grid electricity"] / 3000:.1f}'],
 ['LPG backup heat', f'{f(inv["LPG backup heat (MJ)"] / 3000, 0)} MJ', '0.075 kg/MJ', 'model (high)', f'{l["gwp_contrib"]["LPG backup heat"] / 3000:.1f}'],
 ['CH₄ leaked (digester)', f'{f(inv["CH4 leaked, digester (kg)"] / 3000, 2)} kg', '27.0 kg/kg', 'measured range (low)', f'{inv["CH4 leaked, digester (kg)"] * 27 / 3000:.1f}'],
 ['CH₄ slip (engine exhaust)', f'{f(inv["CH4 slip, CHP (kg)"] / 3000, 2)} kg', '27.0 kg/kg', 'assumed rate (low)', f'{inv["CH4 slip, CHP (kg)"] * 27 / 3000:.1f}'],
 ['**Total burden**', '', '', '', f'**{l["GWP_per_t_fruit"]:.1f}**'],
 ['Electricity exported (avoided grid)', f'{f(inv["Electricity export (kWh)"] / 3000, 0)} kWh', '−0.551 kg/kWh', 'system expansion only', f'−{l["credit_elec"] / 3000:.1f}'],
]
table(d, ['Flow (per t dried fruit)', 'Amount', 'Emission factor', 'Data quality', 'kg CO₂-eq/t fruit'], t2, [52, 26, 28, 30, 24],
      caption='**Table 2** Life cycle inventory of the integrated biorefinery per tonne of dried fruit (base case), with emission factors and data-quality classification.',
      note=f'Outputs per tonne of fruit: {oil_ty / 3:.1f} kg argan oil, {p["sap_powder"] * H / 3000:.1f} kg saponin extract, {p["meal"] * H / 3000:.1f} kg meal, '
           f'{p["biochar"] * H / 3000:.0f} kg biochar, {p["bio_oil"] * H / 3000:.0f} kg bio-oil, {p["digestate"] * H / 3000:.0f} kg solid digestate and {e["export_kW"] * H / 3000:.0f} kWh electricity. Inventories of all configurations are given in Table S5.')
para(d, ('**Multifunctionality.** The biorefinery delivers eight products whose unit values differ by more than three orders of magnitude, and credible substitutes are clear only for electricity. '
 'ISO 14044 prefers avoiding allocation, which our system-level unit does. For the per-kg-oil results we report four treatments side by side rather than selecting one. '
 '(i) **Economic allocation** (base case) partitions burdens by revenue share and is the treatment most commonly used for high-value oils. '
 '(ii) **Mass allocation** is shown to illustrate its behaviour. (iii) **All burden to oil** gives an upper bound. '
 '(iv) **System expansion** credits exported electricity against the Moroccan grid mix and assigns no burden to the other co-products. '
 'Other substitutions are possible, such as biochar for peat or mineral fertiliser, or bio-oil for fuel oil, but the markets are too immature to specify the displaced product; the effect of biochar carbon storage is discussed separately.'), indent=True)

d.add_heading('2.6 Uncertainty and sensitivity analysis', 2)
para(d, (f'All {len(m.UNCERTAIN)} uncertain parameters in Table 1 were sampled jointly from triangular distributions ({R["n_mc"]:,} simple random samples, fixed seed). '
 f'For each sample the reference and integrated configurations were evaluated, so the difference in NPV between them is computed on paired samples. '
 f'Global sensitivity is expressed as Spearman rank correlation coefficients between inputs and outputs. One-at-a-time ranges (Table S6), a two-way map of oil and fruit prices, a solvent-loss sweep and a scenario table (Table 5) complement the Monte Carlo results. '
 f'Results are reported to two significant figures because the evidence does not support more precision.'), indent=True)

d.add_heading('2.7 Break-even thresholds, carbon-removal credits and a regional hub', 2)
para(d, ('Three extensions ask what it would take for a by-product train to pay. '
 'First, for each single-train configuration we solved for the price of its main product (saponin, exported electricity or biochar) at which its NPV equals that of the reference. '
 'Second, we added revenue from certified biochar carbon removal at USD 150/t CO₂, the price assessed for 2025 deliveries [47], counting the same stored carbon as in Section 3.5 (75 % carbon, 80 % permanence). '
 'This is an economic scenario only; the carbon footprint does not take the credit, because the use of biochar lies outside its gate. '
 'Third, we modelled a stand-alone regional hub without an oil line. It buys the residues its trains need from cooperatives at their current outlet prices (pulp and shell at USD 0.05/kg, press cake at USD 0.25/kg), '
 'pays USD 5/t for an extra 50 km of haulage, and employs three reception staff plus the train crews, with total staff scaled by capacity to the power 0.25. '
 'Hub size is expressed as the dried fruit whose residues it collects, from 3,000 to 60,000 t/yr; the upper end corresponds to about 37 % of national fruit. '
 'The pyrolysis hub was also run through 1,000 Monte Carlo samples of the parameter distributions in Table 1, with the credit price drawn from a triangular distribution of USD 50–150–250/t, read as a price net of verification and registry costs.'), indent=True)
para(d, ('Because the hub result rests on extrapolating the kiln cost from a 200 kg/h reference, three robustness tests were added. '
 'The break-even scale was recomputed with a scaling exponent of 0.7 instead of 0.6 for the mill and kiln, and with kilns limited to 1 t/h of shell and numbered up above that size. '
 'For the 3,000 t/yr plant, we solved for the fraction of the pyrolysis-train equipment cost at which the train matches the reference, a proxy for simpler, cheaper kilns. '
 'Finally, we computed the net carbon balance of the hub (stored carbon minus grid electricity and residue haulage) and the amount of LPG per kilogram of shell that would cancel it if households replaced their shell fuel with LPG.'), indent=True)

# ── 3 Results and discussion ───────────────────────────────────────────────
d.add_heading('3 Results and discussion', 1)
d.add_heading('3.1 Mass and energy balances', 2)
para(d, (f'The plant converts {f(fd["F"], 0)} kg/h of fruit into {p["oil"]:.1f} kg/h of argan oil ({f(oil_ty, 0)} t/yr), {p["sap_powder"]:.1f} kg/h of saponin extract, {p["meal"]:.0f} kg/h of meal, {p["biochar"]:.0f} kg/h of biochar, '
 f'{p["bio_oil"]:.0f} kg/h of bio-oil and {p["digestate"]:.0f} kg/h of solid digestate (Table 3). By mass the oil is only {p["oil"] / fd["F"] * 100:.1f} % of the input, but it carries {pc(l["econ_share"])} % of the revenue. '
 f'This asymmetry drives most of the results that follow. The shell, the largest fraction, is the dominant material flow, yet its products have the lowest unit value.'), indent=True)
para(d, (f'The plant is energy self-sufficient. The digester produces {p["CH4_produced"]:.1f} kg/h of methane ({e["chp_fuel_kW"]:.0f} kW LHV), which the engine converts into {e["power_gen_kW"]:.0f} kWe and {e["chp_heat_kW"]:.0f} kWth. '
 f'Site power demand is {e["power_demand_kW"]:.0f} kW, which leaves {e["export_kW"]:.0f} kW for export ({e["export_kW"] * H / 1e3:.0f} MWh/yr). '
 f'Heat demand is only {e["heat_demand_kW"]:.0f} kW, and the solvent recovery unit is the largest consumer ({e["heat_by_unit"]["E102"]:.0f} kW) because it evaporates about {I["units"]["E102"]["Evap kg/h"]:.0f} kg/h of aqueous ethanol. '
 f'The kiln combustor releases {e["pyro_gas_heat_kW"]:.0f} kW from the pyrolysis gas against a pyrolysis demand of {e["pyro_heat_demand_kW"]:.0f} kW, so the kiln is autothermal. Even at the upper enthalpy of 2.0 MJ/kg the pyrolysis gas nearly covers the demand and the CHP surplus closes the small gap, so the uncertain enthalpy for pyrolysis has no effect on the results. '
 f'About {e["chp_heat_kW"] + e["pyro_surplus_kW"] - e["heat_demand_kW"]:.0f} kW of low-grade heat therefore remains unused, an opportunity for fruit drying or for integration with a neighbouring user. '
 f'Integration matters: without the digester, the saponin train must buy its heat from an LPG boiler (oil + saponin configuration), which raises both cost and emissions (Section 3.5).'), indent=True)
t3 = [
 ['Argan oil', f'{p["oil"]:.1f}', f'{oil_ty:.0f}', f'{t["rev"]["Argan oil"] / 1e6:.2f}'],
 ['Saponin extract (powder)', f'{p["sap_powder"]:.2f}', f'{p["sap_powder"] * H / 1e3:.1f}', f'{t["rev"]["Saponin extract"] / 1e6:.2f}'],
 ['Desolventised meal (feed)', f'{p["meal"]:.1f}', f'{p["meal"] * H / 1e3:.0f}', f'{t["rev"]["Press meal (feed)"] / 1e6:.2f}'],
 ['Biochar', f'{p["biochar"]:.0f}', f'{p["biochar"] * H / 1e3:.0f}', f'{t["rev"]["Biochar"] / 1e6:.2f}'],
 ['Bio-oil', f'{p["bio_oil"]:.0f}', f'{p["bio_oil"] * H / 1e3:.0f}', f'{t["rev"]["Bio-oil"] / 1e6:.2f}'],
 ['Solid digestate (25 % TS)', f'{p["digestate"]:.0f}', f'{p["digestate"] * H / 1e3:,.0f}', f'{t["rev"]["Solid digestate"] / 1e6:.2f}'],
 ['Electricity export', f'{e["export_kW"]:.0f} kW', f'{e["export_kW"] * H / 1e3:.0f} MWh', f'{t["rev"]["Electricity export"] / 1e6:.2f}'],
 ['Ethanol in circulation / make-up', f'{p["EtOH_circ"]:.0f} / {p["EtOH_makeup"]:.1f}', f'– / {p["EtOH_makeup"] * H / 1e3:.1f}', f'−{t["EtOH_cost"] / 1e6:.2f}'],
 ['Fresh water', f'{e["fresh_water"]:.0f}', f'{e["fresh_water"] * H / 1e3:,.0f}', '–'],
]
table(d, ['Stream', 'kg/h', 't/yr', 'M USD/yr'], t3, [70, 30, 30, 30],
      caption='**Table 3** Products and key utilities of the integrated biorefinery (base case). The full stream table is given in Table S2.')
para(d, ('These balances can be checked against independent data. The oil yield of 2.8 % of the fruit matches the industrial figure of about 3 L per 100 kg [2]. '
 'The biochar yield follows the argan-shell measurements it is based on [5]. '
 'The methane yield has no argan-specific benchmark; it is consistent with olive pomace [40] but remains the least constrained energy flow in the model. '
 'A measured BMP for argan pulp is the single most useful experiment for reducing this uncertainty.'), indent=True)

d.add_heading('3.2 Economic performance', 2)
para(d, (f'The integrated plant requires an FCI of USD {M(t["FCI"])} M and a total capital investment of USD {M(t["TCI"])} M, including USD {M(t["WC"])} M of working capital, which is mostly stored fruit. '
 f'The rotary kiln and its condenser account for {(t["pce"]["Rotary kiln + combustor"] + t["pce"]["Vapour condenser"]) / t["PCE"] * 100:.0f} % of the purchased equipment, and the solvent-recovery section for a further {t["pce"]["Solvent recovery (2-effect evap. + rectifier)"] / t["PCE"] * 100:.0f} %. '
 f'The annual cost of manufacture is USD {M(t["COMd"], 2)} M. Fruit purchase and contracted kernel extraction together make up {1.23 * (t["fruit_cost"] + t["crack_cost"]) / t["COMd"] * 100:.0f} % of it, and the capital-related charge (0.18 FCI) {0.18 * t["FCI"] / t["COMd"] * 100:.0f} %. '
 f'Revenue is USD {M(t["REV"], 2)} M/yr, so the plant does not cover its cost of manufacture and the NPV is USD {M(t["NPV"])} M. '
 f'The integrated plant breaks even at an oil price of USD {t["MSP"]:.0f}/kg.'), indent=True)
para(d, (f'The oil-only reference has an FCI of only USD {M(t0["FCI"], 2)} M because it consists essentially of a press and a filter (Table 4, Fig. 2). Its cost of manufacture, USD {M(t0["COMd"], 2)} M/yr, is dominated by fruit and kernel extraction, '
 f'and its NPV is USD {M(t0["NPV"])} M with an MSP of USD {t0["MSP"]:.0f}/kg. '
 f'Even this simple plant is marginal at current fruit prices: at {fruit_per_oil:.0f} kg of fruit per kilogram of oil, fruit alone costs about USD {fruit_cost_per_kg_oil:.0f} per kilogram of oil. '
 f'This matches reports that many women’s cooperatives closed after fruit prices rose [41]. '
 f'The integrated plant is nevertheless worse, the opposite of what the by-product literature leads one to expect. '
 f'The reason is structural: argan oil already captures {pc(l["econ_share"])} % of the value of the fruit, so the by-products can contribute at most about USD {(t["REV"] - t["rev"]["Argan oil"]) / 1e6:.1f} M/yr of additional revenue at base prices. '
 f'Against this, the trains add USD {M(t["FCI"] - t0["FCI"])} M of capital and USD {M(t["COMd"] - t0["COMd"], 2)} M/yr of manufacturing cost.'), indent=True)
t4rows = []
for k, lab in (('oil_only', 'Oil only (reference)'), ('oil+sap', 'Oil + saponin'), ('oil+AD', 'Oil + AD/CHP'), ('oil+pyro', 'Oil + pyrolysis'), ('integrated', 'Integrated')):
    tt, ll = B[k]['tea'], B[k]['lca']
    irr = '<0' if (tt['IRR'] is None or tt['IRR'] < 0) else f'{tt["IRR"] * 100:.0f}'
    t4rows.append([lab, f'{tt["FCI"] / 1e6:.2f}', f'{tt["COMd"] / 1e6:.2f}', f'{tt["REV"] / 1e6:.2f}', f'{tt["NPV"] / 1e6:+.1f}',
                   f'{dnpv[k] / 1e6:+.1f}', irr, f'{tt["MSP"]:.0f}', f'{ll["GWP_econ"]:.1f}'])
table(d, ['Configuration', 'FCI', 'COM', 'Revenue', 'NPV', 'ΔNPV vs ref.', 'IRR %', 'MSP', 'GWP'], t4rows, [33, 15, 15, 17, 15, 18, 13, 14, 14],
      caption='**Table 4** Economic and carbon-footprint indicators of the five configurations (base case). FCI, COM (cost of manufacture, COM_{d}), revenue and NPV in M USD (NPV at 10 %); MSP in USD/kg oil; GWP in kg CO₂-eq/kg oil (economic allocation).')
figure(d, os.path.join(OUT, 'Fig2_scenario_economics.png'),
       '**Fig. 2** (a) Annual cost of manufacture by component and revenue by product for the five configurations. (b) NPV at a 10 % discount rate, with the minimum oil selling price (MSP) above or below each bar.')

d.add_heading('3.3 What each valorisation train contributes', 2)
para(d, (f'Adding any single train to the reference lowers NPV (Table 4): by USD {abs(dnpv["oil+sap"]) / 1e6:.1f} M for saponin extraction, USD {abs(dnpv["oil+AD"]) / 1e6:.1f} M for AD/CHP and USD {abs(dnpv["oil+pyro"]) / 1e6:.1f} M for pyrolysis. '
 f'The reasons differ from train to train, and so do the conditions under which each could become worthwhile.'), indent=True)
para(d, (f'**Saponin extraction** yields only {p["saponin"] * H / 1e3:.2f} t/yr of saponins, because the kernel mass is small and the measured saponin content of the cake is below 0.5 % [27, 28]. At USD 35/kg this is worth USD {t["rev"]["Saponin extract"] / 1e6:.3f} M/yr, '
 f'while the extraction, solvent-recovery and drying equipment costs about USD {(B["oil+sap"]["tea"]["FCI"] - t0["FCI"]) / 1e6:.1f} M installed. '
 f'The train breaks even against the reference only at about USD {SAP["breakeven_price"]:,.0f} per kilogram of saponin. '
 f'Such prices imply purified, pharmaceutical-grade saponins, which require purification and certification beyond the scope of this design. '
 f'A value of 4.2 % sometimes quoted as the saponin content of the cake is in fact the saponin concentration of the ethanolic extract [7]; it therefore offers no higher-yield scenario, but it agrees with the purity of our extract. The train would be better justified '
 f'if the same equipment processed press cake bought from many oil producers. The saponin train also depends on the heat of the digester: stand-alone, its LPG boiler adds {B["oil+sap"]["lca"]["gwp_contrib"]["LPG backup heat"] / 3000:.0f} kg CO₂-eq per tonne of fruit.'), indent=True)
para(d, (f'**AD/CHP** converts pulp that currently sells as fodder (USD 0.05/kg) into {e["export_kW"]:.0f} kW of exportable electricity worth only USD {t["rev"]["Electricity export"] / 1e6:.2f} M/yr at the industrial tariff. '
 f'The low value of electricity makes a 125 kWe biogas plant uneconomic without a feed-in premium, a result in line with the dependence of small agricultural biogas plants on support schemes. '
 f'Against the reference, the train breaks even only at an electricity price of about USD {TH["elec_price_AD"]:.2f}/kWh, roughly {TH["elec_price_AD"] / m.BASE["elec_price"]:.0f} times the industrial tariff. '
 f'The train has two further drawbacks. It diverts a feed resource that local herders value, and it creates the largest emission source of the plant (Section 3.5). '
 f'Its benefit is heat integration: it supplies all the heat needed by the saponin train.'), indent=True)
para(d, (f'**Pyrolysis** carries the largest capital charge (USD {(B["oil+pyro"]["tea"]["FCI"] - t0["FCI"]) / 1e6:.1f} M) and earns USD {(t["rev"]["Biochar"] + t["rev"]["Bio-oil"]) / 1e6:.2f} M/yr from biochar and bio-oil. '
 f'Biochar price is, after capital cost, the most influential variable for the gain over the reference (ρ = {SP["dNPV"]["biochar_price"]:.2f}, Fig. 4b). Our USD 0.50/kg is conservative: literature wholesale prices range from USD 0.90 to 2.78/kg [35]. The train matches the reference at USD {TH["biochar_price_pyro"]:.1f}/kg, near the top of that range. Its benefit depends on selling the biochar as a certified product, or as activated carbon, rather than as a bulk soil amendment. '
 f'The yield disagreement between ref. [5] and ref. [6] barely affects NPV, because lower biochar yield is offset by higher bio-oil yield. The shell is also the fraction whose current use, household fuel, would have to be replaced. '
 f'A cheaper kiln helps only together with better prices. The train matches the reference if its equipment costs {PCT["base"] * 100:.0f} % of our rotary-kiln estimate at base prices, {PCT["cdr150"] * 100:.0f} % with credits of USD 150/t, '
 f'and {PCT["cdr150_char1"] * 100:.0f} % if biochar also sells for USD 1.0/kg. Whether a simpler retort kiln can be built at about half the cost and still produce certifiable biochar from argan shell is an open question.'), indent=True)
para(d, (f'The increments are nearly additive: the three single-train penalties sum to USD {(dnpv["oil+sap"] + dnpv["oil+AD"] + dnpv["oil+pyro"]) / 1e6:.1f} M, compared with USD {dnpv["integrated"] / 1e6:.1f} M for the integrated plant. '
 f'Integration therefore brings technical synergies, namely heat supply and a single site and staff, but no economic synergy large enough to change the conclusion. '
 f'The hypothesis that whole-fruit valorisation improves argan-oil economics is rejected at this scale. '
 f'Other fruit-residue biorefineries have paid because one fraction yields a valuable extract in tonnage. In a grape pomace biorefinery, polyphenols supplied 58 % of revenue and turned a loss-making seed-oil plant into a profitable one [48]; '
 f'an integrated olive pomace biorefinery reached an IRR of 12.8 % with its extract sold at EUR 680/t [49]. Argan has no such fraction: its only extract, the saponins, amounts to {p["saponin"] * H / 1e3:.2f} t/yr at this scale, and its high-value product, the oil, is already sold.'), indent=True)

d.add_heading('3.4 Uncertainty and scenarios', 2)
para(d, (f'Across {R["n_mc"]:,} paired Monte Carlo runs, the integrated plant has a positive NPV in {pc(R["prob_npv_pos"])} % of runs and the reference in {pc(R["prob_npv_pos_oil_only"])} % (Fig. 3a). '
 f'The integrated plant never outperforms the reference; the difference in NPV ranges from USD {M(MC["dNPV"]["p5"])} M to {M(MC["dNPV"]["p95"])} M (90 % interval). '
 f'The median MSP is USD {MC["MSP"]["p50"]:.0f}/kg for the integrated plant and USD {MC["MSP_oil_only"]["p50"]:.0f}/kg for the reference, against export unit values of USD 42–59/kg in 2022–2024 [20].'), indent=True)
para(d, (f'Rank correlations separate two questions (Fig. 4). Whether a plant is profitable depends on the fruit price (ρ = {SP["NPV"]["fruit_price"]:.2f}), the oil price (ρ = {SP["NPV"]["oil_price"]:.2f}), the kernel fraction and capital cost. '
 f'Whether the by-product trains are worth adding depends almost entirely on capital cost (ρ = {SP["dNPV"]["FCI_factor"]:.2f}), followed by the biochar price. '
 'Table 5 tests the assumptions most likely to change the conclusion. Cheaper, pre-drought fruit restores profitability to both plants; removing Turton’s general-expense overhead on raw materials lowers both MSPs; and a 10,000 t/yr plant narrows the gap to USD 13/kg. '
 'None of these closes the gap between the integrated plant and the reference, so the ranking is robust even where absolute profitability is not.'), indent=True)
_sc = []
def _row(lbl, o, i):
    _sc.append([lbl, f'{o["NPV"] / 1e6:+.1f}', f'{o["MSP"]:.0f}', f'{i["NPV"] / 1e6:+.1f}', f'{i["MSP"]:.0f}', f'{i["MSP"] - o["MSP"]:.0f}'])
_row('Base case (fruit USD 1.0/kg, oil USD 50/kg)', dict(NPV=t0['NPV'], MSP=t0['MSP']), dict(NPV=t['NPV'], MSP=t['MSP']))
_row('Pre-drought fruit price (USD 0.20/kg)', PD['oil_only'], PD['integrated'])
_row('No general-expense overhead on raw materials', NRO['oil_only'], NRO['integrated'])
_p = dict(m.BASE); _p['capacity_tpy'] = 10000
_r0 = m.evaluate(_p, 'oil_only')['tea']
_row('Capacity 10,000 t/yr', dict(NPV=_r0['NPV'], MSP=_r0['MSP']), dict(NPV=cap[10000]['NPV'], MSP=cap[10000]['MSP']))
table(d, ['Scenario', 'NPV ref.', 'MSP ref.', 'NPV integr.', 'MSP integr.', 'MSP gap'], _sc, [62, 18, 18, 20, 20, 18],
      caption='**Table 5** Scenario results for the oil-only reference and the integrated plant. NPV in M USD at 10 %; MSP and gap in USD/kg oil. The capacity sweep (1,000–10,000 t/yr) is shown in Fig. S2.')
figure(d, os.path.join(OUT, 'Fig3_uncertainty.png'),
       f'**Fig. 3** (a) Monte Carlo NPV distributions of the reference and integrated plants (n = {R["n_mc"]:,}, paired samples). (b) NPV of the integrated plant as a function of oil and fruit prices; solid line, break-even of the integrated plant; dashed line, break-even of the oil-only reference; circle, base case.')
figure(d, os.path.join(OUT, 'Fig4_global_sensitivity.png'),
       '**Fig. 4** Spearman rank correlation between the eight most influential inputs and (a) the NPV of the integrated plant, (b) its NPV gain over the reference and (c) the carbon footprint of the oil (economic allocation).')

d.add_heading('3.5 Carbon footprint', 2)
para(d, (f'Per tonne of fruit, the integrated plant emits {l["GWP_per_t_fruit"]:.0f} kg CO₂-eq before credits, against {l0["GWP_per_t_fruit"]:.0f} kg for the reference (Fig. 5a). '
 f'Methane lost from the digester and slipping through the engine contributes {l["gwp_contrib"]["CH4 leakage & slip"] / l["G_total"] * 100:.0f} %, although only {leak_frac * 100:.1f} % of the methane produced escapes. '
 'The base leakage of 2 % is the average measured at agricultural biogas plants [30], and supply-chain studies report medians near 5 % [31]. '
 f'Leakage (ρ = {SP["GWP_econ"]["CH4_leak_AD"]:.2f}) and slip (ρ = {SP["GWP_econ"]["CH4_slip_CHP"]:.2f}) are therefore the most influential LCA inputs (Fig. 4c), and gas-tight digestate storage, flaring and engine oxidation catalysts the most effective mitigations.'), indent=True)
para(d, (f'With economic allocation the oil footprint is {l["GWP_econ"]:.1f} kg CO₂-eq/kg (90 % interval {MC["GWP_econ"]["p5"]:.1f}–{MC["GWP_econ"]["p95"]:.1f}), {l["GWP_econ"] / l0["GWP_econ"]:.1f} times that of the reference (Fig. 5b). '
 f'Mass allocation gives implausibly low values ({l["GWP_mass"]:.2f}) because each kilogram of oil comes with tens of kilograms of low-value residues. '
 f'Under system expansion, exported electricity displaces {l["credit_elec"] / 1e3:.0f} t CO₂-eq/yr of grid power, more than the plant emits, and the net footprint becomes {l["GWP_sysexp"]:.1f} kg CO₂-eq/kg. '
 'The ranking of the two plants therefore reverses with the multifunctionality method, and a “low-carbon” claim for argan biorefining holds only when grid electricity is credited.'), indent=True)
para(d, (f'Solvent recovery is a design requirement, not an uncertainty. With the loop closed, the footprint rises only from {etoh[0.01]["GWP_econ"]:.1f} to {etoh[0.1]["GWP_econ"]:.1f} kg CO₂-eq/kg across 1–10 % ethanol loss per step, '
 f'whereas single-pass solvent would give {etoh[1.0]["GWP_econ"]:.0f} kg CO₂-eq/kg (Fig. 5c). '
 f'Fresh-water use is {l["water_per_t_fruit"]:.0f} kg per tonne of fruit, mainly digester dilution and cooling. '
 f'Biochar could store about {l["biochar_C_storage_t"] / 3000:.2f} t CO₂ per tonne of fruit (75 % carbon, 80 % permanence), but this lies outside the gate and is not credited here; Section 3.7 values it as a carbon-removal credit.'), indent=True)
para(d, (f'Two footprints of argan oil have been published: 1.5–4.0 kg CO₂-eq/L for cooperative production without allocation [36], and 1.3–3.0 kg CO₂-eq/L for scopes 1 and 2 of 26 producers [37]. '
 f'Our reference ({l0["GWP_econ"]:.1f} kg CO₂-eq/kg) is lower, partly because of economic allocation and partly because firewood roasting is excluded. '
 f'The integrated plant ({l["GWP_econ"]:.1f}) sits inside the band of commodity oils, 2.5–4.3 kg CO₂-eq/kg [38], and virgin olive oil, 1.6–3.3 kg CO₂-eq/kg [39], not below it. '
 'Olive oil turns net negative when orchard sequestration is credited [39]; a comparable argan-forest credit should be reported separately in future work.'), indent=True)
figure(d, os.path.join(OUT, 'Fig5_LCA.png'),
       '**Fig. 5** (a) GWP100 by source per tonne of fruit for the five configurations, before allocation. (b) Footprint of the oil under four multifunctionality treatments; the error bar is the 90 % Monte Carlo interval. (c) Footprint of the oil as a function of the ethanol lost per recovery step.')

d.add_heading('3.6 Scale, feasibility and outlook', 2)
para(d, (f'Scale lowers the MSP of the integrated plant from USD {cap[1000]["MSP"]:.0f}/kg at 1,000 t/yr to USD {cap[10000]["MSP"]:.0f}/kg at 10,000 t/yr (Fig. S2), still above bulk export prices. '
 'A 10,000 t/yr plant would also draw about 6 % of national fruit, which conflicts with the dispersed, rights-based collection system. '
 'A more promising route is a hub-and-spoke model, in which cooperatives press oil locally and a regional hub processes the residues of many of them, giving the by-product trains scale without concentrating fruit collection. Section 3.7 tests this idea.'), indent=True)
para(d, ('Screw pressing and ethanol extraction with solvent recovery are mature. High-solids digestion of dried, tannin-rich pulp has not been demonstrated, and argan-shell pyrolysis data come from laboratory reactors [5, 6]. '
 'Contracting kernel extraction to cooperatives preserves employment but, at reported piece rates, raises concerns about fair pay [22]; mechanisation would trade this cost against regional income.'), indent=True)

d.add_heading('3.7 Carbon credits and a regional residue hub', 2)
_c150 = CDR['150']
para(d, (f'Carbon-removal credits help but do not rescue the 3,000 t/yr plant. Its biochar stores about {g2(_c150["credits_t"])} t CO₂/yr; at USD 150/t this adds USD {_c150["credits_t"] * 150 / 1e6:.2f} M/yr '
 f'and narrows the pyrolysis penalty from USD {abs(CDR["0"]["dNPV_pyro"]) / 1e6:.1f} M to {abs(_c150["dNPV_pyro"]) / 1e6:.1f} M. The train would need about USD {TH["cdr_price_pyro"]:,.0f}/t to break even, more than five times traded prices [47].'), indent=True)
para(d, (f'Scale changes the picture only for pyrolysis (Fig. 6a). A hub built around saponin extraction or digestion loses more money as it grows, because each tonne of residue brings in less than it costs to process, so scale multiplies the loss. '
 f'The pyrolysis hub behaves differently. Its costs are dominated by capital, which grows less than linearly with size, while its revenue grows linearly with throughput. At base prices it still never pays, and its NPV levels off near USD −18 M. '
 f'With credits at USD 150/t it breaks even at about {g2(HB["cdr150"])} t/yr of fruit equivalent ({HB["cdr150"] / NAT * 100:.0f} % of national fruit). '
 f'If biochar also sells for USD 1.0/kg, the low end of the wholesale range [35], the break-even falls to about {g2(HB["char1_cdr150"])} t/yr ({HB["char1_cdr150"] / NAT * 100:.0f} %); biochar at USD 1.0/kg without credits needs about {g2(HB["char1"])} t/yr. '
 f'A 50,000 t/yr hub would treat about {g2(H50["shell_t"])} t/yr of shells, sell {g2(H50["biochar_t"])} t/yr of biochar and generate {g2(H50["co2_t"])} t/yr of removal credits, for an FCI of USD {H50["FCI"] / 1e6:.0f} M. '
 f'The result is fragile (Fig. 6b): the probability of a positive NPV is {HMC["20000"]["prob_pos"] * 100:.0f}, {HMC["30000"]["prob_pos"] * 100:.0f} and {HMC["50000"]["prob_pos"] * 100:.0f} % at 20, 30 and 50 kt/yr.'), indent=True)
para(d, (f'These break-even scales depend on how kiln cost scales, because a 50,000 t/yr hub needs about 16 times the reference kiln throughput. '
 f'With a scaling exponent of 0.7, the break-even with credits alone moves to {g2(HS["exp0.7"]["cdr150"])} t/yr, more than half of national fruit; with kilns limited to 1 t/h and numbered up, it is not reached even with all national shells. '
 f'With biochar at USD 1.0/kg as well, the break-even stays between {g2(ROB_LO)} and {g2(ROB_HI)} t/yr in all three cases (Table S13). '
 'The robust condition for a pyrolysis hub is therefore a biochar price of about USD 1/kg together with carbon-removal credits; credits alone are not enough.'), indent=True)
para(d, (f'The hub is a net carbon sink on its own terms. At 50,000 t/yr it stores {g2(HC["removal_t"])} t CO₂/yr in biochar and emits about {g2(HC["ops_t"])} t/yr from grid electricity and residue haulage, a net removal of {HC["net_per_kg_shell"]:.2f} kg CO₂ per kg of shell (Table S14). '
 f'The shells, however, now heat homes. If households replaced them with LPG, the net removal would be cancelled once each kilogram of shell was replaced by more than {HC["lpg_threshold_MJ_per_kg"]:.1f} MJ of LPG ({HC["lpg_threshold_kg_per_kg"]:.2f} kg). '
 'Certification would require this displacement to be assessed, so the credits a hub could sell, and its revenue, may be smaller than the stored carbon assumed here. '
 'Supplying households with an alternative low-carbon fuel would be part of a credible hub design.'), indent=True)
para(d, ('These numbers point to a different strategy from the whole-fruit concept. The residue worth processing is the shell, the largest and least valued fraction, and only at a scale that gathers shells from a large part of the production region, '
 'with a biochar market of several thousand tonnes per year and certified carbon removal. Both conditions are uncertain. Credits require the biochar to meet certification criteria, such as a limit on its H/C_{org} ratio, and a traceable end use, '
 'and Moroccan demand for biochar has not been quantified.'), indent=True)
figure(d, os.path.join(OUT, 'Fig6_hub.png'),
       '**Fig. 6** Stand-alone regional residue hub. (a) NPV against the amount of fruit whose residues are collected, for hubs built around each train; the upper axis gives the share of national fruit. '
       '(b) Monte Carlo NPV of the pyrolysis hub with carbon-removal credits (USD 50–150–250/t); bars show the 90 % interval and lines the median.')

d.add_heading('3.8 Limitations', 2)
for b_ in ['Unit models are yield-based. Kinetics, phase equilibria in the extractor and digester stability are not modelled, and the results depend on literature yields that have not been validated at pilot scale.',
           'No measured methane potential exists for argan pulp. Saponin content rests on two gravimetric measurements, and no recovery, purity or market-price data exist for an argan saponin extract. These are the priority data gaps.',
           'Fruit, oil, electricity and cracking prices rest partly on press and aggregator sources, and reported fruit-to-oil ratios range from about 33 to 60 kg of fruit per litre; both are covered by the uncertainty ranges but lack an official price series.',
           'Capital costs are Class 5 estimates scaled from generic reference costs; vendor quotations for the kiln, digester and solvent-recovery section would narrow the largest source of uncertainty in the value of the by-product trains.',
           'The LCA covers climate change only; land use, biodiversity effects on the argan forest, and eutrophication from digestate were not assessed.',
           'The reference plant assumes stable markets for pulp as fodder and shell as fuel. If those outlets were saturated, the opportunity cost of the residues, and hence the relative performance of the biorefinery, would change.',
           'The hub analysis assumes that residues can be bought at their current outlet prices and that biochar and carbon credits find buyers at the assumed prices. A hub large enough to pay would itself raise shell prices and test both markets.',
           'Prices were sampled independently. Fruit and oil prices probably move together, so the spread of NPV for each plant is likely overstated; the paired comparison between plants is less affected.']:
    bullet(d, b_)

# ── 4 Conclusions ──────────────────────────────────────────────────────────
d.add_heading('4 Conclusions', 1)
para(d, (f'At a regionally realistic scale of 3,000 t/yr of dried fruit, a whole-fruit argan biorefinery is technically coherent and energy self-sufficient, but it is not economically attractive. '
 f'At the fruit prices that have prevailed since the droughts, even an oil-only plant is marginal, and every by-product train widens the loss. '
 f'Its minimum oil selling price, USD {t["MSP"]:.0f}/kg, is USD {t["MSP"] - t0["MSP"]:.0f}/kg higher than that of an oil-only plant, and it outperformed the oil-only plant in none of {R["n_mc"]:,} paired Monte Carlo runs. '
 f'Each valorisation train lowers NPV because the co-products are worth far less than the capital they require. Fruit price, oil price and capital cost decide whether any argan plant is profitable; capital cost and the biochar price decide whether by-product trains are worth adding. At measured saponin contents, the saponin train needs pharmaceutical-grade prices. '
 f'Environmentally, the footprint of the oil ({l["GWP_econ"]:.1f} kg CO₂-eq/kg with economic allocation) is dominated by methane leakage rather than solvent use once ethanol is recycled, and it becomes negative only under system expansion with grid-electricity credits. '
 f'Scale does not rescue saponin extraction or digestion, which lose more money as they grow. Shell pyrolysis is the exception. A regional hub breaks even at {g2(ROB_LO)}–{g2(ROB_HI)} t/yr of fruit equivalent if biochar sells for USD 1.0/kg and credits for USD 150/t CO₂, '
 f'whatever the kiln-cost scaling; with credits alone it needs {g2(HB["cdr150"])} t/yr or more. At cooperative scale, a pyrolysis train would have to cost about half of our rotary-kiln estimate to pay under the same prices. '
 f'The hub stores {HC["net_per_kg_shell"]:.2f} kg CO₂ net per kg of shell, but replacing the household fuel that shells now provide could consume much of it. '
 f'Argan residue valorisation should therefore start with a shell-pyrolysis hub, a biochar market and certified carbon removal, not with integrated whole-fruit plants. A measured methane potential for argan pulp, vendor quotations for kilns, a survey of Moroccan biochar demand and of household fuel use are the next steps.'), indent=True)

# ── Declarations (RSC) ─────────────────────────────────────────────────────
d.add_heading('Author contributions', 1)
para(d, 'Mouad Hachhach: conceptualization, methodology, software, formal analysis, investigation, visualization, writing – original draft, writing – review & editing.', align='left')
d.add_heading('Conflicts of interest', 1)
para(d, 'There are no conflicts to declare.', align='left')
d.add_heading('Data availability', 1)
para(d, 'The data supporting this article have been included as part of the ESI.† The BioSTEAM model, parameter table, Monte Carlo results and figure scripts are available at ⟦Zenodo DOI⟧.', align='left')
d.add_heading('Acknowledgements', 1)
para(d, ('⟦Funding: name the grant if one supported this work, or delete this sentence.⟧ '
 'A generative AI tool (Claude, Anthropic) was used to assist with model coding, figure scripts, literature checking and language editing. The author checked all code, results and text and takes full responsibility for the content.'), align='left')

d.add_heading('Notes and references', 1)
refs = [
 'Charrouf Z, Guillaume D (2018) The argan oil project: going from utopia to reality in 20 years. OCL 25:D209. https://doi.org/10.1051/ocl/2018006',
 'Hallouch O, Ibourki M, Bijla L, et al. (2025) A review on the utilization of the by-products generated during the production of argan oil. J Agric Food Res 20:101770. https://doi.org/10.1016/j.jafr.2025.101770',
 'Moutik S, Lakram N, Bendaou M, et al. (2019) The effect of including argane by-products (meal and pulp) in dairy ewe diet on milk quality and production, and lamb growth performance. Trop Anim Health Prod 51:2437–2445. https://doi.org/10.1007/s11250-019-01943-w',
 'Zeghlouli J, Christophe G, Guendouz A, et al. (2021) Optimization of bioethanol production from enzymatic treatment of argan pulp feedstock. Molecules 26:2516. https://doi.org/10.3390/molecules26092516',
 'El Kourdi S, Abderafi S, Cheddadi A, Mabrouki J, Abbassi MA (2024) Simulation and multi-objective optimization of argan residues slow pyrolysis for polygeneration of bio-oil, biochar, and gas products. Energy Convers Manag 304:118206. https://doi.org/10.1016/j.enconman.2024.118206',
 'Afailal Z, Gil-Lalaguna N, Macías RJ, Gonzalo A, Sánchez JL (2024) Production of antioxidant additives and high-quality activated biochar from pyrolysis of argan shells. BioEnergy Res 17:453–466. https://doi.org/10.1007/s12155-023-10652-0',
 'Taarji N, Rabelo da Silva CA, Khalid N, et al. (2018) Formulation and stabilization of oil-in-water nanoemulsions using a saponins-rich extract from argan oil press-cake. Food Chem 246:457–463. https://doi.org/10.1016/j.foodchem.2017.12.008',
 'Mirpoor SF, Giosafatto CVL, Mariniello L, et al. (2022) Argan (§Argania spinosa§ L.) seed oil cake as a potential source of protein-based film matrix for pharmaco-cosmetic applications. Int J Mol Sci 23:8478. https://doi.org/10.3390/ijms23158478',
 'Bouqbis L, Daoud S, Koyro H-W, et al. (2016) Biochar from argan shells: production and characterization. Int J Recycl Org Waste Agric 5:361–365. https://doi.org/10.1007/s40093-016-0146-2',
 'Harhar H, Gharby S, El Idrissi Y, et al. (2019) Effect of maturity stage on the chemical composition of argan fruit pulp. OCL 26:15. https://doi.org/10.1051/ocl/2019012',
 'Cortes-Peña Y, Kumar D, Singh V, Guest JS (2020) BioSTEAM: a fast and flexible platform for the design, simulation, and techno-economic analysis of biorefineries under uncertainty. ACS Sustain Chem Eng 8:3302–3310. https://doi.org/10.1021/acssuschemeng.9b07040',
 'Shi R, Guest JS (2020) BioSTEAM-LCA: an integrated modeling framework for agile life cycle assessment of biorefineries under uncertainty. ACS Sustain Chem Eng 8:18903–18914. https://doi.org/10.1021/acssuschemeng.0c05998',
 'Turton R, Bailie RC, Whiting WB, Shaeiwitz JA (2009) Analysis, synthesis, and design of chemical processes, 3rd edn. Prentice Hall, Upper Saddle River',
 'AACE International (2020) Recommended Practice 18R-97: Cost estimate classification system – as applied in engineering, procurement, and construction for the process industries. AACE International, Morgantown',
 'ISO (2006) ISO 14040:2006 Environmental management – Life cycle assessment – Principles and framework. International Organization for Standardization, Geneva',
 'ISO (2006) ISO 14044:2006 Environmental management – Life cycle assessment – Requirements and guidelines. International Organization for Standardization, Geneva',
 'IPCC (2021) Climate Change 2021: The Physical Science Basis. Contribution of Working Group I to the Sixth Assessment Report. Cambridge University Press, Cambridge. https://doi.org/10.1017/9781009157896',
 'Wernet G, Bauer C, Steubing B, et al. (2016) The ecoinvent database version 3 (part I): overview and methodology. Int J Life Cycle Assess 21:1218–1230. https://doi.org/10.1007/s11367-016-1087-8',
 'Angelidaki I, Sanders W (2004) Assessment of the anaerobic biodegradability of macropollutants. Rev Environ Sci Biotechnol 3:117–129. https://doi.org/10.1007/s11157-004-2502-3',
 'Tridge (2026) Argan oil price in Morocco – export transaction data. https://dir.tridge.com/prices/argan-oil/MA. Accessed 27 September 2026',
 'PwC (2026) Morocco – Corporate – Significant developments. Worldwide Tax Summaries. https://taxsummaries.pwc.com/morocco/corporate/significant-developments. Accessed 27 September 2026',
 'Chaudier J, Ferguson J, Facchini A (2026) Huile d’argan. Les Marocaines exploitées, les multinationales enrichies. Orient XXI. https://orientxxi.info. Accessed 27 September 2026',
 'Chemical Engineering (2026) Inflationary pressures push 2025 CEPCI annual average higher than 2024. Chem Eng, April 2026. https://www.chemengonline.com/inflationary-pressures-push-2025-cepci-annual-average-higher-than-2024/',
 'IFI Technical Working Group on GHG Accounting (2019) IFI dataset of default grid factors, v2.0. UNFCCC. https://unfccc.int/sites/default/files/resource/Harmonized_Grid_Emission_factor_data_set.pdf',
 'Kherba (2026) Prix de l’électricité pour l’industrie au Maroc – tarifs ONEE moyenne tension. https://kherba.com/electricite/prix-industrie. Accessed 27 September 2026',
 'Liebetrau J, Reinelt T, Clemens J, et al. (2013) Analysis of greenhouse gas emissions from 10 biogas plants within the agricultural sector. Water Sci Technol 67:1370–1379. https://doi.org/10.2166/wst.2013.005',
 'Lakram N, Moutik S, Mercha I, et al. (2019) Effects of the inclusion of detoxified argan press cake in the diet of dairy goats on milk production and milk quality. Turk J Vet Anim Sci 43:323–333. https://doi.org/10.3906/vet-1809-50',
 'El Kaourat A, Choukri H, Kartah BE, Snoussi A, Zeppa G, Benali A, Taghouti M, El Monfalouti H (2025) Pre-treatment effects on chemico-physical characteristics of argan press cake used for bread production. Foods 14:1315. https://doi.org/10.3390/foods14081315',
 'Kamal R, Kharbach M, Vander Heyden Y, Yu H, Bouklouze A, Cherrah Y, Alaoui K (2021) In vitro & in vivo anti-hyperglycemic potential of saponins cake and argan oil from §Argania spinosa§. Foods 10:1078. https://doi.org/10.3390/foods10051078',
 'Scheutz C, Fredenslund AM (2019) Total methane emission rates and losses from 23 biogas plants. Waste Manag 97:38–46. https://doi.org/10.1016/j.wasman.2019.07.029',
 'Bakkaloglu S, Cooper J, Hawkes A (2022) Methane emissions along biomethane and biogas supply chains are underestimated. One Earth 5:724–736. https://doi.org/10.1016/j.oneear.2022.05.012',
 'Muñoz I, Flury K, Jungbluth N, Rigarlsford G, Milà i Canals L, King H (2014) Life cycle assessment of bio-based ethanol produced from different agricultural feedstocks. Int J Life Cycle Assess 19:109–119. https://doi.org/10.1007/s11367-013-0613-1',
 'PLACEHOLDER_UNUSED',
 'IPCC (2006) 2006 IPCC Guidelines for National Greenhouse Gas Inventories, Vol 2 Energy, Ch 2 Stationary combustion. IGES, Hayama',
 'Nematian M, Keske C, Ng’ombe JN (2021) A techno-economic analysis of biochar production and the bioeconomy for orchard biomass. Waste Manag 135:467–477. https://doi.org/10.1016/j.wasman.2021.09.014',
 'Gebrai Y, Naughton CC, Sánchez KD, Deubel TF, Bargach J (2025) Environmental and social impacts of women’s argan oil production in Morocco. Int J Life Cycle Assess 30:1415–1434. https://doi.org/10.1007/s11367-024-02412-9',
 'Bayssi O, Naimi M, Sabir M, Chikhaoui M, Hallam J (2024) Revealing the ecological footprint of Argan (§Argania spinosa§) derivatives: a comprehensive analysis of the carbon impact of Argan oil. J Clean Prod 461:142636. https://doi.org/10.1016/j.jclepro.2024.142636',
 'Alcock TD, Salt DE, Wilson P, Ramsden SJ (2022) More sustainable vegetable oil: balancing productivity with carbon storage opportunities. Sci Total Environ 829:154539. https://doi.org/10.1016/j.scitotenv.2022.154539',
 'Fernández-Lobato L, García-Ruiz R, Jurado F, Vera D (2021) Life cycle assessment, C footprint and carbon balance of virgin olive oils production from traditional and intensive olive groves in southern Spain. J Environ Manage 293:112951. https://doi.org/10.1016/j.jenvman.2021.112951',
 'Correa S, Llamas M, Passos F, Zahedi S, Espinosa JM, Fermoso FG, Ferrer I (2025) Enhancing methane yield and microbial resilience in olive pomace anaerobic digestion via co-digestion with pig manure. Biotechnol Biofuels Bioprod 18:114. https://doi.org/10.1186/s13068-025-02711-9',
 'Equal Times (2024) Concurrencées par les grandes firmes industrielles, les coopératives de production d’huile d’argan du Maroc ferment, affectant l’emploi des femmes. 17 September 2024. https://www.equaltimes.org/concurrencee-par-les-grandes. Accessed 27 September 2026',
 'Lang HJ (1948) Simplified approach to preliminary cost estimates. Chem Eng 55(6):112–113',
 'Henry M, Kowalczyk M, Maldini M, Piacente S, Stochmal A, Oleszek W (2013) Saponin inventory from §Argania spinosa§ kernel cakes by liquid chromatography and mass spectrometry. Phytochem Anal 24:616–622. https://doi.org/10.1002/pca.2440',
 'Aboudaoud S, El Hallaoui Z, Abderafi S (2025) Specific heat measurements and thermal behaviour analysis of argan residues for pyrolysis applications. Renew Energy 243:122523. https://doi.org/10.1016/j.renene.2025.122523',
 'Daugaard DE, Brown RC (2003) Enthalpy for pyrolysis for several types of biomass. Energy Fuels 17:934–939. https://doi.org/10.1021/ef020260x',
 'Li Z, Shao W, Sun Y, Ren Y (2025) Comparative analysis of three methods for measuring the heat required for biomass pyrolysis. React Kinet Mech Catal 138:3959–3976. https://doi.org/10.1007/s11144-025-02944-7',
 'S&P Global Commodity Insights (2025) Biochar carbon credit prices steady, but sentiment weakens. 13 November 2025. https://www.spglobal.com/commodity-insights/en/news-research/latest-news/electric-power/111325-biochar-carbon-credit-prices-steady-but-sentiment-weakens. Accessed 2 December 2026',
 'Jin Q, O’Keefe SF, Stewart AC, Neilson AP, Kim Y-T, Huang H (2021) Techno-economic analysis of a grape pomace biorefinery: production of seed oil, polyphenols, and biochar. Food Bioprod Process 127:139–151. https://doi.org/10.1016/j.fbp.2021.02.002',
 'Orive M, Cebrián M, Amayra J, Zufía J, Bald C (2021) Integrated biorefinery process for olive pomace valorisation. Biomass Bioenergy 149:106079. https://doi.org/10.1016/j.biombioe.2021.106079',
]
ordered = sorted(range(1, len(refs) + 1), key=lambda i: CITE_ORDER.get(i, 999))
uncited = [i for i in ordered if i not in CITE_ORDER]
if uncited: print('UNCITED refs:', uncited)
ordered = [i for i in ordered if i in CITE_ORDER]
for new_i, old_i in enumerate(ordered, 1):
    r_ = refs[old_i - 1]; i = new_i
    pr = d.add_paragraph(); add_runs(pr, f'{i} {__import__("rsc_refs").rsc(r_)}', 10)
    pr.paragraph_format.line_spacing = 1.15; pr.paragraph_format.left_indent = __import__('docx').shared.Mm(6)
    pr.paragraph_format.first_line_indent = __import__('docx').shared.Mm(-6)

path = os.path.join(OUT, 'Argan_biorefinery_manuscript_RSC_Sustainability.docx')
d.save(path); print('saved', path)
