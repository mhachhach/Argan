# Argan biorefinery: process model, techno-economics and carbon footprint

Code and data for the paper:

> M. Hachhach, *Does whole-fruit valorisation pay? Techno-economic analysis and carbon footprint of argan (Argania spinosa) biorefinery options, from integrated plants to a regional residue hub*. Submitted to RSC Sustainability, 2026.

Argan oil comes from the kernel, which is about 6 % of the dried fruit. The pulp, shell and press cake are often proposed as feedstocks for bioproducts and energy. This repository holds the open model used to test whether that actually pays. It compares an oil-only plant with plants that add saponin extraction from the press cake, anaerobic digestion of the pulp with combined heat and power, and slow pyrolysis of the shell. It also models a stand-alone regional hub that buys residues from many cooperatives.

## What the model does

- Mass and energy balances in [BioSTEAM](https://github.com/BioSTEAMDevelopmentGroup/biosteam), with yield-based unit models and a closed ethanol recycle.
- Techno-economic analysis: equipment costs scaled with the six-tenths rule and CEPCI (2025 USD), Lang factor 3.63, cost of manufacture after Turton et al., discounted cash flow, net present value (NPV) and minimum oil selling price (MSP).
- Cradle-to-gate carbon footprint (GWP100, IPCC AR6), including methane leakage and engine slip, with four multifunctionality treatments: economic and mass allocation, all burden to oil, and system expansion.
- Uncertainty: paired Monte Carlo over 23 parameters (triangular distributions) with Spearman rank correlations, one-at-a-time ranges and scenarios.
- Extensions: break-even prices for each train, biochar carbon-removal credits, the regional residue hub, robustness of the hub to kiln-cost scaling, and the hub's net carbon balance.

## Configurations

| Name in code | Description |
|---|---|
| `oil_only` | Reference plant: press and filter; pulp, shell and cake sold as fodder, fuel and feed |
| `oil+sap` | Reference plus ethanol extraction of saponins from the press cake |
| `oil+AD` | Reference plus anaerobic digestion of the pulp and a biogas engine |
| `oil+pyro` | Reference plus slow pyrolysis of the shell in a rotary kiln |
| `integrated` | All three trains, with shared heat and power |

Calling `evaluate(p, config, hub=True)` removes the oil line and buys the residues at their current outlet prices. This is the regional hub case.

## Main results (base case, 3,000 t/yr of dried fruit)

| | Oil only | Integrated |
|---|---|---|
| Fixed capital investment (M USD) | 0.29 | 6.8 |
| NPV at 10 % (M USD) | −3.9 | −20.1 |
| Minimum oil selling price (USD/kg) | 57 | 84 |
| Share of Monte Carlo runs with NPV > 0 | 38 % | 2 % |
| Oil footprint, economic allocation (kg CO₂-eq/kg) | 1.1 | 2.7 |

The integrated plant did better than the oil-only plant in none of the 2,000 paired runs. A shell-pyrolysis hub breaks even at 15,000 to 24,000 t/yr of fruit equivalent if biochar sells for USD 1.0/kg and carbon-removal credits for USD 150/t CO₂. Saponin and biogas hubs lose more money as they grow.

## Repository contents

| File | Purpose |
|---|---|
| `argan_model.py` | Parameter table `P`, process model, TEA, carbon footprint, Monte Carlo. Writes `results.json`, `monte_carlo.csv`, `stream_table.csv`, `oat.csv` |
| `extensions.py` | Break-even thresholds, carbon credits, regional hub, hub Monte Carlo and robustness tests. Writes `extensions.json` |
| `make_figures.py` | Figs. 1 to 5 and Fig. S2 |
| `make_fig_hub.py` | Fig. 6 (regional hub) |
| `make_pfd.py` | Process flow diagram (Fig. S1) and its stream table |
| `make_toc.py` | Table-of-contents graphic |
| `results/` | Output files used in the paper, so the numbers can be checked without running anything |

All parameter values, ranges and sources are in the dictionary `P` at the top of `argan_model.py`. Each entry is `(base, low, high, note)`. Entries with a low and a high value are sampled in the Monte Carlo analysis.

## Installation

The model was run with Python 3.11. BioSTEAM 2.52 and later need Python 3.12, so the versions below are pinned to keep results identical.

```bash
git clone https://github.com/<your-account>/argan-biorefinery-tea.git
cd argan-biorefinery-tea
python3.11 -m venv .venv
source .venv/bin/activate        # Windows: .venv\Scripts\activate
pip install -r requirements.txt
```

## Running

```bash
N_MC=2000 python argan_model.py   # base case, scenarios and 2,000 Monte Carlo runs (about 1 min)
python extensions.py              # thresholds, carbon credits, hub and robustness (several minutes)
python make_figures.py            # Figs. 1-5 and S2
python make_fig_hub.py            # Fig. 6
python make_pfd.py                # Fig. S1
python make_toc.py                # TOC graphic
```

Output goes to `./out`. Set `OUT_DIR` to write somewhere else. `N_MC` defaults to 1,000; the paper uses 2,000. The random seed is fixed (42 for the main analysis, 7 for the hub), so repeated runs give the same numbers.

To evaluate a single case from Python:

```python
import argan_model as m

p = dict(m.BASE)                 # base-case parameters
p['fruit_price'] = 0.20          # e.g. pre-drought fruit price, USD/kg
r = m.evaluate(p, 'integrated')
print(r['tea']['NPV'], r['tea']['MSP'], r['lca']['GWP_econ'])

hub = m.evaluate(dict(m.BASE, capacity_tpy=30000, cdr_price=150, biochar_price=1.0), 'oil+pyro', hub=True)
print(hub['tea']['NPV'])
```

Scenario parameters that are off in the base case: `cdr_price` (carbon-removal credit, USD/t CO₂), `kiln_exp` (scaling exponent of the kiln), `kiln_max_kgph` (largest single kiln; larger plants use several), `pyro_capex_mult` (multiplier on the pyrolysis equipment cost).

## Limitations

The unit models are yield-based and rely on literature data. No methane potential has been measured for argan pulp, and the saponin content rests on two measurements. Capital costs are AACE Class 5 estimates (about −30/+50 %). Several prices come from press and trade sources. The paper discusses these points and the uncertainty ranges cover them, but the numbers should be read as a screening-level assessment, not a design basis.

## Use of AI tools

A generative AI assistant (Claude, Anthropic) helped write parts of the code and the figure scripts. The author checked every unit against closed mass and energy balances and against the cited literature values, and is responsible for the content.

## Citation

If you use this code, please cite the paper (details will be added on publication) and this repository:

```
Hachhach, M. (2026). Argan biorefinery process model, techno-economic analysis and carbon footprint (v1.0). Zenodo. https://doi.org/<DOI>
```

## License

Released under the MIT License (see `LICENSE`).

## Contact

Mouad Hachhach, LMPEE Laboratory, ENSA Agadir, Ibn Zohr University, Morocco, and Laboratory of Industrial Chemistry and Reaction Engineering, Åbo Akademi University, Finland. m.hachhach@uiz.ac.ma
