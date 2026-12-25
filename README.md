# CLAIM: a country-level climate-economy model

CLAIM is an integrated assessment model (IAM) at **country resolution**. It couples the FaIR
carbon cycle and climate model, MESMER regional downscaling, and **country-level damage
kernels** inverted from empirical impulse responses. It reports climate losses by country and
year, and the social cost of carbon (SCC).

CLAIM differs from most IAMs on the damage side. The damage function is **inverted** from panel
local projection (LP) impulse responses in the style of Bilal & Känzig, and capital
accumulation is modelled explicitly as a second channel. The hit to productivity and the
observed loss of output are therefore two different quantities in the model.

---

## 1. Quick start

CLAIM needs **Julia 1.12** (1.8.1 also works). The first run compiles for about a minute; later
runs take about 4 seconds.

```julia
include("src/MimiCLAIM.jl")

m = get_model(:national; climate=:fair, scenario="ssp245", end_year=2100)
run(m)

scc = compute_scco2(m; year=2030, last_year=2100)
```

Self-check value of the current version, **v2.7**:

```
compute_scco2(get_model(:national; climate=:fair, scenario="ssp245", end_year=2100);
              year=2030, last_year=2100)  ≈  863.8979882
```

**Run this line first.** If the first 8 significant digits differ, the data are incomplete or
your Julia or package versions differ; fix that before using any other result. `SNAPSHOT.md`
lists the changes and self-check values of every version.

From v2.4 on, the main setting of the paper (global temperature channel only, no income
interaction) runs directly:

```julia
m = get_model(:national; climate=:fair, scenario="ssp126", end_year=2100,
              income_state=:none, local_channel=false)
compute_scco2(m; year=2025, last_year=2100)                        # ≈ 640.1367057
compute_scco2(m; year=2025, last_year=2100, equity_weights=true)   # ≈ 1127.0855064, equity-weighted
```

`src/MimiCLAIM.ipynb` is the **main entry point for users**, with the full workflow for
modelling, plotting and uncertainty analysis. `src/MimiCLAIM.jl` is a compact library entry
point for scripts. `get_model` behaves the same in both.

**`CLAIM_model_guide.md`** explains how the model is built and run and how the SCC is computed.
The guide, `SNAPSHOT.md` and the code comments are in Chinese.

---

## The social cost of carbon by country

![Social cost of carbon in 185 countries under SSP1-2.6](scc_results/country_scc_map.png)

Social cost of carbon by country under SSP1-2.6, in 2021 PPP US dollars per tonne of CO₂.
Numbers in brackets in the legend are the number of economies in each class; grey areas are not
covered by the model. Boundaries follow the China edition of Natural Earth.

| Scenario | Global SCC | 66% interval |
|---|---|---|
| SSP1-2.6 | 640 | 358 – 899 |
| SSP2-4.5 | 717 | 408 – 1032 |
| SSP3-7.0 | 899 | 519 – 1320 |
| SSP1-2.6, equity-weighted | 1127 | 686 – 1544 |
| SSP2-4.5, equity-weighted | 1417 | 874 – 1997 |
| SSP3-7.0, equity-weighted | 2094 | 1285 – 3072 |

These results are for an emission pulse in 2025, with damages counted to 2100. They use the main
setting of the paper, which differs from the defaults of `get_model`. Country values, intervals
and settings are in [`scc_results/`](scc_results/README.md).

---

## 2. Contents

```
CLAIM/
├── README.md               this file
├── SNAPSHOT.md             version history, self-check values, conventions (read before citing numbers)
├── CLAIM_model_guide.md    full guide: building, running, SCC
├── scc_results/            SCC of 185 countries, equity-weighted results, world map
├── src/                    the model (components, helpers, two entry points)
│   ├── MimiCLAIM.ipynb       main entry point (notebook)
│   ├── MimiCLAIM.jl          library entry point
│   ├── components_climate/   FaIR carbon cycle, radiative forcing, temperature, downscaling
│   ├── components_damage/    claim_damage (this model) and bhm_damage (for comparison)
│   ├── components_socio/     socioeconomic scenarios
│   └── helper/               support functions: FaIR, MESMER, damage kernels, SCC, Monte Carlo
└── data/
    ├── shared_parameters/    parameters shared by components, such as the region list
    ├── unshared_parameters/  generated parameters of each component (kernel basis, MESMER grid)
    ├── fair_data/            original FaIR gas-cycle parameters
    └── shapefile/            country boundaries (for the SCC map in the notebook)
```

The notebook creates `results/` for its figures and tables.

---

## 3. Base package and optional component

One 115 MB file serves a single feature, so it is distributed separately:

| | Size | What you can do |
|---|---|---|
| **Base package** | **about 82 MB** | Build the model, run any scenario, compute the **SCC** and country losses, run the notebook (except section 11b), and run Monte Carlo without resampling local weather (`sample_mesmer=false`) |
| **+ optional component** | +115 MB | Monte Carlo can also resample local weather (the default of `run_scc_mc`) |

The optional component is this file:

```
data/unshared_parameters/climate_grid_innov_chol.csv
  SHA-256  4265616099C20059E13CE981677F15784A3751EE6F9305EAD41CD3F0EE3CA71F
  bytes    115,241,260
```

**Put it at this path and it is used**; no configuration is needed.

The file is the lower-triangular Cholesky factor of the MESMER innovation covariance for local
variability, stored as 4 million sparse triplets (`row,col,value`) over 5,940 land grid cells. It
turns independent normal innovations into weather fields with the right spatial correlation, so
it is needed only when local weather is **resampled**. `get_model`, `run` and `compute_scco2` use
the national series generated beforehand (`climate_region_lv.csv` and others) and never read it.

Without the file, `run_scc_mc(...; sample_mesmer=true)` stops with an error that names the missing
file. To get an uncertainty interval without it, use
`run_scc_mc(; sample_theta=true, sample_mesmer=false)`: damage parameters, FaIR parameters and
warming patterns are still sampled, and local weather stays at the series in the package.

---

## 4. What to state when citing results

**1. The model covers market output losses only.** It does not use the value of a statistical life
(VSL), so mortality, ecosystems and non-market health losses are outside its boundary. The large
mortality SCCs in the literature come almost entirely from VSL; they are not on the same basis and
cannot be added to or compared with CLAIM's numbers.

**2. Report the mean and the interval with every point estimate.** Uncertainty in the damage
parameters is large: under the default setting, 1,000 draws of the damage parameters give a mean
of 864, a 90% interval of 47 to 1529, and $P(\mathrm{SCC}<0)=4.0\%$.

**3. The interval does not cover all uncertainty.** The Monte Carlo samples 6 pooled regression
coefficients and the climate layer. The country-level kernel shape parameters `B` and `D` stay
fixed. The climate layer is a lower bound too: local variability comes from a single Earth system
model, and models are not weighted by performance. See `CLAIM_model_guide.md`.

**4. The scenarios are SSPs rebased on observed 2024 emissions.** Emissions for **2016–2024 are
observed inventories** (EDGAR-2025, CEDS v_2025_03_18 and GFED5.1), and **2025–2500 is rebased as a
whole on the observed 2024 level**. The SSP scenarios branch in 2015, while damages in the model
start in 2025. The original scenarios therefore miss the 2020 COVID-19 shutdown and overstate CO₂
by about 4%. The correction changes the model's error in the 2024 CH₄ concentration from −21.3 ppb
to +10.9 ppb.

The rebasing scales the whole future path by a constant that differs by scenario (1.0234 for
ssp245, 1.2974 for ssp119). Net-zero years are preserved exactly, but **negative emissions in
low-emission scenarios are scaled up as well**: `ssp119` implies about 30% more carbon removal than
the original scenario. State this when you use `ssp119` or `ssp126`. See `CLAIM_model_guide.md`,
section 4.1.1.

---

## 5. Known structural limitations

The percentages were measured with the v2 parameters.

| Feature | Consequence |
|---|---|
| The depreciation rate $\delta$ is the same with and without damages | Direct destruction of capital by storms and floods is not modelled ⟹ **underestimate** |
| The saving rate $s$ is the same with and without damages | Saving does not adjust to damages ⟹ **overestimate** |
| The two points above work in opposite directions | **The sign of the net bias is unknown**; report them together |
| The lower bound of the kernel parameter $B$ is an extrapolated prior | The 11-year estimation window carries no information on persistence beyond it; the prior is worth about 4% of the SCC |
| The capital recursion is linearised | About 1.6% error in the output path; the marginal response does not change with accumulated damages, as it would in reality |

---

## 6. What is not included

- **The calibration chain**: MESMER grid training, the constrained FaIR ensemble and the kernel
  inversion, with their raw inputs (33 GB, partly third-party Earth system model data that cannot be
  redistributed freely). The package contains the **calibrated parameters** and runs as it is, but
  the calibration cannot be redone from it.
- **The regression stage**: the panel local projections behind the damage kernels belong to the
  upstream research workflow.
- **Tests and research scripts**: these stay in the research repository.

To reproduce the calibration or the inversion, please contact the authors for the research
repository.
