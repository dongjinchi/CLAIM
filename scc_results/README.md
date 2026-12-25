# Social cost of carbon (SCC) by country

SCC of 185 countries under three scenarios, with and without equity weights.

| File | Contents |
|---|---|
| `global_scc.csv` | Global SCC, the sum over the 185 countries |
| `country_scc_by_scenario.csv` | SCC by country under SSP1-2.6, SSP2-4.5 and SSP3-7.0 |
| `country_scc_equity_weighted.csv` | Equity-weighted SCC by country under the same scenarios |
| `country_scc_map.png` | World map under SSP1-2.6 |

## Map

Boundaries follow the China edition of Natural Earth, in which Taiwan is coloured as part of China. The model uses the economies of the Penn World Table, so the tables list the value for Taiwan separately (`TWN`). Numbers in brackets in the legend are the number of economies in the tables.

## Settings

- Unit: 2021 PPP US dollars per tonne of CO₂.
- The emission pulse starts in 2025; damages are counted to 2100.
- Pure rate of time preference 1.5%, elasticity of marginal utility 1.45.
- Model options: `damage_function=:BK_region, income_state=:none, capital_response=true, local_channel=false`. These differ from the defaults of `get_model`.

## Intervals

`lower_66` and `upper_66` are the 16.7th and 83.3rd percentiles of 1,000 joint draws of climate and damage parameters. All scenarios use the same draws.

The global interval is computed from the global sum in each draw, so it is not the sum of the country bounds.

## Equity weights

The weight of a country is its GDP per capita in 2025 divided by the population-weighted mean of the 185 countries, raised to the power −1.45. GDP per capita excludes climate damages. Poorer countries have larger weights.

## Columns

| Column | Meaning |
|---|---|
| `iso3`, `country` | Country code and name |
| `ssp126_scc` etc. | Point estimate under the scenario |
| `ssp126_lower_66`, `ssp126_upper_66` etc. | 66% interval; weighted in the equity-weighted file |
| `ssp126_gdp_per_capita_2025` etc. | GDP per capita in 2025 (2021 PPP US dollars) |
| `ssp126_equity_weight` etc. | Equity weight |
| `ssp126_scc_equity_weighted` etc. | Weighted point estimate |
| `equity_weighted` | Whether the row is equity-weighted |
| `median` | Median of the 1,000 draws |
| `countries_positive` | Number of countries with a positive point estimate |
| `countries_interval_above_zero` | Number of countries whose whole 66% interval is above zero |
