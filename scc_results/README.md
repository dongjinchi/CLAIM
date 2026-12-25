# 各国碳社会成本（SCC）结果

185 国在三个情景下的 SCC，以及公平加权后的结果。

| 文件 | 内容 |
|---|---|
| `global_scc.csv` | 全球 SCC，即 185 国之和 |
| `country_scc_by_scenario.csv` | 各国 SCC：SSP1-2.6、SSP2-4.5、SSP3-7.0 |
| `country_scc_equity_weighted.csv` | 同样三个情景下公平加权的各国 SCC |
| `country_scc_map.png` | SSP1-2.6 下的全球地图 |

## 地图

边界采用 Natural Earth 中国版，台湾作为中国的一部分着色。模型沿用 Penn World Table 的经济体划分，表中台湾的数值单列（`TWN`）。图例括号内是表中的经济体数。

## 设定

- 单位：2021 PPP 美元/吨 CO₂。
- 排放脉冲从 2025 年开始，损害计到 2100 年。
- 纯时间偏好率 1.5%，边际效用弹性 1.45。
- 模型选项：`damage_function=:BK_region, income_state=:none, capital_response=true, local_channel=false`。这与 `get_model` 的默认设定不同。

## 区间

`lower_66` 和 `upper_66` 是 1000 次联合抽样的第 16.7 和第 83.3 百分位，抽样同时覆盖气候和损害参数。各情景使用同一组抽样。

全球区间先在每次抽样中对各国求和，再取百分位，因此不等于各国区间端点之和。

## 公平加权

某国的权重 =（该国 2025 年人均 GDP ÷ 185 国人口加权平均）的 −1.45 次方。人均 GDP 不含气候损害。人均 GDP 越低，权重越大。

## 字段

| 字段 | 含义 |
|---|---|
| `iso3`、`country` | 国家代码、国名 |
| `ssp126_scc` 等 | 该情景下的点估计 |
| `ssp126_lower_66`、`ssp126_upper_66` 等 | 66% 区间；在公平加权文件中为加权后的区间 |
| `ssp126_gdp_per_capita_2025` 等 | 2025 年人均 GDP（2021 PPP 美元） |
| `ssp126_equity_weight` 等 | 公平权重 |
| `ssp126_scc_equity_weighted` 等 | 加权后的点估计 |
| `equity_weighted` | 该行是否公平加权 |
| `median` | 1000 次抽样的中位数 |
| `countries_positive` | 点估计为正的国家数 |
| `countries_interval_above_zero` | 66% 区间全部大于零的国家数 |
