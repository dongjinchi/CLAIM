# 版本与口径

本仓库是 CLAIM 的正式版本，持续更新。
**引用本模型的任何数字，都要写明版本号和口径。**

---

## 当前版本：v2.4

| 项 | 值 |
|---|---|
| 日期 | 2026-12-24 |
| 验证环境 | Julia 1.12.6 |

### 自检值

```
compute_scco2(get_model(:national; climate=:fair, scenario="ssp245", end_year=2100);
              year=2030, last_year=2100)  ≈  863.8979882
```

## 版本记录

SCC 单位为 2021 PPP 美元/吨 CO₂。“默认”即上面的自检设定；“BHM”为
`damage_function=:BHM_global, income_state=:none, capital_response=false`，
以实测排放重基准后的 ssp126，2025 年脉冲，损害计到 2100 年。“论文主设定”为
`damage_function=:BK_region, income_state=:none, capital_response=true, local_channel=false`，
情景与年份同 BHM；它从 v2.4 起可以直接运行，此前各版的数值由 v2.4 的代码配当时的参数算出。

| 版本 | 日期 | 内容 | 默认 | 论文主设定 | BHM |
|---|---|---|---|---|---|
| v2 | 2026-08-18 | 首个完整版本 | 690.4507 | 634.22 | 406.2111 |
| v2.1 | 2026-12-24 | 修正 12 国的次区域编码 | 716.2688 | 621.96 | 406.2111 |
| v2.2 | 2026-12-24 | 修正委内瑞拉收入水平 | 863.8980 | 640.1367 | 407.6385 |
| v2.3 | 2026-12-24 | BHM：修正温度零点，重估系数，可做不确定性分析 | 863.8980 | 640.1367 | 271.2289 |
| **v2.4** | 2026-12-24 | 损害函数选项 `local_channel`、`rho_mode` | 863.8980 | 640.1367 | 271.2289 |

### v2.4

**`local_channel`**：是否计入本地温度渠道，默认计入。设为 `false` 时只用全球温度渠道。

**`rho_mode`**：选择资本留存率和损害核，默认 `:country`。rho 是资本留存率：气候损害使产出
下降，投资随之减少，资本逐年偏离原来的路径，rho 决定这种偏离延续多久。

| 取值 | 含义 | `damage_function` | `capital_response` | SCC |
|---|---|---|---|---|
| `:country` | 各国用自己的 rho（默认） | `:BK_region` | `true` | 640.14 |
| `:common` | 各国共用一个 rho | `:BK_region` | `true` | 641.20 |
| `:none` | 不含资本调整 | `:BK_region` | `false` | 477.75 |
| `:pooled_nocap` | 全球共用一条损害核，不含资本调整 | `:BK_global` | `false` | 542.65 |
| `:pooled_cap` | 全球共用一条损害核，含资本调整 | `:BK_global` | `true` | 716.97 |

表中其余设定同论文主设定：`income_state=:none, local_channel=false`，ssp126，2025 年脉冲，
损害计到 2100 年。不相容的组合会报错；BHM 没有局地渠道和资本调整，只接受这两个选项的
默认值（或 `rho_mode=:none`）。新增参数文件 10 个
（`*_common_rho`、`*_pooled_nocap`、`*_pooled_cap` 及两个说明文件）。

默认设定的数值不变。`run_scc_mc` 的结果表新增 `local_channel` 和 `rho_mode` 两列。

### v2.3

BHM 是对照用的损害函数。本版不改变主损害函数的点估计。

**修正温度零点。** BHM 原以 1950 年的观测温度为零点，损害却从 2025 年起算，等于把
1950–2025 年已经发生的升温当成 2025 年以后持续发生的损害。现改为 2025 年的国别温度，
并剔除当年的天气波动，与主损害函数一致。Monte Carlo 每次抽样都重新确定零点；
此前所有抽样共用默认气候下的零点，主损害函数的抽样结果也受影响。

**重估系数，并可做不确定性分析。** 系数改用本项目的面板（185 国，1950–2023 年）重估，
附带 1000 组抽样。`run_scc_mc` 可以选择损害函数、输出逐国结果，并记录 Base 轨在积分期内
人均收入触及上下限的比例。

| | 一次项 | 二次项 | 最优温度 |
|---|---|---|---|
| 原文 | 0.0127 | −0.000487 | 13.04 °C |
| 重估 | 0.011255 | −0.000444 | 12.68 °C |

| BHM 的变化 | SCC | SCC 为正的国家 |
|---|---|---|
| v2.2 | 407.6385 | 145 |
| 改零点 | −133.74 | 145 |
| 重估系数 | −2.67 | 147 |
| v2.3 | 271.2289 | 147 |

**其他修正**，不影响默认设定的数值：

- 计算 SCC 不再改写传入的模型。换气候参数后，可以在同一个模型上直接重算。
- `run_scc_mc`：不抽 FaIR 参数时不再读取其参数组；时间轴不到 2100 年时 `T2100` 记为缺失；
  气溶胶系数取自所给的 `data_dir`；FaIR 参数组的可选列有缺值时报错；可以指定损害起算年
  `bau_ref_year`；模型选项、情景或年份不同时，默认文件名不同。
- `climate=:csv`：默认起始年由 2020 改为 1950，原默认值会报错；从更晚的年份起步时，
  人均收入先递推到该年。
- notebook：损害起算年和模型选项统一在开头设定，点估计与抽样共用；删去最后一格，它重复上一格的
  瀑布图，并引用了不存在的列。
- 指南：按现行做法改写 Monte Carlo 与参数生成两部分，更正状态中心值和 rho 的说明。

**旧脚本需要注意**

- BHM 组件的参数 `tempbase` 换成 `T_ref`。需要旧零点时，把 `climate_tempbase.csv` 的值传给 `T_ref`。
- BHM 的损害起始年不晚于观测段末年（随包数据为 2024 年）时，必须自行给定 `T_ref`，否则报错。
- `apply_theta!` 改名为 `apply_damage_draw!`，原名保留为别名。
- `run_scc_mc` 的结果表新增 `clipped_frac`，以及记录设定的 `scenario`、`pulse_year`、`last_year`、
  `bau_ref_year`、`damage_function`、`income_state`、`capital_response`。

### v2.2

**修正委内瑞拉收入水平。** PWT 11.0 按 2021 年价格确定各国收入水平。委内瑞拉当年恶性通胀，
价格水平约为美国的 23.7 倍，整条收入序列因此低了约 38 倍，增长率不受影响。
现以 2011 年为基准重新定标，乘以 37.98：1950 年人均 GDP 由 318 美元改为 12,089 美元。
修正在回归的源数据中进行，回归与损害核拟合全部重做。185 国都做了同样的检查，
只有委内瑞拉需要修正。

**货币单位更正为 2021 PPP 美元。** 原文档写作 2017 PPP，标注有误，数值不受影响。

| 默认 SCC 的变化 | |
|---|---|
| v2.1 | 716.2688 |
| 只改收入水平 | +1.45 |
| 换用重做后的损害参数 | +146.18 |
| v2.2 | 863.8980 |

默认 SCC 的上升主要来自收入交互项（`income_state=:dynamic`）。委内瑞拉原来被当作最穷的
国家之一，这一国的数据足以改变“损害如何随收入变化”的估计。关闭收入交互项
（`income_state=:none`）时，同一修正只使 SCC 由 773.33 升至 799.38。
修正后，0 至 10 年共 11 个期限的收入交互系数中，有 10 个的 90% 区间包含零。

更新的参数文件：v2.1 列出的 6 个文件，以及 `socioeconomic_ypc0`、`damage_state_centers`。
代码没有变化。v2.2 前后的默认 SCC 不能混用。

### v2.1

**修正次区域编码。** 损害回归按次区域控制时间趋势。173 国使用联合国 M49 次区域代码，
另有 12 国误填为世界银行的区域名，多分出了 5 个小组。涉及香港、澳门、新加坡、卢森堡、
阿鲁巴、库拉索、荷属圣马丁、巴林、巴勒斯坦、冈比亚、索马里、南苏丹。
12 国改用 M49 代码后，回归与损害核拟合全部重做。

**回归的重抽样由 300 次增至 1000 次。** 重抽样给出标准误，标准误又是拟合损害核的权重，
所以点估计也会小幅变化。`run_scc_mc` 可用的损害参数抽样上限随之升至 1000。

| 默认 SCC 的变化 | |
|---|---|
| v2 | 690.4507 |
| 重抽样增至 1000 次 | −5.80 |
| 次区域编码修正 | +31.62 |
| v2.1 | 716.2688 |

更新的参数文件：`damage_basis`、`damage_structural_params`、`damage_weights`、
`damage_theta_base`、`damage_theta_draws`、`damage_theta_draws_bootstrap`。
代码没有变化。

删除 `damage_cholesky.csv` 和 `damage_theta_draws_sharedz.csv`：旧抽样方法的产物，
模型不读取。

---

## 模型口径

数值随口径变化，且**同一个模型不同口径的数字不可混引**。当前版本是：

| 口径项 | 取值 |
|---|---|
| 情景 | **以实测 2024 年排放重基准后的 ssp245**（不是纯粹的 SSP2-4.5，见下）；脉冲年 2030；损害积分至 2100 |
| 排放输入 | `fair_data/rcmip_ssp*_..._rebased_obs.csv`：**2016–2024 用实测清单**（EDGAR-2025 / CEDS v_2025_03_18 / GFED5.1），2025–2500 按实测 2024 年水平整体重基准。原始 RCMIP 情景文件同目录留存但模型不读。见 `CLAIM_model_guide.md` §4.1.1 |
| 标准误 | year-block bootstrap，**块长 15，重抽样 1000 次**（非 Driscoll-Kraay 渐近） |
| 资本留存权重 $\rho_c$ | **由 PWT 11.0 实测资本存量 `rnna` 算出**（非 $(1-\delta)/(1+g)$ 代理） |
| 结构参数缺失填补 | 同洲之内、人均收入最近 3 国均值（非统一默认值） |
| Ramsey 折现 | FUND 口径：人均产出增长率、一阶折现核、逐国折现后跨国求和 |
| 排放脉冲 | FUND 惯例，平摊到 10 年；实际注入 10⁷ 吨 CO₂，结果折算为每吨 |
| 损害核 | 单核 $\zeta_s=Ae^{-Bs}+Cs^{\nu}e^{-Ds}$，$\nu=3$ 为校准常数 |

### 到达 v2 的变更

| 变更 | 日期 | SCC |
|---|---|---|
| 起点 | 2026-08-08 | 679.3368902160977 |
| $\alpha$ 缺失国改用同洲收入近邻填补 | 2026-08-08 | +0.733% → 684.3140 |
| Ramsey 折现因子期次对齐 FUND | 2026-08-08 | −2.482% → 667.3285 |
| $\rho$ 换成实测资本存量口径 | 2026-08-08 | +3.00% → 687.3172 |
| **排放输入的观测校正**（2016–2024 换实测、2025+ 重基准） | 2026-08-18 | +0.456% → **690.4507** |
| 全量去掉 `_bkw` 命名（纯改名，见下） | 2026-08-18 | **不变**（逐位 690.4507205341098） |

### 2026-08-18 的命名变更

模型已把 Bilal & Känzig 的损害量化方法**内化为一部分**，但只是一部分；到处挂 `bkw`
会让使用者误以为整个模型是他们研究的集成。故全量改名，**纯重命名、零数值影响**
（改后 SCC 逐位不变，全部测试保持绿色）：

| 旧 | 新 |
|---|---|
| `MimiCLAIM_bkw.jl` / `.ipynb` | `MimiCLAIM.jl` / `.ipynb` |
| `helper_bkw.jl` | `helper_damage.jl` |
| `components_damage/bkw_damage.jl` | `components_damage/claim_damage.jl` |
| 组件名 `:bkw_damage` | `:claim_damage` |
| `add_bkw_components!` / `add_bkw_shared_params!` / `connect_bkw_components!` / `setup_bkw_dimensions!` | `add_claim_*` / `connect_claim_*` / `setup_claim_*` |
| `update_bkw_damage_params!` | `update_claim_damage_params!` |
| `load_bkw_state_centers` | `load_damage_state_centers` |

**`:BK_global` / `:BK_region` 两个开关保留原名**：它们是论文对比开关，字面含义就是
"复现 Bilal & Känzig 的那个设定"，改名反而失真。

那次排放校正同时把模型 2024 年的温室气体浓度拉近观测：CH₄ 误差由 −21.33 ppb
变成 +10.85 ppb，三气体相对误差合计由 1.5124% 降到 1.0183%。CO₂ 略微变差
（+0.76 → +0.95 ppm），残差在 FaIR 的碳循环参数上，不在排放清单上。

---

## 未包含的内容

| 未包含 | 原因 |
|---|---|
| MESMER 标定数据（32.8 GB） | 标定阶段输入，`get_model` 不读；含第三方 ESM 原始数据 |
| 标定与回归脚本、测试 | 属于研究仓库 |

## 两档发行

完整包分两档，界线是**一个文件**：

| 档 | 体积 | 内容 |
|---|---|---|
| 基础包 | **约 82 MB** | 除下面那一个文件之外的全部 |
| 可选组件 | +115 MB | `data/unshared_parameters/climate_grid_innov_chol.csv` |

```
climate_grid_innov_chol.csv
  SHA-256  4265616099C20059E13CE981677F15784A3751EE6F9305EAD41CD3F0EE3CA71F
  字节数    115,241,260
```

`.gitignore` 已把它排除，所以 `git add .` 得到的就是基础包。
要随包分发它，用 Git LFS 或单独下载——**不要直接 `git add`**。

### 这条界线是实测出来的，不是按文件名猜的

| 测试 | 结果 |
|---|---|
| 删掉该文件后跑 `get_model` + `run` + `compute_scco2` | ✅ SCC 与完整包**逐位一致** |
| 删掉后调用 `cached_mesmer_grid`（重抽局地天气的入口） | ❌ `missing MESMER grid parameter file: ...climate_grid_innov_chol.csv` |

调用链：`load_innov_cholesky` → `load_mesmer_grid` → `cached_mesmer_grid`，
两个终点分别是 `helper_mc.jl` 的 `run_scc_mc`（且仅当 `sample_mesmer=true`）
与 `regenerate_national_mesmer_inputs`。**`get_model` 不在链上。**

缺它不会静默降级：`sample_mesmer=true` 时直接报错并指名缺哪个文件。
