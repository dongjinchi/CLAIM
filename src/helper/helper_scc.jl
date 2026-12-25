# ============================================================================
# 【helper_scc.jl】CLAIM 损害模块专用的 SCC 计算模块（取代已删除的 MimiFUND 移植文件
# new_marginaldamages.jl）。
# 设计要点：
#   1. 仅支持 CO₂ 脉冲，注入 FaIR 的 co2_cycle（模型须以 climate=:fair 构建）；
#   2. 年份索引全部基于模型自身的 time labels，不再硬编码 1990/1950 基年；
#   3. Base/Pulse 共用参考温度：先跑一次 Base，把它在 damage_start_year 当年的温度
#      显式写进 Pulse 轨的 T0_global（B&K）或 T_ref（BHM），脉冲因此不会挪动零点
#      （get_marginal_model）。传入的模型不被改写，换气候参数后可以直接再算；
#   4. Ramsey 折现率 = prtp + eta·g，g 用含气候损害的 Base 轨
#      claim_damage:ypc_new 增长率逐国逐年递推（DICE 式内生折现——损害压低
#      未来增长 → 折现率内生下降 → SCC 上升）。
#   5. θ 不确定性不在此处抽样——外部循环 get_model(theta_id=i) 后逐次调用
#      compute_scco2 即可（damage_theta_draws.csv 预抽样机制）。
# ============================================================================

# 【emissionspulse 组件】排放脉冲加法器：output = input + add。
# 插在 emissions 组件与 co2_cycle 之间，用于给 Pulse 轨注入边际排放。
# 与 Mimi.adder 类似，但允许 missing 值直接透传。
@defcomp emissionspulse begin
    add    = Parameter(index=[time])
    input  = Parameter(index=[time])
    output = Variable(index=[time])

    function run_timestep(p, v, d, t)
        v.output[t] = Mimi.@allow_missing(p.input[t]) + p.add[t]
    end
end

# 【_time_index】模型时间轴上 year 的下标；year 不在时间轴内时报错。
function _time_index(m, year::Int)
    idx = findfirst(==(year), Mimi.time_labels(m))
    idx === nothing && error("year $year 不在模型时间轴 $(first(Mimi.time_labels(m))):$(last(Mimi.time_labels(m))) 内")
    return idx
end

function active_damage_component(m::Model)
    Mimi.has_comp(m, :claim_damage) && return :claim_damage
    Mimi.has_comp(m, :bhm_damage) && return :bhm_damage
    error("model has no supported damage component")
end

# 【add_co2_pulse!】向模型 m 插入 emissionspulse 组件并接线：断开
# emissions 与 co2_cycle 的直连，改为经过脉冲加法器；把 pulse_size 吨 CO₂
# 平摊到 year 起的 pulse_length 年（换算为 GtC/yr：/1e9 吨→Gt，×12/44 CO₂→C）。
function add_co2_pulse!(m::Model, year::Int; pulse_size::Float64=1e7, pulse_length::Int=10)
    years = Mimi.time_labels(m)
    yi = _time_index(m, year)
    pulse_length >= 1 || error("pulse_length 须至少为 1，收到 $(pulse_length)")
    yi + pulse_length - 1 <= length(years) ||
        error("脉冲窗口 $(year)-$(year + pulse_length - 1) 超出模型时间轴末年 $(last(years))；请缩短 pulse_length 或延长 end_year")

    add_comp!(m, emissionspulse, after=:emissions)
    addem = zeros(length(years))
    addem[yi:(yi + pulse_length - 1)] .= pulse_size / (pulse_length * 1e9) * (12.0 / 44.0)
    update_param!(m, :emissionspulse, :add, addem)
    connect_param!(m, :emissionspulse, :input, :emissions, :E_co2)
    connect_param!(m, :co2_cycle, :E_co2, :emissionspulse, :output)
    return m
end

# 【get_marginal_model】构建 Base/Pulse 双轨边际模型对：以 m 为 Base，
# 复制出 Pulse 轨并注入 CO₂ 脉冲。两轨差分（除以 pulse_size）即得
# 单位排放的边际效应。
#
# 两轨必须共用同一个参考温度。m 的参考温度为自动（NaN）时，把 Base 轨解析到的值
# 显式写进 Pulse 轨；Base 轨保持自动，它没有脉冲，运行时得到的是同一个值。
function get_marginal_model(m::Model; year::Int, pulse_size::Float64=1e7, pulse_length::Int=10)
    run(m)
    mm = create_marginal_model(m, pulse_size)
    if active_damage_component(m) === :claim_damage
        if isnan(m[:claim_damage, :T0_global])
            dsy = Int(m[:claim_damage, :damage_start_year])
            update_param!(mm.modified, :claim_damage, :T0_global,
                          Float64(m[:temperature, :T][_time_index(m, dsy)]))
        end
    elseif any(isnan, m[:bhm_damage, :T_ref])
        update_param!(mm.modified, :bhm_damage, :T_ref,
                      collect(Float64, m[:bhm_damage, :T_ref_used]))
    end
    add_co2_pulse!(mm.modified, year; pulse_size=pulse_size, pulse_length=pulse_length)
    return mm
end

# 【compute_scco2】计算指定排放年份的 CO₂ 社会成本（$/吨 CO₂，价格基准
# 与 ypc 数据一致，即 2021 PPP 不变价美元）。
# 流程：(1) 构建 Base/Pulse 边际模型对，两轨共用 Base 的参考温度；(2) 运行至
# last_year；(3) 差分得边际损害（claim_damage:loss，$/吨），按
# Ramsey 折现（prtp + eta·g）逐国折现后加总。
# 关键字参数：
#   year         —— 排放脉冲年份（必填）
#   last_year    —— 损害积分截断年，默认取模型时间轴末年（get_model 默认
#                   2150；时间轴最远可建到 2500，用户可任选截断年）
#   eta, prtp    —— Ramsey 折现参数（默认 1.45 / 0.015，FUND 口径）。各自可以是
#                    标量（各国共用）或长度等于区域数的向量（逐国偏好）
#   pulse_size   —— 脉冲总量（吨 CO₂，默认 1e7）
#   pulse_length —— 脉冲平摊年数（默认 10，FUND 惯例）
#   equity_weights —— true 时对各国 SCC 做公平加权（见 equity_weight_vector）；
#                    只能配标量 eta
#   equity_weights_normalization_region
#                —— 以谁的收入为参考：0 = 全球人口加权平均，k = 第 k 个区域
#   return_details —— true 时返回 (scc, scc_regional, marginaldamage, df, mm,
#                    equity_weight)。加权时 scc 与 scc_regional 为加权后的值；
#                    marginaldamage 与 df 始终不含权重；不加权时 equity_weight 为
#                    nothing。
#                    mm.base 就是传入的 m（Mimi 的约定），之后改动 m 会同时改动它
# 【_check_preference / _preference_at】折现偏好参数的逐国化。
#
# Ramsey 率 `prtp + eta·g` 里的 g 一直是逐国的（各国走自己的含损害基线增长率）；
# 这两个函数只把 prtp 与 eta 也放开成逐国，折现的结构没有变。
# 向量长度必须正好等于区域数：长度不符时报错而不是循环或补零，否则一次错位
# 会让每个国家用上别人的偏好，而结果看上去完全正常。
_check_preference(v::Real, ::Int, ::AbstractString) = Float64(v)
function _check_preference(v::AbstractVector{<:Real}, n::Int, name::AbstractString)
    length(v) == n ||
        error("$(name) 有 $(length(v)) 个值，但模型有 $(n) 个国家：逐国偏好必须一一对应")
    all(isfinite, v) || error("$(name) 含非有限值")
    return collect(Float64, v)
end
_preference_at(v::Float64, ::Int) = v
_preference_at(v::Vector{Float64}, r::Int) = v[r]

# 【ramsey_scc_regional】把边际损害按 Ramsey 率折现并逐国加总。
#
# 单独提出来，是因为**折现与损害流是可分的**：给定一次模型运行的 marginaldamage
# 与 ypc，换一组 (eta, prtp) 不需要重跑模型。外层 MC 因此可以一次抽样同时产出
# 多种折现口径，三者落在**逐位相同**的损害流上，配对是构造性的而不是靠对齐种子。
#
# eta / prtp 可以是标量（全球共用一组偏好）或长度 nregions 的向量（逐国偏好）。
# 传标量时逐位等价于抽出之前的实现——`_preference_at` 对标量直接返回它本身，
# 不经任何分支或浮点运算，所以既有的每一个结果都不会动。
function ramsey_scc_regional(marginaldamage::AbstractMatrix, ypc::AbstractMatrix,
                             yi::Int, li::Int, eta, prtp)
    nregions = size(marginaldamage, 2)
    eta_v = _check_preference(eta, nregions, "eta")
    prtp_v = _check_preference(prtp, nregions, "prtp")
    df = zeros(li, nregions)
    for r in 1:nregions
        eta_r = _preference_at(eta_v, r)
        prtp_r = _preference_at(prtp_v, r)
        x = 1.0
        for t in yi:li
            df[t, r] = x
            g = ypc[t, r] / ypc[t - 1, r] - 1.0
            isfinite(g) || (g = 0.0)
            denom = 1.0 + prtp_r + eta_r * g
            denom > 0.0 || error("折现因子分母非正（region=$r, t=$t, g=$g）：请检查情景数据")
            x = x / denom
        end
    end
    return vec(sum(marginaldamage[yi:li, :] .* df[yi:li, :], dims=1)), df
end

# 【equity_weight_vector】公平权重 w_c = (y_c / y_ref)^(-eta)。
#
# 功利主义加权（Anthoff, Hepburn & Tol 2009）：同样一美元的损失，对穷国的福利影响
# 更大。各国 SCC 已按本国 Ramsey 率折现到脉冲年，计量单位是本国脉冲年的消费，所以
# 只需在脉冲年乘一次权重：SCC_EW = Σ_c w_c · SCC_c。
#
# y_c 取脉冲年**不含气候损害**的人均 GDP（ypc_baseline）：权重因此不随气候与损害
# 参数的抽样变化，所有抽样共用一组权重。
#
# 选项名沿用 v1（来自 FUND），公式不同：v1 每年用当年不含损害的人均 GDP 加权，折现也
# 随之只用不含损害的收入；这里折现与不加权时相同，用含损害的收入增长率。
#
# m 必须已经运行过。
function equity_weight_vector(m::Model, year::Int; eta::Real=1.45, normalization_region::Int=0)
    dmg = active_damage_component(m)
    yi = _time_index(m, year)
    ypc = Float64.(m[dmg, :ypc_baseline][yi, :])
    pop = Float64.(m[dmg, :population][yi, :])
    all(y -> isfinite(y) && y > 0.0, ypc) || error("公平权重要求 $(year) 年各国人均 GDP 均为正")
    0 <= normalization_region <= length(ypc) ||
        error("equity_weights_normalization_region 须为 0（全球平均）或 1..$(length(ypc))，收到 $(normalization_region)")
    y_ref = normalization_region == 0 ? sum(ypc .* pop) / sum(pop) : ypc[normalization_region]
    return (ypc ./ y_ref) .^ (-eta)
end

function compute_scco2(m::Model; year::Int, last_year::Union{Int,Nothing}=nothing,
                       eta::Union{Float64,AbstractVector{<:Real}}=1.45,
                       prtp::Union{Float64,AbstractVector{<:Real}}=0.015,
                       pulse_size::Float64=1e7, pulse_length::Int=10,
                       equity_weights::Bool=false, equity_weights_normalization_region::Int=0,
                       return_details::Bool=false)
    Mimi.has_comp(m, :co2_cycle) ||
        error("compute_scco2 需要 FaIR 气候链：请用 get_model(:national; climate=:fair) 构建模型")

    # 权重 (y_c / y_ref)^(-eta) 要求各国共用一个边际效用弹性，否则加权后的数没有
    # 共同的计量单位。
    equity_weights && !(eta isa Real) &&
        error("equity_weights=true 只能配单一的 eta，不能配逐国 eta")

    years = Mimi.time_labels(m)
    last_year = last_year === nothing ? Int(last(years)) : last_year
    li = _time_index(m, last_year)
    yi = _time_index(m, year)
    yi <= li || error("排放年份 year=$year 须不晚于 last_year=$last_year")

    # (1) 构建边际模型对，(2) 运行（Base 与 Pulse 共用参考温度，见 get_marginal_model）
    damage_component = active_damage_component(m)
    mm = get_marginal_model(m; year=year, pulse_size=pulse_size, pulse_length=pulse_length)
    run(mm; ntimesteps=li)

    # (3) 边际损害与 Ramsey 折现。population_sspX.csv 为 PWT 口径（百万人），
    # 故 loss 单位是百万美元，差分后 ×1e6 换算为 $/吨 CO₂。
    marginaldamage = mm[damage_component, :loss] .* 1e6
    ypc = mm.base[damage_component, :ypc_new]
    nregions = size(marginaldamage, 2)

    # 期次约定与 MimiFUND 一致（new_marginaldamages.jl:246-254）：**先赋值再前推**，
    #   df_τ = 1,  df_{t+1} = df_t / (1 + prtp + eta·g_t),  g_t = ypc_t/ypc_{t-1} − 1
    # 即 t 年的折现因子只吃到 t−1 年为止的增长。此前写成
    # df_t = df_{t-1}/(1 + prtp + eta·g_t)，整条折现路径比 FUND 晚一期；
    # 比值为 (1+prtp+eta·g_τ)/(1+prtp+eta·g_t)，g 随时间下降时会系统性少折现。
    #
    # ypc 取 mm.base 的 ypc_new——**不打脉冲**那一轨的**含损害**人均 GDP。
    # 两条轨必须共用同一条折现因子：各用各的，(5.11) 的差分里就会混进
    # "脉冲把折现率推动了多少"，那不是边际损害。
    yi > 1 || error("脉冲年份须晚于模型首年：折现率要用**进入**该年的增长率 ypc_t/ypc_{t-1}")
    scc_regional, df = ramsey_scc_regional(marginaldamage, ypc, yi, li, eta, prtp)
    weight = nothing
    if equity_weights
        weight = equity_weight_vector(mm.base, year; eta=eta,
                                      normalization_region=equity_weights_normalization_region)
        scc_regional = scc_regional .* weight
    end
    scc = sum(scc_regional)

    if return_details
        return (scc=scc, scc_regional=scc_regional, marginaldamage=marginaldamage, df=df, mm=mm,
                equity_weight=weight)
    end
    return scc
end
