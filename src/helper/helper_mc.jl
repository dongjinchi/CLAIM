# ============================================================================
# 【helper_mc.jl】外层气候不确定性 Monte Carlo（open_issues.md P1-7）
#
# 气候模块的不确定性分两段，本模块同时抽样：
#   ① 全球平均温升响应 —— FaIR 参数集合 climate_fair_ensemble.csv 的成员
#      （热响应 q/d、CO₂ 强迫 f、碳循环 r、气溶胶 ari/aci），由
#      helper_fairv2.jl::apply_fair_member! 应用。该函数与构建集合时的打分
#      共用同一实现，见其文件内注释。**按 seed 随机置换后取前 n 行**，理由见
#      run_climate_mc 内 fair_idx 处的注释——集合行序有含义，取前缀是有偏的。
#   ② 降尺度的**升温模式** —— MESMER v1.0.0 的 58 个 CMIP6 模式，逐抽样换 ESM，
#      由 apply_region_lt! 覆写国家级 β。
#   ③ 降尺度的内部变率 —— MESMER 局地变率实现，逐抽样换 seed。
#
# ②③ 是 beusch2020mesmer 明确区分的两层：模式间散布在年尺度上 "clearly exceeds"
# 单模式初始条件散布。本项目实测印证了这个次序——③ 只值 SCC 的 0.19%，而 ② 的
# 逐国 β 变异系数中位就有 10.8%（open_issues.md 结构性 caveat #7）。
#
# 关于 ③ 的实现方式：**每次抽样现场在网格上模拟**，不从预生成的实现池里取。
# 池化会退回 P1-3 之前「读现成 emu 文件」的模式，使 helper_mesmer.jl 的网格
# 模拟形同虚设；本项目的目标是模型自身端到端跑通 FaIR 与 MESMER，而非外接
# 参数。实测代价也不支持池化：网格缓存后约 2.6 s/次抽样。
#
# 损害参数 θ 的抽样是**内层**，不在本模块：外部循环 get_model(theta_id=i) 即可
# （damage_theta_draws.csv 预抽样机制，指南 §3.5.1）。本模块固定 theta_id，
# 以便把气候维度的贡献单独分离出来。
# ============================================================================

using CSV, DataFrames, Mimi, Printf, Random, SHA, Statistics

# 【apply_region_lv!】把一条局地变率实现写进已建好的模型（内存内覆写）。
#
# 与既有加载路径的分工——两者职责不重叠，都要保留：
#   * 构造时：get_model 经 helper_global.jl / helper_damage.jl 从磁盘的
#     climate_region_lv.csv 读入。生产运行与单跑走这条路。
#   * 运行时：本函数用内存中现场模拟的矩阵覆写。仅 MC 与反事实实验走这条路，
#     避免每次抽样都重写 CSV。
#
# 两个必须守住的不变量：
#   1. **必须在 compute_scco2 之前调用**。SCC 的 Base/Pulse 两轨要共用同一条 ν，
#      否则局地渠道不再在边际中相消（指南 §3.6）。
#   2. **消费 region_lv 的组件全部要覆写**：climateregional 用它算 ts→regtmp 再
#      喂给损害组件，而损害组件又单独用它走局地渠道。只写其中一处会让两者不
#      自洽，而且**不会报错**。故此处用 active_damage_component 判断当前活跃的
#      损害组件，不硬编码 :claim_damage——那样会静默跳过 :bhm_damage。
# 第三个不变量（P1-19）：climateregional 拿完整 ν（决定国别温度产出），而
# 损害组件的局地渠道只能拿**纯局地**分量，全球年际变率单走 global_lv。
# 三者来自同一次抽样，故本函数一律接 simulate_region_lv_components 的返回值，
# 不接单个矩阵——分开传极易把完整 ν 误接到局地渠道上。
function apply_region_lv!(m::Model, c::NamedTuple)
    update_param!(m, :climateregional, :region_lv, c.total)
    dmg = active_damage_component(m)
    if dmg === :claim_damage
        update_param!(m, dmg, :region_lv_local, c.loc)
        update_param!(m, dmg, :global_lv, c.gv)
    else
        # bhm_damage 用的是绝对温度基线 T_ref + region_lv，不做冲击分解，
        # 因此仍消费完整 ν。
        update_param!(m, dmg, :region_lv, c.total)
    end
    return nothing
end

# 【load_lt_ensemble】加载 58 个 CMIP6 模式的国家级升温模式系数。
#
# 数据来自 build_mesmer_v1_ensemble.py（MESMER v1.0.0 预标定参数 W·β 投影），
# 与自训练的 climate_ltcoef.csv 是**两套网格**：集合走 g025 2957 格点，自训练
# 走 IPSL 原生 5940 格点。两者不可按下标混用，故各自带自己的权重矩阵。
#
# 返回矩阵按 regions 的顺序重排，不依赖 CSV 的行序；任何一个国家缺失都会因
# NaN 检查而报错，不静默补零——旧链路的静默零值正是 P1-3 的病灶。
function load_lt_ensemble(data_dir::AbstractString, regions;
                          path::AbstractString="")
    p = isempty(path) ?
        joinpath(data_dir, "unshared_parameters", "climate_ltcoef_ensemble.csv") : path
    df = CSV.read(p, DataFrame)
    esms = unique(String.(df.esm))
    eidx = Dict(e => i for (i, e) in enumerate(esms))
    ridx = Dict(String(r) => i for (i, r) in enumerate(regions))
    coef = fill(NaN, length(esms), length(regions))
    inter = fill(NaN, length(esms), length(regions))
    for row in eachrow(df)
        r = get(ridx, String(row.region), 0)
        r == 0 && continue
        coef[eidx[String(row.esm)], r] = row.ltcoef
        inter[eidx[String(row.esm)], r] = row.ltinter
    end
    if any(isnan, coef) || any(isnan, inter)
        i, j = Tuple(findfirst(isnan, coef))
        error("climate_ltcoef_ensemble.csv 缺 $(esms[i]) × $(regions[j])")
    end
    return (esms=esms, coef=coef, inter=inter,
            weight=_load_esm_weights(dirname(p), esms))
end

# 【_load_esm_weights】读模式独立性权重（Knutti et al. 2017），与集合同目录。
# 文件缺失时退回等权并给出提示——等权是可用的对照配置，不是错误。
function _load_esm_weights(dir::AbstractString, esms)
    path = joinpath(dir, "climate_ltcoef_ensemble_weights.csv")
    isfile(path) || return fill(1 / length(esms), length(esms))
    df = CSV.read(path, DataFrame)
    lookup = Dict(String(r.esm) => Float64(r.weight) for r in eachrow(df))
    w = [get(lookup, e, NaN) for e in esms]
    any(isnan, w) && error("climate_ltcoef_ensemble_weights.csv 缺模式 " *
                           join(esms[isnan.(w)], ", "))
    all(w .> 0) || error("模式权重必须为正")
    return w ./ sum(w)
end

# 【_sample_categorical】按给定概率抽 n 个下标。逆变换法，不引入 StatsBase。
function _sample_categorical(rng, probs::AbstractVector, n::Int)
    cum = cumsum(probs)
    cum[end] = 1.0                       # 防浮点累积误差让 rand() 落在末尾之外
    return [searchsortedfirst(cum, rand(rng)) for _ in 1:n]
end

# 【apply_region_lt!】把某个 ESM 的国家级升温模式写进已建好的模型。
#
# 与 apply_region_lv! 的关键差别：**region_lt_coef 只有 climateregional 一个
# 消费者**（已核查 src 全域），故不需要 active_damage_component 那套分发；
# 损害组件拿到的是 climateregional 算好的 regtmp，不直接读 β。
#
# region_lt_inter（γ）在生产配置下**不进入前向段**：水平锚由 30 年观测窗口给出，
# 截距只在无观测数据的 legacy 分支与诊断里用（ClimateRegionalComponent.jl 顶部
# 注释）。这里仍一并覆写，是为了让两个分支自洽——只写其一不会报错，但会让
# legacy 分支拿到 A 模式的斜率配 B 模式的截距。
function apply_region_lt!(m::Model, coef::AbstractVector, inter::AbstractVector)
    update_param!(m, :climateregional, :region_lt_coef, collect(Float64, coef))
    update_param!(m, :climateregional, :region_lt_inter, collect(Float64, inter))
    return nothing
end

# 【draw_region_lv】为第 seed 次抽样现场模拟一条国家级变率实现。
#
# gen_years 必须与生产文件 climate_region_lv.csv 的生成区间一致（1950:2500），
# 之后再截到模型年限。原因：RNG 的抽取次数依赖模拟长度，若只在模型年限上模拟，
# **同一 seed 会得到不同的实现**，与生产基准对不上。截断后 seed=42 与生产
# 逐值相同。
function draw_region_lv(grid, model_years, seed::Integer;
                        gen_years=collect(1950:2500))
    c = simulate_region_lv_components(grid, gen_years; seed=seed)
    n = length(model_years)
    return (total=c.total[1:n, :], loc=c.loc[1:n, :], gv=c.gv[1:n])
end

# 【apply_damage_draw!】把第 draw_id 条**损害参数抽样**写进已建好的模型（内存内覆写）。
#
# 与 get_model(theta_id=i) 的分工，同 apply_region_lv! 那一组：构造时走
# update_claim_damage_params! / update_bhm_damage_params!，运行时走本函数。
# **这正是联合抽样能做的原因**——get_model 要 2.84 s 而 run 只要 0.17 s，
# 逐抽样重建模型会把 20 分钟变成 3 小时。
#
# 两个损害组件的参数化不同，但抽样这一层是同构的，故走同一个函数：
#   :claim_damage —— 6 个 pooled θ 系数（各展开成 n_regions × 11 的矩阵）。
#   :bhm_damage   —— BHM 二次式的 (beta1, beta2) 两个标量。
# 两者的国家异质性都在运行时内生产生（前者靠 T_state/Y_state 投影，后者靠各国
# 自己的绝对温度与基线温度），所以都不需要按国分发。
#
# 2026-09-02 前本函数名为 apply_theta! 且**显式拒绝** :bhm_damage。当时 BHM 侧
# 根本没有抽样表，拒绝是对的。现在有了（02i_bhm_bootstrap.do 的国家聚类
# bootstrap，1000 次），继续拒绝会让 BHM 的 SCC 区间只剩气候维，被读成
# "BHM 损害函数没有参数不确定性"——那是实现缺口，不是事实。
function apply_damage_draw!(m::Model, payload, draw_id::Int, regions)
    dmg = active_damage_component(m)
    params = if dmg === :claim_damage
        theta_parameters(payload, draw_id, regions)
    elseif dmg === :bhm_damage
        bhm_parameters(payload, draw_id)
    else
        error("apply_damage_draw! 不认识损害组件 $(dmg)")
    end
    for (name, value) in params
        update_param!(m, dmg, name, value)
    end
    return nothing
end

# 历史入口名，保留以免旧脚本与文档片段失效。语义等价，不再限定损害组件。
apply_theta!(m::Model, payload, draw_id::Int, regions) =
    apply_damage_draw!(m, payload, draw_id, regions)

# 【load_damage_draws / n_damage_draws】按当前损害函数选抽样表。
#
# 两张表的键名不同（"theta_draws" / "bhm_draws"），这是故意的：一个空表在两边
# 的含义相同，但**误把 BHM 的表当 θ 用**会在 theta_parameters 里越界报错，而不是
# 静默展开成 6 个矩阵。键名撞车才是危险的。
function load_damage_draws(unshared_dir::AbstractString, damage_function::Symbol)
    return active_damage_component(damage_function) === :bhm_damage ?
           load_bhm_draws(unshared_dir) : load_theta_draws(unshared_dir)
end

n_damage_draws(payload) =
    haskey(payload, "bhm_draws") ? length(payload["bhm_draws"]) : length(payload["theta_draws"])

# 【_mc_file_tag】默认输出路径里的损害函数前缀。
#
# 没有它，BK 与 BHM 两轮 2×2 会写进同一组 scc_mc_{climate,damage,joint}.csv 并
# **静默互相覆盖**——与三个口径共用一个路径是同一类错误（见 run_scc_mc 里的注释）。
# :BK_region 留空是为了不改动既有生产产物的文件名。其余选项同理：取 run_scc_mc 的
# 默认值时不加后缀，取其他值时各加一段。
function _mc_file_tag(; scenario::AbstractString, damage_function::Symbol, income_state::Symbol,
                      capital_response::Bool, local_channel::Bool, rho_mode::Symbol,
                      pulse_year::Int, last_year::Int, bau_ref_year::Int, theta_id::Int=0,
                      equity_weights::Bool, equity_weights_normalization_region::Int,
                      eta, prtp)
    tag = damage_function === :BK_region ? "" :
          damage_function === :BK_global ? "bkglobal_" :
          damage_function === :BHM_global ? "bhm_" :
          error("未知的 damage_function=$(damage_function)")
    damage_function === :BK_region && income_state === :none && (tag *= "noincome_")
    damage_function !== :BHM_global && !capital_response && (tag *= "nocapital_")
    local_channel || (tag *= "nolocal_")
    rho_mode === :country || (tag *= "rho$(rho_mode)_")
    scenario == "ssp245" || (tag *= "$(scenario)_")
    pulse_year == 2030 || (tag *= "pulse$(pulse_year)_")
    last_year == 2100 || (tag *= "to$(last_year)_")
    bau_ref_year == 2025 || (tag *= "from$(bau_ref_year)_")
    theta_id == 0 || (tag *= "theta$(theta_id)_")
    equity_weights && (tag *= equity_weights_normalization_region == 0 ? "ew_" :
                              "ew$(equity_weights_normalization_region)_")
    if !(eta isa Real && prtp isa Real)
        tag *= "countrydisc$(bytes2hex(sha256(repr((eta, prtp))))[1:8])_"
    elseif (eta, prtp) != (1.45, 0.015)
        tag *= "eta$(eta)_prtp$(prtp)_"
    end
    return tag
end

# 【_mc_run_id】一次运行的指纹：影响抽样结果的全部设定与输入。续跑前核对，任何一项
# 不同都不接着跑。n 不计入，因为第 k 次抽样与 n 无关，可以加大 n 续跑。开头的字母
# 使 CSV 总把它读成字符串。
_mc_run_id(parts...) = "r" * bytes2hex(sha256(repr(parts)))[1:16]

# 【_input_digest】data_dir 下全部模型参数文件的内容指纹。局地变率的 Cholesky 因子有
# 115 MB，且基础包不含它，只在用到时计入。
function _input_digest(data_dir::AbstractString; with_grid::Bool)
    digest = Tuple{String,String}[]
    for sub in ("shared_parameters", "unshared_parameters", "fair_data"),
        f in readdir(joinpath(data_dir, sub))
        endswith(f, ".csv") && (with_grid || f != "climate_grid_innov_chol.csv") || continue
        push!(digest, ("$(sub)/$(f)", bytes2hex(open(sha256, joinpath(data_dir, sub, f)))))
    end
    return digest
end

# 【_read_complete】读回逐次追加的表。中断可能留下半行：最后一个换行符之后的内容丢弃。
# esm 与 label 固定读成字符串，否则纯数字的名称会被读成整数。
function _read_complete(path::AbstractString)
    isfile(path) || error("找不到 $(path)，不能续跑：用 resume=false 重跑")
    txt = read(path, String)
    stop = findlast('\n', txt)
    stop === nothing && return DataFrame()
    return CSV.read(IOBuffer(txt[1:stop]), DataFrame;
                    types=Dict(:esm => String, :label => String), validate=false)
end

# 【_check_resume_table】附表先于全局表写入，所以全局表里已有的抽样，附表必须完整：
# 前 k0 次的 run_id、国家和标签逐行核对。keys 是每次抽样各行应有的取值。
function _check_resume_table(path::AbstractString, run_id::AbstractString, k0::Int, keys)
    t = _read_complete(path)
    m = length(last(first(keys)))
    same = nrow(t) >= k0 * m && hasproperty(t, :run_id)
    if same
        t = t[1:(k0 * m), :]
        same = isequal(t.draw, repeat(1:k0, inner=m)) && all(isequal(run_id), t.run_id) &&
               all(isequal(t[!, c], repeat(v, k0)) for (c, v) in keys)
    end
    same || error("$(path) 的前 $(k0) 次抽样不完整，或来自另一次运行，不能续跑：用 resume=false 重跑")
    return nothing
end

# 【_keep_rows】表头之后只留 nrows 行。直接截短，不重写文件，中断也不会丢已完成的抽样。
function _keep_rows(path::AbstractString, nrows::Int)
    stop = open(path) do io
        foreach(_ -> readline(io), 0:nrows)
        position(io)
    end
    open(io -> truncate(io, stop), path, "r+")
    return nothing
end

# 【_check_output_paths】各输出文件不得是同一个：逐次追加会把几张列不同的表混写在一起。
function _check_output_paths(paths::AbstractString...)
    # Windows 不区分大小写，并忽略文件名末尾的点和空格
    key(p) = Sys.iswindows() ? rstrip(lowercase(abspath(p)), ['.', ' ']) : abspath(p)
    used = [key(p) for p in paths if !isempty(p)]
    allunique(used) || error("输出路径重复：$(join(filter(!isempty, collect(paths)), "、"))")
    return nothing
end

# 【_mc_mode_label】由四个开关**导出**本次运行的口径标签，而不是另设一个 mode 参数。
#
# 设成参数就会出现"mode 写着 :joint、开关却只开了气候"这种自相矛盾且不报错的状态。
# P1-12 记录过三次同型教训：声明的意图与实现只在特例下等价。标签是对实际抽了什么
# 的描述，不是控制项。
function _mc_mode_label(sample_fair::Bool, sample_esm::Bool, sample_mesmer::Bool,
                        sample_theta::Bool)
    climate = sample_fair || sample_esm || sample_mesmer
    climate && sample_theta && return "joint"
    climate && return "climate"
    sample_theta && return "damage"
    return "none"
end

# 【run_scc_mc】SCC 的外层不确定性 MC 主循环（气候 × 损害）。
#
# 2026-08-06 由 run_climate_mc 推广而来：θ 从"外部循环重建模型"改为第四个开关
# sample_theta，与既有三个开关同构（open_issues.md §6.3 H2 / R24）。
#
# 2026-09-02 再推广一层：sample_theta 现在抽的是**当前损害函数的参数**，
# :BK_region/:BK_global 抽 θ，:BHM_global 抽 BHM 二次式的 (β1, β2)。于是同一个
# 2×2 因子实验可以对两个损害函数各跑一遍，BHM 侧的区间也含气候×损害的耦合，
# 而不是只有气候维。damage_function/income_state/capital_response 三个开关直通
# get_model，不在这里重新校验——校验只应有一处（validate_damage_controls）。
#
# **四个维度各用独立 RNG，这不是风格问题而是设计要求**：只有这样，关掉任一维时
# 其余维的抽样序列才原样不动，三个口径（气候边际 / 损害边际 / 联合）才共用同一
# 串随机数。这就是共同随机数（common random numbers）——joint 与 climate 之差
# 于是干净地只反映 θ 层，抽样噪声大部分相消，比独立跑三次精确得多。
#
# 逐次追加写出（append=k>1），因此任何时候中断都保得住已完成的部分，也支持
# 边跑边看收敛（coupling_plan.md §9 的「MC 收敛检验」正需要这种形态）。
#
# 模型只建一次，之后原地 update_param! 换参数：实测 get_model 要 2.84 s 而
# run 仅 0.17 s，反复重建会把耗时放大一个量级。
function run_scc_mc(; n::Int=200,
                        scenario::String="ssp245",
                        damage_function::Symbol=:BK_region,
                        income_state::Symbol=:dynamic,
                        capital_response::Bool=true,
                        local_channel::Bool=true,
                        rho_mode::Symbol=:country,
                        pulse_year::Int=2030,
                        last_year::Int=2100,
                        end_year::Int=2150,
                        bau_ref_year::Int=2025,
                        theta_id::Int=0,
                        eta::Union{Float64,AbstractVector{<:Real}}=1.45,
                        prtp::Union{Float64,AbstractVector{<:Real}}=0.015,
                        data_dir::AbstractString=joinpath(@__DIR__, "..", "..", "data"),
                        ensemble_path::AbstractString="",
                        output_path::AbstractString="",
                        regional_path::AbstractString="",
                        resume::Bool=false,
                        equity_weights::Bool=false,
                        equity_weights_normalization_region::Int=0,
                        sample_fair::Bool=true,
                        sample_esm::Bool=true,
                        sample_mesmer::Bool=true,
                        lt_ensemble_path::AbstractString="",
                        esm_weighting::Symbol=:independence,
                        esm_seed::Int=20260803,
                        fair_sampling::Symbol=:random,
                        fair_seed::Int=20260805,
                        sample_theta::Bool=false,
                        theta_seed::Int=20260806,
                        theta_order::Union{Nothing,AbstractVector{<:Integer}}=nothing,
                        discountings=NamedTuple[],
                        discount_path::AbstractString="",
                        verbose::Bool=true)
    theta_order === nothing || sample_theta ||
        error("theta_order 指定损害参数的抽样顺序，须同时设 sample_theta=true")
    data_dir = abspath(data_dir)
    ens_path = isempty(ensemble_path) ?
               joinpath(data_dir, "unshared_parameters", "climate_fair_ensemble.csv") :
               ensemble_path
    mode = _mc_mode_label(sample_fair, sample_esm, sample_mesmer, sample_theta)
    # 默认输出路径按口径**和损害函数**分开。三个口径写同一个文件会互相覆盖，
    # 两个损害函数写同一组文件也会——而且两种覆盖都不报错。默认值本身就应当
    # 挡住这件事，不能指望调用方每次记得传 output_path。
    tag = _mc_file_tag(; scenario, damage_function, income_state, capital_response, local_channel, rho_mode, 
                       pulse_year, last_year, bau_ref_year,
                       theta_id=(sample_theta ? 0 : theta_id),
                       equity_weights, equity_weights_normalization_region, eta, prtp)
    out_path = isempty(output_path) ?
               abspath(joinpath(@__DIR__, "..", "..", "results",
                                "scc_mc_$(tag)$(mode).csv")) :
               output_path
    _check_output_paths(out_path, regional_path, discount_path)

    ens = sample_fair ? CSV.read(ens_path, DataFrame) : nothing
    if sample_fair
        n <= nrow(ens) || error("n=$n exceeds ensemble size $(nrow(ens))")
        check_fair_ensemble(ens, ens_path)
    end

    # FaIR 成员：**必须随机置换后取，不能取前 n 行**（open_issues.md §6.2 R7 / P1-7）。
    #
    # climate_fair_ensemble.csv 是 build_fair_constrained_ensemble.py 的
    # systematic_resample 产物：2000 行等权，权重由**重复次数**编码，行序即源先验的
    # 生成顺序（source_member_id 单调不减）。因此任何连续切片都是聚簇样本，不是子样本：
    # 前 300 行只覆盖 **119 个不同**的源成员，而随机 300 行平均覆盖 241 个
    # （200 次重抽的范围 226–255）——有效样本量少一半。分布上也可区分，前 300 行
    # 对其余 1700 行的两样本 KS：ECS p=2.3e-4、TCR p=1.7e-5、rT p=1.2e-7，且三者
    # 均偏暖（ECS 2.710 vs 2.658、TCR 1.792 vs 1.754、rT 2.499 vs 2.246）。
    #
    # **按行等概率抽，不要去重**：重复正是后验权重的编码方式，去重等于把加权后验
    # 拍回等权先验。
    #
    # 独立 RNG，理由同下面的 esm_rng。:prefix 保留旧行为，仅用于复现 2026-08-05
    # 之前的产物，不可用于生产。
    fair_idx = if !sample_fair
        Int[]
    elseif fair_sampling === :random
        randperm(MersenneTwister(fair_seed), nrow(ens))[1:n]
    elseif fair_sampling === :prefix
        collect(1:n)
    else
        error("fair_sampling 只能是 :random 或 :prefix，收到 $(fair_sampling)")
    end
    if verbose && sample_fair
        @printf("FaIR 抽样: %s，%d 行集合中取 %d 行（覆盖 %d 个不同源成员）\n",
                fair_sampling, nrow(ens), n,
                length(unique(ens.source_member_id[fair_idx])))
    end

    regions = load_national_regions(joinpath(data_dir, "shared_parameters"))

    # 损害 θ：读 damage_theta_draws.csv 的预抽样，按 draw_id 取，Julia 侧不生成
    # 随机数（指南 §3.5.1）。与 ①②③ 不同的理由记在 CLAIM_model_guide §4.7：
    # 抽样在 Python 侧用 numpy PCG64 完成，预生成才能跨语言逐位复现，也才能被
    # test_theta_draws_stats.py 逐条审计。
    #
    # **与 FaIR 集合的关键差别**：这里每行是一次独立的 MVN 抽样，**没有用重复
    # 次数编码权重**，所以不放回抽样只是效率略优，不涉及后验失真。不要把 R7 的
    # 推理照搬过来。
    theta_payload = sample_theta ?
                    load_damage_draws(joinpath(data_dir, "unshared_parameters"),
                                      damage_function) : nothing
    theta_idx = if sample_theta
        n_theta = n_damage_draws(theta_payload)
        # 两个损害函数的抽样表由不同的上游脚本生成，报错要指到对的那一个，
        # 否则读到消息的人会去重跑一条与本次运行无关的链路。
        src = active_damage_component(damage_function) === :bhm_damage ?
              ("bhm_quadratic_draws.csv",
               "02regression/01scripts/02i_bhm_bootstrap.do + 03Claim/scripts/build_bhm_draws.py") :
              ("damage_theta_draws.csv",
               "02regression/01scripts/02d_bootstrap_lp.do + 03Claim/scripts/build_theta_draws_bootstrap.py")
        n_theta > 0 || error("$(src[1]) 为空，无法抽样损害参数；先跑 $(src[2])")
        n <= n_theta ||
            error("n=$(n) 超过损害参数抽样数 $(n_theta)。$(src[1]) 的条数由 bootstrap " *
                  "的 replicate 数决定，要加只能重跑 $(src[2])，不是换一个参数。")
        # 【theta_order】显式指定第 i 次抽样用池里的第 theta_order[i] 条（2026-09-25）。
        #
        # 池里恰有 1000 条且全部用上，气候抽样又由 FaIR/ESM/MESMER 三个种子固定，
        # 所以换 theta_seed 唯一改变的是"哪条损害配哪条气候"。有限样本里两个独立
        # 流会偶然相关，这份偶然相关直接进入方差分解的交互项；于是配对改由事先
        # 写定的规则给出（01scripts/01regression/19_balanced_pairing.py →
        # mc_balanced_pairing.csv），而不是再换一个种子碰运气。
        #
        # 下标语义与 randperm 分支完全相同：θ 池与 BHM 池都按位置取
        # （theta_parameters / bhm_parameters 的 draws[k]），theta_id 列记的就是
        # 实际用到的这个下标。nothing 时逐位保持原 randperm 行为。
        if theta_order === nothing
            randperm(MersenneTwister(theta_seed), n_theta)[1:n]
        else
            length(theta_order) >= n ||
                error("theta_order 只有 $(length(theta_order)) 条，少于 n=$(n)")
            all(i -> 1 <= i <= n_theta, theta_order) ||
                error("theta_order 越界：必须落在 1..$(n_theta)（$(src[1]) 的条数）")
            allunique(theta_order) ||
                error("theta_order 有重复下标：同一条损害抽样被配给了两次气候抽样")
            collect(Int, theta_order[1:n])
        end
    else
        fill(theta_id, n)
    end
    verbose && sample_theta &&
        (theta_order === nothing ?
         @printf("损害参数抽样: %d 条预抽样中取 %d 条（seed %d，%s）\n",
                 n_damage_draws(theta_payload), n, theta_seed, damage_function) :
         @printf("损害参数抽样: %d 条预抽样中取 %d 条（指定顺序 theta_order，%s）\n",
                 n_damage_draws(theta_payload), n, damage_function))

    m = get_model(:national; climate=:fair, scenario=scenario, end_year=end_year,
                  damage_function=damage_function, income_state=income_state,
                  capital_response=capital_response, local_channel=local_channel,
                  rho_mode=rho_mode,
                  theta_id=theta_id, bau_ref_year=bau_ref_year, data_dir=data_dir)
    years = collect(Mimi.time_labels(m))
    grid = sample_mesmer ? cached_mesmer_grid(data_dir, regions) : nothing

    # ESM 用独立 RNG 抽，不复用 draw 序号：这样开关 sample_esm 不会改变 FaIR
    # 成员与变率 seed 的配对，三个维度可以各自单独开关做归因。
    #
    # 默认按**模式独立性权重**抽（Knutti et al. 2017，标定见
    # build_mesmer_v1_ensemble.py）。等权抽 58 个模式会放大 CMIP6 的模式家族
    # ——EC-Earth3 五个变体、E3SM 四个、CanESM5/CESM2/GISS/CNRM 各三个——
    # 等于让同一个模式投多票。esm_weighting=:equal 保留等权作为对照配置。
    lt = sample_esm ? load_lt_ensemble(data_dir, regions; path=lt_ensemble_path) : nothing
    esm_rng = MersenneTwister(esm_seed)
    esm_draws = if !sample_esm
        fill(0, n)
    elseif esm_weighting === :independence
        _sample_categorical(esm_rng, lt.weight, n)
    elseif esm_weighting === :equal
        rand(esm_rng, 1:length(lt.esms), n)
    else
        error("esm_weighting 只能是 :independence 或 :equal，收到 $(esm_weighting)")
    end
    if verbose && sample_esm
        @printf("ESM 抽样: %s 加权，%d 个模式中抽到 %d 个（有效模式数 %.1f）\n",
                esm_weighting, length(lt.esms), length(unique(esm_draws)),
                1 / sum(abs2, lt.weight))
    end

    base_scc = Float64(compute_scco2(m; year=pulse_year, last_year=last_year, eta=eta, prtp=prtp))
    verbose && @printf("基准 SCC(%d, %s, →%d) = %.2f \$/tCO2\n\n",
                       pulse_year, scenario, last_year, base_scc)

    # 【公平加权】equity_weights=true 时，全局表与逐国表各多一列 scc_equity_weighted，
    # 原有的 scc 列仍是不加权的结果，一次运行同时得到两者。权重只取决于脉冲年的基准
    # 收入与人口，不随抽样变化，所以在循环前算一次（上面的基准 SCC 已运行过 m）。
    equity_weights && !(eta isa Real) &&
        error("equity_weights=true 只能配单一的 eta，不能配逐国 eta")
    eq_weight = equity_weights ?
                equity_weight_vector(m, pulse_year; eta=eta,
                                     normalization_region=equity_weights_normalization_region) :
                nothing

    mkpath(dirname(out_path))

    # source_member_id 单列出来，是因为它才是"抽到了几个不同的气候参数集"的口径：
    # member_id 是重采样后的行号，逐行互异，看不出重复。R7 正是靠这一列发现的。
    # mode 与 theta_id 落盘，三个口径的产物才能直接纵向拼接做方差分解。
    # 未抽样的维度一律写 -1 / NaN 而不是写"当时恰好是什么"：损害边际里若照抄
    # 一个没被应用的 FaIR 成员的 ECS/TCR，读表的人会以为那次抽样用了它。
    # damage_function 单列出来：BK 与 BHM 两轮产物的列结构完全相同，不写进文件
    # 就只能靠路径分辨，而路径是可以被 output_path 覆盖的。
    rows = DataFrame(draw=Int[], mode=String[], run_id=String[], scenario=String[],
                     pulse_year=Int[], last_year=Int[], bau_ref_year=Int[],
                     discounting=String[], damage_function=String[],
                     income_state=String[], capital_response=Bool[],
                     local_channel=Bool[], rho_mode=String[],
                     member_id=Int[], source_member_id=Int[],
                     esm=String[], seed=Int[], theta_id=Int[],
                     ECS=Float64[], TCR=Float64[], beta_med=Float64[],
                     scc=Float64[], T2100=Union{Missing,Float64}[], clipped_frac=Float64[],
                     secs=Float64[])
    # equity_reference：权重以谁的收入为参考，"global" 为全球人口加权平均，否则为国家代码
    eq_ref = !equity_weights || equity_weights_normalization_region == 0 ? "global" :
             String(regions[equity_weights_normalization_region])
    if equity_weights
        rows.equity_reference = String[]
        rows.scc_equity_weighted = Float64[]
    end

    # 【clipped_frac】base 轨（不打脉冲）在积分窗口内被夹断的国家-年占比。
    #
    # 两个损害组件都把受损人均 GDP 夹在 [200, 2×baseline]。夹断是数值护栏，不是
    # 模型的一部分：某条抽样若大面积撞上它，那次的 SCC 是被护栏决定的，而分位数
    # 汇总完全看不出来。**尾部恰恰是区间的信息所在**，所以逐次落盘而不是事后再查。
    # BHM 是增长效应且系数抽样跨度大，这一列在 BHM 那一轮尤其要看。
    dmg_comp = active_damage_component(m)
    yi_clip = findfirst(==(pulse_year), years)
    li_clip = findfirst(==(last_year), years)
    i2100 = findfirst(==(2100), years)          # 时间轴不到 2100 年时 T2100 记为缺失

    # 【断点续跑】resume=true 时从盘上已完成的抽样之后接着跑。
    #
    # 之所以**精确**：四个维度的抽样在循环前就已确定为数组（fair_idx / esm_draws /
    # theta_idx），而局地变率由 draw_region_lv(grid, years, k) 按 k 播种。三者都只
    # 依赖 k，不依赖循环历史，所以从 k0+1 接着跑与一次跑完逐位相同。
    # 这一点是本函数**刻意**的设计（见上面"四个维度各用独立 RNG"），续跑只是把它
    # 兑现出来；若哪天改成沿循环推进的 RNG，续跑就必须一并废掉。
    #
    # 一小时的作业被打断（内存、超时、手动中止）不该从头再来。
    discounting = eta isa Real && prtp isa Real ? "eta=$(eta) prtp=$(prtp)" : "country-specific"
    run_id = _mc_run_id(
        scenario, pulse_year, last_year, end_year, bau_ref_year, damage_function, income_state,
        capital_response, local_channel, rho_mode, eta, prtp, equity_weights,
        equity_weights_normalization_region,
        sample_fair, sample_esm, sample_mesmer, sample_theta, sample_theta ? 0 : theta_id,
        sample_fair ? (fair_sampling, fair_seed, bytes2hex(open(sha256, ens_path))) : nothing,
        sample_esm ? (esm_weighting, esm_seed, lt.esms, lt.coef, lt.inter, lt.weight) : nothing,
        [(String(d.label), d.eta, d.prtp) for d in discountings], !isempty(regional_path),
        _input_digest(data_dir; with_grid=sample_mesmer),
        base_scc)              # 点估计随模型代码而变
    k0 = 0
    if resume && isfile(out_path)
        done = _read_complete(out_path)
        if nrow(done) > 0
            hasproperty(done, :run_id) && all(==(run_id), done.run_id) ||
                error("$(out_path) 的设定或输入文件与本次不同，不能续跑：换一个 output_path，" *
                      "或用 resume=false 重跑")
            done.draw == 1:nrow(done) || error("$(out_path) 的 draw 不是从 1 起的连续编号，不能续跑")
            k0 = min(nrow(done), n)
            # theta_order 可以随 n 加长，所以不计入 run_id，逐行核对已完成的部分
            collect(Int, done.theta_id[1:k0]) == theta_idx[1:k0] ||
                error("$(out_path) 前 $(k0) 次的 theta_id 与本次的损害配对不符，不能续跑")
            append!(rows, done[1:k0, :])
            verbose && @printf("续跑：盘上已有 %d 次，从第 %d 次继续\n", k0, k0 + 1)
        end
    end

    # 【逐国 SCC 落盘】默认关闭。开启后每次抽样追加 n_regions 行，500 次抽样约
    # 92,500 行/口径。**非续跑时必须在循环前把表头写掉并清空文件**：循环里是
    # append，不清空就会把上一次运行的抽样接在后面，而行数看上去只是"多了一些"。
    # 续跑时反之，绝不能清空——那正是要保住的东西；改为把已完成抽样之后的残行截掉，
    # 因为全局表与逐国表是两次独立的写入，中止点可能差一行。
    # 【多折现口径】`discountings` 给一串 (label, eta, prtp)，每次抽样在**同一条**
    # 损害流上把它们各折现一次，写到 discount_path。折现与损害流可分（见
    # helper_scc.jl::ramsey_scc_regional），所以这里不额外跑模型：n 次抽样仍是 n 次
    # 模型运行，而不是 n × length(discountings) 次。三个口径因此逐位共用同一条
    # marginaldamage 与 ypc，配对是构造性的，不依赖种子对齐。这张表始终不加公平权重。
    if !isempty(discountings)
        isempty(discount_path) &&
            error("给了 discountings 就必须给 discount_path，否则结果无处可去")
        for d in discountings
            all(haskey(d, k) for k in (:label, :eta, :prtp)) ||
                error("discountings 的每一项都要有 label / eta / prtp，收到 $(d)")
        end
        labels = [String(d.label) for d in discountings]
        length(unique(labels)) == length(labels) ||
            error("discountings 的 label 有重复：$(labels)")
        all(l -> !isempty(strip(l)) && !occursin(r"[,\"\r\n]", l), labels) ||
            error("discountings 的 label 不能为空，也不能含逗号、引号或换行：$(labels)")
    end

    # 续跑：先核对附表，再把各表截到第 k0 次；已完成 n 次时只核对，不改文件。
    if k0 > 0
        isempty(regional_path) || _check_resume_table(regional_path, run_id, k0, [:ISO => regions])
        isempty(discountings) || _check_resume_table(discount_path, run_id, k0,
            [:label => repeat(labels, inner=length(regions)), :ISO => repeat(regions, length(labels))])
    end
    if k0 >= n
        verbose && println("已完成 $(n) 次，无需续跑。")
        return rows
    end
    k0 > 0 && _keep_rows(out_path, k0)
    if !isempty(discountings)
        mkpath(dirname(discount_path))
        k0 == 0 ? write(discount_path, "draw,label,ISO,scc,run_id\n") :
                  _keep_rows(discount_path, k0 * length(regions) * length(labels))
        verbose && @printf("多折现口径: %s，写入 %s\n", join(labels, ", "), discount_path)
    end
    if !isempty(regional_path)
        mkpath(dirname(regional_path))
        k0 == 0 ? write(regional_path, equity_weights ? "draw,mode,ISO,scc,scc_equity_weighted,run_id\n" :
                                                        "draw,mode,ISO,scc,run_id\n") :
                  _keep_rows(regional_path, k0 * length(regions))
        verbose && @printf("逐国 SCC 将写入 %s（%d 国 × %d 次）\n",
                           regional_path, length(regions), n)
    end
    for k in (k0 + 1):n
        t0 = time()
        row = sample_fair ? ens[fair_idx[k], :] : nothing
        sample_fair && apply_fair_member!(m, row; fair_data_dir=joinpath(data_dir, "fair_data"))
        e = esm_draws[k]
        sample_esm && apply_region_lt!(m, view(lt.coef, e, :), view(lt.inter, e, :))
        sample_mesmer && apply_region_lv!(m, draw_region_lv(grid, years, k))
        sample_theta && apply_damage_draw!(m, theta_payload, theta_idx[k], regions)
        run(m)
        T2100 = i2100 === nothing ? missing : Float64(m[:temperature, :T][i2100])
        clipped_frac = Float64(mean(view(m[dmg_comp, :clipped], yi_clip:li_clip, :)))
        # 不需要逐国结果时**不要**取 return_details：它会把整个 marginal model
        # (mm) 一起返回并因此保活，逐次抽样下白白吃内存。默认路径保持原样。
        scc_ew = NaN
        scc = if isempty(regional_path) && isempty(discountings) && !equity_weights
            Float64(compute_scco2(m; year=pulse_year, last_year=last_year, eta=eta, prtp=prtp))
        else
            det = compute_scco2(m; year=pulse_year, last_year=last_year, eta=eta, prtp=prtp,
                                return_details=true)
            ew = equity_weights ? det.scc_regional .* eq_weight : nothing
            equity_weights && (scc_ew = Float64(sum(ew)))
            if !isempty(regional_path)
                open(regional_path, "a") do io
                    for (ri, iso) in enumerate(regions)
                        print(io, "$(k),$(mode),$(iso),$(det.scc_regional[ri])")
                        println(io, equity_weights ? ",$(ew[ri])" : "", ",$(run_id)")
                    end
                end
            end
            if !isempty(discountings)
                dmg = det.marginaldamage
                ypc_base = det.mm.base[active_damage_component(m), :ypc_new]
                yi_d = findfirst(==(pulse_year), years)
                li_d = findfirst(==(last_year), years)
                open(discount_path, "a") do io
                    for d in discountings
                        alt, _ = ramsey_scc_regional(dmg, ypc_base, yi_d, li_d,
                                                     d.eta, d.prtp)
                        for (ri, iso) in enumerate(regions)
                            println(io, "$(k),$(d.label),$(iso),$(alt[ri]),$(run_id)")
                        end
                    end
                end
            end
            Float64(det.scc)
        end
        rec = (k, mode, run_id, scenario, pulse_year, last_year, bau_ref_year, discounting,
               String(damage_function),
               String(income_state), capital_response, local_channel, String(rho_mode),
               sample_fair ? Int(row.member_id) : -1,
               sample_fair ? Int(row.source_member_id) : -1,
               sample_esm ? lt.esms[e] : "baseline",
               sample_mesmer ? k : -1,
               theta_idx[k],
               sample_fair ? Float64(row.ECS) : NaN,
               sample_fair ? Float64(row.TCR) : NaN,
               sample_esm ? median(view(lt.coef, e, :)) : NaN,
               scc, T2100, clipped_frac, time() - t0)
        equity_weights && (rec = (rec..., eq_ref, scc_ew))
        push!(rows, rec)
        # 逐次落盘。写 rows 的最后一行而非 DataFrame([rec])：后者从裸 Tuple 建表
        # 会把列名退化成 1..10，落盘文件因此丢失全部列名且不报错。
        CSV.write(out_path, rows[end:end, :]; append=(k > 1))
        # 按列名取，不按元组下标：加一列就会让下标全部错位，而 %s 打印一个 Int
        # 不会报错，只会静默印错东西。
        verbose && (k <= 3 || k % 50 == 0) &&
            @printf("  draw %4d/%d  ECS %5.2f  TCR %5.2f  %-18s θ%-5d SCC %8.2f  (%.1f s)\n",
                    k, n, rows.ECS[end], rows.TCR[end], rows.esm[end],
                    rows.theta_id[end], scc, rows.secs[end])
    end

    if verbose
        v = sort(rows.scc)
        q(p) = v[clamp(ceil(Int, p * length(v)), 1, length(v))]
        @printf("\n[%s] %d 次抽样  用时合计 %.1f 分钟（中位 %.1f s/次）\n",
                mode, n, sum(rows.secs) / 60, median(rows.secs))
        @printf("SCC  5%% %.2f   50%% %.2f   95%% %.2f   均值 %.2f   sd %.2f\n",
                q(0.05), q(0.50), q(0.95), mean(v), std(v))
        @printf("相对基准 %.2f: [%+.1f%%, %+.1f%%]   MCSE(均值) %.2f\n",
                base_scc, 100 * (q(0.05) / base_scc - 1), 100 * (q(0.95) / base_scc - 1),
                std(v) / sqrt(length(v)))
        # 夹断必须主动报，不能等人去翻 CSV：它是数值护栏，一旦大面积触发，
        # 上面那个区间就不再是损害函数给出的区间。
        cf = rows.clipped_frac
        @printf("夹断（base 轨，%d–%d）: 均值 %.3f%%  最大 %.3f%%  触发的抽样 %d/%d\n",
                pulse_year, last_year, 100 * mean(cf), 100 * maximum(cf),
                count(>(0), cf), length(cf))
        println("写入 ", out_path)
    end
    return rows
end

# 【run_climate_mc】历史入口名，保留以免旧脚本与文档片段失效。
# 语义等价于 run_scc_mc(; sample_theta=false, ...)，即"只抽气候"这一个口径。
# 新代码请直接用 run_scc_mc，它的名字才反映实际抽了什么。
run_climate_mc(; kwargs...) = run_scc_mc(; kwargs..., sample_theta=false)
