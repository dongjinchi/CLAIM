# ============================================================================
# 【bhm_damage 组件】Burke/Hsiang/Miguel 二次温度-增长损害组件。
# 使用绝对温度而非 anomaly/shock：年度增长损害为
# f(T_climate_abs) - f(T_baseline_abs)，其中 baseline_abs = T_ref + region_lv。
#
# 【T_ref：温度零点，与 claim_damage 的 T0_global 对齐】
# BHM 与 B&K 的前向损害都要一个"从哪里算升温"的零点。claim_damage 用
# damage_start_year 当年的全球温度；这里对应地用同一年的**受迫**国别温度
# regtmp − region_lv（去掉当年天气实现，天气变率在下面每年两侧各加一次）。
# 于是参考年的年度损害恰为零，SCC 基准轨描述的就是"参考年气候下的经济"。
#   T_ref = NaN  → 在 damage_start_year 由本次运行解析（默认）；
#   T_ref 给值   → 原样使用（诊断用，如复现旧的 1950 单年基准）。
# 解析只在 MESMER 前向段成立：拼接年及以前的 regtmp 是含天气的观测、
# region_lv 为零，相减得到的是单年观测而非受迫温度，故直接报错。
# compute_scco2 把 Base 轨解析出的值写回 T_ref，Pulse 轨沿用，脉冲不会挪动零点。
#
# 2026-09-17 之前这里是 tempbase = climate_tempbase.csv（1950 年观测），与
# 2025 起算的损害不对齐：已发生的 1950–2025 升温会被当成 2025 年后的持续增长损害。
#
# beta1/beta2 有两个来源，由 draw_id 选（helper_damage.jl::update_bhm_damage_params!）：
#   draw_id = 0  → bhm_quadratic_params.csv 的点估计
#   draw_id = k  → bhm_quadratic_draws.csv 第 k 条国家聚类 bootstrap 抽样
# 2026-09-02 起两者都用**本项目面板重估**的系数（02i_bhm_bootstrap.do），不再是
# BHM 原文的发表值——与本文损害函数比 SCC 时，数据必须相同，否则差里混着数据差。
# ============================================================================
@defcomp bhm_damage begin
    regions = Index()

    regtmp = Parameter(index=[time, regions])
    region_lv = Parameter(index=[time, regions])
    T_ref = Parameter(index=[regions])
    ypc_baseline = Parameter(index=[time, regions])
    population = Parameter(index=[time, regions])
    beta1 = Parameter()
    beta2 = Parameter()
    model_start_year = Parameter()
    damage_start_year = Parameter()
    observed_end_year = Parameter()

    T_ref_used = Variable(index=[regions])
    khat = Variable(index=[time, regions])
    ypc_new = Variable(index=[time, regions])
    loss = Variable(index=[time, regions])
    yhat = Variable(index=[time, regions])
    z_tfp = Variable(index=[time, regions])
    clipped = Variable(index=[time, regions])

    function run_timestep(p, v, d, t)
        start_idx = max(1, Int(p.damage_start_year) - Int(p.model_start_year) + 1)
        for r in d.regions
            if t.t < start_idx
                v.khat[t, r] = 0.0
                v.ypc_new[t, r] = p.ypc_baseline[t, r]
                v.loss[t, r] = 0.0
                v.yhat[t, r] = 0.0
                v.z_tfp[t, r] = 0.0
                v.clipped[t, r] = 0.0
            else
                if t.t == start_idx
                    if isnan(p.T_ref[r])
                        Int(p.damage_start_year) > Int(p.observed_end_year) ||
                            error("bhm_damage: T_ref can only be resolved in the MESMER forward " *
                                  "segment, but damage_start_year=$(Int(p.damage_start_year)) <= " *
                                  "observed_end_year=$(Int(p.observed_end_year)). Pass an explicit " *
                                  "T_ref for diagnostics that start earlier.")
                        v.T_ref_used[r] = p.regtmp[t, r] - p.region_lv[t, r]
                    else
                        v.T_ref_used[r] = p.T_ref[r]
                    end
                end
                T_climate = p.regtmp[t, r]
                T_baseline = v.T_ref_used[r] + p.region_lv[t, r]
                annual_damage = p.beta1 * (T_climate - T_baseline) + p.beta2 * (T_climate^2 - T_baseline^2)
                if t.t > start_idx
                    prev_t = TimestepIndex(t.t - 1)
                    v.z_tfp[t, r] = v.z_tfp[prev_t, r] + annual_damage
                else
                    v.z_tfp[t, r] = annual_damage
                end
                v.khat[t, r] = 0.0
                v.yhat[t, r] = v.z_tfp[t, r]
                raw_ypc = p.ypc_baseline[t, r] * exp(v.yhat[t, r])
                safe_max = max(200.1, p.ypc_baseline[t, r] * 2.0)
                v.clipped[t, r] = (raw_ypc < 200.0 || raw_ypc > safe_max) ? 1.0 : 0.0
                v.ypc_new[t, r] = clamp(raw_ypc, 200.0, safe_max)
                v.loss[t, r] = (p.ypc_baseline[t, r] - v.ypc_new[t, r]) * p.population[t, r]
            end
        end
    end
end
