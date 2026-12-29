// ============================================================
// fem_3d_nl_decon.hpp —— 施工阶段倒拆（3D，非线性口径，opt-in）
//
// 本文件由 fem_3d.hpp 拆分脚本于 2026-12-28 从 fem_3d_nl.hpp
// 拆出，内容逐行原样搬运；通常不直接包含本文件，改用
// fem_3d_nl.hpp（umbrella，按依赖顺序聚合全部子头）。
// ============================================================
#pragma once

#include "fem_3d.hpp"
#include "section.hpp"   // 第二十一次力学③：纤维本构 materialStress / sectionResponse

#include <Eigen/Dense>
#include <Eigen/Sparse>

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

namespace fem {

inline void rejectNonlinearStageTopLevelLoads3D(const Model3D& m) {
    if (!m.loads.empty() || !m.elemLoads.empty() || !m.gravityLoads.empty()
        || m.g.squaredNorm() > 0.0 || !m.selfWeights.empty()
        || m.uniformTemp != 0.0 || !m.elemTemps.empty()) {
        throw std::runtime_error(
            "三维非线性阶段求解不接受顶层 *CLOAD / *ELEMENT_LOAD / *GRAVITY / "
            "*SELF_WEIGHT / *TEMPERATURE / *ELEMENT_TEMPERATURE；请改用阶段荷载、"
            "阶段重力/自重和阶段温度入口");
    }
}

// ==================== 施工阶段倒拆（3D，非线性口径，opt-in）====================
//
// 无应力状态法应该用这个版本。与线性版（fem_3d.hpp 的
// solveModel3DStagesBackward）的唯一差别是每步用共转列式非线性求解：
// 索直接读 e.L0，不做 istrn 折算，因此没有 O(ε0²) 的线性化误差。
// 代价是每步要 Newton 迭代（NLStage 里 stages 数 × loadSteps 次分解）。
//
// 复用 buildStageCumulative3D / stageModelAt3D 的累计逻辑（只读，不改）。
// 输出的 out[0] 同样是**成桥态**（与正装相反），不要取 back()。
inline std::vector<StageResult3D> solveModel3DStagesBackwardNonlinear(
        const Model3D& m, const NonlinearOptions3D& nl = {}) {
    if (!m.tempProfiles.empty())
        throw std::runtime_error("三维非线性倒拆不支持顶层 *TEMP_PROFILE");
    for (const auto& st : m.stages)
        if (!st.tempProfiles.empty())
            throw std::runtime_error("三维非线性倒拆暂不支持 *STAGE_TEMP_PROFILE（温度作用需按正装阶段输入）");
    for (const auto& st : m.stages)
        if (!st.addedConstraints.empty() || !st.removedConstraints.empty())
            throw std::runtime_error(
                "三维非线性倒拆暂不支持 *STAGE_BOUNDARY/*STAGE_UNBOUNDARY（阶段支座变换需按正装阶段输入）");
    // 阶段分布荷载与重力/自重已由 buildStageCumulative3D / stageModelAt3D 逐阶段
    // 累计为 elemLoadsAfter / gravityLoadsAfter，solveModel3DNonlinear 按参考构形
    // 冻结为保守外力（与线性阶段同口径）。温度作用不可逆，倒拆仍显式拒绝。
    for (const auto& st : m.stages)
        if (stageHasTemperature3D(st))
            throw std::runtime_error(
                "三维非线性倒拆暂不支持阶段温度（*STAGE_TEMP_PROFILE / "
                "*STAGE_TEMPERATURE / *STAGE_ELEMENT_TEMPERATURE）；温度作用需按正装阶段输入");
    rejectNonlinearStageTopLevelLoads3D(m);
    const StageCumulative3D c = buildStageCumulative3D(m);
    const int n = static_cast<int>(c.stages.size());
    std::vector<StageResult3D> out;
    out.reserve(n);
    for (int k = n - 1; k >= 0; --k) {
        Model3D mc = stageModelAt3D(m, c, k);
        const NonlinearResult3D r = solveModel3DNonlinear(mc, nl);
        if (!r.converged)
            throw std::runtime_error("倒拆（非线性）：阶段 " + std::to_string(c.stages[k].id)
                                     + " 未收敛，请减小荷载步或放宽 tolForce");
        const DofMap3D dm = buildDofMap3D(mc);
        auto gd = [&](int node) {
            double v[3] = {0.0, 0.0, 0.0};
            for (int q = 0; q < 3; ++q) {
                const int d = dm.safeDof(node, q);
                if (d >= 0 && d < static_cast<int>(r.u.size())) v[q] = r.u[d];
            }
            return Vec3(v[0], v[1], v[2]);
        };
        // 索力直接取求解器的轴力（与正装同口径，不是事后用弦长反算）
        std::map<int, double> axialOf;
        for (std::size_t i = 0; i < r.elemIds.size() && i < r.axial.size(); ++i)
            axialOf[r.elemIds[i]] = r.axial[i];

        StageResult3D sr;
        sr.stage = c.stages[k].id;
        sr.U = r.u;
        sr.dm = dm;
        for (const auto& e : mc.elements) {
            if (e.type != "CABLE") continue;
            CableStageState3D cs;
            cs.elem = e.id;
            cs.L0 = e.L0;
            const Vec3 dd = (mc.nodes.at(e.n2) + gd(e.n2)) - (mc.nodes.at(e.n1) + gd(e.n1));
            cs.chord = dd.norm();
            const auto it = axialOf.find(e.id);
            cs.T = (it != axialOf.end()) ? it->second : 0.0;
            sr.cables.push_back(cs);
        }
        out.push_back(sr);
    }
    return out;
}

inline std::vector<NLStageResult3D> solveModel3DStagesNonlinear(
        const Model3D& m, NonlinearOptions3D nl = {}) {
    validateShear3DModel(m);
    for (const auto& e : m.elements)
        if (!e.releases.empty())
            throw std::runtime_error(
                "三维非线性阶段分析暂不支持梁端释放（*RELEASE）；仅线性阶段可用");
    if (!m.tempProfiles.empty())
        throw std::runtime_error(
            "三维非线性阶段求解不支持顶层 *TEMP_PROFILE；请用 *STAGE_TEMP_PROFILE 按阶段施加");
    rejectNonlinearStageTopLevelLoads3D(m);
    // 非线性阶段全量平衡：阶段分布荷载 / 重力自重 / 温度与节点荷载 loadSum 同口径
    // 逐阶段累计，按参考构形冻结为保守外力（见 solveModel3DNonlinear 的 Fext）。
    std::map<int, std::vector<Model3D::ElemLoad3D>> cumElemLoads;
    std::vector<Model3D::GravityLoad3D> cumGravityLoads;
    StageGravityState3D gravityState;
    bool hasStageGravity = false;
    for (const auto& st : m.stages)
        if (st.hasGravity || !st.selfWeights.empty()) { hasStageGravity = true; break; }
    // 阶段温度按激活单元固化为共转列式的初应变 / 初曲率（与 crMakeElemData 的
    // istrnEff / k0y 同源），避免后续新浇单元继承旧温度场，也避免进 Fext 重复施加。
    std::map<int, double> cumThermalStrain;
    std::map<int, double> cumThermalK0y;
    std::vector<char> active(m.elements.size(), 0);
    std::map<int, double> L0state;
    std::map<std::pair<int, int>, double> loadSum;
    // 束号 → 等效节点荷载。后一阶段不写这束时荷载仍在，全量平衡才不会把预加力丢掉。
    std::map<int, std::vector<std::tuple<int, int, double>>> psKeep;
    // 已施加的规范温度梯度（按激活单元固化；后续全量平衡持续保留）。
    std::vector<Model3D::TempProfile3D> tempKeep;
    // 徐变只记扣除等效荷载后的应力合力。下一次增量乘的是这个力，不是含徐变位移的内力。
    // 节点力必须是单元实际交到节点上的力。用线性坐标变换去乘局部力，会和共转列式差一截，
    // 弯矩会逐次变大。等效荷载一旦加上就留在后面的全量平衡里。
    std::map<int, std::array<double, 12>> creepStress;      // 局部，用于回报内力
    std::map<int, std::array<double, 12>> creepApplied;     // 已作为外荷载的局部合力
    std::map<int, std::array<double, 12>> creepForceG;      // 局部应力对应的全局节点力
    std::map<int, std::array<double, 12>> creepLoadG;       // 已施加的全局徐变节点力
    double prevCreepTime = 0.0;
    // 单元第一次激活的龄期。规范收缩只计这之后新发展的应变，不把浇筑前的收缩放进平衡。
    std::map<int, double> shrinkBirth;
    int psSeq = 0;
    // 分级顶推 opt-in：非线性 stage 走全量平衡（loadSum 累加、解总位移 u），
    // 故 CE constant 必须是累计目标 Δ_i，而 *STAGE 的 CE= 写的是增量 δ_i。
    // ceB 记录被 CE= 覆盖过的 CE 的历阶段 δ 累加值；未覆盖的 CE 沿用 *CE
    // 原 constant。默认空 = 不触发、既有算例逐位不变。
    std::map<int, double> ceB;
    std::vector<NLStageResult3D> out;
    const bool stageEvolution = stagePrestressAgeEvolution3D(m);
    std::vector<EvolvedStagePrestress3D> evolvedPrestresses;
    bool anyLifecycle = false;
    for (const auto& st : m.stages)
        if (!st.prestressRelease.empty() || !st.prestressReactivate.empty()) {
            anyLifecycle = true;
            break;
        }
    struct LifecyclePrestress3D {
        Model3D::Prestress3D ps;
        double Pe = 0.0;
        bool active = true;
    };
    std::map<std::pair<int, int>, LifecyclePrestress3D> lifecyclePrestresses;
    std::map<std::pair<int, int>, std::size_t> evolvedLifecycleIndex;

    for (const auto& st : m.stages) {
        if (m.k0CreepCouple && st.time > 0.0 && st.time < prevCreepTime)
            throw std::runtime_error("非线性三维 *STAGE " + std::to_string(st.id)
                + " 的 TIME= 小于上一阶段，κ0 徐变耦合要求龄期单调不减");
        for (int id : st.activate) {
            bool found = false;
            for (std::size_t i = 0; i < m.elements.size(); ++i)
                if (m.elements[i].id == id) { active[i] = 1; found = true; break; }
            if (!found)
                throw std::runtime_error("非线性阶段激活了不存在单元 " + std::to_string(id));
        }
        for (int id : st.deactivate) {
            bool found = false;
            for (std::size_t i = 0; i < m.elements.size(); ++i)
                if (m.elements[i].id == id) { active[i] = 0; found = true; break; }
            if (!found)
                throw std::runtime_error("非线性阶段钝化了不存在单元 " + std::to_string(id));
        }
        // *STAGE_UNLOAD：先按 (node,dof) 移除此前累计阶段节点荷载，再加入本阶段
        // loads。非线性正装每阶段都解累计荷载下的全量平衡，因此这里直接维护
        // loadSum 即可；无卸荷时 erase 不命中，结果与原路径一致。
        for (const auto& [un, ud] : st.unloadNodeDofs)
            loadSum.erase({un, ud});
        for (const auto& ld : st.loads)
            loadSum[{std::get<0>(ld), std::get<1>(ld)}] += std::get<2>(ld);
        for (std::size_t i = 0; i < m.elements.size(); ++i) {
            if (!active[i]) continue;
            const int id = m.elements[i].id;
            if (!shrinkBirth.count(id))
                shrinkBirth[id] = st.time > 0.0 ? st.time : m.creepT0;
        }
        // 阶段重力/自重（与线性阶段 advanceStageGravity3D 同源）：
        // 自动密度自重每单元只计一次，显式 *STAGE_SELF_WEIGHT 为本阶段增量。
        if (hasStageGravity) {
            const auto dg = advanceStageGravity3D(
                m, active, st, gravityState,
                "三维 *STAGE " + std::to_string(st.id));
            cumGravityLoads.insert(cumGravityLoads.end(), dg.begin(), dg.end());
        }
        auto activeOf = [&](int eid) {
            for (std::size_t i = 0; i < m.elements.size(); ++i)
                if (m.elements[i].id == eid)
                    return i < active.size() && active[i] != 0;
            return false;
        };
        // *STAGE_UNLOAD ELEM= 先卸除此前累计的分布荷载，再加入本阶段新增项。
        for (int eid : st.unloadElems) {
            if (!activeOf(eid))
                throw std::runtime_error(
                    "三维 *STAGE_UNLOAD ELEM= 引用了本阶段未激活的单元 "
                    + std::to_string(eid));
            cumElemLoads.erase(eid);
        }
        for (const auto& el : normalizedStageElemLoads3D(st)) {
            if (!activeOf(el.e1))
                throw std::runtime_error(
                    "三维 *STAGE_ELEMENT_LOAD 引用了本阶段未激活的单元 "
                    + std::to_string(el.e1));
            cumElemLoads[el.e1].push_back(el);
        }
        std::vector<Model3D::ElemLoad3D> cumElemLoadFlat;
        for (const auto& [eid, lst] : cumElemLoads)
            cumElemLoadFlat.insert(cumElemLoadFlat.end(), lst.begin(), lst.end());
        // 阶段均匀 / 逐单元温度：按线性内核同式换算成共转列式的初应变与初曲率，
        // 仅固化到本阶段已激活单元并跨阶段保留（均匀 α·ΔT，梯度 α·ΔT/h）。
        if (st.hasUniformTemp) {
            if (!std::isfinite(st.uniformTemp))
                throw std::runtime_error("三维 *STAGE_TEMPERATURE 的 DT 必须为有限数");
            if (st.uniformTemp != 0.0) {
                for (std::size_t i = 0; i < m.elements.size(); ++i) {
                    if (!active[i]) continue;
                    const Element3D& e = m.elements[i];
                    if (e.type == "BEAM7" && e.alpha != 0.0)
                        throw std::runtime_error(
                            "三维 *STAGE_TEMPERATURE 暂不支持 BEAM7 单元 "
                            + std::to_string(e.id));
                    if (e.alpha != 0.0)
                        cumThermalStrain[e.id] += e.alpha * st.uniformTemp;
                }
            }
        }
        for (const auto& rawEt : st.elemTemps) {
            const std::string kk = upperAscii3(rawEt.kind);
            if (kk != "UNIFORM" && kk != "GRADIENT")
                throw std::runtime_error(
                    "三维 *STAGE_ELEMENT_TEMPERATURE 未知 KIND: " + rawEt.kind);
            if (!std::isfinite(rawEt.dT))
                throw std::runtime_error(
                    "三维 *STAGE_ELEMENT_TEMPERATURE 的 DT 必须为有限数");
            auto it = std::find_if(m.elements.begin(), m.elements.end(),
                [&](const Element3D& e) { return e.id == rawEt.elem; });
            if (it == m.elements.end())
                throw std::runtime_error(
                    "三维 *STAGE_ELEMENT_TEMPERATURE 引用了不存在的单元 "
                    + std::to_string(rawEt.elem));
            const std::size_t idx = static_cast<std::size_t>(
                std::distance(m.elements.begin(), it));
            if (idx >= active.size() || !active[idx])
                throw std::runtime_error(
                    "三维 *STAGE_ELEMENT_TEMPERATURE 引用了本阶段未激活的单元 "
                    + std::to_string(rawEt.elem));
            if (it->type != "BEAM" && it->type != "TRUSS" && it->type != "CABLE")
                throw std::runtime_error(
                    "三维 *STAGE_ELEMENT_TEMPERATURE 仅支持 BEAM/TRUSS/CABLE；单元 "
                    + std::to_string(rawEt.elem) + " 是 " + it->type);
            if (kk == "GRADIENT") {
                if (it->type != "BEAM")
                    throw std::runtime_error(
                        "三维 *STAGE_ELEMENT_TEMPERATURE 的 GRADIENT 只支持 BEAM 单元；单元 "
                        + std::to_string(rawEt.elem) + " 是 " + it->type);
                if (!(it->h > 0.0))
                    throw std::runtime_error(
                        "三维 *STAGE_ELEMENT_TEMPERATURE 的 GRADIENT 需要梁高 H；单元 "
                        + std::to_string(rawEt.elem));
                if (it->alpha != 0.0)
                    cumThermalK0y[rawEt.elem] += it->alpha * rawEt.dT / it->h;
            } else if (it->alpha != 0.0) {
                cumThermalStrain[rawEt.elem] += it->alpha * rawEt.dT;
            }
        }

        Model3D mc;
        mc.nodes = m.nodes;
        mc.constraints = stageConstraints3D(m, st, false);
        mc.elemLoads = cumElemLoadFlat;
        mc.gravityLoads = cumGravityLoads;
        // ---- 分级顶推 opt-in：复制全局 CE，并把历阶段 δ 累加为累计 Δ ----
        mc.ces = m.ces;
        mc.cePenalty = m.cePenalty;
        for (const auto& [cid, d] : st.ceConstants) {
            ceB[cid] += d;
            bool found = false;
            for (const auto& ce : m.ces)
                if (ce.id == cid) { found = true; break; }
            if (!found)
                throw std::runtime_error("非线性 *STAGE " + std::to_string(st.id)
                    + " 的 CE= 引用了不存在的 CE " + std::to_string(cid));
        }
        for (const auto& [cid, b] : ceB)
            for (auto& ce : mc.ces)
                if (ce.id == cid) { ce.constant = b; break; }
        // 一次徐变：刚度用 E/(1+χφ)。等效预加力不随 E 变，静定梁位移按 1+χφ 放大。
        mc.creepPhi = m.creepPhi;
        mc.creepChi = m.creepChi;
        mc.creepPhi0 = m.creepPhi0; mc.creepT0 = m.creepT0;
        mc.creepBetaH = m.creepBetaH; mc.creepPower = m.creepPower;
        mc.creepRh = m.creepRh; mc.creepH = m.creepH; mc.creepFcm = m.creepFcm;
        mc.shrinkageTs = m.shrinkageTs;
        mc.k0CreepCouple = m.k0CreepCouple; mc.k0CreepT = m.k0CreepT;
        mc.stageTime = st.time; mc.creepPrevTime = prevCreepTime;
        for (const auto& [key, val] : loadSum)
            mc.loads.emplace_back(key.first, key.second, val);
        for (std::size_t i = 0; i < m.elements.size(); ++i) {
            if (!active[i]) continue;
            Element3D e = m.elements[i];
            // 收缩是初应变，每个全量平衡都在，但不是再加一份荷载。
            // 正值缩短。后面的徐变阶段仍用同一个 e.ecs，不会再缩短一个 ε·L。
            if (m.shrinkageEcs != 0.0) {
                e.ecs += m.shrinkageEcs;
            } else if (e.type == "BEAM" && st.time > 0.0
                       && m.creepRh > 0.0 && m.creepFcm > 0.0) {
                // 手写收缩应变优先。没写时，混凝土梁按附录 C.1 随龄期缩短。索不收缩。
                // 模型上的理论厚度优先；否则用该截面自己的 h=2A/u。
                const double h = m.creepH > 0.0 ? m.creepH : e.hTheory;
                if (h <= 0.0) {
                    mc.elements.push_back(e);
                    continue;
                }
                const double birth = shrinkBirth.count(e.id) ? shrinkBirth[e.id] : m.creepT0;
                const double ts = m.shrinkageTs > 0.0 ? m.shrinkageTs : m.creepT0;
                const double eps = jtg3362ShrinkageStrain(
                    st.time, birth, ts, m.creepRh, h, m.creepFcm);
                if (eps != 0.0) e.ecs += eps;
            }
            if (e.type == "CABLE") {
                if (!L0state.count(e.id))
                    L0state[e.id] = (e.L0 > 0.0)
                                        ? e.L0
                                        : (m.nodes.at(e.n2) - m.nodes.at(e.n1)).norm();
                e.L0 = L0state[e.id];
            }
            mc.elements.push_back(e);
        }
        // 温度梯度在含阶段的全量平衡中必须跨阶段保留，但只固化到本阶段
        // 已激活的 BEAM 单元，后续新浇构件不自动继承旧阶段温度场。
        {
            std::vector<int> activeBeams;
            for (const auto& e : mc.elements)
                if (e.type == "BEAM") activeBeams.push_back(e.id);
            for (const auto& tp : st.tempProfiles) {
                Model3D::TempProfile3D keep = tp;
                if (tp.all) {
                    keep.all = false;
                    keep.elems = activeBeams;
                } else {
                    std::vector<int> hit;
                    for (int id : tp.elems)
                        if (std::find(activeBeams.begin(), activeBeams.end(), id)
                            != activeBeams.end())
                            hit.push_back(id);
                    keep.elems = std::move(hit);
                }
                if (!keep.elems.empty()) tempKeep.push_back(std::move(keep));
            }
            mc.tempProfiles = tempKeep;
            mc.tempSectionWidths = m.tempSectionWidths;
        }
        // 阶段温度固化为共转列式的初应变 / 初曲率（作用在 mc.elements 上，
        // 与 crMakeElemData 的 istrnEff / k0y 同源，不再进 Fext）。
        for (auto& e : mc.elements) {
            auto itS = cumThermalStrain.find(e.id);
            if (itS != cumThermalStrain.end()) e.istrn += itS->second;
            auto itK = cumThermalK0y.find(e.id);
            if (itK != cumThermalK0y.end()) e.k0y += itK->second;
        }
        for (const auto& [eid, val] : st.unstrained) {
            if (val <= 0.0)
                throw std::runtime_error("非线性阶段 L0= 必须为正");
            bool found = false;
            for (auto& e : mc.elements)
                if (e.id == eid && e.type == "CABLE") {
                    e.L0 = val;
                    L0state[eid] = val;
                    found = true;
                    break;
                }
            if (!found)
                throw std::runtime_error("非线性阶段 L0= 指向未激活的索 " + std::to_string(eid));
        }
        const std::string stag = "*STAGE " + std::to_string(st.id);
        std::vector<StagePrestressState> stagePrestressStates;
        if (stageEvolution) {
            if (!(st.time > 0.0))
                throw std::runtime_error("STAGEEVOL=1 需要所有三维施工阶段设置 TIME>0");
            if (prevCreepTime > 0.0 && st.time < prevCreepTime - 1e-12)
                throw std::runtime_error("STAGEEVOL=1 三维阶段 TIME 不能倒退");
        }
        auto stepPrestresses = st.prestresses;
        // 与线性/解析路径一致：阶段束按输入顺序从 1 编号，生命周期引用才对得上。
        for (std::size_t k = 0; k < stepPrestresses.size(); ++k)
            stepPrestresses[k].id = static_cast<int>(k) + 1;
        for (auto& ps : stepPrestresses) {
            if (ps.lossRef <= 0) continue;
            const auto it = m.prestressLosses.find(ps.lossRef);
            if (it == m.prestressLosses.end() || it->second.stageEvolve == 0) continue;
            if (!ps.stageEvolveConfigured)
                throw std::runtime_error(stag + " 的 PRESTRESS= 束 " + std::to_string(ps.id)
                    + " 指定了 STAGEEVOL=1 却未解析：请先调用 resolvePrestressLosses3D(m)");
            const PrestressLossInput& li = it->second;
            if (!(li.sigmaCon > 0.0))
                throw std::runtime_error("*PRESTRESS_LOSS 的 SIGMA_CON 必须 >0");
            const PrestressLossResult d = computePrestressLossesAtAge(li, st.time, st.time);
            const double ratio = d.sigmaPe / li.sigmaCon;
            if (!(ratio > 0.0 && ratio <= 1.0))
                throw std::runtime_error("STAGEEVOL=1 有效预应力比不在 (0,1]");
            ps.loss = ratio;
            ps.lossDetail = d;
            ps.hasLossDetail = true;
            ps.stageEvolveConfigured = true;
        }
        for (auto& ev : evolvedPrestresses) {
            if (st.time < ev.tensionTime - 1e-12)
                throw std::runtime_error("STAGEEVOL=1 三维阶段 TIME 不能倒退");
            const PrestressLossResult d = computePrestressLossesAtAge(
                ev.lossInput, ev.tensionTime, st.time);
            const double newRatio = d.sigmaPe / ev.lossInput.sigmaCon;
            if (!(newRatio > 0.0 && newRatio <= 1.0))
                throw std::runtime_error("STAGEEVOL=1 有效预应力比不在 (0,1]");
            const double dPe = ev.ps.P * (newRatio - ev.ratio);
            if (ev.active && std::abs(dPe) > 1e-12)
                psKeep[++psSeq] = prestressEquivalentLoadsAtPe(
                    m, mc.elements, ev.ps, dPe, stag + " 已张拉束龄期演化");
            ev.currentDetail = d;
            ev.ratio = newRatio;
        }
        // 阶段束生命周期：全量平衡框架下把放张/重新激活作为 -Pe/+Pe 等效
        // 荷载分量追加进 psKeep；原有 +Pe 保留，放张时二者相加为零，重新
        // 激活时再叠加 +Pe，复现固定有效系数阶段束的卸载/再次张拉历史。
        if (!st.prestressRelease.empty() || !st.prestressReactivate.empty()) {
            auto validateRefs = [&](const std::vector<std::pair<int, int>>& refs,
                                    const char* key) {
                for (std::size_t i = 0; i < refs.size(); ++i) {
                    const auto& ref = refs[i];
                    if (ref.first <= 0 || ref.second <= 0)
                        throw std::runtime_error(stag + " 的 " + key
                            + " 阶段号与束号必须为正整数");
                    if (ref.first >= st.id)
                        throw std::runtime_error(stag + " 的 " + key
                            + " 只能引用更早阶段的束：" + std::to_string(ref.first)
                            + ":" + std::to_string(ref.second));
                    if (std::find(refs.begin(), refs.begin() + i, ref) != refs.begin() + i)
                        throw std::runtime_error(stag + " 的 " + key + " 重复引用阶段束 "
                            + std::to_string(ref.first) + ":" + std::to_string(ref.second));
                }
            };
            validateRefs(st.prestressRelease, "PRESTRESS_OFF");
            validateRefs(st.prestressReactivate, "PRESTRESS_ON");
            for (const auto& ref : st.prestressRelease)
                if (std::find(st.prestressReactivate.begin(), st.prestressReactivate.end(), ref)
                        != st.prestressReactivate.end())
                    throw std::runtime_error(stag
                        + " 不能在同一阶段同时放张和重新激活同一阶段束 "
                        + std::to_string(ref.first) + ":" + std::to_string(ref.second));
            auto applyRefs = [&](const std::vector<std::pair<int, int>>& refs,
                                 bool release) {
                for (const auto& ref : refs) {
                    auto eit = evolvedLifecycleIndex.find(ref);
                    if (eit != evolvedLifecycleIndex.end()) {
                        auto& ev = evolvedPrestresses[eit->second];
                        if (release && !ev.active)
                            throw std::runtime_error(stag + " 放张的阶段束已处于放张状态："
                                + std::to_string(ref.first) + ":" + std::to_string(ref.second));
                        if (!release && ev.active)
                            throw std::runtime_error(stag + " 重新激活的阶段束尚未放张："
                                + std::to_string(ref.first) + ":" + std::to_string(ref.second));
                        const double PeNow = ev.ps.P * ev.ratio;
                        psKeep[++psSeq] = prestressEquivalentLoadsAtPe(
                            m, mc.elements, ev.ps, release ? -PeNow : PeNow,
                            stag + (release ? " 放张阶段束 " : " 重新激活阶段束 ")
                                + std::to_string(ref.first) + ":" + std::to_string(ref.second));
                        ev.active = !release;
                        continue;
                    }
                    auto it = lifecyclePrestresses.find(ref);
                    if (it == lifecyclePrestresses.end())
                        throw std::runtime_error(stag + " 的阶段束引用不存在："
                            + std::to_string(ref.first) + ":" + std::to_string(ref.second));
                    if (release && !it->second.active)
                        throw std::runtime_error(stag + " 放张的阶段束已处于放张状态："
                            + std::to_string(ref.first) + ":" + std::to_string(ref.second));
                    if (!release && it->second.active)
                        throw std::runtime_error(stag + " 重新激活的阶段束尚未放张："
                            + std::to_string(ref.first) + ":" + std::to_string(ref.second));
                    const double signedPe = release ? -it->second.Pe : it->second.Pe;
                    psKeep[++psSeq] = prestressEquivalentLoadsAtPe(
                        m, mc.elements, it->second.ps, signedPe,
                        stag + (release ? " 放张阶段束 " : " 重新激活阶段束 ")
                            + std::to_string(ref.first) + ":" + std::to_string(ref.second));
                    it->second.active = !release;
                }
            };
            applyRefs(st.prestressRelease, true);
            applyRefs(st.prestressReactivate, false);
        }
        for (const auto& ps : stepPrestresses) {
            // 束号按阶段内顺序从 1 编，跨阶段会撞号。全量平衡用独立序号，两阶段各张一束才都留得住。
            psKeep[++psSeq] = prestressEquivalentLoads(
                m, mc.elements, ps, stag + " 的 PRESTRESS= 束 " + std::to_string(ps.id));
            if (ps.lossRef > 0) {
                const auto it = m.prestressLosses.find(ps.lossRef);
                if (it != m.prestressLosses.end() && it->second.stageEvolve != 0) {
                    EvolvedStagePrestress3D ev;
                    ev.ps = ps;
                    ev.lossInput = it->second;
                    ev.ratio = ps.loss;
                    ev.tensionTime = st.time;
                    ev.tensionStage = st.id;
                    ev.currentDetail = ps.lossDetail;
                    evolvedPrestresses.push_back(ev);
                    evolvedLifecycleIndex[{st.id, ps.id}] =
                        evolvedPrestresses.size() - 1;
                }
            }
        }
        if (anyLifecycle) {
            for (const auto& ps : stepPrestresses) {
                bool isEvolved = false;
                if (ps.lossRef > 0) {
                    const auto it = m.prestressLosses.find(ps.lossRef);
                    isEvolved = (it != m.prestressLosses.end()
                                 && it->second.stageEvolve != 0);
                }
                if (!isEvolved)
                    lifecyclePrestresses[{st.id, ps.id}] =
                        {ps, ps.P * ps.loss, true};
            }
        }
        if (stageEvolution) {
            stagePrestressStates.reserve(evolvedPrestresses.size());
            for (const auto& ev : evolvedPrestresses) {
                StagePrestressState s;
                s.stage = st.id;
                s.tensionStage = ev.tensionStage;
                s.id = ev.ps.id;
                s.sigmaCon = ev.lossInput.sigmaCon;
                s.t0 = ev.tensionTime;
                s.t = st.time;
                s.P = ev.ps.P;
                s.ratio = ev.ratio;
                s.Pe = ev.ps.P * ev.ratio;
                s.detail = ev.currentDetail;
                s.active = ev.active;
                stagePrestressStates.push_back(s);
            }
        }
        for (const auto& [id, lds] : psKeep) {
            (void)id;
            for (const auto& ld : lds) mc.loads.push_back(ld);
        }
        // 有龄期时 Δφ=φ(t)−φ(上一阶段)。第一阶段还没有已积累的应力，增量为 0。
        // 手写 DPHI 只在没写 TIME 时使用，避免同一阶段乘两次。
        const bool codeCreep = m.creepRh > 0.0 && m.creepFcm > 0.0
            && (m.creepH > 0.0 || std::any_of(mc.elements.begin(), mc.elements.end(),
                    [](const Element3D& el) { return el.hTheory > 0.0; }));
        const bool ageCreep = m.creepPhi0 > 0.0 || codeCreep;
        double dphi = st.creepDphi;
        if (st.time > 0.0 && ageCreep && !codeCreep) {
            const double phiNow = creepCoefficientAt3D(m, st.time);
            const double phiPrev = prevCreepTime > 0.0
                                       ? creepCoefficientAt3D(m, prevCreepTime) : 0.0;
            dphi = prevCreepTime > 0.0 ? (phiNow - phiPrev) : 0.0;
        }
        auto dphiAt = [&](double hElem) {
            if (!(st.time > 0.0 && codeCreep)) return dphi;
            const double phiNow = creepCoefficientAt3D(m, st.time, hElem);
            const double phiPrev = prevCreepTime > 0.0
                                       ? creepCoefficientAt3D(m, prevCreepTime, hElem) : 0.0;
            return prevCreepTime > 0.0 ? (phiNow - phiPrev) : 0.0;
        };
        // B2c：开耦合后 Δφ 改按 κ0 时钟 tκ 算，且与 Eeff(φκ)、κ0 等效固端矩同源。
        auto dphiKappaAt = [&](const Element3D& e) {
            return creepDphiForElement3D(m, e, st.time, prevCreepTime);
        };
        for (const auto& e : mc.elements) {
            if (e.type != "BEAM") continue;
            // 与线性链同一口径：耦合开启后只由 Eeff(φκ) 松弛，旧 DPHI 荷载关闭。
            (void)dphiKappaAt;
            const double dphiE = m.k0CreepCouple ? 0.0
                               : (codeCreep ? dphiAt(e.hTheory) : dphi);
            if (dphiE == 0.0) continue;
            const auto itG = creepForceG.find(e.id);
            const auto itL = creepStress.find(e.id);
            if (itG == creepForceG.end() || itL == creepStress.end()) continue;
            auto& g = creepLoadG[e.id];
            auto& loc = creepApplied[e.id];
            for (int i = 0; i < 12; ++i) {
                g[static_cast<std::size_t>(i)] +=
                    dphiE * itG->second[static_cast<std::size_t>(i)];
                loc[static_cast<std::size_t>(i)] +=
                    dphiE * itL->second[static_cast<std::size_t>(i)];
            }
        }
        for (const auto& e : mc.elements) {
            if (e.type != "BEAM") continue;
            const auto it = creepLoadG.find(e.id);
            if (it == creepLoadG.end()) continue;
            bool any = false;
            for (double v : it->second)
                if (v != 0.0) any = true;
            if (!any) continue;
            for (int k = 0; k < 6; ++k) {
                mc.loads.push_back({e.n1, k + 1, it->second[static_cast<std::size_t>(k)]});
                mc.loads.push_back({e.n2, k + 1, it->second[static_cast<std::size_t>(6 + k)]});
            }
        }
        constrainDisconnected3D(mc);

        std::vector<CableTarget3D> targets;
        for (const auto& [eid, val] : st.tensions) {
            if (val <= 0.0)
                throw std::runtime_error("非线性阶段 TENSION= 必须为正");
            bool found = false;
            for (const auto& e : mc.elements)
                if (e.id == eid && e.type == "CABLE") { found = true; break; }
            if (!found)
                throw std::runtime_error("非线性阶段 TENSION= 指向未激活的索 " + std::to_string(eid));
            targets.push_back(CableTarget3D{eid, val});
        }

        bool tuned = true;
        if (!targets.empty()) {
            CableLengthOptions3D co;
            co.nl = nl;
            co.maxIter = 12;
            // 默认 1e-4 = 历史口径（归档严格哈希基线）。opt-in 由 nl.tolTensionStage
            // 覆盖；注意它是外层索长迭代的判据，收紧后要同时提高输出精度才看得出效果。
            co.tolTension = nl.tolTensionStage;
            const CableLengthResult3D cl = iterateCableUnstrainedLengths(mc, targets, co);
            tuned = cl.converged;
            for (std::size_t k = 0; k < cl.elems.size(); ++k) {
                L0state[cl.elems[k]] = cl.L0[k];
                for (auto& e : mc.elements)
                    if (e.id == cl.elems[k]) e.L0 = cl.L0[k];
            }
        }

        const bool lastStage = (&st == &m.stages.back());
        bool hasCable = false;
        for (const auto& e : mc.elements)
            if (e.type == "CABLE") hasCable = true;
        NLTangent3D tangent;
        const NonlinearResult3D r = solveModel3DNonlinear(
            mc, nl, (lastStage && hasCable && !m.lanes.empty()) ? &tangent : nullptr);
        NLStageResult3D row;
        row.id = st.id;
        row.prestressStates = std::move(stagePrestressStates);
        row.newton = r.trace;
        row.converged = tuned && r.converged;
        row.dm = buildDofMap3D(mc);
        row.u = r.u;
        row.model = mc;   // 第二十次 ③b：与 row.u 同源的阶段中间态模型
        row.cableL0 = L0state;
        std::map<int, std::string> kind;
        for (const auto& e : mc.elements) kind[e.id] = e.type;
        for (std::size_t k = 0; k < r.elemIds.size(); ++k) {
            const int id = r.elemIds[k];
            const std::string& tp = kind[id];
            if (tp == "CABLE") {
                row.cableForce[id] = r.axial[k];
                continue;
            }
            if (tp != "BEAM" && tp != "BEAM7") continue;
            const auto& q = r.localForces[k];
            if (tp == "BEAM7" && q.size() >= 14) {
                BeamEnd3D i{-q[0], q[1], q[2], -q[3], -q[4], -q[5]};
                BeamEnd3D j{q[7], -q[8], -q[9], q[10], q[11], q[12]};
                row.beamEnds[id] = {i, j};
            } else if (q.size() >= 12) {
                std::array<double, 12> qs{};
                for (int i = 0; i < 12; ++i) qs[static_cast<std::size_t>(i)] = q[i];
                const auto applied = creepApplied.find(id);
                if (applied != creepApplied.end()) {
                    for (int i = 0; i < 12; ++i)
                        qs[static_cast<std::size_t>(i)] -= applied->second[static_cast<std::size_t>(i)];
                }
                creepStress[id] = qs;
                const Element3D* el = nullptr;
                for (const auto& e : mc.elements)
                    if (e.id == id) { el = &e; break; }
                if (el) {
                    const CRElemData ed = crMakeElemData(mc, *el, row.dm);
                    Eigen::Matrix<double, 14, 1> ue = Eigen::Matrix<double, 14, 1>::Zero();
                    Eigen::Matrix<double, 14, 1> fe = Eigen::Matrix<double, 14, 1>::Zero();
                    for (int i = 0; i < ed.n; ++i) {
                        const int d = ed.gdofs[static_cast<std::size_t>(i)];
                        if (d >= 0 && d < static_cast<int>(row.u.size())) ue[i] = row.u[d];
                    }
                    crElementInternal(ed, ue, fe, false);
                    std::array<double, 12> fg{};
                    const auto held = creepLoadG.find(id);
                    for (int i = 0; i < 12; ++i) {
                        fg[static_cast<std::size_t>(i)] = fe[i];
                        if (held != creepLoadG.end())
                            fg[static_cast<std::size_t>(i)] -= held->second[static_cast<std::size_t>(i)];
                    }
                    creepForceG[id] = fg;
                }
                BeamEnd3D i{-qs[0], qs[1], qs[2], -qs[3], -qs[4], -qs[5]};
                BeamEnd3D j{qs[6], -qs[7], -qs[8], qs[9], qs[10], qs[11]};
                row.beamEnds[id] = {i, j};
            }
        }
        if (st.time > 0.0) prevCreepTime = st.time;
        if (lastStage && hasCable && !m.lanes.empty() && r.converged && tangent.K.rows() > 0) {
            mc.lanes = m.lanes;
            mc.influences = m.influences;
            fillTangentGirderLive(mc, tangent, row);
        }
        out.push_back(std::move(row));
    }
    return out;
}

inline void fillTangentGirderLive(const Model3D& mc, const NLTangent3D& tangent,
                                  NLStageResult3D& row) {
    std::vector<const Element3D*> tgt;
    for (const auto& e : mc.elements) {
        if (e.type != "BEAM" && e.type != "BEAM7") continue;
        const Vec3 d = mc.nodes.at(e.n2) - mc.nodes.at(e.n1);
        if (std::abs(d.x()) < std::max(std::abs(d.y()), std::abs(d.z()))) continue;
        tgt.push_back(&e);
    }
    std::vector<char> isC(tangent.K.rows(), 0);
    for (int d : tangent.cdofs)
        if (d >= 0 && d < static_cast<int>(isC.size())) isC[d] = 1;
    const Factorization3D fac(tangent.K, SolverType::SimplicialLDLT, false);
    const DofMap3D dm = buildDofMap3D(mc);
    bool wantAuto = false;
    for (const auto& lane : mc.lanes)
        if (lane.impact == 1.0) wantAuto = true;
    // 基频用这套切线，不用线弹性 EA/L。没有梁时仍要算挠度和冲击系数。
    row.liveImpact = wantAuto ? resolveLaneImpact3D(mc, &tangent.K) : LaneImpact3D{};
    row.liveTangent = true;
    if (!tgt.empty()) {
    for (const auto& lane : mc.lanes) {
        if (lane.nodes.empty()) continue;
        Model3D::Lane3D laneUse = lane;
        if (lane.impact == 1.0 && row.liveImpact.automatic)
            laneUse.impact = row.liveImpact.factor;
        std::vector<std::vector<double>> eta(tgt.size() * 4,
                                             std::vector<double>(lane.nodes.size(), 0.0));
        scanTangentLane3D(fac, dm, isC, lane.nodes, lane.dof,
            [&](std::size_t k, const std::vector<double>& U) {
                if (k >= lane.nodes.size()) return;
                for (std::size_t t = 0; t < tgt.size(); ++t) {
                    const Element3D& e = *tgt[t];
                    const bool is7 = (e.type == "BEAM7");
                    const int dpe = is7 ? 14 : 12;
                    const Eigen::VectorXd fl =
                        is7 ? beam7LocalEndForces(mc, dm, e, U)
                            : beam3DLocalEndForces(mc, dm, e, U);
                    for (int end = 1; end <= 2; ++end) {
                        const BeamEndForces bf = beamEndForcesAt(fl, dpe, end);
                        eta[t * 4 + (end - 1) * 2 + 0][k] = bf.My;
                        eta[t * 4 + (end - 1) * 2 + 1][k] = bf.Vz;
                    }
                }
            });
        for (std::size_t t = 0; t < tgt.size(); ++t) {
            for (int end = 1; end <= 2; ++end) {
                const auto eMy = envelope3DFromInfluence(
                    mc, laneUse, eta[t * 4 + (end - 1) * 2 + 0]);
                const auto eVz = envelope3DFromInfluence(
                    mc, laneUse, eta[t * 4 + (end - 1) * 2 + 1]);
                LiveBeamEnvelope3D slot;
                slot.elem = tgt[t]->id;
                slot.end = end;
                slot.MyMin = eMy.second;
                slot.MyMax = eMy.first;
                slot.VzMin = eVz.second;
                slot.VzMax = eVz.first;
                row.liveBeam.push_back(slot);
            }
        }
    }
    }
    if (mc.influences.empty()) return;
    const auto& spec = mc.influences.front();
    const int dResp = dm.safeDof(spec.node, spec.dof - 1);
    if (dResp < 0) return;
    double maxAll = -1e300, minAll = 1e300;
    for (const auto& lane : mc.lanes) {
        if (lane.nodes.empty()) continue;
        Model3D::Lane3D laneUse = lane;
        laneUse.impact = 1.0;   // 位移包络不计冲击（表 4.3.2 挠度限值，冲击只放大内力）
        std::vector<double> eta(lane.nodes.size(), 0.0);
        scanTangentLane3D(fac, dm, isC, lane.nodes, lane.dof,
            [&](std::size_t k, const std::vector<double>& U) {
                if (k >= eta.size()) return;
                if (dResp >= 0 && dResp < static_cast<int>(U.size()))
                    eta[k] = U[dResp];
            });
        const auto env = envelope3DFromInfluence(mc, laneUse, eta);
        maxAll = std::max(maxAll, env.first);
        minAll = std::min(minAll, env.second);
    }
    if (maxAll > -1e299)
        row.liveDisp.push_back({row.id, maxAll, minAll});
}


}  // namespace fem
