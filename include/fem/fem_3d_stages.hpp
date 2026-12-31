#pragma once

// 施工阶段（正拆）与倒拆。2026-12-28 自 fem_3d.hpp 拆出（内容逐行未改）。
#include "fem_3d_modal.hpp"
#include "psc_bond_slip_3d.hpp"   // B-6d 粘结滑移—开裂本构耦合（Gauss 纤维 + 滑移效率）

namespace fem {

// ==================== 施工阶段 ====================

// 某阶段末的索状态。
//
// 与梁内力相反：**索力是状态量，不是增量**。梁内力在各阶段间累加
// （见 compute3DFinalStageBeamForces），索力不能累加——把各阶段的索力相加
// 得到的是"张拉动作的总和"，不是"桥上有多少索力"。所以这里记的是阶段末的
// 总量，接口上也就没有对应的"索力包络"函数。
struct CableStageState3D {
    int elem = 0;
    double L0 = 0.0;        // 本阶段末的无应力索长（跨阶段继承）
    double chord = 0.0;     // 本阶段末的弦长（含累积变形）
    double T = 0.0;         // 本阶段末的索力（含垂度，与非线性内核同口径）
    double target = 0.0;    // 本阶段的目标索力；0 = 本阶段未调这根索
    double dev = 0.0;       // |T - target| / target
    // 该索**最近一次**被明确给定的目标索力（跨阶段继承），以及当前偏离。
    // 施工阶段真正要回答的问题是"张好之后被后来的索带跑多少"，所以末阶段的
    // 每一根索都要能看到自己相对设计目标的漂移，而不只是本阶段调过的那几根。
    double Tdes = 0.0;
    double devDes = 0.0;
};

// B-6 内核主线 opt-in（*STAGE SECONDARY=1）：JTG 3362-2018 §6.1.6 条文说明的
// 主/次弯矩分离 M_p2 = M_r − M_1。M_r 来自「仅预应力等效荷载」工况的梁端
// 真实回算；M_1 = −Pe·e_pn 由同阶段张拉束的净截面偏心直接给出，逐单元端
// 记录，不重算力学、不把外荷载或累计效应混进 M_r。
struct StagePrestressSecondary3D {
    int stage = 0;
    int elem = 0;
    int end = 1;                 // 1=i, 2=j
    double Np = 0.0;             // 仅预应力工况下的梁端轴力（压为负）
    double Mr = 0.0;             // 仅预应力等效荷载产生的端弯矩 My（N·m）
    double M1 = 0.0;             // 同端各束主弯矩之和 −Pe·e_pn（N·m）
    double Mp2 = 0.0;            // Mr − M1（N·m）
    std::vector<int> tendons;    // 经过该端并贡献 M1 的阶段束号
    std::vector<double> pe;      // 与各束对应的有效预加力 Pe（N）
    std::vector<double> ecc;     // 与各束对应的该端偏心 e_pn（m）
    std::vector<double> m1;      // 各束主弯矩（N·m）
};

// B-6b / B-6c 内核主线 opt-in（*STAGE COUPLE=1）：本阶段梁单元的钢束—
// 混凝土组合截面刚度演化明细。混凝土项用 B2c 同一 Eeff(t)，钢束项按平行轴
// 定理取 ΣEp·Ap、ΣEp·Ap·⟨e_z²⟩；仅当本阶段活跃束显式给出 EY=/EYPROFILE=
// （B-6c）时追加水平向与扭转列 ΣEp·Ap·⟨e_y²⟩ 与 ΣEp·Ap·⟨e_y²+e_z²⟩。
// 不含惯性积耦合 ⟨e_y·e_z⟩、钢束自身 Saint-Venant 极惯性、BEAM7 翘曲 Iw，
// 也不含粘结滑移与开裂非线性本构，如实披露。
struct StageSectionStiffness3D {
    int stage = 0;
    int elem = 0;
    double Eeff = 0.0;           // 混凝土阶段有效模量（Pa）
    double A = 0.0;              // 原混凝土截面面积（m²）
    double Iy = 0.0;             // 原混凝土截面惯性矩（m^4）
    double EAc = 0.0;            // Eeff·A（N）
    double EIyc = 0.0;           // Eeff·Iy（N·m²）
    double EAp = 0.0;            // Σ Ep·Ap（N）
    double EIyp = 0.0;           // Σ Ep·Ap·⟨e_z²⟩（N·m²）
    double EA = 0.0;             // EAc + EAp（N）
    double EIy = 0.0;            // EIyc + EIyp（N·m²）
    // B-6c：仅 lateral=true 时写出并参与互核；lateral=false 时保持 B-6b 列序逐字节不变。
    bool lateral = false;        // 本阶段存在显式水平偏心（EY=/EYPROFILE=）活跃束
    double Iz = 0.0, J = 0.0, G = 0.0;   // 原混凝土 Iz（m^4）、J（m^4）、G（Pa）
    double EIzc = 0.0, GJc = 0.0;        // Eeff·Iz、θ·G·J（θ=Eeff/E）
    double EIzp = 0.0, GJp = 0.0;        // ΣEp·Ap·⟨e_y²⟩、ΣEp·Ap·⟨e_y²+e_z²⟩
    double EIz = 0.0, GJ = 0.0;          // EIzc+EIzp、GJc+GJp
    std::vector<std::string> tendons; // 本阶段活跃的 AP/EP 束（张拉阶段:束号）
};

struct StageResult3D {
    int stage = 0;
    std::vector<double> U;
    // 本阶段的自由度映射。
    //
    // 阶段 U 是按"该阶段激活单元"的自由度编号来排的：某节点在阶段 1 只连桁架
    // （3 个自由度），阶段 2 接上梁后变 6 个，于是同一个节点在两个阶段里的
    // 全局自由度编号完全不同，总自由度数也不一样。
    // 包络函数若拿全模型的 DofMap3D 去索引阶段 U，轻则读错自由度（静默算错），
    // 重则下标越界（std::vector 断言失败直接 abort —— example_3d_beam_envelope
    // 原来就是这么崩的）。所以每个阶段必须自带自己的映射。
    DofMap3D dm;
    std::vector<CableStageState3D> cables;   // 空 = 本阶段没有索参与受力
    // 本阶段张拉的预应力束的有效预加力（束号 → 有效力 N）。用于前端校核
    // "有效预应力 vs 张拉控制应力"，以及分阶段看"哪批束在哪阶段张拉"。
    std::vector<std::pair<int, double>> prestressForces;
    // LOSSREF 路径的分项损失明细：(束号, σl1~σl6/σpe, σcon)。
    // 只给 LOSS= 或不写损失时为空——那时内核根本没做分项计算，输出段也
    // 不出现，不拿一堆 0 冒充「各项损失为 0」。
    std::vector<std::tuple<int, PrestressLossResult, double>> prestressLossDetails;
    // STAGEEVOL=1（opt-in）：本阶段末每束已张拉演化束的当前状态。默认空。
    std::vector<StagePrestressState> prestressStates;
    // SECONDARY=1（opt-in）：本阶段梁端主/次弯矩分离明细。默认空。
    std::vector<StagePrestressSecondary3D> prestressSecondary;
    // COUPLE=1（opt-in）：本阶段组合截面协同刚度明细。默认空。
    std::vector<StageSectionStiffness3D> sectionStiffness;
    // BOND=1（opt-in）：本阶段粘结滑移—开裂耦合明细。默认空。
    std::vector<StageBondSlip3D> bondSlip;
    // 本阶段施加的徐变等效杆端力（局部坐标，12 分量）。
    // 位移里已经含徐变变形，再按 K·Δu 取内力会把同一批应力算第二遍。
    // 报告用的截面内力要扣掉这一项：静定、均匀 Δφ 时应力增量应为 0。
    std::map<int, std::array<double, 12>> creepRelax;
    // 本阶段施加的温度梯度（用于内端力扣除温度固端力，避免静定梁出假内力）。
    std::vector<Model3D::TempProfile3D> tempProfiles;
    // 本阶段施加的单元分布荷载增量（含卸荷反号）与阶段重力/自重增量。
    // 成桥/包络杆端力回算必须用同一批等效荷载从 K·Δu 中扣除固端力；
    // 否则分布荷载/自重会在杆端内力里多出等效节点荷载项。
    std::vector<Model3D::ElemLoad3D> elemLoads;
    std::vector<Model3D::GravityLoad3D> gravityLoads;
    // 本阶段施加的均匀/逐单元温度增量（回算杆端力时扣除热固端力）。
    double uniformTemp = 0.0;
    std::vector<Model3D::ElemTemp3D> elemTemps;
    // 非阶段静力模型（无 *STAGE）经 solveModel3DStages() 生成单阶段结果时为
    // true：U 是顶层荷载静态解，回算杆端力必须保留 m 的顶层 g/selfWeights/
    // elemLoads/temperature 上下文，不能按阶段增量覆盖。
    // 字段放在结构体末尾，保持既有成员顺序与聚合初始化兼容。
    bool staticFallback = false;
    // 本阶段末仍激活的单元号（升序）；用于区分钝化单元与仅节点仍有 6 DOF
    // 的情况。老式手工构造 StageResult3D 未填时 hasActiveElems=false，回退
    // 到自由度判据。
    std::vector<int> activeElems;
    bool hasActiveElems = false;
};

// 给未参与任何激活单元的节点补齐约束（否则这些节点自由度零刚度）。
// 分级顶推 opt-in：CE 引用的节点（如孤立索鞍节点 S）不补硬约束——它们靠 CE
// 罚刚度获得自由度，硬约束会让 CE 形同虚设（Σci·ui=0 而非 =b）。
// m.ces 为空时豁免集合为空，逻辑与改造前逐位一致。
inline void constrainDisconnected3D(Model3D& mc) {
    const DofMap3D dm = buildDofMap3D(mc);
    std::map<int, bool> connected;
    for (const auto& e : mc.elements) { connected[e.n1] = true; connected[e.n2] = true; }
    std::map<int, bool> ceRef;
    if (!mc.ces.empty())
        for (const auto& ce : mc.ces)
            for (const auto& t : ce.terms)
                ceRef[t.node] = true;
    for (const auto& [id, x] : mc.nodes) {
        (void)x;
        if (connected[id]) continue;
        if (ceRef.count(id)) continue;   // CE 引用节点靠罚刚度，不硬约束
        for (int k = 0; k < dm.count(id); ++k)
            mc.constraints.push_back({id, k + 1, 0.0});
    }
}

// 某阶段的有效约束：基础 constraints 移除本阶段 removedConstraints 后，
// 再追加本阶段 addedConstraints。zeroValues=true 用于成桥构型/影响线：
// 支座位置仍按最终阶段约束，但把阶段强制位移归零，避免在活载/模态基准里
// 重复施加施工阶段支座沉降。
inline std::vector<Constraint3D> stageConstraints3D(
        const Model3D& m, const Model3D::Stage3D& st, bool zeroValues = false) {
    std::vector<Constraint3D> out;
    out.reserve(m.constraints.size() + st.addedConstraints.size());
    for (const auto& c : m.constraints) {
        bool removed = false;
        for (const auto& rd : st.removedConstraints)
            if (c.node == rd.first && c.dof == rd.second) { removed = true; break; }
        if (!removed) out.push_back(c);
    }
    for (const auto& c : st.addedConstraints) {
        Constraint3D add = c;
        if (zeroValues) add.value = 0.0;
        out.push_back(add);
    }
    return out;
}

// 阶段分布荷载规范化为逐单元条目：输入可能用 e1..e2 区间（进程内调用），
// 其余逻辑按 e1==e2 单号处理（与 2D *STAGE_ELEMENT_LOAD 展开口径一致）。
inline std::vector<Model3D::ElemLoad3D> normalizedStageElemLoads3D(
        const Model3D::Stage3D& st) {
    std::vector<Model3D::ElemLoad3D> out;
    for (const auto& el : st.elemLoads) {
        const int lo = std::min(el.e1, el.e2);
        const int hi = std::max(el.e1, el.e2);
        for (int id = lo; id <= hi; ++id) {
            Model3D::ElemLoad3D one = el;
            one.e1 = one.e2 = id;
            out.push_back(one);
        }
    }
    return out;
}

// 阶段是否含任何温度作用（规范折线、均匀或逐单元线性/均匀温度）。
inline bool stageHasTemperature3D(const Model3D::Stage3D& st) {
    return !st.tempProfiles.empty() || st.hasUniformTemp || !st.elemTemps.empty();
}

// 阶段重力/自重状态（opt-in，3D 线性阶段）。
// g 自最后一次 *STAGE_GRAVITY 起生效并延续到后续阶段；autoWeighted 记录已
// 计过“密度+附加质量”自动自重的单元号，保证增量法下每个单元只计一次自重：
// 同一重力重复写、分阶段激活新单元、先钝化后再激活都不会重复计重。
// 显式 *STAGE_SELF_WEIGHT 则是本阶段增量规则，每次声明都叠加在指定单元上。
struct StageGravityState3D {
    Vec3 g = Vec3(0.0, 0.0, 0.0);
    std::set<int> autoWeighted;
};

// 推进一个阶段的阶段重力/自重，返回本阶段新增的按单元展开线荷载。
// 与顶层 *GRAVITY/*SELF_WEIGHT 同式：自动自重 w=(DENS*A+ADDMASS)*|g|，
// RHO 规则 w=value*|g|*A，MASS 规则 w=value*|g|，均沿 g 的单位方向。
inline std::vector<Model3D::GravityLoad3D> advanceStageGravity3D(
        const Model3D& m, const std::vector<char>& active,
        const Model3D::Stage3D& st, StageGravityState3D& state,
        const std::string& tag) {
    if (st.hasGravity) state.g = st.gravity;
    const double gmag = state.g.norm();
    for (const auto& sw : st.selfWeights) {
        if (sw.rule != "RHO" && sw.rule != "MASS")
            throw std::runtime_error(tag + " 的 *STAGE_SELF_WEIGHT 未知规则: " + sw.rule);
        if (!std::isfinite(sw.value))
            throw std::runtime_error(tag + " 的 *STAGE_SELF_WEIGHT VALUE 必须为有限数");
        if (!sw.all) {
            auto it = std::find_if(
                m.elements.begin(), m.elements.end(),
                [&](const Element3D& e) { return e.id == sw.elem; });
            if (it == m.elements.end())
                throw std::runtime_error(tag + " 的 *STAGE_SELF_WEIGHT 引用了不存在的单元 "
                                         + std::to_string(sw.elem));
            if (it->type != "BEAM" && it->type != "TRUSS" && it->type != "CABLE")
                throw std::runtime_error(
                    tag + " 的 *STAGE_SELF_WEIGHT 仅支持 BEAM/TRUSS/CABLE 单元；单元 "
                    + std::to_string(sw.elem) + " 是 " + it->type);
            const std::size_t idx = static_cast<std::size_t>(
                std::distance(m.elements.begin(), it));
            if (idx >= active.size() || !active[idx])
                throw std::runtime_error(
                    tag + " 的 *STAGE_SELF_WEIGHT 引用了本阶段未激活的单元 "
                    + std::to_string(sw.elem));
        }
    }
    if (!st.selfWeights.empty() && !(gmag > 0.0))
        throw std::runtime_error(
            tag + " 的 *STAGE_SELF_WEIGHT 需要本阶段或更早阶段给出非零 *STAGE_GRAVITY");
    if (!(gmag > 0.0)) return {};
    const Vec3 ghat = state.g / gmag;
    std::map<int, double> wOf;
    for (std::size_t i = 0; i < m.elements.size(); ++i) {
        if (i >= active.size() || !active[i]) continue;
        const Element3D& e = m.elements[i];
        if (isDiscrete3D(e)) continue;   // 离散单元不参与静力自重
        double w = 0.0;
        if (!state.autoWeighted.count(e.id)) {
            state.autoWeighted.insert(e.id);
            w += (e.dens * e.A + e.addmass) * gmag;
        }
        for (const auto& sw : st.selfWeights) {
            if (!sw.all && sw.elem != e.id) continue;
            if (sw.rule == "RHO") w += sw.value * gmag * e.A;
            else if (sw.rule == "MASS") w += sw.value * gmag;
        }
        if (w != 0.0) {
            if (e.type == "BEAM7")
                throw std::runtime_error(
                    tag + " 的阶段重力/自重暂不支持 BEAM7 单元 " + std::to_string(e.id)
                    + "；请改用 BEAM 或显式节点荷载");
            wOf[e.id] += w;
        }
    }
    std::vector<Model3D::GravityLoad3D> out;
    out.reserve(wOf.size());
    for (const auto& [eid, w] : wOf) {
        Model3D::GravityLoad3D gl;
        gl.elem = eid;
        gl.dir = ghat;
        gl.q = w;
        out.push_back(gl);
    }
    return out;
}

// 逐阶段求解（增量法）。
//
// 语义（这条决定了下面所有事）：**每个阶段解的是"本阶段荷载在当前构型上的
// 增量"**，不是"累计荷载"——`mc.loads = st.loads` 而不是累计。这是本文件
// 一贯的约定，compute3DFinalStageBeamForces 正是按"成桥态 = Σ 各阶段增量"
// 来累加的。谁把 mc.loads 改成累计，那边的求和就立刻双重计数。
//
// 索张拉在这里实现，原因是线性求解器把 CABLE 当桁架（assembleStiffness3D →
// truss3DStiffness），**根本不读 e.L0**：只改 L0 对结果毫无影响。所以"目标
// 索力"必须翻译成一对**初应变等效节点荷载**（把两端沿索向拉近 P），才能真正
// 进入方程。而 P 的增量才是本阶段该加的量：前面阶段已经张拉过的索，若每阶段
// 都把全量 P 再加一遍，就等于反复张拉。
inline Eigen::VectorXd beam3DLocalEndForces(const Model3D& m, const DofMap3D& dm,
                                            const Element3D& e,
                                            const std::vector<double>& U);

// STAGEEVOL=1（3D，opt-in）：已张拉阶段束的龄期演化状态。线性与非线性
// 阶段求解共用同一记录；仅由 stagePrestressAgeEvolution3D() 启用。
struct EvolvedStagePrestress3D {
    Model3D::Prestress3D ps;
    PrestressLossInput lossInput;
    double ratio = 0.0;
    double tensionTime = 0.0;
    int tensionStage = 0;
    PrestressLossResult currentDetail;
    bool active = true;
};

// 预检所有阶段束引用的损失表：任一 STAGEEVOL=1 即开启三维龄期演化，并要求
// FINAL=1、C2D=1、C_SKIP=0。表引用缺失留给 resolvePrestressLosses3D 报错。
inline bool stagePrestressAgeEvolution3D(const Model3D& m) {
    bool used = false;
    for (const auto& st : m.stages) {
        for (const auto& ps : st.prestresses) {
            if (ps.lossRef <= 0) continue;
            const auto it = m.prestressLosses.find(ps.lossRef);
            if (it == m.prestressLosses.end()) continue;
            const PrestressLossInput& li = it->second;
            if (li.stageEvolve == 0) continue;
            if (li.finalEffective == 0 || li.c2d == 0)
                throw std::runtime_error("STAGEEVOL=1 需要 FINAL=1 且 C2D=1");
            if (li.cSkip != 0)
                throw std::runtime_error("STAGEEVOL=1 不能与 C_SKIP=1 同时启用");
            used = true;
        }
    }
    return used;
}

// 逐节点竖向偏心 PROFILE 的等效节点荷载（线性/非线性阶段共用）。
//
// 线形语义：ELEM 严格按首尾连续的链顺序给出，PROFILE 的第 k 个值对应链第
// k 个梁节点的竖向偏心（m，形心上方为正）。多单元链从首列出单元的自由端出发；
// 单单元从 n1 到 n2（与单元自身方向一致）。每个相邻节点间的筋段按直线处理，
// 端点力 Pe·u 与对梁节点的力矩 r×Pe·u 叠加；因此：
//   * 常量 PROFILE=[e,e,...] 与旧 E= 的两端轴压+端弯矩完全一致；
//   * 任意变高/折线（含抛物线采样）可表达，且不要求单元链共线；
//   * 同一函数同时供线性增量求解与非线性全量平衡使用，符号口径一致。
inline std::vector<std::tuple<int, int, double>> prestressProfileEquivalentLoads3D(
        const Model3D& m, const std::vector<Element3D>& active,
        const Model3D::Prestress3D& ps, double Pe, const std::string& ptag) {
    if (ps.profile.empty())
        throw std::runtime_error(ptag + " 没有 PROFILE");
    if (ps.e != 0.0 || ps.s != 0.0)
        throw std::runtime_error(ptag + " 的 PROFILE 与 E/S 互斥");
    if (ps.elems.empty())
        throw std::runtime_error(ptag + " 没有 ELEM 列表");
    if (ps.profile.size() != ps.elems.size() + 1)
        throw std::runtime_error(
            ptag + " 的 PROFILE 点数必须等于 ELEM 链节点数（单元数+1）");
    for (double v : ps.profile)
        if (!std::isfinite(v))
            throw std::runtime_error(ptag + " 的 PROFILE 含非有限偏心距");
    // 不允许重复单元；否则链长度/节点映射没有唯一含义。
    std::set<int> seenElem;
    for (int eid : ps.elems)
        if (!seenElem.insert(eid).second)
            throw std::runtime_error(ptag + " 的 ELEM 有重复单元 " + std::to_string(eid));
    auto elemIn = [&](int id) -> const Element3D* {
        for (const auto& e : active) if (e.id == id) return &e;
        return nullptr;
    };
    std::vector<const Element3D*> edges;
    edges.reserve(ps.elems.size());
    for (int eid : ps.elems) {
        const Element3D* e = elemIn(eid);
        if (!e)
            throw std::runtime_error(ptag + " 引用了本阶段未激活的单元 "
                                     + std::to_string(eid));
        if (e->type != "BEAM" && e->type != "BEAM7")
            throw std::runtime_error(ptag + " 只能施加到梁单元（单元 "
                                     + std::to_string(eid) + " 不是梁）");
        if (e->n1 == e->n2)
            throw std::runtime_error(ptag + " 的单元 " + std::to_string(eid)
                                     + " 两端节点相同，无法形成 PROFILE 链");
        edges.push_back(e);
    }
    // ELEM 必须按链序给出；用前两条单元固定首端朝向，再逐条向后走。
    int a = edges[0]->n1, b = edges[0]->n2;
    if (edges.size() >= 2) {
        const Element3D* e1 = edges[1];
        const bool e1_at_b = (e1->n1 == b || e1->n2 == b);
        const bool e1_at_a = (e1->n1 == a || e1->n2 == a);
        if (!e1_at_b && e1_at_a) std::swap(a, b);
        else if (!e1_at_b && !e1_at_a)
            throw std::runtime_error(
                ptag + " 的 ELEM 必须按连续链顺序给出（PROFILE 逐节点对应）");
    }
    std::vector<int> chain{a, b};
    std::set<int> usedNodes{a, b};
    for (std::size_t i = 1; i < edges.size(); ++i) {
        const Element3D* e = edges[i];
        const int prev = chain.back();
        int next = 0;
        if (e->n1 == prev) next = e->n2;
        else if (e->n2 == prev) next = e->n1;
        else
            throw std::runtime_error(
                ptag + " 的 ELEM 必须按连续链顺序给出（PROFILE 逐节点对应）");
        if (!usedNodes.insert(next).second)
            throw std::runtime_error(ptag + " 的 ELEM 链出现重复节点或闭环");
        chain.push_back(next);
    }
    auto nodeAt = [&](int id) -> const Vec3& {
        auto it = m.nodes.find(id);
        if (it == m.nodes.end())
            throw std::runtime_error(ptag + " 引用了不存在的节点 " + std::to_string(id));
        return it->second;
    };
    std::map<int, std::array<double, 6>> acc;
    auto addAt = [&](int node, const Vec3& f, const Vec3& mom) {
        auto it = acc.find(node);
        if (it == acc.end())
            it = acc.emplace(node, std::array<double, 6>{}).first;
        it->second[0] += f.x(); it->second[1] += f.y(); it->second[2] += f.z();
        it->second[3] += mom.x(); it->second[4] += mom.y(); it->second[5] += mom.z();
    };
    for (std::size_t k = 0; k < edges.size(); ++k) {
        const Vec3 bp = nodeAt(chain[k]);
        const Vec3 bq = nodeAt(chain[k + 1]);
        const Vec3 pt(bp.x(), bp.y(), bp.z() + ps.profile[k]);
        const Vec3 qt(bq.x(), bq.y(), bq.z() + ps.profile[k + 1]);
        const Vec3 d = qt - pt;
        const double len = d.norm();
        if (len <= 1e-12)
            throw std::runtime_error(ptag + " 的 PROFILE 相邻节点重合或筋段长度为零");
        const Vec3 u = d / len;
        const Vec3 f = u * Pe;
        const Vec3 r0(0.0, 0.0, ps.profile[k]);
        const Vec3 r1(0.0, 0.0, ps.profile[k + 1]);
        addAt(chain[k], f, r0.cross(f));
        addAt(chain[k + 1], -f, r1.cross(-f));
    }
    std::vector<std::tuple<int, int, double>> out;
    for (const auto& [node, vals] : acc) {
        for (int dof = 0; dof < 6; ++dof) {
            if (std::abs(vals[static_cast<std::size_t>(dof)]) > 1e-18)
                out.push_back({node, dof + 1, vals[static_cast<std::size_t>(dof)]});
        }
    }
    return out;
}

// 无 *STAGE 的非阶段静力模型：由静态装配 solveModel3D 求解顶层 *CLOAD /
// *ELEMENT_LOAD / *GRAVITY / *SELF_WEIGHT / 温度 / κ0 等，再包装成单阶段结果，
// 使 example_3d_grillage 及 BridgeStudio 的 3D 主输出链不再静默输出 0。
inline std::vector<StageResult3D> solveModel3DStaticAsStages3D(
    const Model3D& m, SolverType type = SolverType::SimplicialLDLT) {
    const std::vector<double> U = solveModel3D(m, type);
    StageResult3D sr;
    sr.stage = 1;
    sr.staticFallback = true;
    sr.dm = buildDofMap3D(m);
    sr.U = U;
    sr.tempProfiles = m.tempProfiles;
    sr.uniformTemp = m.uniformTemp;
    sr.elemTemps = m.elemTemps;
    sr.elemLoads = m.elemLoads;
    sr.hasActiveElems = true;
    for (const auto& e : m.elements) sr.activeElems.push_back(e.id);
    std::sort(sr.activeElems.begin(), sr.activeElems.end());
    return {sr};
}

inline std::vector<StageResult3D> solveModel3DStages(
    const Model3D& m,
    int tensionRounds = 6,
    double tensionTol = 1e-4,
    SolverType type = SolverType::SimplicialLDLT) {
    validateBeamReleases3D(m);
    if (m.stages.empty()) return solveModel3DStaticAsStages3D(m, type);
    // COUPLE=1 是全模型 opt-in：若没有任何阶段定义 AP/EP 束，显式拒绝
    // （避免静默开启一个没有组合贡献的分支）；放张阶段允许无活跃组合束，
    // 此时自然回退为纯混凝土刚度。
    if (std::any_of(m.stages.begin(), m.stages.end(),
            [](const Model3D::Stage3D& s) { return s.couple; })
        && !std::any_of(m.stages.begin(), m.stages.end(),
            [](const Model3D::Stage3D& s) {
                return std::any_of(s.prestresses.begin(), s.prestresses.end(),
                    [](const Model3D::Prestress3D& p) {
                        return p.Ap > 0.0 && p.Ep > 0.0;
                    });
            }))
        throw std::runtime_error(
            "三维 *STAGE COUPLE=1 需要模型至少一根带 AP/EP 的 PRESTRESS 束");
    // B-6d：BOND=1 必须配合 COUPLE=1，参数须显式给出并满足 0<BONDL, 0<BONDS0<BONDSU。
    for (const auto& s : m.stages) {
        if (!s.bond) continue;
        if (!s.couple)
            throw std::runtime_error(
                "三维 *STAGE " + std::to_string(s.id) + " BOND=1 必须配合 COUPLE=1");
        if (!(s.bondL > 0.0) || !(s.bondS0 > 0.0) || !(s.bondSu > s.bondS0)
                || !std::isfinite(s.bondL) || !std::isfinite(s.bondS0)
                || !std::isfinite(s.bondSu))
            throw std::runtime_error(
                "三维 *STAGE " + std::to_string(s.id)
                + " BOND=1 需要 BONDL>0 且 0<BONDS0<BONDSU（均为有限数）");
    }
    // B-6c：EY=/EYPROFILE= 仅定义水平向组合截面协同刚度通道（COUPLE=1），
    // 等效荷载通道不含水平偏心；无 COUPLE=1 时显式拒绝而不静默忽略。
    for (const auto& s : m.stages) {
        for (const auto& p : s.prestresses) {
            if (!p.eyGiven) continue;
            if (!s.couple || !(p.Ap > 0.0 && p.Ep > 0.0))
                throw std::runtime_error(
                    "三维 *STAGE PRESTRESS 的 EY=/EYPROFILE= 需要同阶段 "
                    "COUPLE=1 且给出 AP=/EP=");
        }
    }
    if (m.cableTensionOnly)
        throw std::runtime_error(
            "*CABLE_TENSION_ONLY 只适用于无阶段静力线性模型；"
            "施工阶段张拉/成桥态请走 cable_stayed 共转列式内核（含只受拉+垂度）");
    if (!m.tempProfiles.empty())
        throw std::runtime_error(
            "三维阶段求解不支持顶层 *TEMP_PROFILE；请用 *STAGE_TEMP_PROFILE 按阶段施加");
    std::vector<char> active(m.elements.size(), 0);
    std::vector<StageResult3D> out;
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

    // 累积位移按**节点**存：各阶段的自由度编号不同（见 StageResult3D::dm），
    // 但"节点 n 沿 x 的位移"这个物理量跨阶段连续。索的弦长必须用累积变形后
    // 的位置——否则逐阶段调索会把前几阶段的伸长量当成本阶段新产生的，越调越大。
    //
    // 7 个分量而不是 6：BEAM7 节点的自由度数是 7（第 7 个是翘曲率 φ）。
    // 用 array<double,6> 时提交循环按 `dm.count(id)` 写到下标 6，越界写坏
    // std::map 节点（堆）——症状是 BEAM7 + 任何带 `ACTIVE=` 列表的阶段求解
    // 直接堆损坏 `0xC0000374`，且崩在求解之后、不带任何错误信息。
    std::map<int, std::array<double, 7>> uTotal;
    // 各索的状态，跨阶段继承：
    //   Tcur     当前（上阶段末）索力。张拉增量 ΔP = N目标 − Tcur 必须建立在
    //            这个状态上，不能每次从"参考几何 + L0"重算（理由见下面张拉段）。
    //   L0state  当前无应力索长。
    //   Tdes     最近一次明确给定的目标索力（写输出算漂移用）。
    std::map<int, double> Tcur, L0state, Tdes;
    // 已积累的截面应力合力（局部 12 分量），不是 K·u。
    // 用 std::array：Eigen 定长矩阵的默认构造不填零，map::operator[]
    // 会把未初始化内存加进下一阶段的等效荷载。
    std::map<int, std::array<double, 12>> creepForce;
    // 收缩等效荷载只在单元第一次激活时进增量方程，后面的阶段不再加 ε·L。
    std::set<int> shrinkageDone;
    // JTG 3362 龄期收缩增量：记录构件首次激活龄期与已累计施加的收缩应变。
    std::map<int, double> shrinkBirth;
    std::map<int, double> shrinkApplied;
    double prevStageTime = 0.0;
    const bool codeCreepModel = m.creepRh > 0.0 && m.creepFcm > 0.0
        && (m.creepH > 0.0 || std::any_of(m.elements.begin(), m.elements.end(),
            [](const Element3D& el) { return el.hTheory > 0.0; }));
    const bool ageCreepModel = m.creepPhi0 > 0.0 || codeCreepModel;
    // 3D 阶段卸荷（opt-in）：线性增量法下，卸除此前累计节点荷载等价于在本阶段
    // 叠加 "被卸除累计值的相反数"。没有任何阶段写 *STAGE_UNLOAD 时不进入该
    // 分支，mc.loads 仍是 st.loads 原样拷贝，既有模型逐位不变。
    const bool hasStageUnloads = std::any_of(
        m.stages.begin(), m.stages.end(),
        [](const Model3D::Stage3D& s) { return !s.unloadNodeDofs.empty(); });
    std::map<std::pair<int, int>, double> cumStageLoads;
    // 3D 阶段单元分布荷载（opt-in）：按单元累计/反号卸载，与节点荷载同理。
    const bool hasStageElemLoads = std::any_of(
        m.stages.begin(), m.stages.end(),
        [](const Model3D::Stage3D& s) {
            return !s.elemLoads.empty() || !s.unloadElems.empty();
        });
    std::map<int, std::vector<Model3D::ElemLoad3D>> cumStageElemLoads;
    // 3D 阶段重力/自重（opt-in）：按阶段推进重力场与自动计重集合；
    // 默认无该段时 hasStageGravity=false，既有路径逐位不变。
    const bool hasStageGravity = std::any_of(
        m.stages.begin(), m.stages.end(),
        [](const Model3D::Stage3D& s) {
            return s.hasGravity || !s.selfWeights.empty();
        });
    StageGravityState3D gravityState;
    // B-6e 累计裂缝历史（opt-in *STAGE CRACKHIST=1）：受拉开裂不可逆（施工
    // 阶段时间尺度上不愈合），按单元累计各 BOND=1 阶段收敛后的即时 ρcr
    // 包络。CRACKHIST=1 的阶段消费该包络计算滑移 s 与 η；默认（无
    // CRACKHIST）链路与 B-6d 完全一致，既有算例逐位不变。循环荷载退化
    // （疲劳 S-N）无输入数据源，不在列。
    std::map<int, double> rhoCrHist;

    for (const auto& st : m.stages) {
        if (m.k0CreepCouple && st.time > 0.0 && st.time < prevStageTime)
            throw std::runtime_error("三维 *STAGE " + std::to_string(st.id)
                + " 的 TIME= 小于上一阶段，κ0 徐变耦合要求龄期单调不减");
        if (ageCreepModel && st.time > 0.0 && prevStageTime > 0.0
            && st.time < prevStageTime - 1e-12)
            throw std::runtime_error("三维 *STAGE " + std::to_string(st.id)
                + " 的 TIME= 小于上一阶段，徐变/收缩龄期曲线要求龄期单调不减");
        for (int id : st.activate) {
            bool found = false;
            for (std::size_t i = 0; i < m.elements.size(); ++i)
                if (m.elements[i].id == id) { active[i] = 1; found = true; break; }
            if (!found) throw std::runtime_error("三维阶段激活了不存在单元");
        }
        for (int id : st.deactivate) {
            bool found = false;
            for (std::size_t i = 0; i < m.elements.size(); ++i)
                if (m.elements[i].id == id) { active[i] = 0; found = true; break; }
            if (!found) throw std::runtime_error("三维阶段钝化了不存在单元");
        }
        for (std::size_t i = 0; i < m.elements.size(); ++i)
            if (active[i] && !shrinkBirth.count(m.elements[i].id))
                shrinkBirth[m.elements[i].id] = st.time > 0.0 ? st.time : m.creepT0;
        std::vector<Model3D::GravityLoad3D> stageDeltaGravity;
        if (hasStageGravity)
            stageDeltaGravity = advanceStageGravity3D(
                m, active, st, gravityState, "三维 *STAGE " + std::to_string(st.id));
        // 阶段均匀/逐单元温度增量（*STAGE_TEMPERATURE / *STAGE_ELEMENT_TEMPERATURE）。
        // 与 *STAGE_TEMP_PROFILE 同口径：仅本阶段增量，作用于本阶段已激活单元。
        const double stageUniformTemp = st.hasUniformTemp ? st.uniformTemp : 0.0;
        if (!std::isfinite(stageUniformTemp))
            throw std::runtime_error("三维 *STAGE_TEMPERATURE 的 DT 必须为有限数");
        std::vector<Model3D::ElemTemp3D> stageElemTemps;
        if (!st.elemTemps.empty()) {
            for (const auto& rawEt : st.elemTemps) {
                auto it = std::find_if(
                    m.elements.begin(), m.elements.end(),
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
                Model3D::ElemTemp3D et = rawEt;
                et.kind = upperAscii3(et.kind);
                if (et.kind != "UNIFORM" && et.kind != "GRADIENT")
                    throw std::runtime_error(
                        "三维 *STAGE_ELEMENT_TEMPERATURE 未知 KIND: " + et.kind
                        + "（仅 UNIFORM/GRADIENT）");
                if (!std::isfinite(et.dT))
                    throw std::runtime_error(
                        "三维 *STAGE_ELEMENT_TEMPERATURE 的 DT 必须为有限数");
                if (it->type != "BEAM" && it->type != "TRUSS" && it->type != "CABLE")
                    throw std::runtime_error(
                        "三维 *STAGE_ELEMENT_TEMPERATURE 仅支持 BEAM/TRUSS/CABLE；单元 "
                        + std::to_string(et.elem) + " 是 " + it->type);
                if (et.kind == "GRADIENT" && it->type != "BEAM")
                    throw std::runtime_error(
                        "三维 *STAGE_ELEMENT_TEMPERATURE 的 GRADIENT 只支持 BEAM 单元；单元 "
                        + std::to_string(et.elem) + " 是 " + it->type);
                stageElemTemps.push_back(et);
            }
        }
        if (stageUniformTemp != 0.0) {
            for (std::size_t i = 0; i < m.elements.size(); ++i) {
                if (i >= active.size() || !active[i]) continue;
                if (m.elements[i].type == "BEAM7" && m.elements[i].alpha != 0.0)
                    throw std::runtime_error(
                        "三维 *STAGE_TEMPERATURE 暂不支持 BEAM7 单元 "
                        + std::to_string(m.elements[i].id));
            }
        }
        Model3D mc;
        mc.nodes = m.nodes;
        mc.constraints = stageConstraints3D(m, st, false);
        std::vector<std::tuple<int, int, double>> stageDeltaLoads = st.loads;
        if (hasStageUnloads) {
            for (const auto& [un, ud] : st.unloadNodeDofs) {
                const auto it = cumStageLoads.find({un, ud});
                if (it != cumStageLoads.end()) {
                    if (it->second != 0.0)
                        stageDeltaLoads.emplace_back(un, ud, -it->second);
                    cumStageLoads.erase(it);
                }
            }
            for (const auto& [node, dof, val] : st.loads)
                cumStageLoads[{node, dof}] += val;
        }
        mc.loads = stageDeltaLoads;
        std::vector<Model3D::ElemLoad3D> stageDeltaElemLoads;
        if (hasStageElemLoads) {
            const auto stageElems = normalizedStageElemLoads3D(st);
            auto activeOf = [&](int eid) {
                for (std::size_t i = 0; i < m.elements.size(); ++i)
                    if (m.elements[i].id == eid) return active[i] != 0;
                return false;
            };
            for (const auto& el : stageElems) {
                if (!activeOf(el.e1))
                    throw std::runtime_error(
                        "三维 *STAGE_ELEMENT_LOAD 引用了本阶段未激活的单元 "
                        + std::to_string(el.e1));
            }
            for (int eid : st.unloadElems) {
                if (!activeOf(eid))
                    throw std::runtime_error(
                        "三维 *STAGE_UNLOAD ELEM= 引用了本阶段未激活的单元 "
                        + std::to_string(eid));
                const auto it = cumStageElemLoads.find(eid);
                if (it == cumStageElemLoads.end()) continue;
                for (const auto& el : it->second) {
                    Model3D::ElemLoad3D neg = el;
                    neg.q1 = -el.q1;
                    neg.q2 = -el.q2;
                    stageDeltaElemLoads.push_back(neg);
                }
                cumStageElemLoads.erase(it);
            }
            for (const auto& el : stageElems) {
                stageDeltaElemLoads.push_back(el);
                cumStageElemLoads[el.e1].push_back(el);
            }
        } else {
            stageDeltaElemLoads = normalizedStageElemLoads3D(st);
        }
        mc.elemLoads = stageDeltaElemLoads;
        mc.gravityLoads = stageDeltaGravity;
        mc.uniformTemp = stageUniformTemp;
        mc.elemTemps = stageElemTemps;
        mc.creepPhi = m.creepPhi; mc.creepChi = m.creepChi; mc.shrinkageEcs = 0.0;
        mc.creepPhi0 = m.creepPhi0; mc.creepT0 = m.creepT0;
        mc.creepBetaH = m.creepBetaH; mc.creepPower = m.creepPower;
        mc.creepRh = m.creepRh; mc.creepH = m.creepH; mc.creepFcm = m.creepFcm;
        mc.shrinkageTs = m.shrinkageTs;
        mc.k0CreepCouple = m.k0CreepCouple; mc.k0CreepT = m.k0CreepT;
        mc.stageTime = st.time; mc.creepPrevTime = prevStageTime;
        mc.tempSectionWidths = m.tempSectionWidths;
        // ---- 分级顶推 opt-in ----
        // 线性 stage 解的是本阶段增量（mc.loads = st.loads），故 CE constant
        // 直接写本阶段新增量 δ_i。m.ces 为空时覆盖循环不执行，逐位不变。
        mc.ces = m.ces;
        mc.cePenalty = m.cePenalty;
        for (const auto& [cid, b] : st.ceConstants) {
            bool found = false;
            for (auto& ce : mc.ces)
                if (ce.id == cid) { ce.constant = b; found = true; break; }
            if (!found)
                throw std::runtime_error("三维 *STAGE " + std::to_string(st.id)
                    + " 的 CE= 引用了不存在的 CE " + std::to_string(cid));
        }
        for (std::size_t i = 0; i < m.elements.size(); ++i) {
            if (!active[i]) continue;
            Element3D e = m.elements[i];
            if (m.shrinkageEcs != 0.0 && !shrinkageDone.count(e.id)) {
                e.ecs = m.shrinkageEcs;
                shrinkageDone.insert(e.id);
            } else if (m.shrinkageEcs == 0.0 && e.type == "BEAM"
                       && st.time > 0.0 && m.creepRh > 0.0 && m.creepFcm > 0.0) {
                const double h = m.creepH > 0.0 ? m.creepH : e.hTheory;
                if (h > 0.0) {
                    const double birth = shrinkBirth.count(e.id)
                                             ? shrinkBirth[e.id] : m.creepT0;
                    const double ts = m.shrinkageTs > 0.0
                                          ? m.shrinkageTs : m.creepT0;
                    const double epsNow = jtg3362ShrinkageStrain(
                        st.time, birth, ts, m.creepRh, h, m.creepFcm);
                    const auto itPrev = shrinkApplied.find(e.id);
                    const double epsPrev = itPrev != shrinkApplied.end()
                                               ? itPrev->second : 0.0;
                    const double deps = epsNow - epsPrev;
                    if (deps != 0.0) e.ecs += deps;
                    shrinkApplied[e.id] = epsNow;
                }
            }
            mc.elements.push_back(e);
        }
        // 温度梯度与非线性阶段同口径：ALL/显式选择器只固化到本阶段已激活的
        // BEAM；成桥态累加时 ms.tempProfiles 使用这份解析结果，不能把温度
        // 固端力误算到尚未激活或已钝化的梁上。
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
                    keep.elems.clear();
                    for (int id : tp.elems)
                        if (std::find(activeBeams.begin(), activeBeams.end(), id)
                            != activeBeams.end())
                            keep.elems.push_back(id);
                }
                if (!keep.elems.empty())
                    mc.tempProfiles.push_back(std::move(keep));
            }
        }
        constrainDisconnected3D(mc);
        const DofMap3D dm = buildDofMap3D(mc);

        // ---- 索的几何工具 ----
        auto elemIn = [&mc](int id) -> const Element3D* {
            for (const auto& e : mc.elements) if (e.id == id) return &e;
            return nullptr;
        };
        auto horiz = [&m](const Element3D& e) {
            const Vec3 d = m.nodes.at(e.n2) - m.nodes.at(e.n1);
            return std::sqrt(d.x() * d.x() + d.y() * d.y());
        };
        // 弦长 = 参考几何 + 已累积位移（+ 本阶段增量，若给了）。
        auto chordOf = [&m](const Element3D& e,
                            const std::map<int, std::array<double, 7>>& u0,
                            const std::vector<double>* dU,
                            const DofMap3D* dmap) {
            Vec3 a = m.nodes.at(e.n1), b = m.nodes.at(e.n2);
            const auto it1 = u0.find(e.n1), it2 = u0.find(e.n2);
            for (int k = 0; k < 3; ++k) {
                if (it1 != u0.end()) a[k] += it1->second[k];
                if (it2 != u0.end()) b[k] += it2->second[k];
                if (dU && dmap) {
                    const int d1 = dmap->safeDof(e.n1, k);
                    const int d2 = dmap->safeDof(e.n2, k);
                    if (d1 >= 0 && d1 < static_cast<int>(dU->size())) a[k] += (*dU)[d1];
                    if (d2 >= 0 && d2 < static_cast<int>(dU->size())) b[k] += (*dU)[d2];
                }
            }
            return (b - a).norm();
        };

        const std::string stag = "*STAGE " + std::to_string(st.id);
        // 本阶段各索要动的力：单元 → 本阶段末的**目标索力增量基准**。
        // tune 标记"需要迭代命中目标"的索（TENSION=）；L0= 是直接给索长，
        // 索力是结果而不是目标，故不进 tune。
        std::map<int, double> Ngoal;
        std::map<int, bool> tune;
        std::map<int, double> tgt;      // 本阶段显式给定的目标索力（写输出用）

        for (const auto& e : mc.elements) {
            if (e.type != "CABLE") continue;
            if (!Tcur.count(e.id)) Tcur[e.id] = 0.0;
            if (!L0state.count(e.id))
                L0state[e.id] = (e.L0 > 0.0
                                     ? e.L0
                                     : (m.nodes.at(e.n2) - m.nodes.at(e.n1)).norm());
        }

        // 显式下料长度：直接换 L0，索力按新索长在"当前弦长"上取值。
        for (const auto& [eid, val] : st.unstrained) {
            const Element3D* e = elemIn(eid);
            if (!e)
                throw std::runtime_error(stag + " 的 L0= 指向单元 " + std::to_string(eid)
                                         + "，该单元在本阶段未激活");
            if (e->type != "CABLE")
                throw std::runtime_error(stag + " 的 L0= 指向单元 " + std::to_string(eid)
                                         + "，它不是 CABLE");
            if (val <= 0.0)
                throw std::runtime_error(stag + " 的 L0= 必须为正（单元 "
                                         + std::to_string(eid) + "）");
            L0state[eid] = val;
            Ngoal[eid] = cableTensionFromChord(chordOf(*e, uTotal, nullptr, nullptr),
                                               val, e->E * e->A, e->w, horiz(*e));
        }

        // 目标索力：本阶段末必须正好是这个力，阶段内迭代。
        for (const auto& [eid, val] : st.tensions) {
            const Element3D* e = elemIn(eid);
            if (!e)
                throw std::runtime_error(stag + " 的 TENSION= 指向单元 " + std::to_string(eid)
                                         + "，该单元在本阶段未激活");
            if (e->type != "CABLE")
                throw std::runtime_error(stag + " 的 TENSION= 指向单元 " + std::to_string(eid)
                                         + "，它不是 CABLE（索力只对索单元有意义）");
            if (val <= 0.0)
                throw std::runtime_error(stag + " 的 TENSION= 必须为正（单元 "
                                         + std::to_string(eid)
                                         + "）；要放张请改用 L0= 给无应力索长");
            if (st.unstrained.end() != std::find_if(
                    st.unstrained.begin(), st.unstrained.end(),
                    [eid](const std::pair<int, double>& p) { return p.first == eid; }))
                throw std::runtime_error(stag + " 对单元 " + std::to_string(eid)
                                         + " 同时给了 TENSION= 与 L0=："
                                           "前者要迭代索长、后者直接给索长，语义冲突");
            Ngoal[eid] = val;
            tune[eid] = true;
            tgt[eid] = val;
            Tdes[eid] = val;      // 设计目标跨阶段继承，末阶段的漂移要能看出来
        }

        // ---- 预应力等效荷载：校验一次、预计算，循环内只做叠加 ----
        //
        // 为什么等效荷载而不是力筋单元：本内核没有 RIGID_PIN 刚臂，直线束的
        // 全部效应就是"两端一对轴压 + 两端一对偏心弯矩"；曲线束（s≠0）再叠加
        // 跨内反向均布力。轴向方向取**首尾节点连线**的单位向量。
        //
        // 曲线筋（抛物线，矢高 s 定义在首尾弦中点）的跨内等效荷载分两项，
        // 缺一不可、且必须同时施加才能静力自平衡（竖向合力 = 0）：
        //   1. 锚固端切线竖向力 4Pe·s/L：两端**同向**（s>0 即跨中筋更高时向上）；
        //   2. 竖向均布 q = −8Pe·s/L²：节点化到链上每个节点（首尾各半跨、
        //      中间节点全跨）。
        // 单单元特例下首尾两项恰好抵消；多单元时首尾节点净竖向力 ≠ 0，不能
        // 图省事只给中间节点——那会漏掉锚固竖向力、竖向合力不为 0，凭空多出
        // 支座反力。均布荷载节点化的精度依赖单元细分：单元内弯矩仍线性，跨内
        // 越细越接近抛物线的二次弯矩。
        //
        // 曲线筋要求链**共线**（抛物线定义在首尾弦上，折线束的线形无定义），
        // 不共线直接报错；直线筋（s=0）保持旧行为：按首尾连线近似轴向。
        // 弯矩向量 = Pe·e·(ẑ × c)，ẑ=(0,0,1) 为竖向。
        struct PsEquiv {
            int ni = 0, nj = 0;
            double fx = 0, fy = 0, fz = 0;   // Pe·c（i 端 +，j 端 −）
            double mx = 0, my = 0, mz = 0;   // 偏心弯矩（i 端 +，j 端 −）
            double tz = 0.0;                 // 锚固切线竖向力（i、j 端都 +tz）
            std::vector<std::pair<int, double>> distFz;  // 均布竖向荷载节点化
            std::vector<std::tuple<int, int, double>> extraLoads; // PROFILE 逐节点荷载
        };
        auto buildPsEquiv = [&](const Model3D::Prestress3D& ps, double Pe,
                                const std::string& ptag) -> PsEquiv {
            if (ps.elems.empty())
                throw std::runtime_error(ptag + " 没有 ELEM 列表");
            if (!ps.profile.empty()) {
                PsEquiv q;
                q.extraLoads = prestressProfileEquivalentLoads3D(
                    m, mc.elements, ps, Pe, ptag);
                return q;
            }
            // 链校验：都是 BEAM/BEAM7、都在本阶段激活、首尾相接成一条开链。
            std::map<int, int> deg;
            for (int eid : ps.elems) {
                const Element3D* e = elemIn(eid);
                if (!e)
                    throw std::runtime_error(ptag + " 引用了本阶段未激活的单元 "
                                             + std::to_string(eid));
                if (e->type != "BEAM" && e->type != "BEAM7")
                    throw std::runtime_error(ptag + " 只能施加到梁单元（单元 "
                                             + std::to_string(eid) + " 不是梁）");
                deg[e->n1]++; deg[e->n2]++;
            }
            int head = 0, tail = 0;
            for (const auto& [nd, c] : deg)
                if (c == 1) { if (head == 0) head = nd; else tail = nd; }
            if (head == 0 || tail == 0 || deg.size() != ps.elems.size() + 1)
                throw std::runtime_error(ptag + " 的单元不构成一条首尾相接的开链");
            const Vec3 dv = m.nodes.at(tail) - m.nodes.at(head);
            const double L = dv.norm();
            if (L <= 1e-12)
                throw std::runtime_error(ptag + " 的锚固端节点重合");
            const double ax = dv.x() / L, ay = dv.y() / L, az = dv.z() / L;
            PsEquiv q;
            q.ni = head; q.nj = tail;
            q.fx = Pe * ax; q.fy = Pe * ay; q.fz = Pe * az;
            // ẑ × c = (0,0,1)×(ax,ay,az) = (−ay, ax, 0)；M = Pe·e·(ẑ × c)
            q.mx = Pe * ps.e * (-ay);
            q.my = Pe * ps.e * ( ax);
            q.mz = 0.0;
            if (ps.s != 0.0) {
                // ---- 曲线筋：先沿链排序节点，再做共线校验 + 均布节点化 ----
                std::map<int, std::vector<int>> adj;
                for (int eid : ps.elems) {
                    const Element3D* e = elemIn(eid);
                    adj[e->n1].push_back(e->n2);
                    adj[e->n2].push_back(e->n1);
                }
                std::vector<int> chain;
                chain.push_back(head);
                int cur = head, prev = -1;
                while (cur != tail) {
                    int nxt = -1;
                    for (int nb : adj[cur]) if (nb != prev) { nxt = nb; break; }
                    if (nxt < 0)
                        throw std::runtime_error(ptag + " 的单元链不连通");
                    chain.push_back(nxt);
                    prev = cur; cur = nxt;
                }
                auto dist = [&](int a, int b) {
                    return (m.nodes.at(b) - m.nodes.at(a)).norm();
                };
                // 共线校验：每个中间节点到首尾弦的垂距 < 1e-6·L。
                for (int nd : chain) {
                    if (nd == head || nd == tail) continue;
                    const Vec3 w = m.nodes.at(nd) - m.nodes.at(head);
                    const double cx = w.y() * dv.z() - w.z() * dv.y();
                    const double cy = w.z() * dv.x() - w.x() * dv.z();
                    const double cz = w.x() * dv.y() - w.y() * dv.x();
                    const double perp = std::sqrt(cx * cx + cy * cy + cz * cz) / L;
                    if (perp > 1e-6 * L)
                        throw std::runtime_error(
                            ptag + " 是曲线筋（S≠0），单元必须共线；节点 "
                            + std::to_string(nd) + " 偏离锚固连线 "
                            + std::to_string(perp) + " m");
                }
                // 锚固端切线竖向力（两端同向，s>0 时向上 +z）
                q.tz = 4.0 * Pe * ps.s / L;
                // 均布 q = −8Pe·s/L²，节点化：首尾各半跨、中间节点全跨。
                const double qz = -8.0 * Pe * ps.s / (L * L);
                for (std::size_t k = 0; k < chain.size(); ++k) {
                    double half = 0.0;
                    if (k == 0)
                        half = dist(chain[0], chain[1]) / 2.0;
                    else if (k + 1 == chain.size())
                        half = dist(chain[k - 1], chain[k]) / 2.0;
                    else
                        half = (dist(chain[k - 1], chain[k])
                                + dist(chain[k], chain[k + 1])) / 2.0;
                    q.distFz.push_back({chain[k], qz * half});
                }
            }
            return q;
        };

        std::vector<StagePrestressState> stagePrestressStates;
        if (stageEvolution) {
            if (!(st.time > 0.0))
                throw std::runtime_error("STAGEEVOL=1 需要所有三维施工阶段设置 TIME>0");
            if (prevStageTime > 0.0 && st.time < prevStageTime - 1e-12)
                throw std::runtime_error("STAGEEVOL=1 三维阶段 TIME 不能倒退");
        }

        // 本阶段新张拉束先按“首次张拉阶段 TIME=t0”算出即时有效比；
        // 非 STAGEEVOL 表保持 resolvePrestressLosses3D 的既有结果。
        auto stepPrestresses = st.prestresses;
        // 与 .dat 读取口径一致：阶段束按输入顺序从 1 编号，保证程序化
        // 构造与解析两条路径的 PRESTRESS_OFF/ON 引用及输出束号一致。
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

        std::vector<PsEquiv> psLoads;
        // 已张拉束：按当前阶段 TIME 重算最终有效比，以 ΔPe 施加增量等效荷载。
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
                psLoads.push_back(buildPsEquiv(
                    ev.ps, dPe, stag + " 已张拉束龄期演化"));
            ev.currentDetail = d;
            ev.ratio = newRatio;
        }
        for (const auto& ps : stepPrestresses) {
            const std::string ptag = stag + " 的 PRESTRESS= 束 " + std::to_string(ps.id);
            if (ps.lossRef > 0 && !ps.hasLossDetail)
                throw std::runtime_error(ptag
                    + " 指定了 LOSSREF 却没解析分项损失：请用 readModel3D 读入 .dat，"
                      "或直接构造模型时先调用 resolvePrestressLosses3D(m)");
            if (ps.elems.empty())
                throw std::runtime_error(ptag + " 没有 ELEM 列表");
            if (ps.P <= 0.0)
                throw std::runtime_error(ptag + " 的张拉力必须为正");
            if (ps.loss <= 0.0 || ps.loss > 1.0)
                throw std::runtime_error(ptag + " 的 LOSS 必须在 (0,1]");
            const double Pe = ps.P * ps.loss;
            psLoads.push_back(buildPsEquiv(ps, Pe, ptag));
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
        // 阶段束生命周期：固定束按 ±Pe，STAGEEVOL 束按当前龄期有效力
        // ±P·ratio 放张/重新激活；放张期间不施加龄期增量，重新激活恢复当前力。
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
                        psLoads.push_back(buildPsEquiv(
                            ev.ps, release ? -PeNow : PeNow,
                            stag + (release ? " 放张阶段束 " : " 重新激活阶段束 ")
                                + std::to_string(ref.first) + ":" + std::to_string(ref.second)));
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
                    psLoads.push_back(buildPsEquiv(
                        it->second.ps, signedPe,
                        stag + (release ? " 放张阶段束 " : " 重新激活阶段束 ")
                            + std::to_string(ref.first) + ":" + std::to_string(ref.second)));
                    it->second.active = !release;
                }
            };
            applyRefs(st.prestressRelease, true);
            applyRefs(st.prestressReactivate, false);
        }
        for (const auto& ps : stepPrestresses) {
            bool isEvolved = false;
            if (ps.lossRef > 0) {
                const auto it = m.prestressLosses.find(ps.lossRef);
                isEvolved = (it != m.prestressLosses.end() && it->second.stageEvolve != 0);
            }
            if (!isEvolved)
                lifecyclePrestresses[{st.id, ps.id}] = {ps, ps.P * ps.loss, true};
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

        // ---- B-6b opt-in（*STAGE COUPLE=1）：钢束—混凝土组合截面协同刚度 ----
        // 混凝土刚度沿用 B2c 的 Eeff(t)（含徐变时变）；本阶段活跃且给了
        // AP/EP 的束按平行轴定理并入 EA / EIy：
        //   EA  = Eeff·A   + Σ Ep·Ap
        //   EIy = Eeff·Iy  + Σ Ep·Ap·⟨e_z²⟩
        // ⟨e_z²⟩ 是竖向偏心沿单元长度的精确积分均值（线性端点 e1/e2 时
        // (e1²+e1·e2+e2²)/3）。只覆盖竖向偏心（My/EIy），水平向与扭转
        // 不含协同。st.couple=false 时整段不执行，既有算例逐位不变。
        std::vector<StageSectionStiffness3D> sectionStiffnessRows;
        // B-6d：活跃组合束信息在 COUPLE 与 BOND 两段间共享；仅在 st.couple 时填充。
        struct ActiveTendon {
            int stage = 0;
            int id = 0;
            Model3D::Prestress3D ps;
            double Pe = 0.0;
        };
        std::vector<ActiveTendon> activeTendons;
        std::map<int, double> eAp, eiYp, eiZp, gjP;
        std::map<int, double> tendPe, tendAp;
        std::map<int, std::vector<std::string>> tendRefs;
        bool hasLateral = false;
        if (st.couple) {
            for (const auto& ev : evolvedPrestresses)
                if (ev.active && ev.ps.Ap > 0.0 && ev.ps.Ep > 0.0)
                    activeTendons.push_back(
                        {ev.tensionStage, ev.ps.id, ev.ps, ev.ps.P * ev.ratio});
            for (const auto& [key, rec] : lifecyclePrestresses)
                if (rec.active && rec.ps.Ap > 0.0 && rec.ps.Ep > 0.0)
                    activeTendons.push_back(
                        {key.first, key.second, rec.ps, rec.Pe});
            for (const auto& at : activeTendons) {
                const auto& ps = at.ps;
                const int n = static_cast<int>(ps.elems.size());
                for (int k = 0; k < n; ++k) {
                    const int eid = ps.elems[k];
                    const Element3D* e = elemIn(eid);
                    if (!e)
                        throw std::runtime_error(stag + " 组合截面束 "
                            + std::to_string(at.stage) + ":" + std::to_string(at.id)
                            + " 引用了本阶段未激活的单元 " + std::to_string(eid));
                    if (e->type != "BEAM" && e->type != "BEAM7")
                        throw std::runtime_error(stag + " 组合截面束 "
                            + std::to_string(at.stage) + ":" + std::to_string(at.id)
                            + " 只能作用于梁单元（单元 " + std::to_string(eid) + "）");
                    double z1 = 0.0, z2 = 0.0;
                    if (!ps.profile.empty()) {
                        z1 = ps.profile[k];
                        z2 = ps.profile[k + 1];
                    } else {
                        const double u0 = static_cast<double>(k) / n;
                        const double u1 = static_cast<double>(k + 1) / n;
                        z1 = ps.e + 4.0 * ps.s * u0 * (1.0 - u0);
                        z2 = ps.e + 4.0 * ps.s * u1 * (1.0 - u1);
                    }
                    double y1 = 0.0, y2 = 0.0;
                    if (ps.eyGiven) {
                        y1 = ps.eyProfile.empty() ? ps.ey : ps.eyProfile[k];
                        y2 = ps.eyProfile.empty() ? ps.ey : ps.eyProfile[k + 1];
                    }
                    const double z2avg = (z1 * z1 + z1 * z2 + z2 * z2) / 3.0;
                    const double y2avg = (y1 * y1 + y1 * y2 + y2 * y2) / 3.0;
                    const double EpAp = ps.Ep * ps.Ap;
                    eAp[eid] += EpAp;
                    eiYp[eid] += EpAp * z2avg;
                    eiZp[eid] += EpAp * y2avg;
                    gjP[eid] += EpAp * (z2avg + y2avg);
                    tendPe[eid] += at.Pe;
                    tendAp[eid] += ps.Ap;
                    tendRefs[eid].push_back(
                        std::to_string(at.stage) + ":" + std::to_string(at.id));
                }
            }
            // B-6c：仅当本阶段有显式水平偏心活跃束时追加 EIz/GJ 协同，
            // 否则保持 B-6b 的列序与逐字节输出不变（不臆造补零）。
            hasLateral = std::any_of(activeTendons.begin(),
                activeTendons.end(),
                [](const ActiveTendon& at) { return at.ps.eyGiven; });
            for (auto& e : mc.elements) {
                if (e.type != "BEAM" && e.type != "BEAM7") continue;
                const double Eeff = effectiveModulus3D(mc, e);
                if (!(Eeff > 0.0) || !std::isfinite(Eeff))
                    throw std::runtime_error(stag
                        + " COUPLE=1 的混凝土有效模量非正（单元 "
                        + std::to_string(e.id) + "）");
                const double A0 = e.A, Iy0 = e.Iy;
                const double EAc = Eeff * A0, EIyc = Eeff * Iy0;
                const double EApv = eAp.count(e.id) ? eAp[e.id] : 0.0;
                const double EIypv = eiYp.count(e.id) ? eiYp[e.id] : 0.0;
                e.A += EApv / Eeff;
                e.Iy += EIypv / Eeff;
                StageSectionStiffness3D row;
                row.stage = st.id;
                row.elem = e.id;
                row.Eeff = Eeff; row.A = A0; row.Iy = Iy0;
                // 原混凝土截面快照（BOND 纤维判据用；非 lateral 时不输出这些列，
                // 保持 B-6b 段逐字节不变）。
                row.Iz = e.Iz; row.G = e.G; row.J = e.J;
                row.EAc = EAc; row.EIyc = EIyc;
                row.EAp = EApv; row.EIyp = EIypv;
                row.EA = EAc + EApv; row.EIy = EIyc + EIypv;
                if (hasLateral) {
                    if (!(e.E > 0.0) || !(e.G > 0.0) || !(e.Iz > 0.0) || !(e.J > 0.0))
                        throw std::runtime_error(stag
                            + " COUPLE=1 带 EY=/EYPROFILE= 需要混凝土 E/Iz/G/J "
                              "均为正（单元 " + std::to_string(e.id) + "）");
                    // 混凝土 E/G 同按 θ=Eeff/E0 时变折减（等效恒定泊松比），
                    // GJ 的钢束项按平行轴极惯性 ΣEp·Ap·⟨e_y²+e_z²⟩ 并入。
                    const double theta = Eeff / e.E;
                    const double Geff = theta * e.G;
                    const double EIzc = Eeff * e.Iz;
                    const double GJc = Geff * e.J;
                    const double EIzpv = eiZp.count(e.id) ? eiZp[e.id] : 0.0;
                    const double GJpv = gjP.count(e.id) ? gjP[e.id] : 0.0;
                    row.lateral = true;
                    row.Iz = e.Iz; row.J = e.J; row.G = e.G;
                    row.EIzc = EIzc; row.GJc = GJc;
                    row.EIzp = EIzpv; row.GJp = GJpv;
                    row.EIz = EIzc + EIzpv; row.GJ = GJc + GJpv;
                    e.Iz += EIzpv / Eeff;
                    e.G = Geff;
                    e.J = (GJc + GJpv) / Geff;
                }
                if (tendRefs.count(e.id)) row.tendons = tendRefs[e.id];
                sectionStiffnessRows.push_back(row);
            }
        }

        // ---- B-6d opt-in（*STAGE BOND=1）：粘结滑移—开裂本构耦合 ----
        // 在 B-6b/c 组合刚度基础上，用 section.hpp 混凝土纤维受拉开裂本构
        // （与 fem_3d_nl_cr.hpp::crMakeElemData 同源）逐单元求开裂纤维比 ρcr，
        // 再按双线性 bond-slip 得传递效率 η，折减钢束组合刚度并固定点迭代。
        // 口径：**本阶段增量位移**对应的截面应变；不含累计裂缝历史、循环退化、
        // 钢筋屈服与 3D 实体粘结场。st.bond=false 时整段不执行。
        std::vector<StageBondSlip3D> bondSlipRows;
        if (st.bond) {
            if (!Ngoal.empty())
                throw std::runtime_error(stag + "BOND=1 暂不支持与 TENSION= 调索同模型");
            if (st.creepDphi != 0.0 || (st.time > 0.0
                    && (m.creepPhi0 > 0.0 || codeCreepModel)))
                throw std::runtime_error(stag + "BOND=1 暂不支持与徐变等效荷载同阶段");
            std::map<int, const StageSectionStiffness3D*> secRowOf;
            for (const auto& r : sectionStiffnessRows) secRowOf[r.elem] = &r;
            std::vector<int> bondElems;
            for (const auto& [eid, apv] : eAp) {
                (void)apv;
                if (!secRowOf.count(eid))
                    throw std::runtime_error(stag + " BOND=1 的单元 "
                        + std::to_string(eid) + " 不在本阶段组合截面明细中");
                const Element3D* e = elemIn(eid);
                if (!e || e->matKind != "CONCRETE" || !(e->matFt > 0.0))
                    throw std::runtime_error(stag + " BOND=1 的单元 "
                        + std::to_string(eid) + " 缺少 MATKIND=CONCRETE 与 MATFT>0");
                if (!tendAp.count(eid) || !(tendAp[eid] > 0.0))
                    throw std::runtime_error(stag + " BOND=1 的单元 "
                        + std::to_string(eid) + " 没有有效钢束面积 AP");
                bondElems.push_back(eid);
            }
            std::map<int, double> eta, rhoRec, slipRec, sigPRec;
            for (int eid : bondElems) eta[eid] = 1.0;
            auto applyBondEta = [&](const std::map<int, double>& et) {
                for (auto& e : mc.elements) {
                    auto rit = secRowOf.find(e.id);
                    if (rit == secRowOf.end()) continue;
                    const auto& r = *rit->second;
                    const double ev = et.count(e.id) ? et.at(e.id) : 1.0;
                    e.A  = (r.EAc  + ev * r.EAp) / r.Eeff;
                    e.Iy = (r.EIyc + ev * r.EIyp) / r.Eeff;
                    if (r.lateral) {
                        const double Geff = r.G * (r.Eeff / e.E);
                        e.Iz = (r.EIzc + ev * r.EIzp) / r.Eeff;
                        e.G = Geff;
                        e.J = (r.GJc + ev * r.GJp) / Geff;
                    }
                }
            };
            // 由本阶段增量位移反算开裂纤维比与相对滑移，与 crFiberLocalForce 同源。
            auto bondStateOf = [&](int eid, const std::vector<double>& U,
                                   double& rho, double& sigmaP) {
                const Element3D& e = *elemIn(eid);
                const auto& r = *secRowOf.at(eid);
                const Vec3 p1 = m.nodes.at(e.n1), p2 = m.nodes.at(e.n2);
                const double L = std::max((p2 - p1).norm(), 1.0e-12);
                Eigen::Matrix<double, 12, 1> ug =
                    Eigen::Matrix<double, 12, 1>::Zero();
                for (int k = 0; k < 6; ++k) {
                    const int d1 = dm.safeDof(e.n1, k), d2 = dm.safeDof(e.n2, k);
                    if (d1 >= 0 && d1 < static_cast<int>(U.size())) ug[k] = U[d1];
                    if (d2 >= 0 && d2 < static_cast<int>(U.size())) ug[6 + k] = U[d2];
                }
                const Eigen::Matrix<double, 12, 1> uloc =
                    beam3DTransformation(p1, p2) * ug;
                // 纤维网格与截面刚度均取原混凝土截面（不含折减后的钢束项）。
                Element3D ec = e;
                ec.A = r.A; ec.Iy = r.Iy; ec.Iz = r.Iz;
                const Eigen::Matrix<double, 12, 1> q =
                    beam3DStiffnessForElement(m, ec, r.Eeff, L) * uloc;
                // section.hpp 约定：N=∫σdA, Mz=−∫σ·y·dA=−Eeff·Iz·kz,
                // My=+∫σ·z·dA=+Eeff·Iy·ky；局部端力 q[4]=−My(端1)、q[10]=+My(端2)，
                // q[5]=−Mz(端1)、q[11]=+Mz(端2)（与 crFiberLocalForce 一致）。
                const double eps0 = q[6] / (r.Eeff * r.A);
                const double kz0 = q[5] / (r.Eeff * r.Iz);
                const double kz1 = -q[11] / (r.Eeff * r.Iz);
                const double ky0 = -q[4] / (r.Eeff * r.Iy);
                const double ky1 = q[10] / (r.Eeff * r.Iy);
                rho = 0.5 * (
                    pscCrackedFiberRatio3D(ec, r.Eeff, eps0, kz0, ky0)
                    + pscCrackedFiberRatio3D(ec, r.Eeff, eps0, kz1, ky1));
                sigmaP = tendPe[eid] / tendAp[eid];
            };
            // 有效开裂比：CRACKHIST=1 时消费累计包络（裂缝不愈合），否则即时。
            auto rhoEffOf = [&](int eid, double rhoNow) {
                if (!st.crackHist) return rhoNow;
                const auto it = rhoCrHist.find(eid);
                return it != rhoCrHist.end() ? std::max(it->second, rhoNow)
                                             : rhoNow;
            };
            auto slipOf = [&](int eid, double rhoEff) {
                const auto& r = *secRowOf.at(eid);
                const double EpAvg = r.EAp / tendAp[eid];
                if (!(EpAvg > 0.0) || !std::isfinite(EpAvg))
                    throw std::runtime_error(stag + " BOND=1 的单元 "
                        + std::to_string(eid) + " 钢束等效 Ep 非正");
                return st.bondL * rhoEff * (tendPe[eid] / tendAp[eid] / EpAvg);
            };
            auto makeBondModel = [&]() -> Model3D {
                Model3D mcs = mc;
                mcs.loads = mc.loads;
                for (const auto& q : psLoads) {
                    if (q.ni != 0 && q.nj != 0) {
                        mcs.loads.push_back({q.ni, 1,  q.fx});
                        mcs.loads.push_back({q.ni, 2,  q.fy});
                        mcs.loads.push_back({q.ni, 3,  q.fz});
                        mcs.loads.push_back({q.ni, 4,  q.mx});
                        mcs.loads.push_back({q.ni, 5,  q.my});
                        mcs.loads.push_back({q.ni, 6,  q.mz});
                        mcs.loads.push_back({q.nj, 1, -q.fx});
                        mcs.loads.push_back({q.nj, 2, -q.fy});
                        mcs.loads.push_back({q.nj, 3, -q.fz});
                        mcs.loads.push_back({q.nj, 4, -q.mx});
                        mcs.loads.push_back({q.nj, 5, -q.my});
                        mcs.loads.push_back({q.nj, 6, -q.mz});
                        if (q.tz != 0.0) {
                            mcs.loads.push_back({q.ni, 3, q.tz});
                            mcs.loads.push_back({q.nj, 3, q.tz});
                        }
                        for (const auto& [nd, f] : q.distFz)
                            mcs.loads.push_back({nd, 3, f});
                    }
                    for (const auto& [nd, dof, val] : q.extraLoads)
                        mcs.loads.push_back({nd, dof, val});
                }
                return mcs;
            };
            int bondIters = 0;
            bool bondConverged = false;
            // 纤维开裂比是离散阶梯函数，采用较小松弛抑制 2-周期振荡。
            double omega = 0.25;
            double prevChange = 1.0e300;
            for (int it = 1; it <= 80; ++it) {
                bondIters = it;
                applyBondEta(eta);
                const std::vector<double> Utry = solveModel3D(makeBondModel(), type);
                double maxChange = 0.0;
                for (int eid : bondElems) {
                    double rho = 0.0, sigmaP = 0.0;
                    bondStateOf(eid, Utry, rho, sigmaP);
                    rhoRec[eid] = rho; sigPRec[eid] = sigmaP;
                    slipRec[eid] = slipOf(eid, rhoEffOf(eid, rho));
                    const double target = pscBondEfficiency3D(slipRec[eid],
                                                              st.bondS0, st.bondSu);
                    const double etaNew = (1.0 - omega) * eta[eid] + omega * target;
                    maxChange = std::max(maxChange, std::abs(etaNew - eta[eid]));
                    eta[eid] = etaNew;
                }
                if (maxChange > prevChange * 0.9 && omega > 0.05) omega *= 0.5;
                prevChange = maxChange;
                if (maxChange <= 1.0e-8) { bondConverged = true; break; }
            }
            // 端段投影：滑移越过阈值时精确取 η=0 / η=1，避免阻尼迭代残留 1e-8 量级。
            for (int eid : bondElems) {
                if (slipRec.count(eid)) {
                    if (slipRec[eid] >= st.bondSu) eta[eid] = 0.0;
                    else if (slipRec[eid] <= st.bondS0) eta[eid] = 1.0;
                }
            }
            applyBondEta(eta);
            // 终态复评：用收敛后的 η 重解一次记录 ρcr/s/σp，确认 η 自洽；
            // CRACKHIST=1 时按包络 ρ 计算滑移，并把收敛后即时 ρ 并入累计
            // 包络（裂缝不可逆，供后续阶段消费）。
            {
                const std::vector<double> Ufin = solveModel3D(makeBondModel(), type);
                for (int eid : bondElems) {
                    double rho = 0.0, sigmaP = 0.0;
                    bondStateOf(eid, Ufin, rho, sigmaP);
                    rhoRec[eid] = rho; sigPRec[eid] = sigmaP;
                    slipRec[eid] = slipOf(eid, rhoEffOf(eid, rho));
                    double& hist = rhoCrHist[eid];
                    hist = std::max(hist, rho);
                    if (std::abs(pscBondEfficiency3D(slipRec[eid], st.bondS0,
                                                     st.bondSu)
                            - eta[eid]) > 1.0e-6)
                        bondConverged = false;
                }
            }
            for (auto& r : sectionStiffnessRows) {
                auto it = eta.find(r.elem);
                if (it == eta.end()) continue;
                const double ev = it->second;
                r.EAp = ev * r.EAp;
                r.EIyp = ev * r.EIyp;
                r.EA = r.EAc + r.EAp;
                r.EIy = r.EIyc + r.EIyp;
                if (r.lateral) {
                    r.EIzp = ev * r.EIzp;
                    r.GJp = ev * r.GJp;
                    r.EIz = r.EIzc + r.EIzp;
                    r.GJ = r.GJc + r.GJp;
                }
            }
            for (int eid : bondElems) {
                const auto& r = *secRowOf.at(eid);
                StageBondSlip3D row;
                row.stage = st.id;
                row.elem = eid;
                row.rhoCr = rhoRec[eid];
                const auto hit = rhoCrHist.find(eid);
                row.rhoHist = hit != rhoCrHist.end() ? hit->second : rhoRec[eid];
                row.crackHist = st.crackHist;
                row.slip = slipRec[eid];
                row.eta = eta[eid];
                row.sigmaP = sigPRec[eid];
                row.eAp = eAp[eid];
                row.eApEff = r.EAp;
                row.eiYpEff = r.EIyp;
                row.EA = r.EA;
                row.EIy = r.EIy;
                row.lateral = r.lateral;
                if (r.lateral) {
                    row.eiZpEff = r.EIzp;
                    row.gjPeff = r.GJp;
                    row.EIz = r.EIz;
                    row.GJ = r.GJ;
                }
                row.iters = bondIters;
                row.converged = bondConverged;
                if (tendRefs.count(eid)) row.tendons = tendRefs[eid];
                bondSlipRows.push_back(row);
            }
        }

        // ---- 求解；有目标索力时在阶段内迭代 ----
        //
        // 张拉量必须按**索力状态**算，不能按"参考几何上的初张力"算：
        //     ΔP = N目标 − N当前(本阶段开始时)
        // 早期版本用的是 f(L_geom, L0新) − f(L_geom, L0旧)，在斜拉桥分批张拉
        // 里直接翻车——结构变形 0.5 m 时 f(L_geom, ·) 与真实索力能差近一倍，
        // 实测后期张拉的索把前期张好的索带到 +89%。
        // 迭代修的是"刚度响应"这一项：解出来 Δu 使弦长变化 ext，索力还会
        // 跟着变 EA/L·ext，所以要把这点残差从 ΔP 里扣回去。
        const bool codeCreep = m.creepRh > 0.0 && m.creepFcm > 0.0
            && (m.creepH > 0.0 || std::any_of(mc.elements.begin(), mc.elements.end(),
                [](const Element3D& el) { return el.hTheory > 0.0; }));
        const bool ageCreep = m.creepPhi0 > 0.0 || codeCreep;
        double stageCreepDphi = st.creepDphi;
        if (st.time > 0.0 && ageCreep && !codeCreep) {
            const double phiNow = creepCoefficientAt3D(m, st.time);
            const double phiPrev = prevStageTime > 0.0
                                       ? creepCoefficientAt3D(m, prevStageTime) : 0.0;
            stageCreepDphi = prevStageTime > 0.0 ? (phiNow - phiPrev) : 0.0;
        }
        auto stageDphiFor = [&](double hElem) {
            if (!(st.time > 0.0 && codeCreep)) return stageCreepDphi;
            const double phiNow = creepCoefficientAt3D(m, st.time, hElem);
            const double phiPrev = prevStageTime > 0.0
                                       ? creepCoefficientAt3D(m, prevStageTime, hElem) : 0.0;
            return prevStageTime > 0.0 ? (phiNow - phiPrev) : 0.0;
        };
        std::map<int, double> corr;
        std::vector<double> U;
        for (int round = 0; round <= tensionRounds; ++round) {
            Model3D mcs = mc;
            mcs.loads = mc.loads;
            // 预应力等效荷载：每个 round 都要叠加（mcs 每次都重建，不叠的话
            // 第二次迭代起预应力就"消失"了）。端节点是梁端、必有 6 自由度，
            // 不会落到无效 dof 上；曲线筋的均布节点化会作用到链的中间节点，
            // 那些节点只加竖向力（dof 3），梁节点必有该自由度。
            for (const auto& q : psLoads) {
                if (q.ni != 0 && q.nj != 0) {
                    mcs.loads.push_back({q.ni, 1,  q.fx});
                    mcs.loads.push_back({q.ni, 2,  q.fy});
                    mcs.loads.push_back({q.ni, 3,  q.fz});
                    mcs.loads.push_back({q.ni, 4,  q.mx});
                    mcs.loads.push_back({q.ni, 5,  q.my});
                    mcs.loads.push_back({q.ni, 6,  q.mz});
                    mcs.loads.push_back({q.nj, 1, -q.fx});
                    mcs.loads.push_back({q.nj, 2, -q.fy});
                    mcs.loads.push_back({q.nj, 3, -q.fz});
                    mcs.loads.push_back({q.nj, 4, -q.mx});
                    mcs.loads.push_back({q.nj, 5, -q.my});
                    mcs.loads.push_back({q.nj, 6, -q.mz});
                    if (q.tz != 0.0) {
                        mcs.loads.push_back({q.ni, 3, q.tz});
                        mcs.loads.push_back({q.nj, 3, q.tz});
                    }
                    for (const auto& [nd, f] : q.distFz)
                        mcs.loads.push_back({nd, 3, f});
                }
                for (const auto& [nd, dof, val] : q.extraLoads)
                    mcs.loads.push_back({nd, dof, val});
            }
            // K0COUPLE 开启后徐变 relaxation 只由 Eeff(φκ) 承担；旧 DPHI 等效荷载
            // 必须关闭，否则同一份应力会被 χφ 与 Δφ 各松弛一次（双计）。
            if (!m.k0CreepCouple && (st.creepDphi != 0.0 || (st.time > 0.0 && ageCreep))) {
                for (const auto& e : mc.elements) {
                    if (e.type != "BEAM") continue;
                    const auto itc = creepForce.find(e.id);
                    if (itc == creepForce.end()) continue;
                    const double dphiUse = stageDphiFor(e.hTheory);
                    if (dphiUse == 0.0) continue;
                    Eigen::Matrix<double, 12, 1> fl;
                    for (int i = 0; i < 12; ++i)
                        fl(i) = dphiUse * itc->second[static_cast<std::size_t>(i)];
                    const Vec3 p1 = m.nodes.at(e.n1), p2 = m.nodes.at(e.n2);
                    const auto Tg = beam3DTransformation(p1, p2);
                    // fl = Kl·(T·u) 时，T^T·fl = Ke·u，再求解得到 Δu = Δφ·u。
                    const Eigen::VectorXd fe = Tg.transpose() * fl;
                    for (int k = 0; k < 6; ++k) {
                        mcs.loads.push_back({e.n1, k + 1, fe(k)});
                        mcs.loads.push_back({e.n2, k + 1, fe(6 + k)});
                    }
                }
            }
            for (auto& e : mcs.elements) {
                if (e.type != "CABLE") continue;
                const auto it = Ngoal.find(e.id);
                if (it == Ngoal.end()) continue;       // 本阶段不动这根索
                const double dP = it->second + corr[e.id] - Tcur[e.id];
                if (std::abs(dP) <= 1e-9) continue;
                // 组装时用的是徐变折减后的模量：写成 istrn = ΔP/(Eeff·A) 才能
                // 保证等效节点力正好等于 ΔP，不受 creepPhi 影响。
                const double Eeff = effectiveModulus3D(m, e);
                e.istrn += dP / (Eeff * e.A);
            }
            U = solveModel3D(mcs, type);
            if (tgt.empty()) break;              // 未调索：一次求解即结果
            bool needMore = false;
            // 注意：这里必须从 tgt（单元→目标索力）取目标值。曾经写成从
            // tune（单元→是否需要迭代，map<int,bool>）里结构化绑定，Ttar
            // 就成了 bool 的 true=1.0——迭代会把索力精确地拉到 1 N，
            // 而且编译器一声不响。
            for (const auto& [eid, Ttar] : tgt) {
                const Element3D* e = elemIn(eid);
                const double c0 = chordOf(*e, uTotal, nullptr, nullptr);
                const double c1 = chordOf(*e, uTotal, &U, &dm);
                const double Tnow = Tcur[eid] + (Ngoal[eid] + corr[eid] - Tcur[eid])
                                    + e->E * e->A / c0 * (c1 - c0);
                const double err = Tnow - Ttar;
                if (std::abs(err) > tensionTol * Ttar) {
                    corr[eid] -= err;
                    needMore = true;
                }
            }
            if (!needMore || round == tensionRounds) break;
        }

        // ---- 记录本阶段末各索的力（在提交位移之前算，弦长要用 c0/c1）----
        std::map<int, double> Tnew, chordEnd;
        for (const auto& e : mc.elements) {
            if (e.type != "CABLE") continue;
            const double c0 = chordOf(e, uTotal, nullptr, nullptr);
            const double c1 = chordOf(e, uTotal, &U, &dm);
            const double dP = Ngoal.count(e.id) ? (Ngoal[e.id] + corr[e.id] - Tcur[e.id]) : 0.0;
            chordEnd[e.id] = c1;
            Tnew[e.id] = Tcur[e.id] + dP + e.E * e.A / c0 * (c1 - c0);
            // 调过索的，把 L0 落成"与该状态一致"的下料长度：f(chord, L0) = T。
            // 这样下一阶段接手时，两种口径（跟踪力 / 弦长-索长关系）不会打架。
            const auto it = tune.find(e.id);
            if (it != tune.end())
                L0state[e.id] = cableUnstrainedLengthForTension(
                    c1, Tnew[e.id], e.E * e.A, e.w, horiz(e));
        }

        // ---- 提交状态（只在本阶段收敛后写，迭代过程中的中间值不落地）----
        for (const auto& [id, x] : m.nodes) {
            (void)x;
            const int cnt = dm.count(id);
            for (int k = 0; k < cnt; ++k) {
                const int d = dm.safeDof(id, k);
                if (d >= 0 && d < static_cast<int>(U.size())) uTotal[id][k] += U[d];
            }
        }
        for (const auto& [eid, v] : Tnew) Tcur[eid] = v;

        StageResult3D sr;
        sr.stage = st.id;
        sr.dm = dm;
        sr.U = U;
        sr.hasActiveElems = true;
        for (std::size_t i = 0; i < m.elements.size(); ++i)
            if (active[i]) sr.activeElems.push_back(m.elements[i].id);
        std::sort(sr.activeElems.begin(), sr.activeElems.end());
        sr.tempProfiles = mc.tempProfiles;
        sr.uniformTemp = stageUniformTemp;
        sr.elemTemps = stageElemTemps;
        sr.elemLoads = stageDeltaElemLoads;
        sr.gravityLoads = stageDeltaGravity;
        sr.prestressStates = std::move(stagePrestressStates);
        sr.sectionStiffness = std::move(sectionStiffnessRows);
        sr.bondSlip = std::move(bondSlipRows);
        for (const auto& e : mc.elements) {
            if (e.type != "CABLE") continue;
            CableStageState3D cs;
            cs.elem = e.id;
            cs.L0 = L0state[e.id];
            cs.chord = chordEnd[e.id];
            cs.T = Tnew[e.id];
            const auto it = tgt.find(e.id);
            if (it != tgt.end() && it->second > 0.0) {
                cs.target = it->second;
                cs.dev = std::abs(cs.T - cs.target) / cs.target;
            }
            const auto id2 = Tdes.find(e.id);
            if (id2 != Tdes.end() && id2->second > 0.0) {
                cs.Tdes = id2->second;
                cs.devDes = std::abs(cs.T - cs.Tdes) / cs.Tdes;
            }
            sr.cables.push_back(cs);
        }
        for (const auto& ps : stepPrestresses) {
            sr.prestressForces.push_back({ps.id, ps.P * ps.loss});
            if (ps.hasLossDetail) {
                const auto it = m.prestressLosses.find(ps.lossRef);
                const double sc = (it != m.prestressLosses.end()) ? it->second.sigmaCon : 0.0;
                sr.prestressLossDetails.push_back({ps.id, ps.lossDetail, sc});
            }
        }

        // ---- B-6 opt-in：*STAGE SECONDARY=1，仅预应力工况分离主/次弯矩 ----
        // JTG 3362-2018 §6.1.6 条文说明：M_p2 = M_r − M_1，M_1 = N_p·e_pn。
        // M_r 是真跑「仅本阶段预应力等效荷载」得到的梁端 My；M_1 由同批已张拉
        // 束的净截面偏心给出。默认 SECONDARY=0 时本段不执行，默认逐位不变。
        if (st.secondary && !stepPrestresses.empty()) {
            if (!st.tensions.empty() || !st.unstrained.empty())
                throw std::runtime_error("SECONDARY=1 不支持同阶段索张拉（TENSION=/L0=）");
            Model3D mps = mc;
            mps.loads.clear();
            mps.elemLoads.clear();
            mps.gravityLoads.clear();
            mps.selfWeights.clear();
            mps.uniformTemp = 0.0;
            mps.elemTemps.clear();
            mps.tempProfiles.clear();
            mps.creepPhi = 0.0;
            mps.creepChi = 0.0;
            mps.shrinkageEcs = 0.0;
            mps.ces.clear();
            mps.g = Vec3(0.0, 0.0, 0.0);
            for (const auto& q : psLoads) {
                if (q.ni != 0 && q.nj != 0) {
                    mps.loads.push_back({q.ni, 1,  q.fx});
                    mps.loads.push_back({q.ni, 2,  q.fy});
                    mps.loads.push_back({q.ni, 3,  q.fz});
                    mps.loads.push_back({q.ni, 4,  q.mx});
                    mps.loads.push_back({q.ni, 5,  q.my});
                    mps.loads.push_back({q.ni, 6,  q.mz});
                    mps.loads.push_back({q.nj, 1, -q.fx});
                    mps.loads.push_back({q.nj, 2, -q.fy});
                    mps.loads.push_back({q.nj, 3, -q.fz});
                    mps.loads.push_back({q.nj, 4, -q.mx});
                    mps.loads.push_back({q.nj, 5, -q.my});
                    mps.loads.push_back({q.nj, 6, -q.mz});
                    if (q.tz != 0.0) {
                        mps.loads.push_back({q.ni, 3, q.tz});
                        mps.loads.push_back({q.nj, 3, q.tz});
                    }
                    for (const auto& [nd, f] : q.distFz)
                        mps.loads.push_back({nd, 3, f});
                }
                for (const auto& [nd, dof, val] : q.extraLoads)
                    mps.loads.push_back({nd, dof, val});
            }
            const std::vector<double> Ups = solveModel3D(mps, type);

            struct M1Contrib {
                double M1 = 0.0;
                int ps = 0;
                double Pe = 0.0, e = 0.0;
            };
            std::map<std::pair<int, int>, std::vector<M1Contrib>> contrib;
            for (const auto& ps : stepPrestresses) {
                const double Pe = ps.P * ps.loss;
                std::vector<const Element3D*> edges;
                for (int eid : ps.elems) {
                    const Element3D* ep = nullptr;
                    for (const auto& el : mc.elements)
                        if (el.id == eid) { ep = &el; break; }
                    if (!ep)
                        throw std::runtime_error("SECONDARY=1 找不到束引用的单元 "
                                                 + std::to_string(eid));
                    edges.push_back(ep);
                }
                int a = edges[0]->n1, b = edges[0]->n2;
                if (edges.size() >= 2) {
                    const Element3D* e1 = edges[1];
                    const bool atB = (e1->n1 == b || e1->n2 == b);
                    const bool atA = (e1->n1 == a || e1->n2 == a);
                    if (!atB && atA) std::swap(a, b);
                    else if (!atB && !atA)
                        throw std::runtime_error("SECONDARY=1 束单元链不连续");
                }
                std::vector<int> chain{a, b};
                for (std::size_t k = 1; k < edges.size(); ++k) {
                    const int prev = chain.back();
                    const Element3D* e = edges[k];
                    const int next = (e->n1 == prev) ? e->n2
                                   : ((e->n2 == prev) ? e->n1 : -1);
                    if (next < 0)
                        throw std::runtime_error("SECONDARY=1 束单元链不连续");
                    chain.push_back(next);
                }
                const Vec3 d = m.nodes.at(chain.back()) - m.nodes.at(chain.front());
                const double L = d.norm();
                const double ax = d.x() / L;
                if (L <= 1e-12 || std::abs(d.y()) > 1e-9 * L
                    || std::abs(d.z()) > 1e-9 * L || std::abs(ax) < 1.0 - 1e-9)
                    throw std::runtime_error(
                        "SECONDARY=1 仅支持沿水平 X 轴的共线束（斜/空间束暂不支持，"
                        "不伪造 M1）");
                const int n = static_cast<int>(edges.size());
                std::vector<double> ecc(static_cast<std::size_t>(n) + 1, ps.e);
                if (!ps.profile.empty()) {
                    if (static_cast<int>(ps.profile.size()) != n + 1)
                        throw std::runtime_error("SECONDARY=1 的 PROFILE 点数与链不符");
                    ecc = ps.profile;
                } else if (ps.s != 0.0) {
                    for (int k = 0; k <= n; ++k) {
                        const double xi = static_cast<double>(k) / n;
                        ecc[static_cast<std::size_t>(k)] =
                            ps.e + ps.s * 4.0 * xi * (1.0 - xi);
                    }
                }
                for (int k = 0; k < n; ++k) {
                    const Element3D& el = *edges[static_cast<std::size_t>(k)];
                    const bool fwd = (el.n1 == chain[static_cast<std::size_t>(k)]
                                      && el.n2 == chain[static_cast<std::size_t>(k) + 1]);
                    const bool rev = (el.n2 == chain[static_cast<std::size_t>(k)]
                                      && el.n1 == chain[static_cast<std::size_t>(k) + 1]);
                    if (!fwd && !rev)
                        throw std::runtime_error("SECONDARY=1 束单元方向与链不符");
                    const double eI = fwd ? ecc[static_cast<std::size_t>(k)]
                                          : ecc[static_cast<std::size_t>(k) + 1];
                    const double eJ = fwd ? ecc[static_cast<std::size_t>(k) + 1]
                                          : ecc[static_cast<std::size_t>(k)];
                    contrib[{el.id, fwd ? 1 : 2}].push_back(
                        {-Pe * eI * ax, ps.id, Pe, eI});
                    contrib[{el.id, fwd ? 2 : 1}].push_back(
                        {-Pe * eJ * ax, ps.id, Pe, eJ});
                }
            }
            for (const auto& e : mc.elements) {
                if (e.type != "BEAM" && e.type != "BEAM7") continue;
                const int dpe = (e.type == "BEAM7") ? 14 : 12;
                const Eigen::VectorXd fl = beam3DLocalEndForces(mps, dm, e, Ups);
                for (int end = 1; end <= 2; ++end) {
                    // 与 beamEndForcesAt 同源：My=-fl(4)/fl(10 or 11)，N=-fl(0)/fl(6 or 7)
                    const double my = (dpe == 14)
                        ? (end == 1 ? -fl(4) : fl(11))
                        : (end == 1 ? -fl(4) : fl(10));
                    const double np = (dpe == 14)
                        ? (end == 1 ? -fl(0) : fl(7))
                        : (end == 1 ? -fl(0) : fl(6));
                    StagePrestressSecondary3D row;
                    row.stage = st.id;
                    row.elem = e.id;
                    row.end = end;
                    row.Np = np;
                    row.Mr = my;
                    const auto it = contrib.find({e.id, end});
                    if (it != contrib.end()) {
                        for (const auto& c : it->second) {
                            row.M1 += c.M1;
                            row.tendons.push_back(c.ps);
                            row.pe.push_back(c.Pe);
                            row.ecc.push_back(c.e);
                            row.m1.push_back(c.M1);
                        }
                    }
                    row.Mp2 = row.Mr - row.M1;
                    sr.prestressSecondary.push_back(row);
                }
            }
        }

        for (const auto& e : mc.elements) {
            if (e.type != "BEAM") continue;
            const Eigen::VectorXd fel = beam3DLocalEndForces(mc, dm, e, U);
            std::array<double, 12> prev{};
            const auto itc = creepForce.find(e.id);
            if (itc != creepForce.end()) prev = itc->second;
            // 收缩是初应变。自由缩短时 K·Δu 与等效荷载抵消，应力里不留这份力。
            const double Eeff = effectiveModulus3D(m, e);
            const double Psh = (e.ecs == 0.0) ? 0.0 : Eeff * e.A * e.ecs;
            std::array<double, 12> stress = prev;
            std::array<double, 12> applied{};
            // 收缩初应变在装配时已按静力凝聚进入等效荷载；端内力回算扣的
            // 必须是同一个凝聚后的局部荷载。若 N 被释放，梁不再传递轴力，
            // 凝聚后的收缩荷载为 0，不能仍按固结情形的 ±Psh 扣除。
            Eigen::Matrix<double, 12, 1> shrinkLocal =
                Eigen::Matrix<double, 12, 1>::Zero();
            if (Psh != 0.0) {
                if (e.releases.empty()) {
                    shrinkLocal(0) = Psh;
                    shrinkLocal(6) = -Psh;
                } else {
                    const Vec3 p1 = mc.nodes.at(e.n1), p2 = mc.nodes.at(e.n2);
                    const double L = (p2 - p1).norm();
                    const auto Kl = beam3DStiffnessForElement(mc, e, e.E, L);
                    Eigen::Matrix<double, 12, 1> fl0 =
                        Eigen::Matrix<double, 12, 1>::Zero();
                    fl0(0) = Psh;
                    fl0(6) = -Psh;
                    shrinkLocal = condenseBeamRelease3D(Kl, fl0, e.releases).Fc;
                }
            }
            for (int i = 0; i < 12 && i < static_cast<int>(fel.size()); ++i) {
                const std::size_t k = static_cast<std::size_t>(i);
                const double dphiUse = m.k0CreepCouple ? 0.0 : stageDphiFor(e.hTheory);
                applied[k] = dphiUse * prev[k] + shrinkLocal(i);
                // 应力合力增量 = K·Δu − 徐变等效荷载 − 收缩等效荷载。
                stress[k] = prev[k] + fel(i) - applied[k];
            }
            creepForce[e.id] = stress;
            const double dphiUse = m.k0CreepCouple ? 0.0 : stageDphiFor(e.hTheory);
            if (dphiUse != 0.0 || Psh != 0.0) sr.creepRelax[e.id] = applied;
        }
        if (st.time > 0.0) prevStageTime = st.time;
        out.push_back(sr);
    }
    return out;
}

// ==================== 施工阶段倒拆（3D，opt-in）====================
//
// 为什么要单独一条路径：无应力状态法需要「从成桥态逆推各阶段」，但用户明确
// 要求**原有正装算法一行不能动**。本节只在显式调用时进入；
// solveModel3DStages / solveModel3DStagesNonlinear 的代码路径完全不经过这里。
//
// 口径（与 2D solveModel2DStagesBackward 同构，差别是补了索的无应力长度）：
//
//   1. 累计：activeAfter[k] = 阶段 0..k 激活/钝化之后的单元集；
//      loadsAfter[k] = 阶段 0..k 的节点荷载累计。
//   2. 逆序：out[0] 对应最后一阶段（成桥态），out[k] 对应阶段 n-1-k。
//      **拿成桥态要用 out.front()，不是 out.back()**——与正装相反。
//   3. 每步对「剩余结构」做全量平衡（不是增量叠加）。
//   4. 索的无应力长度 L0 跨阶段**恒定**（无应力状态法的基本假定）。
//      `TENSION=` 是「迭代 L0 命中目标索力」的正问题，与倒拆方向相反，遇到即报错。
//
// 两个求解口径，差别只在"每步用哪个求解器"：
//   - 线性（本文件 solveModel3DStagesBackward）：索的预应力靠
//     istrn=(L_ref-L0)/L0 折算，位移误差 O(ε0²)。ε0=1% 时单根索差 1 mm 量级，
//     **索承体系不要用**。
//   - 非线性（fem_3d_nl.hpp 的 solveModel3DStagesBackwardNonlinear）：
//     共转列式，索直接读 e.L0，与正装同精度。无应力状态法应该用这个。
//
// 未覆盖（如实标明，不静默少算）：
//   - 预应力束（*PRESTRESS）：倒拆不施加，含束模型请配合正装使用；
//   - 徐变 / 收缩 / 温度：与 2D 倒拆同口径，均不施加（时变效应不可逆）；
//   - 索鞍滑移重分配：分段 L0 视为恒定，悬索桥请走 cable_solver 的总长守恒口径。

// 倒拆的累计状态：阶段 k 末"有哪些单元在、有哪些荷载"。
struct StageCumulative3D {
    std::vector<Model3D::Stage3D> stages;                      // 已按 id 升序
    std::vector<std::vector<char>> activeAfter;                // [k][单元下标]
    std::vector<std::vector<std::tuple<int, int, double>>> loadsAfter;
    std::vector<std::vector<Model3D::ElemLoad3D>> elemLoadsAfter;
    std::vector<std::vector<Model3D::GravityLoad3D>> gravityLoadsAfter;
    std::map<int, std::vector<std::pair<int, double>>> l0Decl;  // 单元 -> [(k, L0)]
};

inline StageCumulative3D buildStageCumulative3D(const Model3D& m) {
    if (m.stages.empty())
        throw std::runtime_error("倒拆需要施工阶段 *STAGE");
    for (const auto& st : m.stages)
        if (stageHasTemperature3D(st))
            throw std::runtime_error(
                "三维倒拆暂不支持阶段温度（*STAGE_TEMP_PROFILE / *STAGE_TEMPERATURE / "
                "*STAGE_ELEMENT_TEMPERATURE）；温度作用需按正装阶段输入");
    for (const auto& st : m.stages)
        if (!st.prestressRelease.empty() || !st.prestressReactivate.empty())
            throw std::runtime_error(
                "三维倒拆暂不支持阶段预应力放张/重新激活（PRESTRESS_OFF/PRESTRESS_ON）；"
                "请使用正装阶段求解");
    StageCumulative3D c;
    c.stages = m.stages;
    std::sort(c.stages.begin(), c.stages.end(),
              [](const Model3D::Stage3D& a, const Model3D::Stage3D& b) { return a.id < b.id; });
    const int n = static_cast<int>(c.stages.size());

    std::map<int, std::size_t> eIdx;
    for (std::size_t i = 0; i < m.elements.size(); ++i) eIdx[m.elements[i].id] = i;

    c.activeAfter.resize(n);
    c.loadsAfter.resize(n);
    c.elemLoadsAfter.resize(n);
    c.gravityLoadsAfter.resize(n);
    std::vector<char> act(m.elements.size(), 0);
    std::vector<std::tuple<int, int, double>> ld;
    std::vector<Model3D::ElemLoad3D> ldElem;
    std::vector<Model3D::GravityLoad3D> ldGravity;
    StageGravityState3D gravityState;

    for (int k = 0; k < n; ++k) {
        const auto& st = c.stages[k];
        if (!st.tensions.empty())
            throw std::runtime_error(
                "倒拆不支持 *STAGE 的 TENSION=：它是「迭代 L0 命中目标索力」的"
                "正问题，与倒拆方向相反。请先用正装求出 L0，再改用 L0= 给下料长度");
        for (int id : st.activate) {
            auto it = eIdx.find(id);
            if (it == eIdx.end())
                throw std::runtime_error("倒拆：阶段 " + std::to_string(st.id)
                                         + " 激活了不存在单元 " + std::to_string(id));
            act[it->second] = 1;
        }
        for (int id : st.deactivate) {
            auto it = eIdx.find(id);
            if (it == eIdx.end())
                throw std::runtime_error("倒拆：阶段 " + std::to_string(st.id)
                                         + " 钝化了不存在单元 " + std::to_string(id));
            act[it->second] = 0;
        }
        // *STAGE_UNLOAD：先按 (node,dof) 移除此前累计阶段荷载，再加入本阶段
        // loads。倒拆按各阶段末累计荷载快照反求状态，因此这里处理卸荷后，
        // 线性/非线性倒拆都自动沿用正确的阶段累计荷载。
        for (const auto& [un, ud] : st.unloadNodeDofs) {
            ld.erase(std::remove_if(ld.begin(), ld.end(),
                                    [un, ud](const std::tuple<int, int, double>& t) {
                                        return std::get<0>(t) == un && std::get<1>(t) == ud;
                                    }), ld.end());
        }
        ld.insert(ld.end(), st.loads.begin(), st.loads.end());
        // *STAGE_ELEMENT_LOAD / *STAGE_UNLOAD ELEM=：阶段末累计单元分布荷载快照。
        for (int eid : st.unloadElems) {
            auto it = eIdx.find(eid);
            if (it == eIdx.end())
                throw std::runtime_error("倒拆：阶段 " + std::to_string(st.id)
                                         + " 的 ELEM= 卸荷引用了不存在单元 "
                                         + std::to_string(eid));
            if (!act[it->second])
                throw std::runtime_error("倒拆：阶段 " + std::to_string(st.id)
                                         + " 的 ELEM= 卸荷引用了未激活单元 "
                                         + std::to_string(eid));
            ldElem.erase(std::remove_if(ldElem.begin(), ldElem.end(),
                                        [eid](const Model3D::ElemLoad3D& el) {
                                            return el.e1 == eid || el.e2 == eid;
                                        }), ldElem.end());
        }
        for (const auto& el : normalizedStageElemLoads3D(st)) {
            auto it = eIdx.find(el.e1);
            if (it == eIdx.end())
                throw std::runtime_error("倒拆：阶段 " + std::to_string(st.id)
                                         + " 的单元分布荷载引用了不存在单元 "
                                         + std::to_string(el.e1));
            if (!act[it->second])
                throw std::runtime_error("倒拆：阶段 " + std::to_string(st.id)
                                         + " 的单元分布荷载引用了未激活单元 "
                                         + std::to_string(el.e1));
            ldElem.push_back(el);
        }
        // *STAGE_GRAVITY / *STAGE_SELF_WEIGHT：各阶段末累计重力/自重快照。
        for (const auto& gl : advanceStageGravity3D(
                 m, act, st, gravityState,
                 "倒拆：阶段 " + std::to_string(st.id)))
            ldGravity.push_back(gl);
        for (const auto& [eid, v] : st.unstrained) {
            if (v <= 0.0)
                throw std::runtime_error("倒拆：阶段 " + std::to_string(st.id)
                                         + " 的 L0= 必须为正");
            c.l0Decl[eid].push_back({k, v});
        }
        c.activeAfter[k] = act;
        c.loadsAfter[k] = ld;
        c.elemLoadsAfter[k] = ldElem;
        c.gravityLoadsAfter[k] = ldGravity;
    }
    return c;
}

// 阶段 k 末的模型：累计单元 + 累计荷载 + 该阶段及之前最后一次声明的 L0。
inline Model3D stageModelAt3D(const Model3D& m, const StageCumulative3D& c, int k) {
    Model3D mc;
    mc.nodes = m.nodes;
    mc.constraints = m.constraints;
    mc.loads = c.loadsAfter[k];
    mc.elemLoads = c.elemLoadsAfter[k];
    mc.gravityLoads = c.gravityLoadsAfter[k];
    mc.shear3d = m.shear3d;
    // 阶段模型不接受顶层 *GRAVITY/*SELF_WEIGHT；阶段重力/自重已由上面
    // gravityLoadsAfter 按单元展开，不能再用 m.g 对当前激活单元整体重算。
    mc.g = Vec3(0.0, 0.0, 0.0);
    for (std::size_t i = 0; i < m.elements.size(); ++i) {
        if (!c.activeAfter[k][i]) continue;
        Element3D e = m.elements[i];
        auto it = c.l0Decl.find(e.id);
        if (it != c.l0Decl.end()) {
            bool has = false;
            double v = e.L0;
            for (const auto& [k0, l0] : it->second)
                if (k0 <= k) { v = l0; has = true; }
            if (has) e.L0 = v;
        }
        mc.elements.push_back(e);
    }
    constrainDisconnected3D(mc);
    return mc;
}

inline std::vector<StageResult3D> solveModel3DStagesBackward(const Model3D& m) {
    if (!m.tempProfiles.empty())
        throw std::runtime_error("三维倒拆不支持顶层 *TEMP_PROFILE");
    for (const auto& st : m.stages)
        if (stageHasTemperature3D(st))
            throw std::runtime_error(
                "三维倒拆暂不支持阶段温度（*STAGE_TEMP_PROFILE / *STAGE_TEMPERATURE / "
                "*STAGE_ELEMENT_TEMPERATURE）；温度作用需按正装阶段输入");
    for (const auto& st : m.stages)
        if (!st.addedConstraints.empty() || !st.removedConstraints.empty())
            throw std::runtime_error(
                "三维倒拆暂不支持 *STAGE_BOUNDARY/*STAGE_UNBOUNDARY（阶段支座变换需按正装阶段输入）");
    const StageCumulative3D c = buildStageCumulative3D(m);
    const int n = static_cast<int>(c.stages.size());
    std::vector<StageResult3D> out;
    out.reserve(n);
    for (int k = n - 1; k >= 0; --k) {
        Model3D mc = stageModelAt3D(m, c, k);
        const DofMap3D dm = buildDofMap3D(mc);
        // 线性杆的 ε0 必须用**参考几何**弦长：它是「零应力状态相对参考构形
        // 的应变」，是常量。若拿变形后弦长回代会形成正反馈
        // （ε0↑→u↑→Ln↓→ε0↓），实测直接振荡到无意义的正值。
        for (auto& e : mc.elements) {
            if (e.type != "CABLE" || e.L0 <= 0.0) continue;
            const double Lref = (mc.nodes.at(e.n2) - mc.nodes.at(e.n1)).norm();
            e.istrn = (Lref - e.L0) / e.L0;
        }
        const std::vector<double> U = solveModel3D(mc);
        auto gd = [&](int node) {
            double v[3] = {0.0, 0.0, 0.0};
            for (int q = 0; q < 3; ++q) {
                const int d = dm.safeDof(node, q);
                if (d >= 0 && d < static_cast<int>(U.size())) v[q] = U[d];
            }
            return Vec3(v[0], v[1], v[2]);
        };
        StageResult3D sr;
        sr.stage = c.stages[k].id;
        sr.U = U;
        sr.dm = dm;
        for (const auto& e : mc.elements) {
            if (e.type != "CABLE" || e.L0 <= 0.0) continue;
            CableStageState3D cs;
            cs.elem = e.id;
            cs.L0 = e.L0;
            const Vec3 dd = (mc.nodes.at(e.n2) + gd(e.n2)) - (mc.nodes.at(e.n1) + gd(e.n1));
            cs.chord = dd.norm();
            cs.T = cableTensionFromChord(cs.chord, cs.L0, e.E * e.A, e.w,
                                         std::hypot(dd.x(), dd.y()));
            sr.cables.push_back(cs);
        }
        out.push_back(sr);
    }
    return out;
}

struct Envelope3D {
    int id = 0;
    double Nmin = 0.0, Nmax = 0.0;
};

// 某阶段末单元是否仍激活。solveModel3DStages 输出 activeElems（升序）；
// 老式手工 StageResult3D 未提供时回退到自由度判据。
inline bool stageHasActiveElement3D(const StageResult3D& sr, int elemId) {
    if (!sr.hasActiveElems) return true;
    return std::binary_search(sr.activeElems.begin(), sr.activeElems.end(), elemId);
}

inline std::vector<Envelope3D> compute3DStageEnvelope(const Model3D& m,
                                                      const std::vector<StageResult3D>& stages) {
    std::map<int, Envelope3D> env;
    for (const auto& sr : stages) {
        const DofMap3D& dm = sr.dm;   // 必须用本阶段的映射
        Model3D ms = m;
        if (!sr.staticFallback) {
            ms.tempProfiles = sr.tempProfiles;
            ms.uniformTemp = sr.uniformTemp;
            ms.elemTemps = sr.elemTemps;
            ms.elemLoads = sr.elemLoads;
            ms.gravityLoads = sr.gravityLoads;
            ms.g = Vec3(0.0, 0.0, 0.0);
            ms.selfWeights.clear();
        }
        for (const auto& e : m.elements) {
            if (!stageHasActiveElement3D(sr, e.id)) continue;
            const int d1 = dm.safeDof(e.n1, 0), d2 = dm.safeDof(e.n2, 0);
            if (d1 < 0 || d2 < 0) continue;
            double dL = 0.0;
            double N = 0.0;
            if (e.type == "BEAM" && dm.safeDof(e.n1, 5) >= 0 && dm.safeDof(e.n2, 5) >= 0) {
                const Eigen::VectorXd fl = beam3DLocalEndForces(ms, dm, e, sr.U);
                N = -fl(0);
            } else {
                const Vec3 d = m.nodes.at(e.n2) - m.nodes.at(e.n1);
                const double L = std::max(d.norm(), 1e-12);
                const Vec3 c = d / L;
                for (int k = 0; k < 3; ++k)
                    dL += (sr.U[d2 + k] - sr.U[d1 + k]) * c(k);
                double thermalStrain = e.alpha * ms.uniformTemp;
                for (const auto& et : ms.elemTemps)
                    if (et.elem == e.id && upperAscii3(et.kind) == "UNIFORM")
                        thermalStrain += e.alpha * et.dT;
                N = e.E * e.A / L * dL - e.E * e.A * thermalStrain;
            }
            auto& r = env[e.id]; r.id = e.id;
            r.Nmin = std::min(r.Nmin, N); r.Nmax = std::max(r.Nmax, N);
        }
    }
    std::vector<Envelope3D> out;
    for (const auto& [id, r] : env) out.push_back(r);
    return out;
}

struct Camber3D {
    int node = 0, dof = 0;
    double camber = 0.0;
};

struct DisplacementEnvelope3D {
    int node = 0, dof = 0;
    double minVal = 0.0, maxVal = 0.0;
};

struct BeamEnvelope3D {
    int id = 0;
    double Nmin=0,Nmax=0,VyMin=0,VyMax=0,VzMin=0,VzMax=0;
    double Tmin=0,Tmax=0,MyMin=0,MyMax=0,MzMin=0,MzMax=0;
    double Bmin=0,Bmax=0;   // 双力矩（BEAM7 约束扭转）
    bool valid=false;
};

// 梁单元的局部杆端力：无分布荷载时 fl = Kl · (T · ug)；
// 有分布荷载/自重时须扣固端力 fl = Kl·(T·ug) − T·fe（对照 fem_2d.cpp:2932-2935）。
inline Eigen::VectorXd beam3DLocalEndForces(const Model3D& m, const DofMap3D& dm,
                                            const Element3D& e,
                                            const std::vector<double>& U) {
    Eigen::VectorXd ug(12);
    for (int k = 0; k < 6; ++k) {
        // 该阶段该节点可能只有 3 个平动自由度（梁尚未激活）→ 转动分量取 0。
        const int d1 = dm.safeDof(e.n1, k), d2 = dm.safeDof(e.n2, k);
        ug(k)     = (d1 >= 0 && d1 < static_cast<int>(U.size())) ? U[d1] : 0.0;
        ug(6 + k) = (d2 >= 0 && d2 < static_cast<int>(U.size())) ? U[d2] : 0.0;
    }
    const Vec3 p1 = m.nodes.at(e.n1), p2 = m.nodes.at(e.n2);
    const double L = (p2 - p1).norm();
    const auto T = beam3DTransformation(p1, p2);
    const auto Kl = beam3DStiffnessForElement(m, e, e.E, L);
    const Eigen::VectorXd fl = Kl * (T * ug);
    const Eigen::VectorXd fe = elementEquivalentLoad3D(m, e);  // 全局一致节点荷载
    if (!e.releases.empty()) {
        const Eigen::Matrix<double, 12, 1> Fq = T * fe;
        const BeamRelease3D rel = condenseBeamRelease3D(Kl, Fq, e.releases);
        const Eigen::Matrix<double, 12, 1> uloc = T * ug;
        const int nf = static_cast<int>(rel.freeLocal.size());
        const int nr = static_cast<int>(rel.relLocal.size());
        Eigen::VectorXd uf(nf), Fr(nr), ur(nr);
        for (int a = 0; a < nf; ++a)
            uf(a) = uloc(rel.freeLocal[static_cast<std::size_t>(a)]);
        for (int a = 0; a < nr; ++a)
            Fr(a) = Fq(rel.relLocal[static_cast<std::size_t>(a)]);
        ur = rel.KrrInv * (Fr - rel.Krf * uf);
        Eigen::Matrix<double, 12, 1> ul = Eigen::Matrix<double, 12, 1>::Zero();
        for (int a = 0; a < nf; ++a)
            ul(rel.freeLocal[static_cast<std::size_t>(a)]) = uf(a);
        for (int a = 0; a < nr; ++a)
            ul(rel.relLocal[static_cast<std::size_t>(a)]) = ur(a);
        Eigen::VectorXd fphys = Kl * ul - Fq;
        for (int r : rel.relLocal) fphys(r) = 0.0;
        return fphys;
    }
    // 零荷载时直接返回 fl，连"减零"都不做，保证旧基线逐位不变。
    if (fe.cwiseAbs().maxCoeff() == 0.0) return fl;
    return fl - T * fe;   // T 正交：T·(T^T·fef_local) = fef_local
}

// 7 自由度梁局部杆端力：fl = Kl · (T · ug)，14 分量含双力矩 B。
inline Eigen::VectorXd beam7LocalEndForces(const Model3D& m, const DofMap3D& dm,
                                           const Element3D& e,
                                           const std::vector<double>& U) {
    Eigen::VectorXd ug(14);
    for (int k = 0; k < 7; ++k) {
        const int d1 = dm.safeDof(e.n1, k), d2 = dm.safeDof(e.n2, k);
        ug(k)     = (d1 >= 0 && d1 < static_cast<int>(U.size())) ? U[d1] : 0.0;
        ug(7 + k) = (d2 >= 0 && d2 < static_cast<int>(U.size())) ? U[d2] : 0.0;
    }
    const Vec3 p1 = m.nodes.at(e.n1), p2 = m.nodes.at(e.n2);
    const double L = (p2 - p1).norm();
    const auto T = beam7Transformation(p1, p2);
    const auto Kl = beam7LocalStiffness(e.E, e.A, e.Iy, e.Iz, e.J, e.G, e.Iw, L);
    return Kl * (T * ug);
}

// 徐变阶段的 K·Δu 含徐变变形。截面应力要扣掉本阶段等效荷载。
inline Eigen::VectorXd withoutCreepRelax(
    const Eigen::VectorXd& fl,
    const std::map<int, std::array<double, 12>>& relax, int eid) {
    const auto it = relax.find(eid);
    if (it == relax.end()) return fl;
    Eigen::VectorXd out = fl;
    const int n = std::min(12, static_cast<int>(out.size()));
    for (int i = 0; i < n; ++i)
        out(i) -= it->second[static_cast<std::size_t>(i)];
    return out;
}

// 累积一个截面内力样本（首个样本初始化，避免 0 初值吞掉负值极值）。
static inline void accumBeamEnv(BeamEnvelope3D& r,
                                double N, double Vy, double Vz, double T,
                                double My, double Mz, double B = 0.0) {
    if (!r.valid) {
        r.Nmin = r.Nmax = N;
        r.VyMin = r.VyMax = Vy;
        r.VzMin = r.VzMax = Vz;
        r.Tmin = r.Tmax = T;
        r.MyMin = r.MyMax = My;
        r.MzMin = r.MzMax = Mz;
        r.Bmin = r.Bmax = B;
        r.valid = true;
        return;
    }
    r.Nmin = std::min(r.Nmin, N);   r.Nmax = std::max(r.Nmax, N);
    r.VyMin = std::min(r.VyMin, Vy); r.VyMax = std::max(r.VyMax, Vy);
    r.VzMin = std::min(r.VzMin, Vz); r.VzMax = std::max(r.VzMax, Vz);
    r.Tmin = std::min(r.Tmin, T);   r.Tmax = std::max(r.Tmax, T);
    r.MyMin = std::min(r.MyMin, My); r.MyMax = std::max(r.MyMax, My);
    r.MzMin = std::min(r.MzMin, Mz); r.MzMax = std::max(r.MzMax, Mz);
    r.Bmin = std::min(r.Bmin, B);   r.Bmax = std::max(r.Bmax, B);
}

inline std::vector<BeamEnvelope3D> compute3DBeamEnvelope(
    const Model3D& m, const std::vector<StageResult3D>& stages) {
    std::map<int, BeamEnvelope3D> env;
    for (const auto& sr : stages) {
        const DofMap3D& dm = sr.dm;   // 必须用本阶段的映射
        Model3D ms = m;
        if (!sr.staticFallback) {
            ms.tempProfiles = sr.tempProfiles;
            ms.uniformTemp = sr.uniformTemp;
            ms.elemTemps = sr.elemTemps;
            ms.elemLoads = sr.elemLoads;
            ms.gravityLoads = sr.gravityLoads;
            ms.g = Vec3(0.0, 0.0, 0.0);
            ms.selfWeights.clear();
        }
        for (const auto& e : m.elements) {
            if (e.type != "BEAM" && e.type != "BEAM7") continue;
            if (!stageHasActiveElement3D(sr, e.id)) continue;
            // 本阶段该梁是否激活：两端节点都得有转动自由度（6 自由度）才算。
            if (dm.safeDof(e.n1, 5) < 0 || dm.safeDof(e.n2, 5) < 0) continue;
            auto& r = env[e.id]; r.id = e.id;
            if (e.type == "BEAM7") {
                const Eigen::VectorXd fl = withoutCreepRelax(
                    beam7LocalEndForces(m, dm, e, sr.U), sr.creepRelax, e.id);
                accumBeamEnv(r, -fl(0),  fl(1),  fl(2), -fl(3), -fl(4), -fl(5), -fl(6));   // i 端
                accumBeamEnv(r,  fl(7), -fl(8), -fl(9),  fl(10), fl(11), fl(12), fl(13)); // j 端
            } else {
                const Eigen::VectorXd fl = withoutCreepRelax(
                    beam3DLocalEndForces(ms, dm, e, sr.U), sr.creepRelax, e.id);
                // 截面内力（成员端力，两端同一约定）：
                //   N(受拉正) = -fl(0) / +fl(6)
                //   Vy,Vz     = +fl(1) / -fl(7), +fl(2) / -fl(8)
                //   T(扭转)   = -fl(3) / +fl(9)
                //   My,Mz     = -fl(4)/+fl(10), -fl(5)/+fl(11)   (下侧受拉正)
                accumBeamEnv(r, -fl(0),  fl(1),  fl(2), -fl(3), -fl(4), -fl(5));  // i 端
                accumBeamEnv(r,  fl(6), -fl(7), -fl(8),  fl(9),  fl(10), fl(11)); // j 端
            }
        }
    }
    std::vector<BeamEnvelope3D> out;
    for (auto& [id, r] : env) out.push_back(r);
    return out;
}

// 成桥态（最后一个施工阶段）的梁端内力：运营期荷载组合的基准。
// 实现放在 beamEndForcesAt 之后（见前文 LiveBeamEnvelope3D 一节），
// 这里只留一条指向，避免把工具函数提前声明得七零八落。

// 成桥态位移：阶段包络里同样混着半成品构型，运营期挠度组合要用单一状态。
// 成桥态位移：同样是**各阶段累加**（理由见 compute3DFinalStageBeamForces）。
// 每个阶段按自己的自由度映射取值——同一节点在只连桁架的阶段有 3 个自由度、
// 接上梁后变 6 个，两个阶段的全局编号根本不同，拿最后阶段的映射去索引前一
// 阶段的 U 会读错自由度。
inline std::vector<DisplacementEnvelope3D> compute3DFinalStageDisplacement(
    const Model3D& m, const std::vector<StageResult3D>& stages) {
    std::vector<DisplacementEnvelope3D> out;
    if (stages.empty()) return out;
    const DofMap3D& dmLast = stages.back().dm;
    for (const auto& [id, x] : m.nodes) {
        const int nd = dmLast.count(id);
        for (int k = 0; k < nd; ++k) {
            double sum = 0.0;
            for (const auto& s : stages) {
                const int d = s.dm.safeDof(id, k);
                if (d < 0 || d >= static_cast<int>(s.U.size())) continue;
                sum += s.U[d];
            }
            DisplacementEnvelope3D e;
            e.node = id; e.dof = k + 1; e.minVal = sum; e.maxVal = sum;
            out.push_back(e);
        }
    }
    return out;
}

inline std::vector<DisplacementEnvelope3D> compute3DDisplacementEnvelope(
    const Model3D& m, const std::vector<StageResult3D>& stages) {    // 用"最后一个阶段"的映射决定输出哪些自由度；每个阶段再用它自己的映射取值。
    // 未激活阶段的自由度视为 0（该阶段此节点还没参与受力）。
    const DofMap3D dmLast = stages.empty() ? buildDofMap3D(m) : stages.back().dm;
    std::vector<DisplacementEnvelope3D> out;
    for (const auto& [id, x] : m.nodes) {
        const int nd = dmLast.count(id);
        for (int k = 0; k < nd; ++k) {
            double mn = 1e300, mx = -1e300;
            bool seen = false;
            for (const auto& s : stages) {
                const int d = s.dm.safeDof(id, k);
                if (d < 0 || d >= static_cast<int>(s.U.size())) continue;
                const double v = s.U[d];
                if (!seen) { mn = v; mx = v; seen = true; }
                else { mn = std::min(mn, v); mx = std::max(mx, v); }
            }
            if (!seen) { mn = 0.0; mx = 0.0; }
            out.push_back({id, k + 1, mn, mx});
        }
    }
    return out;
}

} // namespace fem
