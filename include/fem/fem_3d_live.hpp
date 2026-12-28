#pragma once

// 车道扫描/影响面/切线刚度影响线扫描。2026-12-28 自 fem_3d.hpp 拆出（内容逐行未改）。
#include "fem_3d_stages.hpp"

namespace fem {

// ==================== 车道扫描（一次分解，多次回代）====================
//
// 旧实现对每个加载位置都重新装配并重新分解一次总体矩阵，而 K 完全相同、
// 只有右端项相差一个单位荷载。这里装配一次、分解一次，之后只做回代。
template <class F>
inline void scanLane3D(const Model3D& m, const Model3D::Lane3D& lane, F&& f,
                       SolverType type = SolverType::SimplicialLDLT) {
    Model3D bare = m;
    bare.loads.clear();                    // 影响线只反映单位荷载的增量
    const Assembled3D a = assembleModel3D(bare);
    const Factorization3D fac(a.K, type);
    const std::vector<double> Ubase = toStdVec(fac.solve(a.F));

    Eigen::VectorXd Fk(a.F.size());
    for (std::size_t k = 0; k < lane.nodes.size(); ++k) {
        Fk = a.F;
        const int d = a.dm.safeDof(lane.nodes[k], lane.dof - 1);
        // 加载点若被约束，单位荷载直接由支座承担，对结构无影响。
        if (d >= 0 && !a.isConstrained[d]) Fk(d) += 1.0;
        f(k, toStdVec(fac.solve(Fk)), Ubase);
    }
}

inline std::vector<double> compute3DInfluence(const Model3D& m,
                                              const Model3D::Influence3D& spec,
                                              const Model3D::Lane3D& lane) {
    const DofMap3D dm = buildDofMap3D(m);
    const int dResp = dm.safeDof(spec.node, spec.dof - 1);
    if (dResp < 0)
        throw std::runtime_error("三维影响线：响应自由度不存在（节点 " +
                                std::to_string(spec.node) + " dof " +
                                std::to_string(spec.dof) + "）");

    std::vector<double> eta(lane.nodes.size(), 0.0);
    scanLane3D(m, lane,
               [&](std::size_t k, const std::vector<double>& U, const std::vector<double>& Ub) {
                   eta[k] = U[dResp] - Ub[dResp];
               });
    return eta;
}

inline std::vector<double> compute3DBeamAxialInfluence(const Model3D& m,
                                                       int elemId,
                                                       const Model3D::Lane3D& lane) {
    const Element3D* target = nullptr;
    for (const auto& e : m.elements) if (e.id == elemId) { target = &e; break; }
    if (!target) throw std::runtime_error("三维梁单元不存在");

    const DofMap3D dm = buildDofMap3D(m);
    const Vec3 d0 = m.nodes.at(target->n2) - m.nodes.at(target->n1);
    const double L = std::max(d0.norm(), 1e-12);
    const Vec3 c = d0 / L;

    auto axial = [&](const std::vector<double>& U) {
        double dl = 0.0;
        for (int k = 0; k < 3; ++k)
            dl += (U[dm.dof(target->n2, k)] - U[dm.dof(target->n1, k)]) * c(k);
        return target->E * target->A / L * dl;
    };

    std::vector<double> eta(lane.nodes.size(), 0.0);
    scanLane3D(m, lane,
               [&](std::size_t k, const std::vector<double>& U, const std::vector<double>& Ub) {
                   eta[k] = axial(U) - axial(Ub);
               });
    return eta;
}

// 梁端截面内力（12/14 自由度统一）：N 轴力、Vy/Vz 剪力、T 扭矩、
// My/Mz 弯矩、B 双力矩（仅 BEAM7）。
struct BeamEndForces {
    double N = 0.0, Vy = 0.0, Vz = 0.0, T = 0.0, My = 0.0, Mz = 0.0, B = 0.0;
};

// 从局部杆端力向量取出 i 端（end=1）或 j 端（end=2）的截面内力。
inline BeamEndForces beamEndForcesAt(const Eigen::VectorXd& fl, int dofsPerElem, int end) {
    BeamEndForces f;
    if (dofsPerElem == 14) {
        if (end == 1) {
            f.N = -fl(0); f.Vy = fl(1); f.Vz = fl(2); f.T = -fl(3);
            f.My = -fl(4); f.Mz = -fl(5); f.B = -fl(6);
        } else {
            f.N = fl(7); f.Vy = -fl(8); f.Vz = -fl(9); f.T = fl(10);
            f.My = fl(11); f.Mz = fl(12); f.B = fl(13);
        }
    } else {
        if (end == 1) {
            f.N = -fl(0); f.Vy = fl(1); f.Vz = fl(2); f.T = -fl(3);
            f.My = -fl(4); f.Mz = -fl(5);
        } else {
            f.N = fl(6); f.Vy = -fl(7); f.Vz = -fl(8); f.T = fl(9);
            f.My = fl(10); f.Mz = fl(11);
        }
    }
    return f;
}

// 梁单元内力/应力影响线的统一实现：extractor 从梁端截面内力取出关注分量。
inline std::vector<double> compute3DBeamResponseInfluence(
    const Model3D& m, int elemId, int end,
    const std::function<double(const BeamEndForces&, const Element3D&)>& extract,
    const Model3D::Lane3D& lane) {
    const Element3D* target = nullptr;
    for (const auto& e : m.elements) if (e.id == elemId) { target = &e; break; }
    if (!target || (target->type != "BEAM" && target->type != "BEAM7"))
        throw std::runtime_error("三维梁单元不存在: " + std::to_string(elemId));

    const bool is7 = (target->type == "BEAM7");
    const int dpe = is7 ? 14 : 12;
    const DofMap3D dm = buildDofMap3D(m);
    std::vector<double> eta(lane.nodes.size(), 0.0);
    scanLane3D(m, lane,
               [&](std::size_t k, const std::vector<double>& U, const std::vector<double>& Ub) {
                   const Eigen::VectorXd fl  = is7 ? beam7LocalEndForces(m, dm, *target, U)
                                                   : beam3DLocalEndForces(m, dm, *target, U);
                   const Eigen::VectorXd flb = is7 ? beam7LocalEndForces(m, dm, *target, Ub)
                                                   : beam3DLocalEndForces(m, dm, *target, Ub);
                   eta[k] = extract(beamEndForcesAt(fl, dpe, end), *target)
                          - extract(beamEndForcesAt(flb, dpe, end), *target);
               });
    return eta;
}

inline std::vector<double> compute3DBeamMomentInfluence(const Model3D& m, int elemId,
                                                        const std::string& comp, int end,
                                                        const Model3D::Lane3D& lane) {
    if (comp != "MY" && comp != "MZ")
        throw std::runtime_error("未知弯矩分量: " + comp);
    return compute3DBeamResponseInfluence(m, elemId, end,
        [comp](const BeamEndForces& f, const Element3D&) {
            return (comp == "MY") ? f.My : f.Mz;
        }, lane);
}

inline std::vector<double> compute3DBeamShearInfluence(const Model3D& m, int elemId,
                                                       const std::string& comp, int end,
                                                       const Model3D::Lane3D& lane) {
    if (comp != "VY" && comp != "VZ")
        throw std::runtime_error("未知剪力分量: " + comp);
    return compute3DBeamResponseInfluence(m, elemId, end,
        [comp](const BeamEndForces& f, const Element3D&) {
            return (comp == "VY") ? f.Vy : f.Vz;
        }, lane);
}

inline std::vector<double> compute3DBeamBimomentInfluence(const Model3D& m, int elemId, int end,
                                                          const Model3D::Lane3D& lane) {
    return compute3DBeamResponseInfluence(m, elemId, end,
        [](const BeamEndForces& f, const Element3D&) { return f.B; }, lane);
}

inline std::vector<double> compute3DBeamStressInfluence(const Model3D& m, int elemId,
                                                        const std::string& comp, int end,
                                                        const Model3D::Lane3D& lane) {
    return compute3DBeamResponseInfluence(m, elemId, end,
        [comp](const BeamEndForces& f, const Element3D& e) {
            if (comp == "TORSION") {
                if (e.Wt <= 0)
                    throw std::runtime_error("梁扭转剪应力需要 WT（扭转截面模量）");
                return f.T / e.Wt;   // τ = T / Wt
            }
            if (comp == "TOP" || comp == "BOT" || comp == "MAX" || comp == "MIN") {
                if (e.Wtop <= 0 || e.Wbot <= 0)
                    throw std::runtime_error("梁应力需要 WT/WB");
            }
            if (comp == "LEFT" || comp == "RIGHT" || comp == "MAX" || comp == "MIN") {
                if (e.Wy <= 0)
                    throw std::runtime_error("梁水平应力需要 WY");
            }
            if (comp == "TOP")   return f.N / e.A - f.Mz / e.Wtop;
            if (comp == "BOT")   return f.N / e.A + f.Mz / e.Wbot;
            if (comp == "LEFT")  return f.N / e.A - f.My / e.Wy;
            if (comp == "RIGHT") return f.N / e.A + f.My / e.Wy;
            // MAX/MIN：四角点组合应力
            const double s1 = f.N / e.A - f.Mz / e.Wtop - f.My / e.Wy;  // 左上
            const double s2 = f.N / e.A - f.Mz / e.Wtop + f.My / e.Wy;  // 右上
            const double s3 = f.N / e.A + f.Mz / e.Wbot - f.My / e.Wy;  // 左下
            const double s4 = f.N / e.A + f.Mz / e.Wbot + f.My / e.Wy;  // 右下
            if (comp == "MAX") return std::max(std::max(s1, s2), std::max(s3, s4));
            return std::min(std::min(s1, s2), std::min(s3, s4));   // MIN
        }, lane);
}

// ==================== 影响面 ====================

// 由纵向节点 xn 与横向节点 yn 确定网格交点处的节点号。
// 交点定义为坐标为 ( nodes[xn].x, nodes[yn].y ) 的节点。
//
// 旧实现的内层循环完全不使用 yn，"影响面"实际是同一条一维影响线被复制
// N 遍，横向维度从未生效，得到的包络值是错的。
inline int surfaceGridNode(const Model3D& m, int xn, int yn) {
    const auto itx = m.nodes.find(xn);
    const auto ity = m.nodes.find(yn);
    if (itx == m.nodes.end() || ity == m.nodes.end())
        throw std::runtime_error("LANE_SURFACE_3D 引用了不存在的节点");
    const double targetX = itx->second.x();
    const double targetY = ity->second.y();

    double span = 1.0;
    for (const auto& [id, p] : m.nodes)
        span = std::max(span, std::max(std::abs(p.x()), std::abs(p.y())));
    const double tol = 1e-6 * std::max(1.0, span);

    int best = -1;
    double bestD2 = 0.0;
    for (const auto& [id, p] : m.nodes) {
        const double dx = p.x() - targetX;
        const double dy = p.y() - targetY;
        const double d2 = dx * dx + dy * dy;
        if (best < 0 || d2 < bestD2) { bestD2 = d2; best = id; }
    }
    if (best < 0 || std::sqrt(bestD2) > tol)
        throw std::runtime_error(
            "LANE_SURFACE_3D 需要规则的节点网格：找不到坐标 (" +
            std::to_string(targetX) + ", " + std::to_string(targetY) + ") 处的节点");
    return best;
}

inline std::vector<std::tuple<int,int,double>> compute3DInfluenceSurface(
    const Model3D& m, const Model3D::Influence3D& spec,
    const Model3D::LaneSurface3D& surface) {
    const DofMap3D dm = buildDofMap3D(m);
    const int dResp = dm.safeDof(spec.node, spec.dof - 1);
    if (dResp < 0)
        throw std::runtime_error("三维影响面：响应自由度不存在");

    // 预计算每个 (纵向, 横向) 组合对应的实际加载节点。
    struct Cell { int xn, yn, node; };
    std::vector<Cell> cells;
    cells.reserve(surface.xNodes.size() * surface.yNodes.size());
    for (int yn : surface.yNodes)
        for (int xn : surface.xNodes)
            cells.push_back({xn, yn, surfaceGridNode(m, xn, yn)});

    Model3D bare = m;
    bare.loads.clear();
    const Assembled3D a = assembleModel3D(bare);
    const Factorization3D fac(a.K);
    const std::vector<double> Ubase = toStdVec(fac.solve(a.F));
    const double baseResp = Ubase[dResp];

    std::vector<std::tuple<int,int,double>> out;
    out.reserve(cells.size());
    Eigen::VectorXd Fk(a.F.size());
    for (const auto& cell : cells) {
        Fk = a.F;
        const int d = a.dm.safeDof(cell.node, surface.dof - 1);
        if (d >= 0 && !a.isConstrained[d]) Fk(d) += 1.0;
        const std::vector<double> U = toStdVec(fac.solve(Fk));
        out.push_back({cell.xn, cell.yn, U[dResp] - baseResp});
    }
    return out;
}

inline std::pair<double,double> envelope3DFromSurface(
    const Model3D::LaneSurface3D& surface,
    const std::vector<std::tuple<int,int,double>>& vals) {
    // 每个纵向位置取所有横向位置中的最不利值（影响面的标准用法）。
    std::map<int, double> perXMax, perXMin;
    std::map<int, bool> seen;
    for (auto [xn, yn, v] : vals) {
        if (!seen[xn]) {
            perXMax[xn] = v; perXMin[xn] = v; seen[xn] = true;
        } else {
            perXMax[xn] = std::max(perXMax[xn], v);
            perXMin[xn] = std::min(perXMin[xn], v);
        }
    }

    // 旧实现用 std::map 的默认值 0 做初值，负值影响线会被 max(0, v) 吞掉，
    // 负向车道荷载（如 Q=-10）算出的包络恒为 0。这里改用真实极值初始化。
    double pos = 0.0, neg = 0.0;
    double globalMax = -1e300, globalMin = 1e300;
    for (const auto& [xn, mx] : perXMax) {
        const double mn = perXMin[xn];
        const double vsel = (surface.q >= 0.0) ? mx : mn;   // 均布荷载取同向最不利
        if (vsel > 0.0) pos += vsel; else neg += vsel;
        globalMax = std::max(globalMax, mx);
        globalMin = std::min(globalMin, mn);
    }

    const double qMaxArea = (surface.q >= 0.0) ? pos : neg;
    const double qMinArea = (surface.q >= 0.0) ? neg : pos;
    const double pMaxOrd  = (surface.p >= 0.0) ? globalMax : globalMin;
    const double pMinOrd  = (surface.p >= 0.0) ? globalMin : globalMax;

    double factor = surface.reduction;
    // 仅在 reduction 为默认值 1.0 且 laneCount>1 时，按规范自动折减；
    // 用户显式指定了 REDUCTION= 则完全尊重用户输入，不再覆盖。
    if (factor == 1.0 && surface.laneCount > 1) {
        factor = jtgD60LaneReduction(surface.laneCount);
    }

    return {surface.impact * factor * (surface.q * qMaxArea + surface.p * pMaxOrd),
            surface.impact * factor * (surface.q * qMinArea + surface.p * pMinOrd)};
}

// 车道各加载位置的积分权重（梯形法则）。
//
// 为什么必须有这一步：线荷载 q 的效应是 ∫q·η dx，而影响线只在离散节点上
// 有值。直接 Ση 等于假设"每个节点代表单位长度"，量纲少了一个 m——
// q·Ση 得到的是 N 而不是 N·m，数值上偏小一个节点间距（本项目 2.5 m）。
// 实测：中跨跨中单元，活载弯矩 q 项 72 kN·m（错）对 181 kN·m（对）；
// 位移包络同样小 2.5 倍（−2.72 mm 应为 −6.8 mm）。
//
// 集中力 p 只在最不利的一个位置作用，取影响线最大竖标即可，不乘权重。
inline std::vector<double> laneWeights3D(const Model3D& m,
                                         const Model3D::Lane3D& lane) {
    const std::size_t n = lane.nodes.size();
    std::vector<double> w(n, 0.0);
    if (n == 0) return w;
    if (n == 1) { w[0] = 1.0; return w; }
    auto seg = [&](std::size_t i, std::size_t j) {
        const Vec3& a = m.nodes.at(lane.nodes[i]);
        const Vec3& b = m.nodes.at(lane.nodes[j]);
        const Vec3 d = b - a;
        return std::sqrt(d.x() * d.x() + d.y() * d.y() + d.z() * d.z());
    };
    // 端点只取梁内的半段。若再向外镜像半段，总长度变成 L 加两个半跨，
    // 简支跨中弯矩碰巧不受影响（支座处影响线为 0），悬臂固端弯矩会被放大。
    for (std::size_t i = 0; i < n; ++i) {
        const double left = (i > 0) ? 0.5 * seg(i - 1, i) : 0.0;
        const double right = (i + 1 < n) ? 0.5 * seg(i, i + 1) : 0.0;
        w[i] = left + right;
    }
    return w;
}

inline std::pair<double,double> envelope3DFromInfluence(const Model3D& m,
                                                        const Model3D::Lane3D& lane,
                                                        const std::vector<double>& eta) {
    const std::vector<double> w = laneWeights3D(m, lane);
    double pos=0,neg=0,maxv=-1e300,minv=1e300;
    for (std::size_t i=0;i<eta.size();++i) {
        const double wi = (i < w.size()) ? w[i] : 0.0;
        if (eta[i]>0) pos += eta[i]*wi; else neg += eta[i]*wi;
        maxv=std::max(maxv,eta[i]); minv=std::min(minv,eta[i]);
    }
    const double qMaxArea = lane.q>=0 ? pos : neg;
    const double qMinArea = lane.q>=0 ? neg : pos;
    const double pMaxOrd = lane.p>=0 ? maxv : minv;
    const double pMinOrd = lane.p>=0 ? minv : maxv;
    // 横向分布系数 = 车道数 × 多车道横向折减 × 偏载增大。单梁模型算不出
    // 严格横向影响面（横向只有一个节点），规范上用横向分布系数把多车道
    // 并排布载 + 偏载放大折进纵向影响线包络。单车道默认值 (1,1.0) 退化为
    // 旧的 impact·reduction 乘子。
    const double factor = lane.impact * lane.reduction
                        * static_cast<double>(lane.laneCount) * lane.eccentricity;
    return {factor*(lane.q*qMaxArea + lane.p*pMaxOrd),
            factor*(lane.q*qMinArea + lane.p*pMinOrd)};
}

struct StageLiveEnvelope3D {
    int stage = 0;
    double maxVal = 0.0, minVal = 0.0;
};

// IMPACT 缺省（=1）时由竖向基频自动填 1+μ。显式写成非 1 的倍数则尊重手动值。
// 冲击系数只用于**内力/应力包络**（承载力组合）；位移包络不计冲击，见
// compute3DStageLiveEnvelope。两处用同一套 resolveLaneImpact3D 求 f1/μ，系数一致。
struct LaneImpact3D {
    double f1 = 0.0;
    double mu = 0.0;
    double factor = 1.0;
    bool automatic = false;
};

inline LaneImpact3D resolveLaneImpact3D(const Model3D& mc, const SparseMat3D* Kt = nullptr) {
    // 模态/屈曲现在通过释放凝聚支持端部释放；但若含释放模型的模态仍失败
    // （例如无质量），不能沿用非释放模型的静默回退把 IMPACT 当成 1.0。
    bool hasReleases = false;
    for (const auto& e : mc.elements)
        if (!e.releases.empty()) { hasReleases = true; break; }
    LaneImpact3D autoImp;
    try {
        const ModalResult3D modal = computeNaturalFrequencies3D(mc, 8, Kt);
        const DofMap3D dmMod = buildDofMap3D(mc);
        double f1 = verticalBendingFrequency3D(mc, dmMod, modal);
        if (f1 < 0.0 && !modal.frequencies.empty()) f1 = modal.frequencies[0];
        if (f1 > 0.0) {
            autoImp.f1 = f1;
            autoImp.mu = jtgD60ImpactCoefficient(f1);
            autoImp.factor = 1.0 + autoImp.mu;
            autoImp.automatic = true;
        }
    } catch (const std::exception&) {
        if (hasReleases) throw;
        autoImp.automatic = false;
    }
    if (hasReleases && !autoImp.automatic)
        throw std::runtime_error(
            "三维梁端释放模型未能从模态分析得到有效基频，无法自动计算冲击系数；"
            "请检查质量与约束，或在 *LANE_3D 显式给出 IMPACT=1+μ（且不等于 1.0）");
    return autoImp;
}

inline std::vector<StageLiveEnvelope3D> compute3DStageLiveEnvelope(
    const Model3D& m, const Model3D::Influence3D& spec) {
    std::vector<StageLiveEnvelope3D> out;
    auto evalOne = [&](const Model3D& mc) {
        double maxAll = -1e300, minAll = 1e300;
        // 位移包络不计冲击：JTG D60-2015 表 4.3.2 的挠度限值针对汽车荷载
        // 本身（不计冲击），冲击系数只放大内力（承载力组合）。故这里把
        // lane.impact 压成 1.0，横向折减/偏载增大仍保留。基频也不用算。
        for (const auto& lane : m.lanes) {
            Model3D::Lane3D laneUse = lane;
            laneUse.impact = 1.0;
            auto eta = compute3DInfluence(mc, spec, lane);
            auto env = envelope3DFromInfluence(mc, laneUse, eta);
            maxAll = std::max(maxAll, env.first);
            minAll = std::min(minAll, env.second);
        }
        return std::pair<double, double>{maxAll, minAll};
    };
    if (m.stages.empty()) {
        Model3D mc = m;
        constrainDisconnected3D(mc);
        const auto [mx, mn] = evalOne(mc);
        out.push_back({1, mx, mn});
        return out;
    }
    std::vector<char> active(m.elements.size(),0);
    for (const auto& st : m.stages) {
        for (int id : st.activate)
            for (std::size_t i=0;i<m.elements.size();++i) if(m.elements[i].id==id) active[i]=1;
        for (int id : st.deactivate)
            for (std::size_t i=0;i<m.elements.size();++i) if(m.elements[i].id==id) active[i]=0;
        Model3D mc;
        mc.nodes=m.nodes; mc.constraints=m.constraints;
        mc.creepPhi=m.creepPhi; mc.creepChi=m.creepChi; mc.shrinkageEcs=m.shrinkageEcs;
        for (std::size_t i=0;i<m.elements.size();++i) if(active[i]) mc.elements.push_back(m.elements[i]);
        constrainDisconnected3D(mc);

        const auto [mx, mn] = evalOne(mc);
        out.push_back({st.id, mx, mn});
    }
    return out;
}

// 成桥态活载**内力**包络：位移包络拿不到承载力组合要用的 M、V。
//
// 只算最后一个阶段。前几个施工阶段的模型是残缺的（未激活跨的节点没有
// 单元、被 constrainDisconnected3D 约束掉），在其上布载得到的内力没有
// 物理意义——实测阶段 1 的跨中弯矩恒为 0，读起来像"活载不产生内力"。
// 运营期组合本来也只用成桥态。
//
// 为什么批量扫而不是调 compute3DBeamMomentInfluence：那个函数每次都对整条
// 车道扫一遍，逐个单元调用等于把同样的 180 次求解重复 222 遍。
// 这里一次扫描、所有单元同时填影响线，总成本与"一个单元"相同。
//
// 为什么两端分开算：梁端弯矩通常异号，若按位置挑"绝对值大的那端"，不同位置
// 会来自不同端，拼出一条非物理的影响线，再套 q·同号面积 + P·最大竖标
// 会把包络显著放大。这里对两端各求一条包络，最后取外包。
// 成桥态（各施工阶段累加）的梁端内力：运营期荷载组合的基准。
//
// 为什么不能拿 compute3DBeamEnvelope 的阶段包络来组合：逐跨施工的包络里
// 含"第 2 跨还没浇、第 1 跨悬臂端"这种临时构型的内力，它与运营期的活载
// 效应属于两个不同构型，极值相加没有物理意义。施工阶段验算用包络，
// 运营期组合用成桥态——两个问题不能共用一个数。
//
// **为什么必须逐阶段累加**（这条曾经错过）：每个阶段是独立求解的
// （solveModel3DStages 里 mc.loads = st.loads），所以 stages.back().U 只是
// "最后一个阶段那批荷载"在当前构型上的解，不含前面阶段的内力。只取最后一
// 阶段等于把先浇好的几跨恒载丢掉。判决性反例：两阶段模型把全部荷载加在
// 第 1 阶段、第 2 阶段不加载，只取最后一阶段会输出**全零**成桥态。
// 累加的正确性来自施工阶段分析的基本假定：已硬化构件的内力冻结、不因后续
// 构件接入而重分配，故成桥态 = Σ_k（第 k 阶段荷载在第 k 阶段构型上的增量）。
struct BeamEndForces3D {
    int elem = 0, end = 1;
    double N = 0.0, Vy = 0.0, Vz = 0.0, T = 0.0, My = 0.0, Mz = 0.0;
};

inline std::vector<BeamEndForces3D> compute3DFinalStageBeamForces(
    const Model3D& m, const std::vector<StageResult3D>& stages) {
    std::vector<BeamEndForces3D> out;
    if (stages.empty()) return out;
    std::map<std::pair<int, int>, BeamEndForces3D> acc;   // (单元, 端) → 累加值
    for (const auto& sr : stages) {
        const DofMap3D& dm = sr.dm;                       // 每阶段必用自己的映射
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
            // 该阶段此单元尚未接入（节点自由度不存在）→ 本阶段无贡献
            if (dm.safeDof(e.n1, 5) < 0 || dm.safeDof(e.n2, 5) < 0) continue;
            const bool is7 = (e.type == "BEAM7");
            const int dpe = is7 ? 14 : 12;
            const Eigen::VectorXd fl = withoutCreepRelax(
                is7 ? beam7LocalEndForces(m, dm, e, sr.U)
                    : beam3DLocalEndForces(ms, dm, e, sr.U),
                sr.creepRelax, e.id);
            for (int end = 1; end <= 2; ++end) {
                const BeamEndForces f = beamEndForcesAt(fl, dpe, end);
                auto& a = acc[{e.id, end}];
                a.elem = e.id; a.end = end;
                a.N += f.N; a.Vy += f.Vy; a.Vz += f.Vz;
                a.T += f.T; a.My += f.My; a.Mz += f.Mz;
            }
        }
    }
    out.reserve(acc.size());
    for (const auto& [key, v] : acc) out.push_back(v);    // std::map 已按 (单元, 端) 有序
    return out;
}

// 为什么按端输出而不是先外包成"单元包络"：同一单元两端弯矩通常异号，
// 若先把两端包成一对 (min,max) 再与恒载相加，会出现"i 端的恒载 + j 端的
// 活载"——两个不同截面的极值相加，既不是 i 端也不是 j 端。按端给，
// 组合才能落在同一个截面上。
struct LiveBeamEnvelope3D {
    int elem = 0;
    int end = 1;                 // 1 = i 端，2 = j 端
    double MyMin = 0.0, MyMax = 0.0, VzMin = 0.0, VzMax = 0.0;
};

// 完整状态影响线：每个车道、每个位置单位集中力下，同一梁端同时产生的
// N/Vy/Vz/T/My/Mz 六分量内力。下游可用同一加载布置在各影响线上积分，
// 得到真正并发的完整响应向量，而不是分别取各分量极值后再拼凑。
struct LiveBeamStateLane3D {
    int index = 0;
    std::vector<int> nodes;
    std::vector<double> weights;
    double q = 0.0, p = 0.0;
    double impact = 1.0, reduction = 1.0, eccentricity = 1.0;
    int laneCount = 1;
    double factor = 1.0;
};

struct LiveBeamStateInfluence3D {
    int lane = 0;
    int elem = 0;
    int end = 1;
    std::vector<double> N, Vy, Vz, T, My, Mz;
};

struct LiveBeamStateData3D {
    std::vector<LiveBeamStateLane3D> lanes;
    std::vector<LiveBeamStateInfluence3D> influences;
};

// 成桥态构型：按各 *STAGE 的 activate / deactivate 取最后仍在的单元，
// 断开的孤立节点补约束。活载影响线与模态分析都必须用**同一个构型**——
// 拿"某一跨还没浇完"的临时刚度去算自振频率，和拿全桥刚度算，结果不是
// 一回事；汽车冲击系数的 f1_vertical 用的就是这个 mc。
//
// 无施工阶段时全模型即成桥态（调用方自己决定要不要早退）。
inline Model3D finalStageModel3D(const Model3D& m) {
    if (m.stages.empty()) return m;
    std::vector<char> active(m.elements.size(), 0);
    for (const auto& st : m.stages) {
        for (int id : st.activate)
            for (std::size_t i = 0; i < m.elements.size(); ++i)
                if (m.elements[i].id == id) active[i] = 1;
        for (int id : st.deactivate)
            for (std::size_t i = 0; i < m.elements.size(); ++i)
                if (m.elements[i].id == id) active[i] = 0;
    }
    Model3D mc;
    mc.nodes = m.nodes;
    mc.constraints = stageConstraints3D(m, m.stages.back(), true);
    mc.creepPhi = m.creepPhi; mc.creepChi = m.creepChi;
    mc.shrinkageEcs = m.shrinkageEcs;
    for (std::size_t i = 0; i < m.elements.size(); ++i)
        if (active[i]) mc.elements.push_back(m.elements[i]);
    constrainDisconnected3D(mc);
    return mc;
}

// 线性屈曲的**参考荷载模型**：成桥态构型 + 成桥态恒载合力。
//
// finalStageModel3D 只给构型，不复制荷载（它是给模态用的：模态只需要
// K/M，不需要 F）。屈曲不一样 —— 几何刚度 Kg 由参考荷载下的轴力决定，
// 没有荷载就没有 Kg，也就没有屈曲模态。
//
// 施工阶段是**增量法**（每阶段 `mc.loads = st.loads`，成桥态 = Σ 各阶段
// 增量），所以这里按 (node,dof) 把各阶段增量累加；无阶段时才用全局
// *CLOAD。**不要把 m.loads 与 stages.loads 相加**：有阶段时阶段求解根本
// 不读 m.loads，两者同时给会重复计入，λ 会偏小一倍。
inline Model3D finalStageBucklingModel3D(const Model3D& m) {
    Model3D ref = finalStageModel3D(m);
    // finalStageModel3D 两条分支口径不一致：无阶段时 `return m` 是连 loads
    // 一起拷的，有阶段时只新建构型、不带 loads。不清空的话无阶段模型会
    // 把同一份 *CLOAD 算两遍 —— 实测悬臂柱 λ 正好减半（10.17 vs Euler
    // 20.33），P_ref 翻倍而 P_cr 不变，是个极隐蔽的错。
    ref.loads.clear();
    std::map<std::pair<int, int>, double> acc;
    if (m.stages.empty()) {
        for (const auto& [node, dof, val] : m.loads) acc[{node, dof}] += val;
    } else {
        std::vector<Model3D::ElemLoad3D> accElem;
        std::vector<Model3D::GravityLoad3D> accGravity;
        std::vector<char> actG(m.elements.size(), 0);
        std::map<int, std::size_t> eIdx;
        for (std::size_t i = 0; i < m.elements.size(); ++i)
            eIdx[m.elements[i].id] = i;
        StageGravityState3D gravityState;
        for (const auto& st : m.stages) {
            for (int id : st.activate) {
                auto it = eIdx.find(id);
                if (it != eIdx.end()) actG[it->second] = 1;
            }
            for (int id : st.deactivate) {
                auto it = eIdx.find(id);
                if (it != eIdx.end()) actG[it->second] = 0;
            }
            for (const auto& [node, dof] : st.unloadNodeDofs)
                acc.erase({node, dof});
            for (const auto& [node, dof, val] : st.loads) acc[{node, dof}] += val;
            for (int eid : st.unloadElems)
                accElem.erase(std::remove_if(
                    accElem.begin(), accElem.end(),
                    [eid](const Model3D::ElemLoad3D& el) {
                        return el.e1 == eid || el.e2 == eid;
                    }), accElem.end());
            for (const auto& el : normalizedStageElemLoads3D(st))
                accElem.push_back(el);
            for (const auto& gl : advanceStageGravity3D(
                     m, actG, st, gravityState,
                     "三维屈曲参考荷载 *STAGE " + std::to_string(st.id)))
                accGravity.push_back(gl);
        }
        ref.elemLoads = accElem;
        ref.gravityLoads = accGravity;
    }
    for (const auto& [key, val] : acc)
        if (val != 0.0) ref.loads.push_back({key.first, key.second, val});
    return ref;
}

inline std::vector<LiveBeamEnvelope3D> compute3DLiveBeamEnvelope(
    const Model3D& m, LaneImpact3D* impactOut = nullptr) {
    std::vector<LiveBeamEnvelope3D> out;
    if (m.lanes.empty()) return out;

    const Model3D mc = finalStageModel3D(m);

    std::vector<const Element3D*> tgt;
    for (const auto& e : mc.elements)
        if (e.type == "BEAM" || e.type == "BEAM7") tgt.push_back(&e);
    if (tgt.empty()) return out;
    const DofMap3D dm = buildDofMap3D(mc);

    std::map<std::pair<int,int>, LiveBeamEnvelope3D> acc;   // (elem, end)
    for (const Element3D* e : tgt)
        for (int end = 1; end <= 2; ++end) {
            auto& slot = acc[{e->id, end}];
            slot.elem = e->id; slot.end = end;
        }

    bool wantAuto = false;
    for (const auto& lane : m.lanes)
        if (lane.impact == 1.0) wantAuto = true;
    const LaneImpact3D autoImp = wantAuto ? resolveLaneImpact3D(mc) : LaneImpact3D{};
    if (impactOut) *impactOut = autoImp;

    for (const auto& lane : m.lanes) {
        const std::size_t npos = lane.nodes.size();
        if (npos == 0) continue;
        Model3D::Lane3D laneUse = lane;
        if (lane.impact == 1.0 && autoImp.automatic)
            laneUse.impact = autoImp.factor;
        // 每单元 × 2 端 × 2 分量
        std::vector<std::vector<double>> eta(tgt.size() * 4,
                                             std::vector<double>(npos, 0.0));
        scanLane3D(mc, lane,
            [&](std::size_t k, const std::vector<double>& U,
                const std::vector<double>& Ub) {
                if (k >= npos) return;
                for (std::size_t t = 0; t < tgt.size(); ++t) {
                    const Element3D& e = *tgt[t];
                    const bool is7 = (e.type == "BEAM7");
                    const int dpe = is7 ? 14 : 12;
                    const Eigen::VectorXd fl =
                        is7 ? beam7LocalEndForces(mc, dm, e, U)
                            : beam3DLocalEndForces(mc, dm, e, U);
                    const Eigen::VectorXd fr =
                        is7 ? beam7LocalEndForces(mc, dm, e, Ub)
                            : beam3DLocalEndForces(mc, dm, e, Ub);
                    for (int end = 1; end <= 2; ++end) {
                        const BeamEndForces fi = beamEndForcesAt(fl, dpe, end);
                        const BeamEndForces fb = beamEndForcesAt(fr, dpe, end);
                        eta[t * 4 + (end - 1) * 2 + 0][k] = fi.My - fb.My;
                        eta[t * 4 + (end - 1) * 2 + 1][k] = fi.Vz - fb.Vz;
                    }
                }
            });

        for (std::size_t t = 0; t < tgt.size(); ++t) {
            for (int end = 1; end <= 2; ++end) {
                const auto eMy = envelope3DFromInfluence(mc, laneUse, eta[t * 4 + (end - 1) * 2 + 0]);
                const auto eVz = envelope3DFromInfluence(mc, laneUse, eta[t * 4 + (end - 1) * 2 + 1]);
                auto& slot = acc[{tgt[t]->id, end}];
                slot.MyMin = std::min(slot.MyMin, eMy.second);
                slot.MyMax = std::max(slot.MyMax, eMy.first);
                slot.VzMin = std::min(slot.VzMin, eVz.second);
                slot.VzMax = std::max(slot.VzMax, eVz.first);
            }
        }
    }
    out.reserve(acc.size());
    for (auto& [key, v] : acc) out.push_back(v);
    return out;
}

inline LiveBeamStateData3D compute3DLiveBeamStateInfluences(const Model3D& m) {
    LiveBeamStateData3D out;
    if (m.lanes.empty()) return out;
    const Model3D mc = finalStageModel3D(m);
    std::vector<const Element3D*> tgt;
    for (const auto& e : mc.elements)
        if (e.type == "BEAM" || e.type == "BEAM7") tgt.push_back(&e);
    if (tgt.empty()) return out;
    const DofMap3D dm = buildDofMap3D(mc);

    bool wantAuto = false;
    for (const auto& lane : m.lanes)
        if (lane.impact == 1.0) wantAuto = true;
    const LaneImpact3D autoImp = wantAuto ? resolveLaneImpact3D(mc) : LaneImpact3D{};

    for (std::size_t li = 0; li < m.lanes.size(); ++li) {
        const auto& lane = m.lanes[li];
        const std::size_t npos = lane.nodes.size();
        if (npos == 0) continue;
        Model3D::Lane3D laneUse = lane;
        if (lane.impact == 1.0 && autoImp.automatic) laneUse.impact = autoImp.factor;
        LiveBeamStateLane3D meta;
        meta.index = static_cast<int>(li);
        meta.nodes = lane.nodes;
        meta.weights = laneWeights3D(mc, lane);
        meta.q = lane.q; meta.p = lane.p;
        meta.impact = laneUse.impact; meta.reduction = lane.reduction;
        meta.laneCount = lane.laneCount; meta.eccentricity = lane.eccentricity;
        meta.factor = laneUse.impact * lane.reduction
                    * static_cast<double>(lane.laneCount) * lane.eccentricity;
        out.lanes.push_back(std::move(meta));

        std::vector<std::vector<double>> eta(tgt.size() * 12,
                                             std::vector<double>(npos, 0.0));
        scanLane3D(mc, lane,
            [&](std::size_t k, const std::vector<double>& U,
                const std::vector<double>& Ub) {
                if (k >= npos) return;
                for (std::size_t t = 0; t < tgt.size(); ++t) {
                    const Element3D& e = *tgt[t];
                    const bool is7 = (e.type == "BEAM7");
                    const int dpe = is7 ? 14 : 12;
                    const Eigen::VectorXd fl = is7 ? beam7LocalEndForces(mc, dm, e, U)
                                                   : beam3DLocalEndForces(mc, dm, e, U);
                    const Eigen::VectorXd fr = is7 ? beam7LocalEndForces(mc, dm, e, Ub)
                                                   : beam3DLocalEndForces(mc, dm, e, Ub);
                    for (int end = 1; end <= 2; ++end) {
                        const BeamEndForces fi = beamEndForcesAt(fl, dpe, end);
                        const BeamEndForces fb = beamEndForcesAt(fr, dpe, end);
                        const std::size_t base = t * 12 + (end - 1) * 6;
                        eta[base + 0][k] = fi.N  - fb.N;
                        eta[base + 1][k] = fi.Vy - fb.Vy;
                        eta[base + 2][k] = fi.Vz - fb.Vz;
                        eta[base + 3][k] = fi.T  - fb.T;
                        eta[base + 4][k] = fi.My - fb.My;
                        eta[base + 5][k] = fi.Mz - fb.Mz;
                    }
                }
            });
        for (std::size_t t = 0; t < tgt.size(); ++t) {
            for (int end = 1; end <= 2; ++end) {
                LiveBeamStateInfluence3D row;
                row.lane = static_cast<int>(li);
                row.elem = tgt[t]->id; row.end = end;
                const std::size_t base = t * 12 + (end - 1) * 6;
                row.N  = eta[base + 0]; row.Vy = eta[base + 1];
                row.Vz = eta[base + 2]; row.T  = eta[base + 3];
                row.My = eta[base + 4]; row.Mz = eta[base + 5];
                out.influences.push_back(std::move(row));
            }
        }
    }
    return out;
}

// ==================== 切线刚度影响线扫描（几何非线性活载）====================
//
// 几何非线性结构（斜拉桥/悬索桥）的活载影响线必须在**成桥态一致切线刚度**上
// 线性化，而不是线弹性装配：张紧索的切线刚度远大于其弹性刚度（Ernst 模量），
// 用 EA/L 会把索的约束算软、活载内力算得严重失真。
//
// 与 scanLane3D 唯一的差别是"刚度从哪来"：后者内部调用 assembleModel3D（线性
// 弹性装配 + 初应变 base 响应），本函数接受外部已分解的切线刚度（NLTangent3D.K
// 经 Factorization3D 分解）。基态恒为零——切线刚度定义在成桥态平衡位置，单位
// 荷载是纯增量，无需像线性装配那样减去初应变/收缩引起的 base 响应。
//
// fac 必须已分解；isConstrained 与 NLTangent3D.cdofs 对应（约束自由度跳过，
// 否则对角置 1 的行会把单位荷载回代成 1 的位移，物理上错）。
template <class F>
inline void scanTangentLane3D(const Factorization3D& fac,
                              const DofMap3D& dm,
                              const std::vector<char>& isConstrained,
                              const std::vector<int>& laneNodes,
                              int laneDof, F&& f) {
    const int nd = dm.nDofs;
    Eigen::VectorXd Fk = Eigen::VectorXd::Zero(nd);
    for (std::size_t k = 0; k < laneNodes.size(); ++k) {
        Fk.setZero();
        const int d = dm.safeDof(laneNodes[k], laneDof - 1);
        // 加载点若被约束，单位荷载直接由支座承担，对结构无影响。
        if (d >= 0 && d < nd && !(d < static_cast<int>(isConstrained.size())
                                   && isConstrained[d])) Fk(d) += 1.0;
        f(k, toStdVec(fac.solve(Fk)));
    }
}

// 切线刚度下的梁端内力影响线：extract 从 BeamEndForces 取出关注分量（N/My/Vz…）。
// 梁端内力增量用 beam3DLocalEndForces（线性弹性刚度）提取——梁的几何刚度
// （P-Δ）是二阶小量，恒载已由非线性求解精确算入，活载增量按一阶提取是标准做法。
inline std::vector<double> tangentBeamResponseInfluence(
    const Model3D& m, const Factorization3D& fac, const DofMap3D& dm,
    const std::vector<char>& isConstrained,
    int elemId, int end,
    const std::function<double(const BeamEndForces&, const Element3D&)>& extract,
    const std::vector<int>& laneNodes, int laneDof) {
    const Element3D* target = nullptr;
    for (const auto& e : m.elements) if (e.id == elemId) { target = &e; break; }
    if (!target || (target->type != "BEAM" && target->type != "BEAM7"))
        throw std::runtime_error("三维梁单元不存在: " + std::to_string(elemId));
    const bool is7 = (target->type == "BEAM7");
    const int dpe = is7 ? 14 : 12;
    std::vector<double> eta(laneNodes.size(), 0.0);
    scanTangentLane3D(fac, dm, isConstrained, laneNodes, laneDof,
        [&](std::size_t k, const std::vector<double>& U) {
            const Eigen::VectorXd fl = is7 ? beam7LocalEndForces(m, dm, *target, U)
                                           : beam3DLocalEndForces(m, dm, *target, U);
            eta[k] = extract(beamEndForcesAt(fl, dpe, end), *target);
        });
    return eta;
}

// 自动识别加劲梁/主梁的纵向链，作为缺省车道。
//
// 判据：BEAM/BEAM7 单元且方向以水平纵向为主（|Δx| >= max(|Δy|,|Δz|)），
// 把桥塔（竖向）与横梁（横向）排除在外。返回按 x 排序的车道节点序列；
// 空 = 识别不出（调用方应明说"未定义车道"，不静默当作无活载）。
inline Model3D::Lane3D autoIdentifyGirderLane(const Model3D& m) {
    Model3D::Lane3D lane;
    std::set<int> usedNodes;
    bool any = false;
    for (const auto& e : m.elements) {
        if (e.type != "BEAM" && e.type != "BEAM7") continue;
        const Vec3 d = m.nodes.at(e.n2) - m.nodes.at(e.n1);
        const double ax = std::abs(d.x()), ay = std::abs(d.y()), az = std::abs(d.z());
        if (ax < std::max(ay, az)) continue;   // 竖向塔 / 横向梁
        any = true;
        usedNodes.insert(e.n1);
        usedNodes.insert(e.n2);
    }
    if (!any) return lane;
    // 主梁是单梁线：每个 x 位置一个节点，按 x 排序即得连续链。
    std::map<double, int> byX;
    for (int nd : usedNodes) byX.emplace(m.nodes.at(nd).x(), nd);
    for (const auto& [x, nd] : byX) lane.nodes.push_back(nd);
    lane.dof = 3;   // 竖向加载
    return lane;
}

inline std::vector<Camber3D> compute3DCamber(const Model3D& m,
                                             const std::vector<StageResult3D>& stages) {
    if (stages.empty()) return {};
    const DofMap3D& dm = stages.back().dm;   // 用最后一个阶段自己的映射
    const std::vector<double>& Ulast = stages.back().U;
    std::vector<Camber3D> out;
    for (const auto& [id, x] : m.nodes) {
        for (int k = 0; k < dm.count(id); ++k) {
            const int d = dm.safeDof(id, k);
            out.push_back({id, k + 1, (d >= 0 && d < static_cast<int>(Ulast.size()))
                                          ? -Ulast[d] : 0.0});
        }
    }
    return out;
}

// JTG D60 自动车道荷载：对标记 CODE=JTG_D60 的车道按跨径填入 qk、Pk，
// 并按车道数自动横向折减（仅影响面）。
inline void applyJtgD60LaneLoads(Model3D& m) {
    for (auto& lane : m.lanes) {
        if (!lane.autoCode || lane.nodes.size() < 2) continue;
        const Vec3 a = m.nodes.at(lane.nodes.front());
        const Vec3 b = m.nodes.at(lane.nodes.back());
        const double L = (b - a).norm();
        lane.q = -jtgD60LaneLoadQk();   // 负号 = 沿 dof 负方向（向下）
        lane.p = -jtgD60LaneLoadPk(L);
    }
    if (m.laneSurface.autoCode && m.laneSurface.xNodes.size() >= 2) {
        const Vec3 a = m.nodes.at(m.laneSurface.xNodes.front());
        const Vec3 b = m.nodes.at(m.laneSurface.xNodes.back());
        const double L = (b - a).norm();
        m.laneSurface.q = -jtgD60LaneLoadQk();
        m.laneSurface.p = -jtgD60LaneLoadPk(L);
        if (m.laneSurface.reduction == 1.0 && m.laneSurface.laneCount > 1)
            m.laneSurface.reduction = jtgD60LaneReduction(m.laneSurface.laneCount);
    }
}

} // namespace fem
