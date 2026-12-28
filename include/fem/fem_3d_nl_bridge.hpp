// ============================================================
// fem_3d_nl_bridge.hpp —— 成桥态：无应力索长迭代（含留痕）/ 成桥态闭环（P3-3）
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

// ==================== 成桥态：无应力索长迭代 ====================
//
// 成桥态的目标：在设计线形下恒载由索力平衡，各索达到目标索力 T*。
// 索是"做短一点"才张得紧的构件，因此控制量不是索力而是**无应力索长 L0**
// ——它同时也是施工下料的直接依据。
//
// 未知量与方程：每根索一个未知量 L0、一个目标 T*，故迭代对 T(L0) 求根：
//   ① 初值取"目标状态估计"：
//        L0 = (L* + s(T*)) / (1 + T*/(EA))，  s(T) = w²Lh³/(24T²) 为垂度缩短
//      （L* = 设计弦长；即先假设"结构上正好落在设计几何时索力为 T*"）
//   ② 完整非线性求解（含恒载 + 索自重），取出该索的索力 Tn；
//   ③ 影响矩阵 Newton 步：ΔL0 = -J⁻¹·(Tn - T*)，  J_ij = ∂T_i/∂L0_j
//      J = M·D 由 cableSensitivity3D 闭式给出：复用收敛构形的一次切线
//      分解 + nc 次回代，而不是 nc 次扰动重跑非线性求解（详见实现处注释）。
//      J 冻结复用，残差停滞才重建。
//      索与索之间通过结构位移耦合，若只用对角斜率，收敛率≈耦合系数，
//      实测会退化到数十轮；完整 J 才恢复二次收敛。
//
// 为什么必须对 T(L0) 求根，而不能"跟着弦长走"（L0 ← L0 + (Ln - L*)）：
//   弦长与索力在柔性体系里是**反号**的。以竖索吊悬臂梁为例：索力偏大 →
//   梁端被拉高 → 弦变短 → 上式继续缩短 L0 → 索力更大 → 发散。
//   而对 T(L0)，串联弹簧论证给出 dT/dL0 = -EA/(L0 + EA/k_s) < 0 恒成立
//   （k_s 为结构沿索轴方向的局部刚度），故 Newton 方向恒正确、必收敛。
//
// 收敛后：
//   · 索力 = 目标成桥索力 T*；
//   · 位移 u 是**物理上正确的成桥变形**：本模型以设计线形为参考构形（梁在
//     该构形下无内力），故恒载下梁必然变形，u ≠ 0。-u 是预抬高的**一阶估计**。
//     要真正让结构"恒载下正好落到设计线形"，用 P3-3 的 solveCompletionState3D：
//     它先在**设计弦长**上闭式反算 L0（本函数是在变形后的弦长上迭代，二者
//     差别正是成桥变形量），再解几何闭合方程 ΔX + u(X0 + ΔX) = 0 得制造线形。
//     直接拿 -u 当预抬高会过冲：移动节点改变索弦长 → 改变索力 → 又改变位移，
//     反馈环增益 = Kc/(kb + Kc)，索-梁刚度同量级时 ≈ 0.5，不动点迭代数十轮。
//     （成桥态梁内应有的弯矩由"无应力曲率"承担，属无应力状态法的后续扩展，
//       不影响索长迭代本身。）
//   · L0 可直接用于下料与正装分析。

// ==================== 迭代过程留痕（只记录，不改数值）====================
// 段格式见 cable_length_output_3d.hpp。这两个结构由索长迭代 / 制造线形
// 几何闭合在循环里顺手填，绝不参与判据、步长或收敛计算——"暴露过程量"
// 不允许改变既有数值口径。
struct IterationStep3D {
    int iter = 0;                  // 从 1 起
    double err = 0.0;              // 控制误差：索长迭代=max 相对索力偏差；几何闭合=max|ΔX+u| (m)
    double geomErr = 0.0;          // max|成桥弦长 − 设计弦长| (m)
    double stepMax = 0.0;          // 本轮最大修正量 |ΔL0| / |ΔX| (m)
    double stepRelMax = 0.0;       // stepMax / 对应参考长度
    double alpha = 1.0;            // 线搜索实际步长因子（索长迭代恒 1，靠 stepCap 限幅）
    int lineSearch = 0;            // 本轮线搜索评估次数
    bool rebuilt = false;          // 本轮是否重建影响矩阵 / 索敏感度
    bool capped = false;           // 修正是否被步长上限截断
    bool fallback = false;         // 是否退化为不动点步（Newton 方向失效）
    bool converged = false;        // 本轮命中收敛判据
};

struct IterationTrace3D {
    std::string kind;              // "cable_length" | "erection_geometry"
    std::string errKind;           // "tension_rel" | "closure_m"
    int maxIter = 0;
    double tol = 0.0;
    bool converged = false;
    std::vector<IterationStep3D> steps;
    std::vector<int> elems;
    std::vector<double> targetTension;   // N（仅索长迭代）
    Eigen::MatrixXd J;                   // 索长迭代最后一次影响矩阵 (nc×nc)
    bool jAvailable = false;
    int jRebuilds = 0;
    double sensDiagMin = 0.0, sensDiagMax = 0.0;  // 影响/敏感度矩阵对角范围
};

struct CableTarget3D {
    int elem = 0;
    double tension = 0.0;        // 目标成桥索力（N，拉为正）
};

struct CableLengthOptions3D {
    int maxIter = 30;
    double tolTension = 1e-6;    // 索力相对容差（唯一收敛判据）
    double stepCap = 0.1;        // 单轮 L0 步长上限（相对 L0），防野步长
    NonlinearOptions3D nl;       // 每轮内部使用的非线性求解选项
};

struct CableLengthResult3D {
    bool converged = false;
    int iterations = 0;
    std::vector<int> elems;
    std::vector<double> L0;          // 收敛后的无应力索长（施工下料用）
    std::vector<double> chord;       // 最终弦长
    std::vector<double> tension;     // 最终索力
    std::vector<double> Ltarget;     // 设计弦长（仅用于报告成桥变形量级）
    double maxGeomErr = 0.0;         // max|弦长 - 设计弦长|：成桥变形量（报告，不作判据）
    double maxTensionErr = 0.0;
    std::vector<double> u;           // 成桥态位移；其反号 = 需要的预抬高量
    IterationTrace3D trace;          // 逐轮过程留痕（只记录，不参与计算）
    NewtonTrace3D lastNewton;        // 收敛那一轮的内层 Newton 过程（透传给 CLI）
    // 第十九次 ③：本函数按值接收 Model3D，内部会迭代改写索的 L0。
    // 返回的 u 是相对**这个内部模型**的位移，调用方若拿外部原模型去算
    // Fint(u) / 切线刚度就会不同源（实测 CB3D10 起点 RES0=3.15 MN）。
    // 这里把最终模型一并回传，供 STABASIS=COMPLETION 做同源成桥态基准。
    Model3D basisModel;
};

inline CableLengthResult3D iterateCableUnstrainedLengths(
        Model3D m,
        const std::vector<CableTarget3D>& targets,
        const CableLengthOptions3D& opt = {}) {
    CableLengthResult3D out;
    if (targets.empty()) return out;

    // ---- 索单元指针、设计弦长、水平投影、EA ----
    const std::size_t nc = targets.size();
    std::vector<Element3D*> ep(nc, nullptr);
    std::vector<double> Ltar(nc, 0.0), Lh(nc, 0.0), EA(nc, 0.0);
    for (std::size_t k = 0; k < nc; ++k) {
        Element3D* e = nullptr;
        for (auto& q : m.elements) if (q.id == targets[k].elem) { e = &q; break; }
        if (!e) throw std::runtime_error("索长迭代：找不到单元 " + std::to_string(targets[k].elem));
        if (targets[k].tension <= 0.0)
            throw std::runtime_error("索长迭代：目标索力必须为正（单元 "
                                     + std::to_string(targets[k].elem) + "）");
        ep[k] = e;
        const Vec3 p1 = m.nodes.at(e->n1), p2 = m.nodes.at(e->n2);
        const Vec3 d = p2 - p1;
        Ltar[k] = d.norm();
        Lh[k] = std::sqrt(d.x() * d.x() + d.y() * d.y());
        EA[k] = e->E * e->A;
        out.elems.push_back(targets[k].elem);
        out.trace.targetTension.push_back(targets[k].tension);
        // 初始 L0：目标状态估计（含垂度缩短 s(T*) = w²Lh³/(24T*²)）
        double sag = 0.0;
        if (e->w > 0.0 && Lh[k] > 1e-12)
            sag = e->w * e->w * Lh[k] * Lh[k] * Lh[k]
                  / (24.0 * targets[k].tension * targets[k].tension);
        e->L0 = (Ltar[k] + sag) / (1.0 + targets[k].tension / EA[k]);
    }
    out.Ltarget = Ltar;
    out.trace.kind = "cable_length";
    out.trace.errKind = "tension_rel";
    out.trace.maxIter = opt.maxIter;
    out.trace.tol = opt.tolTension;
    out.trace.elems = out.elems;

    // ---- 影响矩阵 Newton：对 T(L0) 求根 ----
    // 索与索之间通过结构位移耦合。若只用对角斜率，收敛率≈耦合系数（本仓库
    // 双索算例实测 0.7，40 轮才收敛到 1e-6），因此必须建立**完整影响矩阵**
    // J_ij = ∂T_i/∂L0_j。
    //
    // J 不再靠"每根索扰动一次 + 重跑一次完整非线性求解"去凑，而是闭式给出：
    //     J = M·D，  M = I - Kc·(BᵀK⁻¹B)，  D = diag(dT/dL0)
    // 推导见 cableSensitivity3D。代价 = 1 次矩阵分解 + nc 次回代，而不是
    // nc 次非线性求解（每含若干 Newton 迭代 + 若干次分解）。
    // 之后冻结复用 J——它随 L0 的变化很小，Newton 保持二次收敛；
    // 若某轮收敛停滞（残差降不到一半）就重建一次。
    const DofMap3D dm = buildDofMap3D(m);
    const int nd = dm.nDofs;
    std::vector<char> isC(nd, 0), isT(nd, 0);
    for (const auto& c : m.constraints) {
        if (c.k > 0.0) continue;
        const int d = dm.safeDof(c.node, c.dof - 1);
        if (d >= 0) isC[d] = 1;
    }
    for (std::size_t i = 0; i < dm.nodeIds.size(); ++i) {
        const int cnt = std::min(dm.dofCount[i], 3);
        for (int a = 0; a < cnt; ++a) isT[dm.dofStart[i] + a] = 1;
    }
    for (int d = 0; d < nd; ++d) if (isC[d]) isT[d] = 0;

    std::vector<int> ids(nc, 0);
    for (std::size_t k = 0; k < nc; ++k) ids[k] = targets[k].elem;

    const int ncv = static_cast<int>(nc);
    Eigen::MatrixXd J = Eigen::MatrixXd::Zero(ncv, ncv);
    Eigen::VectorXd res = Eigen::VectorXd::Zero(ncv);
    std::vector<double> chord(nc, 0.0), tens(nc, 0.0);
    bool needJ = true;
    double terrPrev = 0.0;
    for (int it = 0; it < opt.maxIter; ++it) {
        NLTangent3D tan;
        const NonlinearResult3D r =
            solveModel3DNonlinear(m, opt.nl, needJ ? &tan : nullptr);
        chord.assign(nc, 0.0);
        tens.assign(nc, 0.0);
        for (std::size_t k = 0; k < nc; ++k) {
            std::size_t idx = 0;
            while (idx < r.elemIds.size() && r.elemIds[idx] != targets[k].elem) ++idx;
            if (idx >= r.elemIds.size())
                throw std::runtime_error("索长迭代：结果缺少单元 "
                                         + std::to_string(targets[k].elem));
            chord[k] = r.Ln[idx];
            tens[k] = r.axial[idx];
        }
        out.iterations = it + 1;
        out.u = r.u;
        out.lastNewton = r.trace;

        IterationStep3D step;       // 逐轮留痕，不参与任何判据/步长计算
        step.iter = it + 1;
        double gerr = 0.0, terr = 0.0;
        for (std::size_t k = 0; k < nc; ++k) {
            gerr = std::max(gerr, std::abs(chord[k] - Ltar[k]));
            terr = std::max(terr, std::abs(tens[k] - targets[k].tension) / targets[k].tension);
        }
        out.chord = chord;
        out.tension = tens;
        out.maxGeomErr = gerr;
        out.maxTensionErr = terr;
        step.err = terr;
        step.geomErr = gerr;
        if (terr <= opt.tolTension) {
            step.converged = true;
            out.trace.steps.push_back(step);
            out.converged = true;
            break;
        }

        // 影响矩阵：J = M·D（一次分解 + nc 次回代）
        step.rebuilt = needJ;
        if (needJ) {
            const CableSensitivity3D s =
                cableSensitivity3D(m, dm, ids, r.u, tens, isT, tan);
            J = s.M * s.D.asDiagonal();
            out.trace.J = J;
            out.trace.jAvailable = true;
            ++out.trace.jRebuilds;
        }

        // Newton 步 + 步长保护（J 奇异时退化为对角步）
        for (std::size_t k = 0; k < nc; ++k) res(k) = tens[k] - targets[k].tension;
        const Eigen::VectorXd dL = J.fullPivLu().solve(-res);
        needJ = (it > 0 && terrPrev > 0.0 && terr > 0.5 * terrPrev);   // 停滞则重建
        terrPrev = terr;
        for (std::size_t k = 0; k < nc; ++k) {
            const int kk = static_cast<int>(k);
            double s = dL(kk);
            if (!std::isfinite(s))
                s = (J(kk, kk) < -1e-12) ? -res(kk) / J(kk, kk) : 0.0;
            const double cap = opt.stepCap * ep[k]->L0;
            if (s > cap) { s = cap; step.capped = true; }
            if (s < -cap) { s = -cap; step.capped = true; }
            step.stepMax = std::max(step.stepMax, std::abs(s));
            step.stepRelMax = std::max(step.stepRelMax,
                                       std::abs(s) / std::max(ep[k]->L0, 1e-12));
            ep[k]->L0 = std::max(ep[k]->L0 + s, 1e-6);
        }
        out.trace.steps.push_back(step);
    }

    out.trace.converged = out.converged;
    if (out.trace.jAvailable && out.trace.J.rows() > 0) {
        double dmin = out.trace.J(0, 0), dmax = dmin;
        for (int k = 1; k < out.trace.J.rows(); ++k) {
            dmin = std::min(dmin, out.trace.J(k, k));
            dmax = std::max(dmax, out.trace.J(k, k));
        }
        out.trace.sensDiagMin = dmin;
        out.trace.sensDiagMax = dmax;
    }

    // ---- 输出最终 L0 ----
    out.L0.clear();
    for (const auto& t : targets) {
        for (const auto& e : m.elements)
            if (e.id == t.elem) { out.L0.push_back(e.L0); break; }
    }
    out.basisModel = m;   // 与 out.u / out.L0 同源（含迭代收敛后的 L0）
    return out;
}

// ==================== 成桥态闭环（P3-3）====================
//
// 成桥态要交付两件东西，也正是施工最需要的两件：
//   · 下料索长 L0 —— 工厂按此长度制索（无应力长度，可直接正装分析）；
//   · 制造/安装线形 Xm —— 现场按此线形拼梁挂索，与设计线形之差即预抬高。
//
// 关键结论：**这两个量是解耦的**，不必联立迭代。
//
//   L0 —— 成桥位置被定义为设计线形 X0，故成桥弦长必为设计弦长 L*，索力由
//         力-伸长关系单值决定，于是 L0 可**闭式反算**，一次都不用解结构：
//              L0 = (L* + s(T*)) / (1 + T*/(EA))，  s(T*) = w²Lh³/(24T*²)
//
//   Xm —— 梁/塔在制造线形下无应力（参考构形 = 制造线形），成桥时恒载 + 索力
//         使其变形到 X0，即几何闭合方程
//              F(ΔX) = ΔX + u(X0 + ΔX) = 0
//
// 这个拆分把"索力 ↔ 几何"的强反馈消掉了。常规做法先在一个**会变形**的构形上
// 调索力，再把位移反号当预抬高，二者互相打架：闭环增益 = Kc/(kb + Kc)，
// 索-梁刚度同量级时 ≈ 0.5，不动点迭代数十轮，单次代入必过冲（P3-2 实测）。
// 本方案 L0 一步到位，几何迭代只处理剩下的弱耦合，Newton 2~3 轮收敛。
//
// 几何闭合方程的 Jacobian 是良态的，但**条件数随索刚度增大而恶化**：
//      ∂u/∂ΔX = -K⁻¹K_索   ⇒   I + ∂u/∂ΔX = K⁻¹K_梁塔
// （K = K_梁塔 + K_索）。索越刚、梁塔相对越柔，K⁻¹K_梁塔 越小 → Newton 步被
// 放大 1/|λ_min| 倍（斜拉桥算例实测 λ_min ≈ 0.03，步长放大 30 倍）。因此
// 几何迭代**必须**带回溯线搜索：取整步会直接反弹发散。
//
// 这个"只计索"的 Jacobian 究竟够不够？实测（46 索斜拉桥、在成桥构形上逐列
// 对拍：扰动一个节点坐标、重解、与预测的 dF/dΔX 比较）：
//     主跨跨中梁竖向 1.1%、索锚点梁竖向 1.9%、塔顶竖向 0.4%
// 即已经准到 1~2%。早前注释里"G 的误差约 20%"是在**畸变索力**下测的，属于
// 另一个问题（索力确定法），不是 Jacobian 的锅。
// 残下这 1~2% 来自梁的**参考轴**项：移动节点同时改变参考长度 L0，轴力随之
// 变化，量级 N/L（与梁弯曲刚度 12EI/L³ 相比约 1%，恰好对上实测）。
// 它使收敛从二次退化为线性（每轮 ×0.12，46 索算例 10 轮收敛到 1e-9）。
// 补齐这一项要精确的 ∂F_int/∂X，而且一旦 K_X 变成满秩，(I+G) 不再是低秩形式、
// Woodbury 直接失效，必须改成每次分解 (K - K_X)——在 145 ms 的成桥态里只能
// 省下 4 轮，不划算。因此这里保留低秩 Newton + 线搜索 + 不动点兜底。
// （试过的弯路：把 K_X 猜成轴力几何刚度 (N/L)[[I,-I],[-I,I]]，结果比不加更差
//   70 倍——说明真修正项的符号/结构都不平凡，必须严格推导，不能拍脑袋。）
//
// 最后一条工程判断：预抬高量应当**小**（厘米～分米级）。若迭代给出的 ΔX 达到
// 米级，说明目标索力本身不合理（梁被强迫变形到设计线形会产生巨大内力），
// 应当回到索力的确定方法，而不是靠几何迭代硬凑——刚性支承连续梁法在"支座与
// 索锚点紧邻"时会给出畸变的反力（实测 min/max 相差 17 倍），这是它的已知局限。
//
// 几何迭代的敏感度是**低秩**的：共转梁单元对节点坐标的平移/转动严格不变
// （刚体不变性，test_3d_nl 已钉死到 1e-16），所以 ΔX 只通过索产生不平衡力：
//
//     δLn_k = b_kᵀΔX，  b_k = [-e_k; +e_k]
//     Δu    = -K⁻¹·Σ_k Kc_k·b_k·δLn_k
//     G     = ∂u/∂ΔX = -K⁻¹·B·Kc·Bᵀ      （秩 ≤ nc，nc = 索数）
//
// 于是 (I + G) 的 Newton 步可以用 Woodbury 精确求解，只需 nc 次**线性回代**
// （复用同一次分解）+ 一个 nc×nc 求逆，而不是 nd 维矩阵运算：
//
//     W = K⁻¹B，  M = I - Kc·(BᵀW)
//     δ = -F - W·M⁻¹·(Kc·(BᵀF))
//
// 对百根以上拉索的实桥，这正是把成桥态从"几十次非线性求解"降到"几次"的关键。
//
// 目标索力 T* 若未给定，用**最小弯曲能量法**自动确定（见 ②b）：令全桥弯曲应变
// 能最小，等价于"每根索两端锚点沿索向的相对位移为零"的变形协调方程。相比刚性
// 支承连续梁法（把每个锚点的竖向位移各自压成 0），它在锚点紧邻支座时不会给出
// 畸变反力，索力沿跨径平滑分布。

// ① 由设计弦长与目标索力闭式反算无应力（下料）索长。（定义见 fem_3d.hpp：
//    施工阶段调索也要用同一个式子，故放在公共头文件里。）

// ② 刚性支承连续梁法：索 → 锚点处刚性竖向支承，反力沿索向分解即得目标索力。
struct CableAnchor3D {
    int elem = 0;
    int anchorNode = 0;        // 梁侧锚点（在该节点加刚性竖向支承）
};

inline std::vector<double> cableTensionsRigidSupport(const Model3D& m,
                                                     const std::vector<CableAnchor3D>& cables,
                                                     int verticalDof = 3) {
    const std::size_t nc = cables.size();
    std::vector<double> T(nc, 0.0);
    if (nc == 0) return T;

    // 去掉索，改为锚点处的刚性竖向支承
    Model3D mc = m;
    std::vector<Element3D> keep;
    keep.reserve(mc.elements.size());
    for (const auto& e : mc.elements) {
        bool isTgt = false;
        for (const auto& c : cables) if (c.elem == e.id) { isTgt = true; break; }
        if (!isTgt) keep.push_back(e);
    }
    mc.elements = keep;
    for (const auto& c : cables)
        mc.constraints.push_back({c.anchorNode, verticalDof, 0.0, 0.0});
    constrainDisconnected3D(mc);      // 塔顶锚点等孤立节点：补齐约束，避免奇异

    DofMap3D dm = buildDofMap3D(mc);
    const int nd = dm.nDofs;
    const SparseMat3D K0 = assembleStiffness3D(mc, dm);     // 未施加 Dirichlet
    Eigen::VectorXd F0 = Eigen::VectorXd::Zero(nd);
    for (const auto& [node, dof, val] : mc.loads) {
        const int d = dm.safeDof(node, dof - 1);
        if (d >= 0) F0(d) += val;
    }
    std::vector<int> cdofs;
    std::vector<double> cvals;
    for (const auto& c : mc.constraints) {
        if (c.k > 0.0) continue;                    // 弹性支承不参与
        const int d = dm.safeDof(c.node, c.dof - 1);
        if (d < 0) continue;
        auto it = std::find(cdofs.begin(), cdofs.end(), d);
        if (it == cdofs.end()) { cdofs.push_back(d); cvals.push_back(c.value); }
        else cvals[std::distance(cdofs.begin(), it)] = c.value;
    }
    SparseMat3D K = K0;
    Eigen::VectorXd F = F0;
    applyDirichlet(K, F, cdofs, cvals);
    const Eigen::VectorXd u = solveSparse3D(K, F);

    // 支承反力：K0·u = F0 + R  ⇒  R = K0·u - F0（沿坐标正向为正）
    const Eigen::VectorXd R = K0 * u - F0;

    for (std::size_t k = 0; k < nc; ++k) {
        const int d = dm.safeDof(cables[k].anchorNode, verticalDof - 1);
        if (d < 0) throw std::runtime_error("刚性支承连续梁法：锚点 "
                                            + std::to_string(cables[k].anchorNode) + " 无竖向自由度");
        const Element3D* e = nullptr;
        for (const auto& q : m.elements) if (q.id == cables[k].elem) { e = &q; break; }
        if (!e) throw std::runtime_error("刚性支承连续梁法：找不到索单元 "
                                         + std::to_string(cables[k].elem));
        const int other = (e->n1 == cables[k].anchorNode) ? e->n2 : e->n1;
        // 索对锚点的力沿"锚点 → 另一端"方向，其竖向分量 = T·ea.z
        const Vec3 ea = (m.nodes.at(other) - m.nodes.at(cables[k].anchorNode)).normalized();
        if (std::abs(ea.z()) < 1e-6)
            throw std::runtime_error("刚性支承连续梁法：索 "
                                     + std::to_string(cables[k].elem) + " 近水平，竖向分量退化");
        T[k] = R(d) / ea.z();
    }
    return T;
}

// ②b 最小弯曲能量法（斜拉桥成桥索力的经典优化方法，本内核默认）
//
// 目标函数：恒载 + 索力作用下全桥（主梁 + 桥塔）的弯曲应变能
//      U(T) = ∫ M²/(2EI) ds ,     T = 各索索力（作为赘余力）
//
// 关键实现技巧：**不必真的去积分弯矩图**。由虚功原理，U 对 T 的一、二阶导数
// 都能用裸结构（去掉全部索）的**柔度**表示：
//      f_i = 索 i 的单位力对（锚点 +e_i、另端 -e_i 的自平衡力系）
//      u_j = K⁻¹ f_j ,   u_0 = 裸结构在恒载下的位移
//      F_ij = f_i·u_j ,  g_i = f_i·u_0
//      ⇒  U(T) = U_0 + ½TᵀFT + Tᵀg ,   ∂U/∂T = 0  ⇒  F·T = -g
// 算价 = 1 次分解 + (nc+1) 次回代（与索长迭代共用同一套低秩思路），
// 对 100 根索的实桥也是毫秒级——而不是"nc 次完整求解 + 逐个积分弯矩"。
//
// 这个方程的力学含义很清楚：f_i·u = -(u_B - u_A)·e_i = -δ_i，故 F·T = -g 就是
//      δ_i(T) = 0   —— 每根索两端锚点**沿索向**的相对位移为零（索视为不可伸长）
// 即力法的变形协调方程。它和"刚性竖向支承法"的区别正在这里：
//   · 刚性支承法把锚点的**竖向位移**各自压成 0：锚点紧邻支座时该点竖向刚度
//     极大，反力按局部刚度比例分配，实测 min/max 相差 17 倍（畸变）；
//   · 最小弯曲能量法约束的是**沿索向的相对位移**（允许锚点随塔顶一起位移），
//     力由变形协调而非局部刚度决定，索力沿跨径平滑分布。
//
// 计入索自身伸长时（rigidCables = false），协调方程变为
//      δ_i(T) = T_i·L_i/(EA_i)   ⇒   F 的对角加 L_i/(EA_i)
// 等价于"把索换成刚度 EA/L 的弹性支承"，可用线性模型的弹性支承反力独立校核。
//
// 已知局限（工程上公认）：跨中短索（紧邻塔柱）可能算出零/负索力——那里梁本身
// 刚度大、不需要索。本实现用**主动集**把这类索固定在下限（默认 0）后重解其余
// 索，而不是让它们参与方程制造噪声。实桥若要求所有索都受力，应改用影响矩阵法
// 或直接指定索力。
struct CableForceOptions3D {
    bool rigidCables = true;     // true = 经典最小弯曲能量法（索不可伸长）
    double minTension = 0.0;     // 索力下限（绝对值）：低于此值的索钉在该值
    double minTensionFraction = 0.02;  // 保力下限 = 该比例 × 最大索力（短索不为 0）
    int maxActiveSet = 40;       // 主动集迭代上限
    bool checkStability = true;  // 检查"去掉索后结构是否仍稳定"（见下）
    bool verbose = false;
};

inline std::vector<double> cableTensionsMinBendingEnergy(const Model3D& m,
                                                         const std::vector<CableAnchor3D>& cables,
                                                         const CableForceOptions3D& opt = {}) {
    const std::size_t nc = cables.size();
    if (nc == 0) return {};

    // ---- 裸结构：去掉全部待定索；只由索连接的孤立节点补齐约束 ----
    Model3D mc = m;
    {
        std::vector<Element3D> keep;
        keep.reserve(mc.elements.size());
        for (const auto& e : mc.elements) {
            bool isTgt = false;
            for (const auto& c : cables) if (c.elem == e.id) { isTgt = true; break; }
            if (!isTgt) keep.push_back(e);
        }
        mc.elements = keep;
    }
    // 只由索连接的孤立节点（例如去索后的浮式塔顶）：补齐约束避免矩阵奇异。
    // **不能直接调 constrainDisconnected3D** —— 它会把有弹簧支承的节点也硬约束
    // 掉，于是"塔顶柔性"变成"塔顶刚性"，弹簧刚度彻底失效，索力退化成刚性支承
    // 法的结果（实测：本该 947 kN 的索被算成 2400 kN = P，恰好等于把塔当无限刚）。
    // 这里只补"没有弹簧支承"的那些自由度。
    {
        std::map<int, bool> connected;
        for (const auto& e : mc.elements) { connected[e.n1] = true; connected[e.n2] = true; }
        const DofMap3D dm0 = buildDofMap3D(mc);
        for (const auto& [id, x] : mc.nodes) {
            (void)x;
            if (connected[id]) continue;
            for (int k = 0; k < dm0.count(id); ++k) {
                bool hasSpring = false;
                for (const auto& c : mc.constraints)
                    if (c.node == id && c.dof == k + 1 && c.k > 0.0) { hasSpring = true; break; }
                if (!hasSpring) mc.constraints.push_back({id, k + 1, 0.0, 0.0});
            }
        }
    }

    DofMap3D dm = buildDofMap3D(mc);
    const int nd = dm.nDofs;
    SparseMat3D K = assembleStiffness3D(mc, dm);
    Eigen::VectorXd F0 = Eigen::VectorXd::Zero(nd);
    for (const auto& [node, dof, val] : mc.loads) {
        const int d = dm.safeDof(node, dof - 1);
        if (d >= 0) F0(d) += val;
    }
    // 弹性支承（k>0）：刚度已由 assembleStiffness3D 计入（见其"弹性支承留在
    // 刚度里"一段），这里**只补 k·value 的等效荷载项**。重复再加一次 k 会让
    // 弹簧刚度翻倍——实测「悬臂梁 + 塔顶弹簧」算例的索力被算成 1358 kN 而
    // 闭式解是 947 kN（误差 43%）。F0 的 k·value 项 assembleStiffness3D 不管，
    // 必须在这里补上（弹性支承带非零强制位移时才有）。
    for (const auto& c : mc.constraints) {
        if (c.k <= 0.0) continue;
        const int d = dm.safeDof(c.node, c.dof - 1);
        if (d < 0) continue;
        F0(d) += c.k * c.value;
    }
    std::vector<int> cdofs;
    std::vector<double> cvals;
    for (const auto& c : mc.constraints) {
        if (c.k > 0.0) continue;
        const int d = dm.safeDof(c.node, c.dof - 1);
        if (d < 0) continue;
        auto it = std::find(cdofs.begin(), cdofs.end(), d);
        if (it == cdofs.end()) { cdofs.push_back(d); cvals.push_back(c.value); }
        else cvals[std::distance(cdofs.begin(), it)] = c.value;
    }
    Eigen::VectorXd Fdl = F0;
    applyDirichlet(K, Fdl, cdofs, cvals);

    // ---- 单位力对矩阵 Ld（nd×nc）：列 k = 锚点 +e、另端 -e ----
    const auto isC = [&](int d) {
        return std::find(cdofs.begin(), cdofs.end(), d) != cdofs.end();
    };
    Eigen::MatrixXd Ld = Eigen::MatrixXd::Zero(nd, static_cast<int>(nc));
    std::vector<double> chord(nc, 0.0), EA(nc, 0.0);
    for (std::size_t k = 0; k < nc; ++k) {
        const Element3D* e = nullptr;
        for (const auto& q : m.elements) if (q.id == cables[k].elem) { e = &q; break; }
        if (!e) throw std::runtime_error("最小弯曲能量法：找不到索单元 "
                                         + std::to_string(cables[k].elem));
        const int A = cables[k].anchorNode;
        const int B = (e->n1 == A) ? e->n2 : e->n1;
        if (A != e->n1 && A != e->n2)
            throw std::runtime_error("最小弯曲能量法：锚点 " + std::to_string(A)
                                     + " 不是索单元 " + std::to_string(e->id) + " 的端点");
        const Vec3 d3 = m.nodes.at(B) - m.nodes.at(A);
        const double L = d3.norm();
        if (L < 1e-12) throw std::runtime_error("最小弯曲能量法：索 "
                                                + std::to_string(e->id) + " 长度退化");
        chord[k] = L;
        EA[k] = e->E * e->A;
        const Vec3 ev = d3 / L;
        const int sA = dm.dofStart[dm.index.at(A)];
        const int sB = dm.dofStart[dm.index.at(B)];
        // 单位**拉力**对：锚点被拉向另一端（+e），另一端被拉向锚点（-e）。
        // 符号不能反：写成"压力对"时整个解会反号，索力被解成负值后被主动集
        // 钉在下限 0 上（第一版就是这样，T 全是 0）。
        for (int a = 0; a < 3; ++a) {
            const int dA = sA + a, dB = sB + a;
            if (!isC(dA)) Ld(dA, static_cast<int>(k)) = +ev[a];
            if (!isC(dB)) Ld(dB, static_cast<int>(k)) = -ev[a];
        }
    }

    // ---- 柔度矩阵：一次分解 + (nc+1) 次回代 ----
    Factorization3D fac(K, SolverType::SimplicialLDLT, false);

    // 裸结构稳定性自检：最小弯曲能量法的前提是"去掉索后结构仍稳定"。
    // 这在索承体系里并非自动成立——若主梁的竖向支承全由索提供（纯索承、
    // 无支座），去索后梁在竖向是**机构**，柔度矩阵毫无意义，解出来的索力是
    // 舍入噪声（实测：三索算例的端索被解成 0）。用"随机向量 → K⁻¹ → 回代"
    // 检验分解是否为真逆：机构会沿零能模式放大到天文数字。
    if (opt.checkStability && nd > 0) {
        double eworst = 0.0;
        for (int probe = 0; probe < 2; ++probe) {
            Eigen::VectorXd r = Eigen::VectorXd::Zero(nd);
            for (int d = 0; d < nd; ++d) {
                if (isC(d)) continue;
                r(d) = (probe == 0) ? std::sin(1.7 * d + 0.3)
                                    : std::cos(0.31 * d + 1.1);
            }
            if (r.norm() < 1e-12) continue;
            const Eigen::VectorXd z = fac.solve(K * r);
            eworst = std::max(eworst, (z - r).norm() / r.norm());
        }
        if (!(eworst < 1e-4))
            throw std::runtime_error(
                "最小弯曲能量法：去掉索后结构接近机构（回代相对误差 "
                + std::to_string(eworst) + "），柔度矩阵不可用。"
                "该体系的主梁竖向支承由索提供（纯索承），请改用刚性支承连续梁法"
                "（CompletionStateOptions3D::CableForceMethod::RigidSupport）或直接指定索力。");
    }

    const Eigen::VectorXd u0 = fac.solve(Fdl);
    const Eigen::MatrixXd U = fac.solveMulti(Ld);
    Eigen::MatrixXd Fm = Ld.transpose() * U;
    Fm = 0.5 * (Fm + Fm.transpose());                  // 消掉舍入造成的非对称
    Eigen::VectorXd g = Ld.transpose() * u0;
    if (!opt.rigidCables)
        for (std::size_t k = 0; k < nc; ++k) Fm(static_cast<int>(k), static_cast<int>(k))
                                                += chord[k] / EA[k];

    // 锚点自由度全被约束时该索无法定力（柔度恒为 0）——直接报错，而不是给个伪解
    {
        double dmax = 0.0;
        for (std::size_t k = 0; k < nc; ++k) dmax = std::max(dmax, std::abs(Fm(static_cast<int>(k), static_cast<int>(k))));
        for (std::size_t k = 0; k < nc; ++k) {
            if (std::abs(Fm(static_cast<int>(k), static_cast<int>(k))) <= 1e-14 * std::max(dmax, 1e-30))
                throw std::runtime_error("最小弯曲能量法：索 " + std::to_string(cables[k].elem)
                                         + " 的锚点自由度被完全约束，无法由变形协调定力");
        }
    }

    // ---- 主动集：解 F·T = -g；低于下限的索钉住后重解其余 ----
    //
    // 下限的来历：跨中短索（紧邻塔柱）在最小弯曲能量下可能算出 0 或**负**索力
    // ——那里梁本身刚度大、确实"不需要"这根索。但实桥不许索松弛（风振、疲劳、
    // 索力测点、换索），工程上统一按"短索保力"处理：给一个下限，把这根索从
    // 方程中移出、力固定在下限。下限取**最大索力的固定比例**（默认 2%），
    // 这样与桥的规模、单位无关。
    auto runActiveSet = [&](double floor, std::vector<double>& Tv) {
        Tv.assign(nc, 0.0);
        std::vector<char> fx(nc, 0);
        int npin = 0;
        for (int pass = 0; pass < opt.maxActiveSet; ++pass) {
            std::vector<int> freeIdx;
            for (std::size_t k = 0; k < nc; ++k) if (!fx[k]) freeIdx.push_back(static_cast<int>(k));
            if (freeIdx.empty()) break;
            const int nf = static_cast<int>(freeIdx.size());
            Eigen::MatrixXd Fr(nf, nf);
            Eigen::VectorXd gr(nf);
            for (int i = 0; i < nf; ++i) {
                const int ki = freeIdx[i];
                double bi = -g(ki);
                for (std::size_t k = 0; k < nc; ++k)
                    if (fx[k]) bi -= Fm(ki, static_cast<int>(k)) * Tv[k];
                gr(i) = bi;
                for (int j = 0; j < nf; ++j) Fr(i, j) = Fm(ki, freeIdx[j]);
            }
            const Eigen::VectorXd Ts = Fr.ldlt().solve(gr);
            for (int i = 0; i < nf; ++i) Tv[freeIdx[i]] = Ts(i);
            int added = 0;
            for (int i = 0; i < nf; ++i) {
                const int ki = freeIdx[i];
                if (!(Tv[ki] > floor)) { Tv[ki] = floor; fx[ki] = 1; ++added; }
            }
            npin += added;
            if (added == 0) break;
        }
        return npin;
    };

    std::vector<double> T;
    int pinned = runActiveSet(opt.minTension, T);
    if (opt.minTensionFraction > 0.0) {
        double Tmax0 = 0.0;
        for (double t : T) Tmax0 = std::max(Tmax0, t);
        const double floor = std::max(opt.minTension, opt.minTensionFraction * Tmax0);
        if (floor > opt.minTension) {
            // 只需在"确有索低于该下限"时才重跑
            bool need = false;
            for (double t : T) if (t < floor) { need = true; break; }
            if (need) pinned = runActiveSet(floor, T);
        }
    }
    if (opt.verbose) {
        double tmin = 1e30, tmax = -1e30, sum = 0.0;
        for (std::size_t k = 0; k < nc; ++k) {
            tmin = std::min(tmin, T[k]);
            tmax = std::max(tmax, T[k]);
            sum += T[k];
        }
        std::printf("  [最小弯曲能量] T ∈ [%.4g, %.4g] kN，ΣT = %.4g kN，"
                    "保力下限钉住 %d 根（下限 %.4g kN）\n",
                    tmin / 1e3, tmax / 1e3, sum / 1e3, pinned, tmin / 1e3);
    }
    return T;
}

// ③ 制造线形（预抬高）迭代：解几何闭合 ΔX + u(X0 + ΔX) = 0。
//
// 敏感度口径（P3-3b）：三条路径统一写成 δ = -(I + G)⁻¹·(ΔX + u)，区别只在 G：
//   LowRank    G = -K⁻¹B·Kc·Bᵀ（Woodbury，nc 秩）——**默认**，与既有算例逐位一致；
//   Full       G = -K_t⁻¹·K_shape（完整形状敏感度，nt×nt 稠密，见上一节）；
//   FixedPoint G = 0（纯不动点 ΔX ← -u，用作收敛率对照）。
// 线搜索与不动点兜底三条路径完全相同，保证对比只反映 G 的差别。
enum class SensitivityMode3D { LowRank, Full, FixedPoint };

struct ErectionGeometryOptions3D {
    int maxIter = 20;
    double tolClosure = 1e-9;    // 几何闭合容差（m）
    double stepCap = 2.0;        // 单轮节点坐标变化上限（m），防野步长
    int maxLineSearch = 8;       // 回溯线搜索次数
    double lineSearchFactor = 0.4;   // 每次回溯的衰减系数
    // 每轮刷新索敏感度（W=K⁻¹B 与 Kc）。关掉能省一次分解，但 W 被冻在误差最大
    // 的那一轮上，收敛会明显变慢（实测 8 轮 → 10 轮，且每轮收敛率更差）。
    bool refreshSensitivity = true;
    SensitivityMode3D sensitivity = SensitivityMode3D::LowRank;
    ShapeSensitivityOptions3D shape;   // 仅 Full 使用
    bool verbose = false;
    NonlinearOptions3D nl;
};

struct ErectionGeometryResult3D {
    bool converged = false;
    int iterations = 0;
    std::vector<int> cableIds;
    std::map<int, Vec3> erected;    // 制造/安装线形节点坐标
    std::vector<double> camber;     // 预抬高 = erected - design（按自由度向量）
    std::vector<double> u;          // 成桥位移（相对制造线形）
    std::vector<double> tension;
    std::vector<double> chord;
    double maxClosureErr = 0.0;
    IterationTrace3D trace;          // 逐轮过程留痕（只记录，不参与计算）
    NewtonTrace3D lastNewton;        // 最后一次 evalGeom 的内层 Newton 过程
    // 第十九次 ③：几何闭合把参考构形改成了制造线形 X0+ΔX，out.u 是相对
    // 该构形的位移。回传最终模型（节点=制造线形、索 L0=下料长度），
    // 使成桥态稳定路径的 F0 / Fint(u0) / 切线刚度与 u0 严格同源。
    Model3D basisModel;
};

inline ErectionGeometryResult3D iterateErectionGeometry(Model3D m,
                                                        const std::vector<int>& cableIds,
                                                        const ErectionGeometryOptions3D& opt = {}) {
    ErectionGeometryResult3D out;
    if (cableIds.empty()) throw std::runtime_error("制造线形迭代：未指定索单元");
    out.cableIds = cableIds;
    out.trace.kind = "erection_geometry";
    out.trace.errKind = "closure_m";
    out.trace.maxIter = opt.maxIter;
    out.trace.tol = opt.tolClosure;
    out.trace.elems = cableIds;

    const DofMap3D dm = buildDofMap3D(m);
    const int nd = dm.nDofs;
    const std::map<int, Vec3> X0 = m.nodes;             // 设计线形

    // 约束自由度（不可动）与平动自由度（几何闭合只针对位置，不含转角）：
    // 制造线形是节点坐标，梁端转角由变形自行决定，不参与闭合方程。
    // **弹性支承（k>0）的自由度必须排除**：弹簧的平衡本身决定 u = T/k ≠ 0，
    // 这个沉降是物理的（基础/支座沉降），不能靠预抬高"抬掉"——若把它写进闭合
    // 方程，迭代会不断要求 u→0，而弹簧力只认位移，最终把索力压到零（实测）。
    std::vector<char> isC(nd, 0), isT(nd, 0), isSpring(nd, 0);
    for (const auto& c : m.constraints) {
        const int d = dm.safeDof(c.node, c.dof - 1);
        if (d < 0) continue;
        if (c.k > 0.0) { isSpring[d] = 1; continue; }
        isC[d] = 1;
    }
    for (std::size_t i = 0; i < dm.nodeIds.size(); ++i) {
        const int cnt = std::min(dm.dofCount[i], 3);
        for (int a = 0; a < cnt; ++a) isT[dm.dofStart[i] + a] = 1;
    }
    for (int d = 0; d < nd; ++d) if (isC[d] || isSpring[d]) isT[d] = 0;

    const std::size_t nc = cableIds.size();
    std::vector<const Element3D*> ep(nc, nullptr);
    for (std::size_t k = 0; k < nc; ++k) {
        for (const auto& q : m.elements) if (q.id == cableIds[k]) { ep[k] = &q; break; }
        if (!ep[k]) throw std::runtime_error("制造线形迭代：找不到索单元 "
                                             + std::to_string(cableIds[k]));
    }
    // 设计弦长（只用于过程留痕里的"成桥弦长偏差"，不参与闭合方程）
    std::vector<double> Ltar(nc, 0.0);
    for (std::size_t k = 0; k < nc; ++k)
        Ltar[k] = (X0.at(ep[k]->n2) - X0.at(ep[k]->n1)).norm();

    // 一次"应用几何 → 非线性求解 → 取闭合残差"
    struct GeomEval {
        double err = 0.0;
        std::vector<double> u, tension, chord;
        Eigen::VectorXd Fv;
        NewtonTrace3D newton;       // 本次评估的内层 Newton 过程（只留痕）
    };
    auto evalGeom = [&](const std::vector<double>& dx, NLTangent3D* tan) {
        // 把 ΔX 落到节点坐标上（参考构形随之改变 = 制造线形无应力）
        for (std::size_t i = 0; i < dm.nodeIds.size(); ++i) {
            const int s = dm.dofStart[i];
            Vec3 p = X0.at(dm.nodeIds[i]);
            const int cnt = std::min(dm.dofCount[i], 3);
            for (int a = 0; a < cnt; ++a) p[a] += dx[s + a];
            m.nodes[dm.nodeIds[i]] = p;
        }
        const NonlinearResult3D r = solveModel3DNonlinear(m, opt.nl, tan);
        GeomEval g;
        g.newton = r.trace;         // 每次评估自带内层过程，由主循环挑选收敛那轮
        g.u = r.u;
        g.chord.assign(nc, 0.0);
        g.tension.assign(nc, 0.0);
        for (std::size_t k = 0; k < nc; ++k) {
            std::size_t idx = 0;
            while (idx < r.elemIds.size() && r.elemIds[idx] != cableIds[k]) ++idx;
            if (idx >= r.elemIds.size())
                throw std::runtime_error("制造线形迭代：结果缺少索单元 "
                                         + std::to_string(cableIds[k]));
            g.chord[k] = r.Ln[idx];
            g.tension[k] = r.axial[idx];
        }
        g.Fv = Eigen::VectorXd::Zero(nd);
        double err = 0.0;
        for (int d = 0; d < nd; ++d) {
            if (!isT[d]) continue;
            g.Fv(d) = dx[d] + r.u[d];
            err = std::max(err, std::abs(g.Fv(d)));
        }
        g.err = err;
        return g;
    };

    std::vector<double> dX(nd, 0.0);                    // 制造线形相对设计线形的偏移
    CableSensitivity3D sens;                            // 冻结复用（G 随 ΔX 变化很小）
    bool haveS = false;
    double errPrev = 0.0;
    GeomEval cur;

    for (int it = 0; it < opt.maxIter; ++it) {
        const std::vector<double> dXprev = dX;   // 只用于过程留痕的步长统计
        NLTangent3D tan;
        const bool isLowRank = (opt.sensitivity == SensitivityMode3D::LowRank);
        // LowRank 需要收敛构形切线建 W/M；Full 需要它解 K_t⁻¹·K_shape；
        // FixedPoint 不需要任何切线，省掉一次装配。
        const bool needS = isLowRank && (!haveS || opt.refreshSensitivity ||
                       (it > 0 && errPrev > 0.0 && cur.err > 0.5 * errPrev));
        const bool needTangent = needS || (opt.sensitivity == SensitivityMode3D::Full);
        cur = evalGeom(dX, needTangent ? &tan : nullptr);
        out.lastNewton = cur.newton;   // 收敛轮（或末轮）的内层 Newton 过程
        out.iterations = it + 1;
        out.u = cur.u;
        out.tension = cur.tension;
        out.chord = cur.chord;
        out.maxClosureErr = cur.err;

        IterationStep3D step;       // 逐轮留痕，不参与任何判据/步长计算
        step.iter = it + 1;
        step.err = cur.err;
        for (std::size_t k = 0; k < nc; ++k)
            step.geomErr = std::max(step.geomErr, std::abs(cur.chord[k] - Ltar[k]));
        step.rebuilt = needS;
        if (opt.verbose)
            std::printf("  几何迭代 %d：闭合误差 = %.3e m\n", it + 1, cur.err);
        if (cur.err <= opt.tolClosure) {
            step.converged = true;
            out.trace.steps.push_back(step);
            out.converged = true;
            break;
        }
        if (needS) {
            sens = cableSensitivity3D(m, dm, cableIds, cur.u, cur.tension, isT, tan);
            haveS = true;
            ++out.trace.jRebuilds;
            if (sens.M.rows() > 0) {
                double dmin = sens.M(0, 0), dmax = dmin;
                for (int q = 1; q < sens.M.rows(); ++q) {
                    dmin = std::min(dmin, sens.M(q, q));
                    dmax = std::max(dmax, sens.M(q, q));
                }
                out.trace.sensDiagMin = dmin;
                out.trace.sensDiagMax = dmax;
            }
        }
        errPrev = cur.err;

        // ---- Newton 步：δ = -(I + G)⁻¹·Fv，三条路径只换 G ----
        Eigen::VectorXd delta = Eigen::VectorXd::Zero(nd);
        if (isLowRank) {
            // 低秩 Woodbury：G = -W·Kc·Bᵀ，(I+G)⁻¹ = I + W·M⁻¹·Kc·Bᵀ。
            // 这一分支保持与 P3-3b 之前逐位一致，不要改写运算顺序。
            const Eigen::VectorXd y =
                sens.M.fullPivLu().solve(sens.Kc.asDiagonal() * (sens.B.transpose() * cur.Fv));
            delta = -cur.Fv - sens.W * y;
            for (int d = 0; d < nd; ++d) if (!isT[d]) delta(d) = 0.0;
        } else if (opt.sensitivity == SensitivityMode3D::Full) {
            // 完整形状敏感度：G_full = -K_t⁻¹·K_shape，只在 isT 子空间求逆。
            // K_shape 不再是 nc 秩 ⇒ 不能走 Woodbury，代价是 nt×nt 稠密 LU。
            const ShapeSensitivityResult3D ss =
                computeShapeSensitivity3D(m, dm, cur.u, isT, tan, opt.shape);
            const int nt = static_cast<int>(ss.tdofs.size());
            Eigen::VectorXd FvT(nt);
            for (int i = 0; i < nt; ++i) FvT(i) = cur.Fv(ss.tdofs[i]);
            const Eigen::MatrixXd A =
                Eigen::MatrixXd::Identity(nt, nt) + ss.Gfull;
            const Eigen::FullPivLU<Eigen::MatrixXd> lu(A);
            if (!lu.isInvertible()) {
                // 不静默兜底：矩阵奇异就退到不动点步，由线搜索按实际误差裁决。
                // 成桥态若有近刚体规范自由度，稠密 (I+G_full) 会比低秩
                // Woodbury（只作用在索子空间）更容易病态——这是 Full 路径
                // 在实桥上并不比默认路径快的实测原因，见 §9.8。
                if (opt.verbose)
                    std::printf("      [shape] (I+G_full) 奇异 → 退到不动点步\n");
                for (int i = 0; i < nt; ++i) delta(ss.tdofs[i]) = -FvT(i);
            } else {
                const Eigen::VectorXd dT = lu.solve(-FvT);
                for (int i = 0; i < nt; ++i) delta(ss.tdofs[i]) = dT(i);
            }
            if (opt.verbose) {
                const Eigen::JacobiSVD<Eigen::MatrixXd> svd(A);
                std::printf("      [shape] nt=%d |K_shape|max=%.4g |G_full|max=%.4g "
                            "σ(I+G)∈[%.3g,%.3g] cond=%.3g invertible=%d\n",
                            nt, ss.kShapeMax, ss.gMax,
                            svd.singularValues().tail<1>()(0),
                            svd.singularValues()(0),
                            svd.singularValues()(0) /
                                std::max(svd.singularValues().tail<1>()(0), 1e-30),
                            lu.isInvertible() ? 1 : 0);
            }
        } else {
            // FixedPoint：G=0 ⇒ δ = -Fv，即 ΔX ← -u（对照用，非生产路径）。
            for (int d = 0; d < nd; ++d) if (isT[d]) delta(d) = -cur.Fv(d);
        }

        // ---- 回溯线搜索 ----
        // Newton 步在远离解时会严重超调：(I+G) 的最小特征值实测可达 0.03，
        // 步长被放大 30 倍，直接取整步会让误差反弹震荡（实桥算例实测）。
        // Armijo 条件按**实际**闭合误差衰减步长，是这里唯一可靠的判据。
        double mx = 0.0;
        for (std::size_t i = 0; i < dm.nodeIds.size(); ++i) {
            const int s = dm.dofStart[i];
            mx = std::max(mx, std::sqrt(delta(s) * delta(s) + delta(s + 1) * delta(s + 1)
                                        + delta(s + 2) * delta(s + 2)));
        }
        step.capped = (mx > opt.stepCap);
        double alpha = (mx > opt.stepCap) ? opt.stepCap / mx : 1.0;
        bool accepted = false;
        GeomEval bestG = cur;
        std::vector<double> bestDx = dX;
        double bestErr = cur.err;
        for (int ls = 0; ls < opt.maxLineSearch; ++ls) {
            ++step.lineSearch;
            std::vector<double> trial(nd, 0.0);
            for (int d = 0; d < nd; ++d) trial[d] = dX[d] + alpha * delta(d);
            const GeomEval g = evalGeom(trial, nullptr);
            if (g.err < bestErr) { bestErr = g.err; bestDx = trial; bestG = g; }
            if (opt.verbose)
                std::printf("      线搜索 α=%.4g → %.3e m\n", alpha, g.err);
            if (g.err <= opt.tolClosure || g.err <= (1.0 - 1.0e-4 * alpha) * cur.err) {
                dX = trial;
                cur = g;
                accepted = true;
                step.alpha = alpha;
                break;
            }
            alpha *= opt.lineSearchFactor;
        }
        if (!accepted) {
            step.fallback = true;
            step.alpha = 1.0;       // 不动点步是全量替换，不是带 α 的增量
            // Newton 方向失效时的兜底：退化为不动点步 ΔX ← -u。
            //
            // LowRank 的 G 只计入了索（ΔX 只通过索的弦长产生不平衡力），
            // 梁的参考形状同样参与：移动锚点改变梁参考轴方向、无应力长度
            // 与局部刚度，量级与索项相当。完整计入已由
            // computeShapeSensitivity3D 实现（P3-3b 完成），通过
            // SensitivityMode3D::Full 显式选用；默认仍走 LowRank，因为真实
            // 斜拉桥 COMPLETION 算例 6 轮闭合误差 0.158 → 1.4e-9 m、
            // 逐轮收敛比约 0.025、每轮 Newton 步均被线搜索接受、
            // 零次 FALLBACK，近似 G 没有导致 Newton 失效。三条路径的
            // 对拍与逐轮误差见 test_shape_sensitivity_3d.cpp / §9.8。
            //
            // 不动点步 ΔX ← -u 的收敛率 = |G| 的谱半径 < 1（结构稳定时），
            // 不需要任何敏感度，是这里唯一的收敛保证。
            std::vector<double> fp(nd, 0.0);
            for (int d = 0; d < nd; ++d) if (isT[d]) fp[d] = -cur.u[d];
            const GeomEval g = evalGeom(fp, nullptr);
            if (opt.verbose)
                std::printf("      Newton 步失效 → 不动点步 → %.3e m\n", g.err);
            if (g.err < bestErr) { dX = fp; cur = g; }
            else { dX = bestDx; cur = bestG; }   // 取试过的最优点
        }
        double smax = 0.0;
        for (int d = 0; d < nd; ++d)
            smax = std::max(smax, std::abs(dX[d] - dXprev[d]));
        step.stepMax = smax;
        // 几何闭合没有单一参考长度，stepRelMax 留给 0，Python 侧不展示该列。
        out.trace.steps.push_back(step);
    }
    out.trace.converged = out.converged;

    out.camber = dX;
    out.erected = m.nodes;
    out.basisModel = m;   // 节点 = 制造线形，L0 = 下料长度；与 out.u 同源
    return out;
}

// ④ 组合：一次给出下料索长 + 制造线形（施工要的两件套）。
struct CompletionCable3D {
    int elem = 0;
    int anchorNode = 0;       // 梁侧锚点（自动定索力时用）
    double tension = 0.0;     // 目标成桥索力；<=0 表示用刚性支承连续梁法自动确定
};

// ---- 目标索力：给定则用；否则按所选方法自动确定 ----
struct CompletionStateOptions3D {
    int maxIter = 20;
    double tolClosure = 1e-9;    // 几何闭合容差（m）
    double stepCap = 2.0;
    bool verbose = false;
    // 自动定索力的方法：默认最小弯曲能量法（见 ②b）。
    // RigidSupport 保留作对照——它在锚点紧邻支座时会给出畸变索力，只适合
    // 无塔、竖索、锚点远离支座的简单体系。
    enum class CableForceMethod { MinBendingEnergy, RigidSupport };
    CableForceMethod cableForce = CableForceMethod::MinBendingEnergy;
    CableForceOptions3D minEnergy;      // 最小弯曲能量法的选项
    // 几何闭合的敏感度口径（默认 LowRank，与既有算例逐位一致）。
    SensitivityMode3D sensitivity = SensitivityMode3D::LowRank;
    ShapeSensitivityOptions3D shape;
    NonlinearOptions3D nl;
};

struct CompletionStateResult3D {
    bool converged = false;
    int iterations = 0;
    std::vector<int> elems;
    std::vector<double> L0;          // 下料索长（无应力长度）
    std::vector<double> tension;     // 成桥索力
    std::vector<double> chord;       // 成桥弦长（应回到设计弦长）
    std::vector<double> Ltarget;     // 设计弦长
    std::map<int, Vec3> erected;     // 制造/安装线形
    std::vector<double> camber;      // 预抬高 = erected - design（按自由度向量）
    std::vector<double> u;           // 成桥位移（相对制造线形）
    double maxClosureErr = 0.0;
    double maxTensionErr = 0.0;
    IterationTrace3D trace;          // 透传制造线形几何闭合的逐轮过程
    NewtonTrace3D lastNewton;        // 透传收敛轮的内层 Newton 过程
    // 第十九次 ③：与 out.u 同源的最终模型（制造线形 + 下料 L0）。
    // solveCompletionState3D 按值接收 Model3D，调用方手里的模型仍是
    // 设计线形 + .dat 原始 L0，不能直接拿来算成桥态起点的内力。
    Model3D basisModel;
};

inline CompletionStateResult3D solveCompletionState3D(Model3D m,
                                                      const std::vector<CompletionCable3D>& cables,
                                                      const CompletionStateOptions3D& opt = {}) {
    CompletionStateResult3D out;
    if (cables.empty()) throw std::runtime_error("成桥态求解：未指定索");
    const std::size_t nc = cables.size();
    out.elems.resize(nc);
    for (std::size_t k = 0; k < nc; ++k) out.elems[k] = cables[k].elem;

    // ---- 目标索力：给定则用；否则按所选方法自动定 ----
    std::vector<double> Tst(nc, 0.0);
    std::vector<int> needAuto;
    for (std::size_t k = 0; k < nc; ++k) {
        if (cables[k].tension > 0.0) Tst[k] = cables[k].tension;
        else needAuto.push_back(static_cast<int>(k));
    }
    if (!needAuto.empty()) {
        std::vector<CableAnchor3D> ca;
        for (int k : needAuto) ca.push_back({cables[k].elem, cables[k].anchorNode});
        std::vector<double> Ta;
        if (opt.cableForce == CompletionStateOptions3D::CableForceMethod::RigidSupport) {
            Ta = cableTensionsRigidSupport(m, ca);
        } else {
            CableForceOptions3D fo = opt.minEnergy;
            fo.verbose = opt.minEnergy.verbose || opt.verbose;
            Ta = cableTensionsMinBendingEnergy(m, ca, fo);
        }
        for (std::size_t j = 0; j < needAuto.size(); ++j) {
            Tst[needAuto[j]] = Ta[j];
            // 索力非正 ⇒ 下料索长反算无解（索做多长都张不紧）。必须报错而不是
            // 塞一个数进去：这意味着该索在此恒载下不参与受力（短索紧邻塔柱时
            // 常见），应当指定索力或用影响矩阵法。
            if (Ta[j] <= 0.0)
                throw std::runtime_error(
                    "成桥态求解：自动定出的索力非正（索 " + std::to_string(cables[needAuto[j]].elem)
                    + " = " + std::to_string(Ta[j] / 1e3) + " kN）。"
                    "请指定该索的目标索力，或改用影响矩阵法/最小弯曲能量法加索力下限。");
        }
    }

    // ---- 下料索长：由设计弦长 + 目标索力闭式反算（无需任何结构迭代）----
    std::vector<double> Ltar(nc, 0.0);
    for (std::size_t k = 0; k < nc; ++k) {
        Element3D* e = nullptr;
        for (auto& q : m.elements) if (q.id == cables[k].elem) { e = &q; break; }
        if (!e) throw std::runtime_error("成桥态求解：找不到索单元 "
                                         + std::to_string(cables[k].elem));
        const Vec3 d3 = m.nodes.at(e->n2) - m.nodes.at(e->n1);
        Ltar[k] = d3.norm();
        const double Lh = std::sqrt(d3.x() * d3.x() + d3.y() * d3.y());
        e->L0 = cableUnstrainedLengthForTension(Ltar[k], Tst[k], e->E * e->A, e->w, Lh);
    }
    out.Ltarget = Ltar;

    // ---- 制造线形：几何闭合迭代 ----
    std::vector<int> ids(nc);
    for (std::size_t k = 0; k < nc; ++k) ids[k] = cables[k].elem;
    ErectionGeometryOptions3D eo;
    eo.maxIter = opt.maxIter;
    eo.tolClosure = opt.tolClosure;
    eo.stepCap = opt.stepCap;
    eo.verbose = opt.verbose;
    eo.sensitivity = opt.sensitivity;
    eo.shape = opt.shape;
    eo.nl = opt.nl;
    const ErectionGeometryResult3D eg = iterateErectionGeometry(m, ids, eo);

    out.trace = eg.trace;              // 制造线形几何闭合的逐轮过程
    out.lastNewton = eg.lastNewton;    // 收敛轮的内层 Newton 过程
    out.trace.targetTension = Tst;     // 给定或自动定出的目标成桥索力
    out.iterations = eg.iterations;
    out.converged = eg.converged;
    out.maxClosureErr = eg.maxClosureErr;
    out.tension = eg.tension;
    out.chord = eg.chord;
    out.camber = eg.camber;
    out.erected = eg.erected;
    out.u = eg.u;
    out.L0.assign(nc, 0.0);
    for (std::size_t k = 0; k < nc; ++k) {
        for (const auto& e : m.elements)
            if (e.id == cables[k].elem) { out.L0[k] = e.L0; break; }
        out.maxTensionErr = std::max(out.maxTensionErr,
                                     std::abs(eg.tension[k] - Tst[k]) / Tst[k]);
    }
    out.basisModel = eg.basisModel;   // 与 out.u 同源（制造线形 + 最终 L0）
    return out;
}

// 预应力等效荷载，公式与线性阶段 solveModel3DStages 相同：
// 直线束 = 两端轴力 Pe·c 与偏心弯矩 Pe·e·(ẑ×c)；
// 曲线束再加两端同向竖向力 4Pe·s/L 和均布 q=−8Pe·s/L² 的节点化。
// 非线性阶段每次都重算全量平衡，这些荷载必须在张拉之后一直保留。
inline std::vector<std::tuple<int, int, double>> prestressEquivalentLoadsAtPe(
        const Model3D& m, const std::vector<Element3D>& active,
        const Model3D::Prestress3D& ps, double Pe, const std::string& ptag) {
    if (!ps.profile.empty())
        return prestressProfileEquivalentLoads3D(m, active, ps, Pe, ptag);
    auto elemIn = [&](int id) -> const Element3D* {
        for (const auto& e : active) if (e.id == id) return &e;
        return nullptr;
    };
    if (ps.elems.empty())
        throw std::runtime_error(ptag + " 没有 ELEM 列表");
    std::map<int, int> deg;
    for (int eid : ps.elems) {
        const Element3D* e = elemIn(eid);
        if (!e)
            throw std::runtime_error(ptag + " 引用了本阶段未激活的单元 "
                                     + std::to_string(eid));
        if (e->type != "BEAM" && e->type != "BEAM7")
            throw std::runtime_error(ptag + " 只能施加到梁单元");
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
    std::vector<std::tuple<int, int, double>> loads;
    const double mx = Pe * ps.e * (-ay);
    const double my = Pe * ps.e * ax;
    loads.push_back({head, 1, Pe * ax});
    loads.push_back({head, 2, Pe * ay});
    loads.push_back({head, 3, Pe * az});
    loads.push_back({head, 4, mx});
    loads.push_back({head, 5, my});
    loads.push_back({tail, 1, -Pe * ax});
    loads.push_back({tail, 2, -Pe * ay});
    loads.push_back({tail, 3, -Pe * az});
    loads.push_back({tail, 4, -mx});
    loads.push_back({tail, 5, -my});
    if (ps.s == 0.0) return loads;

    std::map<int, std::vector<int>> adj;
    for (int eid : ps.elems) {
        const Element3D* e = elemIn(eid);
        adj[e->n1].push_back(e->n2);
        adj[e->n2].push_back(e->n1);
    }
    std::vector<int> chain{head};
    int cur = head, prev = -1;
    while (cur != tail) {
        int nxt = -1;
        for (int nb : adj[cur]) if (nb != prev) { nxt = nb; break; }
        if (nxt < 0) throw std::runtime_error(ptag + " 的单元链不连通");
        chain.push_back(nxt);
        prev = cur;
        cur = nxt;
    }
    auto dist = [&](int a, int b) {
        return (m.nodes.at(b) - m.nodes.at(a)).norm();
    };
    for (int nd : chain) {
        if (nd == head || nd == tail) continue;
        const Vec3 w = m.nodes.at(nd) - m.nodes.at(head);
        const double cx = w.y() * dv.z() - w.z() * dv.y();
        const double cy = w.z() * dv.x() - w.x() * dv.z();
        const double cz = w.x() * dv.y() - w.y() * dv.x();
        const double perp = std::sqrt(cx * cx + cy * cy + cz * cz) / L;
        if (perp > 1e-6 * L)
            throw std::runtime_error(ptag + " 是曲线筋，单元必须共线");
    }
    const double tz = 4.0 * Pe * ps.s / L;
    const double qz = -8.0 * Pe * ps.s / (L * L);
    loads.push_back({head, 3, tz});
    loads.push_back({tail, 3, tz});
    for (std::size_t k = 0; k < chain.size(); ++k) {
        double half = 0.0;
        if (k == 0) half = dist(chain[0], chain[1]) / 2.0;
        else if (k + 1 == chain.size()) half = dist(chain[k - 1], chain[k]) / 2.0;
        else half = (dist(chain[k - 1], chain[k]) + dist(chain[k], chain[k + 1])) / 2.0;
        loads.push_back({chain[k], 3, qz * half});
    }
    return loads;
}

inline std::vector<std::tuple<int, int, double>> prestressEquivalentLoads(
        const Model3D& m, const std::vector<Element3D>& active,
        const Model3D::Prestress3D& ps, const std::string& ptag) {
    if (ps.P <= 0.0)
        throw std::runtime_error(ptag + " 的张拉力必须为正");
    if (ps.loss <= 0.0 || ps.loss > 1.0)
        throw std::runtime_error(ptag + " 的 LOSS 必须在 (0,1]");
    return prestressEquivalentLoadsAtPe(m, active, ps, ps.P * ps.loss, ptag);
}

// 非线性施工阶段。每个阶段是当前已激活结构上的**全量平衡**，不是线性内核的
// 荷载增量。位移不能再按阶段相加。TENSION= 用无应力索长迭代命中目标力；
// 没有 TENSION= 的阶段只做一次共转求解，已有索的 L0 保持不变。
// 预应力等效荷载从张拉阶段起一直保留在外荷载里。
// 与线性内核 compute3DBeamEnvelope 同一套截面内力约定：N 拉为正，My 下侧受拉为正。
struct BeamEnd3D {
    double N = 0, Vy = 0, Vz = 0, T = 0, My = 0, Mz = 0;
};

struct NLStageResult3D {
    int id = 0;
    bool converged = false;
    NewtonTrace3D newton;   // 本阶段全量平衡的内层 Newton 过程（每阶段一段）
    DofMap3D dm;
    std::vector<double> u;
    // 第二十次 ③b：本阶段平衡态的**同源模型**（只含已激活单元、累计阶段
    // 荷载、当前 L0、constrainDisconnected3D 补过的约束）。u 是相对这份
    // 模型求解出来的，调用方要拿它做切线刚度 / 弧长起点时必须用这一份，
    // 不能拿全阶段的 m 或成桥态 basisModel（第十九次 ③ 同源缺陷同理）。
    // 默认路径只是多一次拷贝，既有输出逐位不变。
    Model3D model;
    std::map<int, double> cableForce;
    std::map<int, double> cableL0;
    // STAGEEVOL=1（opt-in）：本阶段末每束已张拉演化束的当前状态。默认空。
    std::vector<StagePrestressState> prestressStates;
    // 键是单元号，值是 i 端、j 端。只含本阶段激活的梁。
    std::map<int, std::pair<BeamEnd3D, BeamEnd3D>> beamEnds;
    // 仅最后一个含索阶段：切线刚度上的活载梁端包络。无索模型不填，避免和线弹性包络重复。
    std::vector<LiveBeamEnvelope3D> liveBeam;
    std::vector<StageLiveEnvelope3D> liveDisp;
    LaneImpact3D liveImpact;
    bool liveTangent = false;
};

inline void fillTangentGirderLive(const Model3D& mc, const NLTangent3D& tangent,
                                  NLStageResult3D& row);


}  // namespace fem
