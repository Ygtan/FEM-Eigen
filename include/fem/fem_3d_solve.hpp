#pragma once

// 装配与求解/诊断/一致节点荷载(FEF)。2026-12-28 自 fem_3d.hpp 拆出（内容逐行未改）。
#include "fem_3d_model.hpp"

namespace fem {

// ==================== 装配与求解 ====================

// 三维线性系统的装配结果。影响线/影响面扫描可复用同一份 K 的分解。
struct Assembled3D {
    DofMap3D dm;
    SparseMat3D K0;                 // 未施加约束（可用于反力 K0*U - F0）
    Eigen::VectorXd F0;
    SparseMat3D K;                  // 已施加 Dirichlet，可直接分解
    Eigen::VectorXd F;              // 已施加 Dirichlet
    std::vector<int> cdofs;
    std::vector<double> cvals;
    std::vector<char> isConstrained;
};

// 一次三维线性求解的诊断元数据：实际后端、是否回退、回退原因、最大相对残差、
// 实际求解矩阵自由度规模（内核 K.rows()，含 BEAM7 翘曲自由度）。
// 供结果文件写出，避免"结果看不出 LDLT 是否回退 / 残差多大 / 规模多大"这类黑箱。
struct SolveDiagnostics3D {
    std::string backend = "SimplicialLDLT";
    bool fellBack = false;
    std::string fallbackReason;
    double relativeResidual = 0.0;
    long long solves = 0;
    long long dofs = 0;
    // G22 opt-in 只受拉活动集迭代诊断；off 时摘要不写这些字段，逐位不变。
    std::string tensionOnly = "off";
    int tensionOnlyRounds = 0;
    std::string tensionOnlyDeactivated;
    double tensionOnlyMinActiveN = 0.0;
};

inline SolveDiagnostics3D& lastSolveDiagnostics3D() {
    static SolveDiagnostics3D d;
    return d;
}

inline double linearResidual3D(const SparseMat3D& K,
                               const Eigen::VectorXd& b,
                               const Eigen::VectorXd& x) {
    const double fNorm = std::max(1.0, b.norm());
    return (K * x - b).norm() / fNorm;
}

// 残差分两级：明显错误直接抛异常；中等残差只警告——
// 细长梁单元链的条件数按 ~N⁴ 增长，残差 1e-5 量级属于模型本身病态，
// 并不是求解错误，不应因此中断计算。
// 一次求解与 Factorization3D 复用回代必须走同一道守卫，不能只查 NaN/Inf。
inline double solveRelativeResidual3D(const SparseMat3D& K,
                                      const Eigen::VectorXd& b,
                                      const Eigen::VectorXd& x) {
    const double rel = linearResidual3D(K, b, x);
    if (rel > 1e-3)
        throw std::runtime_error("三维求解：相对残差过大 (" + std::to_string(rel) +
                                 ")，矩阵可能奇异或约束不足");
    if (rel > 1e-6)
        std::cerr << "[警告] 三维求解相对残差 " << rel
                  << "：模型可能病态（细长梁单元过多或刚度比悬殊）\n";
    return rel;
}

inline void recordSolveDiagnostics3D(const char* backend, bool fellBack,
                                     const std::string& reason, double rel,
                                     int dofs = 0) {
    auto& d = lastSolveDiagnostics3D();
    d.backend = backend;
    d.fellBack = fellBack;
    d.fallbackReason = reason;
    d.relativeResidual = std::max(d.relativeResidual, rel);
    d.dofs = std::max(d.dofs, static_cast<long long>(dofs));
    ++d.solves;
}

// 稀疏直接法求解。首选 SimplicialLDLT（对称正定），失败时回退 SparseLU。
// 显式请求 SolverType::CHOLMOD 时走 SuiteSparse 可复用分解，CHOLMOD 不可用
// 或不适用时直接抛错，拒绝静默回退（与 Factorization3D 策略一致）。
// 旧实现把稀疏矩阵转成 Eigen::MatrixXd 后用 FullPivLU 稠密求解，
// 内存 O(n²)、时间 O(n³)：6000 自由度需 288 MB，是三维分析的规模天花板。
inline Eigen::VectorXd solveSparse3D(
    const SparseMat3D& K, const Eigen::VectorXd& F,
    SolverType type = SolverType::SimplicialLDLT) {
    if (type == SolverType::CHOLMOD) {
        // 显式请求 CHOLMOD：分解失败直接抛错，不静默回退 LDLT/LU。
        ReusableSolver cholmod(SolverType::CHOLMOD);
        cholmod.analyze(K);
        cholmod.factorize(K);
        Eigen::VectorXd U = cholmod.solve(F);
        const double rel = solveRelativeResidual3D(K, F, U);
        recordSolveDiagnostics3D("CHOLMOD", false, "", rel,
                                 static_cast<int>(K.rows()));
        return U;
    }
    Eigen::VectorXd U;
    bool usedLu = false;
    Eigen::SimplicialLDLT<SparseMat3D> ldlt;
    ldlt.compute(K);
    if (ldlt.info() == Eigen::Success) {
        U = ldlt.solve(F);
        if (ldlt.info() != Eigen::Success || !U.allFinite()) U.resize(0);
    }
    if (U.size() == 0) {
        usedLu = true;
        Eigen::SparseLU<SparseMat3D, Eigen::COLAMDOrdering<int>> lu;
        lu.compute(K);
        if (lu.info() != Eigen::Success)
            throw std::runtime_error("三维求解失败：矩阵奇异，请检查约束是否充分");
        U = lu.solve(F);
        if (lu.info() != Eigen::Success || !U.allFinite())
            throw std::runtime_error("三维求解失败：矩阵奇异，请检查约束是否充分");
    }

    const double rel = solveRelativeResidual3D(K, F, U);
    recordSolveDiagnostics3D(usedLu ? "SparseLU" : "SimplicialLDLT", usedLu,
        usedLu ? "SimplicialLDLT 分解失败或解非有限，回退 SparseLU" : "", rel,
        static_cast<int>(K.rows()));
    return U;
}

// 可复用的稀疏分解：一次分解，多次回代。
//
// 默认 SimplicialLDLT，失败自动回退 SparseLU（保持旧行为）。
// 显式传 SolverType::CHOLMOD 时走 SuiteSparse——fem.hpp 里那套
// analyzePattern/factorize 分离的 CHOLMOD 封装此前只在 example_cholmod.cpp
// 里演示过一次，从来没有接到真正的求解路径上（P1-7）。CHOLMOD 不可用
// （未装 SuiteSparse）或矩阵不适用时，这里会静默回退到 LDLT/ LU。
class Factorization3D {
public:
    // enforceResidual=true（默认，线性/影响线/多右端项路径）：回代后走与
    // solveSparse3D 同级的残差守卫。非线性 Newton 的试探切线可能病态，
    // 由外层平衡残差与线搜索判收敛，构造时显式传 false 避免误中断。
    explicit Factorization3D(const SparseMat3D& K,
                             SolverType type = SolverType::SimplicialLDLT,
                             bool enforceResidual = true) {
        compute(K, type, false, enforceResidual);
    }

    void compute(const SparseMat3D& K,
                 SolverType type = SolverType::SimplicialLDLT,
                 bool allowFallback = false,
                 bool enforceResidual = true) {
        enforceResidual_ = enforceResidual;
        n_ = static_cast<int>(K.rows());
        K_ = K;                    // 回代残差守卫与一次求解同 K 同判据
        type_ = type;
        useCholmod_ = false;
        useLu_ = false;
        ok_ = false;
        fallbackReason_.clear();

        if (type == SolverType::CHOLMOD) {
            try {
                cholmod_.analyze(K);
                cholmod_.factorize(K);
                useCholmod_ = true;
                ok_ = true;
                return;
            } catch (const std::exception& e) {
                fallbackReason_ = e.what();
                if (!allowFallback) {
                    throw std::runtime_error(
                        std::string("三维求解：显式请求 CHOLMOD 失败，已拒绝静默回退：")
                        + fallbackReason_);
                }
                useCholmod_ = false;   // 仅调用方明确允许时才回退
            }
        }

        ldlt_.compute(K);
        if (ldlt_.info() == Eigen::Success) {
            ok_ = true;
            return;
        }
        fallbackReason_ = "SimplicialLDLT 分解失败，回退 SparseLU";
        useLu_ = true;
        lu_.compute(K);
        ok_ = (lu_.info() == Eigen::Success);
    }

    // 结构不变、只有数值变化时只做数值分解，省掉重复的符号分解与排序。
    void refactorize(const SparseMat3D& K) {
        K_ = K;
        if (!ok_) { compute(K, type_); return; }
        if (useCholmod_) { cholmod_.factorize(K); return; }
        if (useLu_) {
            lu_.factorize(K);
            ok_ = (lu_.info() == Eigen::Success);
            return;
        }
        ldlt_.factorize(K);
        if (ldlt_.info() != Eigen::Success) {
            fallbackReason_ = "SimplicialLDLT 数值分解失败，回退 SparseLU";
            useLu_ = true;
            lu_.compute(K);
            ok_ = (lu_.info() == Eigen::Success);
        }
    }

    SolverType type() const { return type_; }
    bool ok() const { return ok_; }
    bool usingCholmod() const { return useCholmod_; }
    bool usingLu() const { return useLu_; }
    bool fellBack() const { return !fallbackReason_.empty(); }
    const std::string& fallbackReason() const { return fallbackReason_; }
    const char* usedBackend() const {
        if (useCholmod_) return "CHOLMOD";
        if (useLu_) return "SparseLU";
        return "SimplicialLDLT";
    }

    Eigen::VectorXd solve(const Eigen::VectorXd& b) const {
        if (!ok_) throw std::runtime_error("三维求解：矩阵分解失败");
        // 三种分解的 solve() 返回不同的表达式类型，不能放在同一个 ?: 里。
        Eigen::VectorXd x;
        if (useCholmod_) x = cholmod_.solve(b);
        else if (useLu_) x = lu_.solve(b);
        else             x = ldlt_.solve(b);
        if (!x.allFinite())
            throw std::runtime_error("三维求解失败：结果含 NaN/Inf，矩阵可能奇异");
        const double rel = linearResidual3D(K_, b, x);
        recordSolveDiagnostics3D(usedBackend(), fellBack(), fallbackReason_, rel,
                                 static_cast<int>(K_.rows()));
        if (enforceResidual_) {
            if (rel > 1e-3)
                throw std::runtime_error("三维求解：相对残差过大 ("
                    + std::to_string(rel) + ")，矩阵可能奇异或约束不足");
            if (rel > 1e-6)
                std::cerr << "[警告] 三维求解相对残差 " << rel
                          << "：模型可能病态（细长梁单元过多或刚度比悬殊）\n";
        }
        return x;
    }

    // 多右端项：B 的每一列一个右端项，返回同尺寸解矩阵。
    // CHOLMOD 原生支持多右端项；Eigen 后端逐列回代。
    Eigen::MatrixXd solveMulti(const Eigen::MatrixXd& B) const {
        if (useCholmod_) {
            Eigen::MatrixXd X = cholmod_.solveMulti(B);
            double rel = 0.0;
            for (int c = 0; c < static_cast<int>(B.cols()); ++c) {
                if (!X.col(c).allFinite())
                    throw std::runtime_error("三维求解失败：结果含 NaN/Inf，矩阵可能奇异");
                const Eigen::VectorXd bc = B.col(c);
                const Eigen::VectorXd xc = X.col(c);
                rel = std::max(rel, linearResidual3D(K_, bc, xc));
                if (enforceResidual_ && rel > 1e-3)
                    throw std::runtime_error("三维求解：相对残差过大 ("
                        + std::to_string(rel) + ")，矩阵可能奇异或约束不足");
            }
            recordSolveDiagnostics3D(usedBackend(), fellBack(), fallbackReason_, rel,
                                     static_cast<int>(K_.rows()));
            return X;
        }
        Eigen::MatrixXd X(n_, B.cols());
        for (int c = 0; c < static_cast<int>(B.cols()); ++c)
            X.col(c) = solve(Eigen::VectorXd(B.col(c)));
        return X;
    }

private:
    SparseMat3D K_;
    bool enforceResidual_ = true;
    Eigen::SimplicialLDLT<SparseMat3D> ldlt_;
    Eigen::SparseLU<SparseMat3D, Eigen::COLAMDOrdering<int>> lu_;
    ReusableSolver cholmod_{SolverType::CHOLMOD};
    SolverType type_ = SolverType::SimplicialLDLT;
    bool useCholmod_ = false;
    bool useLu_ = false;
    bool ok_ = false;
    int n_ = 0;
    std::string fallbackReason_;
};

// =====================================================================
// 3D 单元分布荷载 / 自重的一致节点荷载（含固端力 FEF）
// ---------------------------------------------------------------------
// 与 fem_2d.cpp::distributedLoadEquivalent / elementEquivalentLoad 同构。
// 唯一的关键差异：3D 有两个弯曲平面。局部 y(v-θz, 用 Iz) 平面的弯矩 FEF
// 与局部 z(w-θy, 用 Iy) 平面**符号相反**，依据 beam3DLocalStiffness 中
//   K(1,5) = +6·kz·L   (v-θz)
//   K(2,4) = -6·ky·L   (w-θy, 因 θy = -∂w/∂x，Hermite 形函数 N2/N4 取负)
// 局部自由度顺序 [u1,v1,w1,θx1,θy1,θz1,u2,v2,w2,θx2,θy2,θz2]。
// 全局等效荷载 = T^T · fl（T 为 beam3DTransformation，正交分块对角）。
// =====================================================================
inline std::string upperAscii3(std::string s) {
    for (char& c : s)
        if (c >= 'a' && c <= 'z') c = static_cast<char>(c - 'a' + 'A');
    return s;
}

// 支持 "1"、"1-10"、"1,3,5-8"（2D 的 detail::parseRange 在 fem_2d.hpp，
// fem_3d.hpp 不 include 它，故这里自带一份轻量实现）。
inline std::vector<int> parseElemRange3(const std::string& spec) {
    std::vector<std::string> parts;
    std::string cur;
    for (char c : spec) {
        if (c == ',') { parts.push_back(cur); cur.clear(); }
        else cur.push_back(c);
    }
    parts.push_back(cur);
    std::vector<int> ids;
    for (const auto& p : parts) {
        if (p.empty()) continue;
        const std::size_t dash = p.find('-');
        if (dash == std::string::npos) {
            ids.push_back(std::stoi(p));
        } else {
            const int a = std::stoi(p.substr(0, dash));
            const int b = std::stoi(p.substr(dash + 1));
            for (int i = a; i <= b; ++i) ids.push_back(i);
        }
    }
    return ids;
}

// 返回全局单位方向向量。G* = 全局轴；L* = 单元局部轴（随单元朝向变化）。
inline Vec3 resolveLoadDir3(const std::string& raw, const Vec3& p1, const Vec3& p2) {
    const std::string d = upperAscii3(raw);
    if (d == "GX") return Vec3(1.0, 0.0, 0.0);
    if (d == "GY") return Vec3(0.0, 1.0, 0.0);
    if (d == "GZ") return Vec3(0.0, 0.0, 1.0);
    if (d == "LX" || d == "LY" || d == "LZ") {
        const auto T = beam3DTransformation(p1, p2);
        const Mat3 R = T.block<3, 3>(0, 0).transpose();  // col0=ex, col1=ey, col2=ez
        return R.col(d == "LX" ? 0 : (d == "LY" ? 1 : 2));
    }
    throw std::runtime_error("3D *ELEMENT_LOAD 方向不支持: " + raw +
                             "（仅支持 GX/GY/GZ/LX/LY/LZ）");
}

// 单个分布荷载的等效节点荷载，返回【全局】向量：BEAM 12 / 轴向 6。
inline Eigen::VectorXd distributedLoadEquivalent3D(const Element3D& e,
        const Vec3& p1, const Vec3& p2, const Vec3& gdir, double q1, double q2) {
    const Vec3 d = p2 - p1;
    const double L = std::max(d.norm(), 1e-12);
    const bool axial = (e.type != "BEAM" && e.type != "BEAM7");
    if (axial) {  // 线性形函数：只有 6 个平动自由度，直接按全局方向分配
        Eigen::VectorXd fe = Eigen::VectorXd::Zero(6);
        const double wi = L / 6.0 * (2.0 * q1 + q2);
        const double wj = L / 6.0 * (q1 + 2.0 * q2);
        for (int k = 0; k < 3; ++k) {
            fe(k)     = wi * gdir(k);
            fe(3 + k) = wj * gdir(k);
        }
        return fe;
    }
    const auto T = beam3DTransformation(p1, p2);
    const Mat3 lam = T.block<3, 3>(0, 0);          // = R^T，全局 -> 局部
    const Vec3 gi = lam * (q1 * gdir);             // 局部 i 端分布荷载
    const Vec3 gj = lam * (q2 * gdir);
    const double L2 = L * L;
    Eigen::VectorXd fl = Eigen::VectorXd::Zero(12);
    // 轴向（含梯形）：与 2D 完全同式
    fl(0) = L / 6.0 * (2.0 * gi(0) + gj(0));
    fl(6) = L / 6.0 * (gi(0) + 2.0 * gj(0));
    // 局部 y 弯曲 v-θz（Iz）：FEF 弯矩 +qL^2/12 / -qL^2/12
    fl(1)  = L / 20.0 * (7.0 * gi(1) + 3.0 * gj(1));
    fl(5)  =  L2 / 60.0 * (3.0 * gi(1) + 2.0 * gj(1));
    fl(7)  = L / 20.0 * (3.0 * gi(1) + 7.0 * gj(1));
    fl(11) = -L2 / 60.0 * (2.0 * gi(1) + 3.0 * gj(1));
    // 局部 z 弯曲 w-θy（Iy）：两个弯矩项符号与上面相反
    fl(2)  = L / 20.0 * (7.0 * gi(2) + 3.0 * gj(2));
    fl(4)  = -L2 / 60.0 * (3.0 * gi(2) + 2.0 * gj(2));
    fl(8)  = L / 20.0 * (3.0 * gi(2) + 7.0 * gj(2));
    fl(10) =  L2 / 60.0 * (2.0 * gi(2) + 3.0 * gj(2));
    // fl(3)/fl(9) 为分布扭矩，暂不开放（保持 0）
    return T.transpose() * fl;
}

// 第五十一次 opt-in：3D 温度等效节点荷载（与 2D uniformTempEquivalent /
// gradientTempEquivalent 同公式、同符号约定）。
//   均匀 UNIFORM：轴力 N = E·A·α·ΔT，升温把两端沿轴向推开
//                （i 端 -N·î，j 端 +N·î；与收缩 strain 的符号相反）。
//   梯度 GRADIENT：竖向温度梯度沿局部 z，绕局部 y 轴弯曲，
//                M = E·Iy·α·ΔT/h，落在 (θy1, θy2) = (-M, +M)，
//                与 κ0y 固端力同式（θy = -dw/dx）。只支持 BEAM。
// alpha=0 或 dT=0 时返回长度 0 的空向量，调用方据此早退、逐位不变。
inline Eigen::VectorXd temperatureEquivalent3D(const Model3D& m,
        const Element3D& e, double dT, bool gradient) {
    if (e.alpha == 0.0 || dT == 0.0) return Eigen::VectorXd::Zero(0);
    if (e.type == "BEAM7")
        throw std::runtime_error("3D BEAM7 暂不支持温度荷载；请改用 BEAM 单元");
    const Vec3 p1 = m.nodes.at(e.n1), p2 = m.nodes.at(e.n2);
    const double Eeff = effectiveModulus3D(m, e);
    if (gradient) {
        if (e.type != "BEAM")
            throw std::runtime_error("3D 梯度温度只支持 BEAM 单元；单元 "
                + std::to_string(e.id) + " 的类型是 " + e.type);
        if (e.h <= 0.0)
            throw std::runtime_error("3D 梯度温度需要梁高 H（*R H= 或 *EN H=）；单元 "
                + std::to_string(e.id));
        const double M = Eeff * e.Iy * e.alpha * dT / e.h;
        Eigen::VectorXd fl = Eigen::VectorXd::Zero(12);
        fl(4)  = -M;   // θy1
        fl(10) = +M;   // θy2
        const auto T = beam3DTransformation(p1, p2);
        return T.transpose() * fl;
    }
    const double N = Eeff * e.A * e.alpha * dT;
    const Vec3 d = p2 - p1;
    const double L = std::max(d.norm(), 1e-12);
    const Vec3 c = d / L;
    if (e.type != "BEAM") {   // TRUSS/CABLE/SPRING 等轴向单元：6 平动自由度
        Eigen::VectorXd fe = Eigen::VectorXd::Zero(6);
        for (int k = 0; k < 3; ++k) {
            fe(k)     = -N * c(k);
            fe(3 + k) = +N * c(k);
        }
        return fe;
    }
    Eigen::VectorXd fl = Eigen::VectorXd::Zero(12);
    fl(0) = -N;   // u1 局部 x
    fl(6) = +N;   // u2 局部 x
    const auto T = beam3DTransformation(p1, p2);
    return T.transpose() * fl;
}

// 3D 规范折线温度梯度（*TEMP_PROFILE）：与 2D 共用同一份积分层。
// 温度沿梁局部 z（竖向，向上为正）分布，顶面 z=+H/2 对应 T1；输出局部
// 等效节点力：轴力 N 落在 (u1,u2) 的 (-N,+N)，弯矩 M 落在 (θy1,θy2) 的
// (-M,+M) —— 与既有 linear GRADIENT 的符号约定一致。
inline Eigen::VectorXd temperatureProfileEquivalent3D(
        const Model3D& m, const Element3D& e,
        const Model3D::TempProfile3D& tp) {
    if (e.alpha == 0.0) return Eigen::VectorXd::Zero(0);
    if (e.type != "BEAM") return Eigen::VectorXd::Zero(0);
    const double H = (tp.H > 0.0) ? tp.H : e.h;
    if (!(H > 0.0))
        throw std::runtime_error("3D *TEMP_PROFILE 需要梁高 H（*R H= 或 *EN H=）；单元 "
                                 + std::to_string(e.id));
    const std::vector<TempSectionPoint>* widths = nullptr;
    const auto itw = m.tempSectionWidths.find(e.realId);
    if (itw != m.tempSectionWidths.end()) widths = &itw->second;
    const double Eeff = effectiveModulus3D(m, e);
    const TempProfileResult tr = integrateTempProfile(
        Eeff, e.alpha, e.A, H, tp.T1, tp.T2, tp.A, tp.B, widths);
    if (tr.N == 0.0 && tr.M == 0.0) return Eigen::VectorXd::Zero(0);
    Eigen::VectorXd fl = Eigen::VectorXd::Zero(12);
    fl(0)  = -tr.N;
    fl(6)  = +tr.N;
    fl(4)  = -tr.M;
    fl(10) = +tr.M;
    const auto T = beam3DTransformation(m.nodes.at(e.n1), m.nodes.at(e.n2));
    return T.transpose() * fl;
}

// 供共转列式非线性内核使用：温度折线等价为初始轴向应变 + 初始曲率 κ0y。
// 返回 {轴向初应变, κ0y}；仅 BEAM 参与，非 BEAM 或未选中返回 0。
struct ThermalProfileStrain3D {
    double strain = 0.0;
    double k0y = 0.0;
};

inline ThermalProfileStrain3D thermalProfileStrain3D(
        const Model3D& m, const Element3D& e) {
    ThermalProfileStrain3D out;
    if (e.type != "BEAM" || e.alpha == 0.0 || m.tempProfiles.empty()) return out;
    double N = 0.0, M = 0.0;
    bool any = false;
    const double Eeff = effectiveModulus3D(m, e);
    for (const auto& tp : m.tempProfiles) {
        if (!tp.all && std::find(tp.elems.begin(), tp.elems.end(), e.id) == tp.elems.end())
            continue;
        const double H = (tp.H > 0.0) ? tp.H : e.h;
        if (!(H > 0.0))
            throw std::runtime_error("3D *TEMP_PROFILE 需要梁高 H；单元 " + std::to_string(e.id));
        const std::vector<TempSectionPoint>* widths = nullptr;
        const auto itw = m.tempSectionWidths.find(e.realId);
        if (itw != m.tempSectionWidths.end()) widths = &itw->second;
        const TempProfileResult tr = integrateTempProfile(
            Eeff, e.alpha, e.A, H, tp.T1, tp.T2, tp.A, tp.B, widths);
        N += tr.N; M += tr.M; any = true;
    }
    if (!any) return out;
    if (!(e.A > 0.0) || !(e.Iy > 0.0))
        throw std::runtime_error("3D *TEMP_PROFILE 的非线性换算需要正的 A 与 Iy；单元 "
                                 + std::to_string(e.id));
    out.strain = N / (Eeff * e.A);
    out.k0y = M / (Eeff * e.Iy);
    return out;
}

// 汇总某单元的全部等效节点荷载：*ELEMENT_LOAD + 自动自重 + *SELF_WEIGHT。
// 无荷载时返回严格零向量，保证既有算例的端内力结果逐位不变。
inline Eigen::VectorXd elementEquivalentLoad3D(const Model3D& m, const Element3D& e) {
    // S1 离散单元没有分布荷载/自重，返回与轴向单元同长度的零向量，
    // 兼容各调用方按 fe(0..2) 取轴向分量的既有写法。
    if (isDiscrete3D(e)) return Eigen::VectorXd::Zero(6);
    const int nd = (e.type == "BEAM") ? 12 : ((e.type == "BEAM7") ? 14 : 6);
    const Vec3 p1 = m.nodes.at(e.n1), p2 = m.nodes.at(e.n2);
    bool hasLoad = false;
    Eigen::VectorXd fe = Eigen::VectorXd::Zero(nd);
    for (const auto& el : m.elemLoads) {
        if (e.id < el.e1 || e.id > el.e2) continue;
        const Vec3 gdir = resolveLoadDir3(el.dir, p1, p2);
        fe += distributedLoadEquivalent3D(e, p1, p2, gdir, el.q1, el.q2);
        hasLoad = true;
    }
    const double gmag = m.g.norm();
    if (gmag > 0.0) {
        const Vec3 gdir = m.g / gmag;
        // 与 2D 一致：线质量 = DENS*A + ADDMASS，w = 线质量 * |g| [N/m]
        const double w = (e.dens * e.A + e.addmass) * gmag;
        if (w != 0.0) {
            fe += distributedLoadEquivalent3D(e, p1, p2, gdir, w, w);
            hasLoad = true;
        }
        for (const auto& sw : m.selfWeights) {
            if (!sw.all && sw.elem != e.id) continue;
            double wi = 0.0;
            if (sw.rule == "RHO") wi = sw.value * gmag * e.A;
            else if (sw.rule == "MASS") wi = sw.value * gmag;
            else throw std::runtime_error("3D *SELF_WEIGHT 未知规则: " + sw.rule);
            fe += distributedLoadEquivalent3D(e, p1, p2, gdir, wi, wi);
            hasLoad = true;
        }
    }
    // 阶段重力/自重（opt-in，内核内部按单元展开）：与顶层 *GRAVITY/*SELF_WEIGHT
    // 同式（q 为沿单位方向 dir 的线荷载 N/m）；列表为空时既有路径逐位不变。
    for (const auto& gl : m.gravityLoads) {
        if (gl.elem != e.id) continue;
        const double dn = gl.dir.norm();
        if (dn <= 0.0 || gl.q == 0.0) continue;
        fe += distributedLoadEquivalent3D(e, p1, p2, gl.dir / dn, gl.q, gl.q);
        hasLoad = true;
    }
    // 第五十一次 opt-in：3D 温度荷载。m.uniformTemp=0 且 elemTemps 空时整段早退，
    // 既有算例逐字节不变；alpha=0 的单元也不会产生力。
    if (m.uniformTemp != 0.0 || !m.elemTemps.empty() || !m.tempProfiles.empty()) {
        if (m.uniformTemp != 0.0) {
            const Eigen::VectorXd ft = temperatureEquivalent3D(m, e, m.uniformTemp, false);
            if (ft.size() != 0) { fe += ft; hasLoad = true; }
        }
        for (const auto& et : m.elemTemps) {
            if (et.elem != e.id) continue;
            const std::string kind = upperAscii3(et.kind);
            if (kind != "UNIFORM" && kind != "GRADIENT")
                throw std::runtime_error("3D *ELEMENT_TEMPERATURE 未知 kind: " + et.kind
                                         + "（仅 UNIFORM/GRADIENT）");
            const Eigen::VectorXd ft =
                temperatureEquivalent3D(m, e, et.dT, kind == "GRADIENT");
            if (ft.size() != 0) { fe += ft; hasLoad = true; }
        }
        for (const auto& tp : m.tempProfiles) {
            if (e.type != "BEAM") continue;
            if (!tp.all && std::find(tp.elems.begin(), tp.elems.end(), e.id) == tp.elems.end())
                continue;
            const Eigen::VectorXd ft = temperatureProfileEquivalent3D(m, e, tp);
            if (ft.size() != 0) { fe += ft; hasLoad = true; }
        }
    }
    // 第二十六次 opt-in：成桥态无应力曲率 κ0 的等效固端力。
    // 常曲率 κ0 的固端力（局部 12 分量）：绕 z 弯曲落在 (θz1, θz2) = (−EIz·κ0z, +EIz·κ0z)；
    // 绕 y 弯曲因 θy = −dw/dx 取同式（推导见 BridgeStudio 规格 §4.1）。
    // 用 Eeff 与刚度同源，保证零外荷载时 K·u0 = f_eq 精确成立（自平衡）。
    if (e.k0y != 0.0 || e.k0z != 0.0) {
        if (e.type != "BEAM")
            throw std::runtime_error(
                "无应力曲率 K0Y/K0Z 只支持 BEAM 单元；单元 "
                + std::to_string(e.id) + " 的类型是 " + e.type);
        const double Eeff = effectiveModulus3D(m, e);
        Eigen::VectorXd fl = Eigen::VectorXd::Zero(12);
        fl(5)  = -Eeff * e.Iz * e.k0z;   // θz1
        fl(11) = +Eeff * e.Iz * e.k0z;   // θz2
        fl(4)  = -Eeff * e.Iy * e.k0y;   // θy1
        fl(10) = +Eeff * e.Iy * e.k0y;   // θy2
        const auto T = beam3DTransformation(p1, p2);
        fe += T.transpose() * fl;
        hasLoad = true;
    }
    if (hasLoad && e.type == "BEAM7")
        throw std::runtime_error(
            "3D BEAM7 暂不支持单元分布荷载/自重；请改用 BEAM 或把荷载节点化");
    return fe;
}

// CE 罚系数：用户给正值直接用；<=0 时按结构最大对角刚度自适应（与 2D 一致）。
inline double effectiveCePenalty3D(const SparseMat3D& K, double userPenalty) {
    if (userPenalty > 0.0) return userPenalty;
    const double md = K.diagonal().cwiseAbs().maxCoeff();
    return 1e8 * (md > 0.0 ? md : 1.0);
}

inline Assembled3D assembleModel3D(const Model3D& m) {
    validateShear3DModel(m);
    validateBeamReleases3D(m);
    Assembled3D a;
    a.dm = buildDofMap3D(m);
    const int nd = a.dm.nDofs;

    // 只有模型确实含释放梁时才启用“释放导致零刚度转角”的自动约束，
    // 保证无 *RELEASE 的既有模型仍走原零刚度诊断，错误行为逐位不变。
    bool hasBeamRelease = false;
    std::set<int> releaseNodes;
    for (const auto& e : m.elements) {
        if (e.type == "BEAM" && !e.releases.empty()) {
            hasBeamRelease = true;
            releaseNodes.insert(e.n1);
            releaseNodes.insert(e.n2);
        }
    }

    std::vector<Eigen::Triplet<double>> trips;
    for (const auto& e : m.elements) {
        if (!m.nodes.count(e.n1) || !m.nodes.count(e.n2))
            throw std::runtime_error("单元 " + std::to_string(e.id) + " 引用了不存在的节点");
        if (m.cableTensionOnly && e.type == "CABLE" && m.inactiveCables.count(e.id))
            continue;   // G22：已退出只受拉索不进 K，也不施加其等效荷载
        const double Eeff = effectiveModulus3D(m, e);
        const std::vector<int> g = elementGdofs3D(a.dm, e);

        if (e.type == "BEAM") {
            const Vec3 p1 = m.nodes.at(e.n1), p2 = m.nodes.at(e.n2);
            const double L = (p2 - p1).norm();
            auto Kl = beam3DStiffnessForElement(m, e, Eeff, L);
            const auto T = beam3DTransformation(p1, p2);
            if (!e.releases.empty()) {
                const Eigen::Matrix<double, 12, 1> zero =
                    Eigen::Matrix<double, 12, 1>::Zero();
                Kl = condenseBeamRelease3D(Kl, zero, e.releases).Kc;
            }
            const auto Ke = T.transpose() * Kl * T;
            // 坐标变换会引入 1e-17 量级的数值噪声，按相对阈值过滤以控制 nnz。
            const double scale = std::max(1.0, Ke.cwiseAbs().maxCoeff());
            for (int r = 0; r < 12; ++r)
                for (int c = 0; c < 12; ++c)
                    if (std::abs(Ke(r, c)) > 1e-12 * scale)
                        trips.emplace_back(g[r], g[c], Ke(r, c));
        } else if (e.type == "BEAM7") {
            const Vec3 p1 = m.nodes.at(e.n1), p2 = m.nodes.at(e.n2);
            const double L = (p2 - p1).norm();
            const auto Kl = beam7LocalStiffness(Eeff, e.A, e.Iy, e.Iz, e.J, e.G, e.Iw, L);
            const auto T = beam7Transformation(p1, p2);
            const auto Ke = T.transpose() * Kl * T;
            const double scale = std::max(1.0, Ke.cwiseAbs().maxCoeff());
            for (int r = 0; r < 14; ++r)
                for (int c = 0; c < 14; ++c)
                    if (std::abs(Ke(r, c)) > 1e-12 * scale)
                        trips.emplace_back(g[r], g[c], Ke(r, c));
        } else if (e.type == "SPRING") {
            const double k = e.springK;
            trips.emplace_back(g[0], g[0], k);
            trips.emplace_back(g[1], g[1], k);
            trips.emplace_back(g[0], g[1], -k);
            trips.emplace_back(g[1], g[0], -k);
        } else if (isDiscrete3D(e)) {
            continue;   // MASS / DAMP 不进静力 K
        } else {
            const auto Ke = truss3DStiffness(Eeff, e.A, m.nodes.at(e.n1), m.nodes.at(e.n2));
            const double scale = std::max(1.0, Ke.cwiseAbs().maxCoeff());
            for (int r = 0; r < 6; ++r)
                for (int c = 0; c < 6; ++c)
                    if (std::abs(Ke(r, c)) > 1e-12 * scale)
                        trips.emplace_back(g[r], g[c], Ke(r, c));
        }
    }

    SparseMat3D K(nd, nd);
    K.setFromTriplets(trips.begin(), trips.end());
    K.makeCompressed();
    a.K0 = K;

    Eigen::VectorXd F = Eigen::VectorXd::Zero(nd);
    for (const auto& [node, dof, val] : m.loads) {
        const int d = a.dm.safeDof(node, dof - 1);
        if (d >= 0) F(d) += val;
    }

    // 单元分布荷载 / 自重的一致节点荷载（含固端力）。
    // 必须早于下面的 a.F0 = F 快照，否则支座反力 K0*U - F0 会漏掉这部分。
    for (const auto& e : m.elements) {
        if (m.cableTensionOnly && e.type == "CABLE" && m.inactiveCables.count(e.id))
            continue;
        const Eigen::VectorXd fe = elementEquivalentLoad3D(m, e);
        if (fe.cwiseAbs().maxCoeff() == 0.0) continue;
        const std::vector<int> g = elementGdofs3D(a.dm, e);
        if (e.type == "BEAM" && !e.releases.empty()) {
            const Vec3 p1 = m.nodes.at(e.n1), p2 = m.nodes.at(e.n2);
            const double L = (p2 - p1).norm();
            const double Eeff = effectiveModulus3D(m, e);
            const auto Kl = beam3DStiffnessForElement(m, e, Eeff, L);
            const auto T = beam3DTransformation(p1, p2);
            const Eigen::Matrix<double, 12, 1> Fq = T * fe;
            const auto rel = condenseBeamRelease3D(Kl, Fq, e.releases);
            const Eigen::Matrix<double, 12, 1> fec = T.transpose() * rel.Fc;
            for (int r = 0; r < 12; ++r)
                if (g[r] >= 0) F(g[r]) += fec(r);
        } else {
            for (int r = 0; r < static_cast<int>(g.size()) && r < fe.size(); ++r)
                if (g[r] >= 0) F(g[r]) += fe(r);
        }
    }

    // 初应变 / 收缩等效节点荷载
    for (const auto& e : m.elements) {
        if (m.cableTensionOnly && e.type == "CABLE" && m.inactiveCables.count(e.id))
            continue;
        const double ecs = m.shrinkageEcs + e.ecs;
        if (e.istrn == 0.0 && ecs == 0.0) continue;
        const Vec3 d = m.nodes.at(e.n2) - m.nodes.at(e.n1);
        const double L = std::max(d.norm(), 1e-12);
        const Vec3 c = d / L;
        const double Eeff = effectiveModulus3D(m, e);
        // 正的收缩应变与正的初应变一样，把两端拉向对方（缩短）。
        const double P = Eeff * e.A * (e.istrn + ecs);
        if (e.type == "BEAM" && !e.releases.empty()) {
            const auto Kl = beam3DStiffnessForElement(m, e, Eeff, L);
            const auto T = beam3DTransformation(m.nodes.at(e.n1), m.nodes.at(e.n2));
            Eigen::Matrix<double, 12, 1> fl0 = Eigen::Matrix<double, 12, 1>::Zero();
            fl0(0) = P;
            fl0(6) = -P;
            const auto rel = condenseBeamRelease3D(Kl, fl0, e.releases);
            const Eigen::Matrix<double, 12, 1> fec = T.transpose() * rel.Fc;
            const std::vector<int> g = elementGdofs3D(a.dm, e);
            for (int r = 0; r < 12; ++r)
                if (g[r] >= 0) F(g[r]) += fec(r);
            continue;
        }
        for (int k = 0; k < 3; ++k) {
            const int d1 = a.dm.safeDof(e.n1, k);
            const int d2 = a.dm.safeDof(e.n2, k);
            if (d1 >= 0) F(d1) += P * c(k);
            if (d2 >= 0) F(d2) -= P * c(k);
        }
    }
    a.F0 = F;

    // 弹性支承（k>0）：刚度对角加 k，等效荷载加 k·value；不作为硬约束。
    for (const auto& c : m.constraints) {
        if (c.k <= 0.0) continue;
        const int d = a.dm.safeDof(c.node, c.dof - 1);
        if (d < 0) continue;
        K.coeffRef(d, d) += c.k;
        a.K0.coeffRef(d, d) += c.k;
        F(d) += c.k * c.value;
        a.F0(d) += c.k * c.value;
    }

    // ---- CE 约束方程罚函数装配（opt-in：m.ces 为空时整段跳过，逐位不变）----
    // 每条 CE：sum(coef_i·u_i) = constant。罚函数 Π=½·p·(Σci·ui−b)²，
    // 对 K 加 p·ci·cj，对 F 加 p·b·ci。必须同时写 K0/F0，否则 K0*U−F0
    // 算出的支座反力会漏掉 CE 那部分。自由度经 safeDof 取（纯轴向节点无转动
    // 自由度时返回 -1，直接拒绝并给出 CE 编号，避免静默丢项）。
    if (!m.ces.empty()) {
        const double penalty = effectiveCePenalty3D(K, m.cePenalty);
        for (const auto& ce : m.ces) {
            struct Term { int dof; double coef; };
            std::vector<Term> terms;
            std::map<int, double> cmap;   // 合并同 dof 的重复系数
            for (const auto& t : ce.terms) {
                if (t.dof < 1 || t.dof > 6)
                    throw std::runtime_error("CE " + std::to_string(ce.id)
                        + " 自由度必须在 1~6 之间");
                const int d = a.dm.safeDof(t.node, t.dof - 1);
                if (d < 0)
                    throw std::runtime_error("CE " + std::to_string(ce.id)
                        + " 引用了节点 " + std::to_string(t.node)
                        + " 不存在的自由度 " + std::to_string(t.dof));
                cmap[d] += t.coef;
            }
            for (const auto& [d, coef] : cmap) terms.push_back({d, coef});
            for (const auto& ti : terms)
                for (const auto& tj : terms) {
                    const double v = penalty * ti.coef * tj.coef;
                    if (v != 0.0) {
                        K.coeffRef(ti.dof, tj.dof) += v;
                        a.K0.coeffRef(ti.dof, tj.dof) += v;
                    }
                }
            for (const auto& ti : terms) {
                const double v = penalty * ce.constant * ti.coef;
                F(ti.dof) += v;
                a.F0(ti.dof) += v;
            }
        }
    }

    // 约束：支持非零指定位移（支座沉降）。
    a.isConstrained.assign(nd, 0);
    for (const auto& c : m.constraints) {
        const int d = a.dm.safeDof(c.node, c.dof - 1);
        if (d < 0) continue;   // 纯轴向节点没有该转动自由度，约束无意义
        if (c.k > 0.0) continue;   // 弹性支承不作硬约束
        a.isConstrained[d] = 1;
        const auto it = std::find(a.cdofs.begin(), a.cdofs.end(), d);
        if (it == a.cdofs.end()) {
            a.cdofs.push_back(d);
            a.cvals.push_back(c.value);
        } else {
            a.cvals[std::distance(a.cdofs.begin(), it)] = c.value;
        }
    }

    // 梁端释放可能使某节点的转动自由度不再由任何单元提供刚度（例如两侧梁端
    // 同时释放 MY 形成内铰）。与 2D autoConstrainFreeRotations 同口径：无节点
    // 弯矩时自动约束为 0；若该自由度承受节点弯矩则显式报错，不静默吞荷载。
    if (hasBeamRelease) {
        const double maxFabs = F.cwiseAbs().maxCoeff();
        const Eigen::VectorXd diagK = K.diagonal();
        for (int d = 0; d < nd; ++d) {
            if (a.isConstrained[d] || diagK(d) != 0.0) continue;
            int owner = -1, local = -1;
            for (std::size_t i = 0; i < a.dm.nodeIds.size(); ++i) {
                if (d >= a.dm.dofStart[i] && d < a.dm.dofStart[i] + a.dm.dofCount[i]) {
                    owner = a.dm.nodeIds[i];
                    local = d - a.dm.dofStart[i];
                    break;
                }
            }
            if (owner >= 0 && releaseNodes.count(owner) && local >= 3 && local <= 5) {
                if (std::abs(F(d)) > 1e-12 * std::max(1.0, maxFabs))
                    throw std::runtime_error(
                        "三维求解：节点 " + std::to_string(owner) + " 的第 "
                        + std::to_string(local + 1)
                        + " 个转动自由度因梁端释放失去刚度，但仍承受节点弯矩");
                a.isConstrained[d] = 1;
                a.cdofs.push_back(d);
                a.cvals.push_back(0.0);
            }
        }
    }

    // 诊断：未约束且未被任何单元连接的自由度（零对角线）。
    for (int d = 0; d < nd; ++d) {
        if (a.isConstrained[d]) continue;
        if (K.coeff(d, d) == 0.0) {
            int owner = -1;
            for (std::size_t i = 0; i < a.dm.nodeIds.size(); ++i) {
                if (d >= a.dm.dofStart[i] && d < a.dm.dofStart[i] + a.dm.dofCount[i]) {
                    owner = a.dm.nodeIds[i];
                    break;
                }
            }
            throw std::runtime_error(
                "三维求解：零刚度自由度——节点 " + std::to_string(owner) +
                " 的第 " + std::to_string(d - a.dm.dofStart[a.dm.index.at(owner)] + 1) +
                " 个自由度未约束且未被任何单元连接");
        }
    }

    a.K = K;
    a.F = F;
    applyDirichlet(a.K, a.F, a.cdofs, a.cvals);
    return a;
}

// 线性 CABLE 轴力（拉为正）：与 assembleModel3D 的刚度/等效荷载同口径，
// 供只受拉活动集迭代判定激活状态（含初应变、收缩与均匀温度）。
inline double cableAxialForce3D(const Model3D& m, const Element3D& e,
                                const Eigen::VectorXd& u, const DofMap3D& dm) {
    const Vec3 d = m.nodes.at(e.n2) - m.nodes.at(e.n1);
    const double L = std::max(d.norm(), 1e-12);
    const Vec3 c = d / L;
    const std::vector<int> g = elementGdofs3D(dm, e);
    double dL = 0.0;
    for (int k = 0; k < 3; ++k) {
        const double u1 = g[k] >= 0 ? u(g[k]) : 0.0;
        const double u2 = g[k + 3] >= 0 ? u(g[k + 3]) : 0.0;
        dL += (u2 - u1) * c(k);
    }
    double thermalStrain = e.alpha * m.uniformTemp;
    for (const auto& et : m.elemTemps)
        if (et.elem == e.id && upperAscii3(et.kind) == "UNIFORM")
            thermalStrain += e.alpha * et.dT;
    const double Eeff = effectiveModulus3D(m, e);
    // 装配阶段把 istrn / 收缩作为反向等效节点力施加；固定端或受约束时
    // 它们产生拉力，自由杆收缩时应被位移项精确抵消，故恢复轴力必须加回。
    const double eigenstrain = e.istrn + m.shrinkageEcs + e.ecs;
    return Eeff * e.A / L * dL - Eeff * e.A * thermalStrain
           + Eeff * e.A * eigenstrain;
}

inline std::vector<double> solveModel3D(
    const Model3D& m, SolverType type) {
    if (!m.cableTensionOnly) {
        const Assembled3D a = assembleModel3D(m);
        return toStdVec(solveSparse3D(a.K, a.F, type));
    }
    // G22 opt-in：只受拉活动集迭代。受压激活索退出，同时检查已退出索在当前
    // 位移下的试探轴力；若转为受拉则重新激活（避免单调删除漏掉真实活动集）。
    // 空集/每次变化后求解，检测到集合重复即报 cycle；压力容差默认 0。
    Model3D mc = m;
    std::set<int> inactive;
    std::set<std::set<int>> visited;
    visited.insert(inactive);
    auto& sd = lastSolveDiagnostics3D();
    std::string status = "max_iter";
    int rounds = 0;
    Eigen::VectorXd u = Eigen::VectorXd::Zero(1);
    const int maxIter = m.cableTensionOnlyMaxIter > 0 ? m.cableTensionOnlyMaxIter : 30;
    try {
        for (int it = 0; it < maxIter; ++it) {
            mc.inactiveCables = inactive;
            const Assembled3D a = assembleModel3D(mc);
            u = solveSparse3D(a.K, a.F, type);
            std::set<int> next = inactive;
            double minN = 0.0;
            bool hasActive = false;
            for (const auto& e : mc.elements) {
                if (e.type != "CABLE") continue;
                const double N = cableAxialForce3D(mc, e, u, a.dm);
                if (!inactive.count(e.id)) {
                    if (!hasActive || N < minN) { minN = N; hasActive = true; }
                    if (N < -m.cableTensionOnlyTol) next.insert(e.id);
                } else if (N > m.cableTensionOnlyTol) {
                    next.erase(e.id);
                }
            }
            rounds = it + 1;
            sd.tensionOnlyMinActiveN = hasActive ? minN : 0.0;
            if (next == inactive) {
                status = "converged";
                break;
            }
            if (!visited.insert(next).second) {
                status = "cycle";
                break;
            }
            if (it + 1 >= maxIter) {
                status = "max_iter";
                break;
            }
            inactive = std::move(next);
        }
    } catch (const std::runtime_error& e) {
        std::ostringstream ids;
        bool first = true;
        for (int id : inactive) {
            if (!first) ids << ",";
            ids << id; first = false;
        }
        throw std::runtime_error(
            std::string("只受拉活动集迭代中结构失稳/零刚度：") + e.what() +
            "；已退出受压索=[" + ids.str() + "]，请检查支座或改走 cable_stayed 共转列式内核");
    }
    std::ostringstream ids;
    bool first = true;
    for (int id : inactive) {
        if (!first) ids << ",";
        ids << id; first = false;
    }
    sd.tensionOnly = status;
    sd.tensionOnlyRounds = rounds;
    sd.tensionOnlyDeactivated = ids.str();
    return toStdVec(u);
}

} // namespace fem
