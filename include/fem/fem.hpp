#pragma once

#include <Eigen/Dense>
#include <Eigen/Sparse>
#include <Eigen/Eigenvalues>

#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <iostream>
#include <map>
#include <memory>
#include <stdexcept>
#include <tuple>
#include <vector>

#if defined(_WIN32)
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#endif

// ---- 可选的高性能后端 AMGCL（代数多重网格）----
#if defined(__has_include)
#if __has_include(<amgcl/amg.hpp>) && __has_include(<amgcl/make_solver.hpp>)
#define FEM_HAS_AMGCL 1
#endif
#endif

#ifdef FEM_HAS_AMGCL
#ifndef AMGCL_NO_BOOST
#define AMGCL_NO_BOOST
#endif
#include <amgcl/adapter/crs_tuple.hpp>
#include <amgcl/amg.hpp>
#include <amgcl/backend/builtin.hpp>
#include <amgcl/coarsening/smoothed_aggregation.hpp>
#include <amgcl/make_solver.hpp>
#include <amgcl/relaxation/spai0.hpp>
#include <amgcl/solver/bicgstab.hpp>
#endif

// ---- 可选的高性能后端 CHOLMOD（SuiteSparse 直接法）----
#if defined(__has_include) && __has_include(<cholmod.h>)
#define FEM_HAS_CHOLMOD 1
#endif

#ifdef FEM_HAS_CHOLMOD
#include <cholmod.h>
#endif

// ---- 可选的高性能稀疏特征值库 Spectra（Lanczos/Arnoldi）----
#if defined(__has_include)
#if __has_include(<Spectra/SymGEigsShiftSolver.h>) && __has_include(<Spectra/MatOp/SymShiftInvert.h>)
#define FEM_HAS_SPECTRA 1
#endif
#endif

#ifdef FEM_HAS_SPECTRA
#include <Spectra/SymEigsSolver.h>
#include <Spectra/SymGEigsShiftSolver.h>
#include <Spectra/MatOp/SymShiftInvert.h>
#include <Spectra/MatOp/SparseSymMatProd.h>
#endif

// 轻量有限元框架：支持一维杆、二维/三维桁架、二维平面应力三角形、
// 三维四面体，以及每节点多自由度组装与 Dirichlet 边界条件。
namespace fem {

using SparseMat = Eigen::SparseMatrix<double>;
using DenseMat = Eigen::MatrixXd;
using DenseVec = Eigen::VectorXd;

// 让 Windows 控制台按 UTF-8 解释程序输出，避免中文乱码。
inline void setupConsoleUTF8() {
#if defined(_WIN32)
    SetConsoleOutputCP(CP_UTF8);
    SetConsoleCP(CP_UTF8);
#endif
}

// ---- 自由度与组装辅助函数 ----

// 节点 node 的第 localDof 个自由度对应的全局自由度编号。
inline int dofIndex(int node, int localDof, int dofsPerNode) {
    return node * dofsPerNode + localDof;
}

// 一组节点各自的所有自由度编号（按节点顺序展开）。
inline std::vector<int> nodeDofs(const std::vector<int>& nodes, int dofsPerNode) {
    std::vector<int> g;
    g.reserve(nodes.size() * dofsPerNode);
    for (int n : nodes)
        for (int d = 0; d < dofsPerNode; ++d)
            g.push_back(n * dofsPerNode + d);
    return g;
}

// 把单元刚度矩阵按自由度映射散入 Triplet 列表。
inline void scatter(const DenseMat& Ke, const std::vector<int>& gdofs,
                    std::vector<Eigen::Triplet<double>>& triplets) {
    assert(static_cast<int>(gdofs.size()) == Ke.rows());
    double maxAbs = 0.0;
    for (int i = 0; i < Ke.rows(); ++i)
        for (int j = 0; j < Ke.cols(); ++j)
            maxAbs = std::max(maxAbs, std::abs(Ke(i, j)));
    const double eps = 1e-12 * std::max(1.0, maxAbs);
    for (int i = 0; i < Ke.rows(); ++i)
        for (int j = 0; j < Ke.cols(); ++j)
            if (std::abs(Ke(i, j)) > eps)
                triplets.emplace_back(gdofs[i], gdofs[j], Ke(i, j));
}

// 由若干单元刚度矩阵组装全局稀疏刚度矩阵。
inline SparseMat assemble(const std::vector<DenseMat>& kes,
                          const std::vector<std::vector<int>>& gdofsList,
                          int nDofs) {
    std::vector<Eigen::Triplet<double>> triplets;
    for (std::size_t e = 0; e < kes.size(); ++e)
        scatter(kes[e], gdofsList[e], triplets);
    SparseMat K(nDofs, nDofs);
    K.setFromTriplets(triplets.begin(), triplets.end());
    K.makeCompressed();
    return K;
}

// Dirichlet 边界条件：对指定自由度施加指定位移（行/列消去法）。
inline void applyDirichlet(SparseMat& K, DenseVec& F,
                           const std::vector<int>& constrainedDofs,
                           const std::vector<double>& prescribedValues) {
    assert(constrainedDofs.size() == prescribedValues.size());
    const int n = static_cast<int>(K.rows());
    std::vector<char> isConstrained(n, 0);
    std::vector<double> val(n, 0.0);
    for (std::size_t i = 0; i < constrainedDofs.size(); ++i) {
        isConstrained[constrainedDofs[i]] = 1;
        val[constrainedDofs[i]] = prescribedValues[i];
    }

    // 单次遍历矩阵非零元：
    // - 若列被约束且行自由 → 把列贡献移到右端；
    // - 若行或列被约束 → 清零该非零元。
    for (int col = 0; col < K.outerSize(); ++col) {
        for (SparseMat::InnerIterator it(K, col); it; ++it) {
            const int r = it.row();
            const int c = it.col();
            if (isConstrained[r] || isConstrained[c]) {
                if (!isConstrained[r] && isConstrained[c])
                    F(r) -= it.value() * val[c];
                it.valueRef() = 0.0;
            }
        }
    }

    // 对角线置 1，右端置为指定位移。
    for (int d : constrainedDofs) {
        K.coeffRef(d, d) = 1.0;
        F(d) = val[d];
    }
}

// 统一自由度映射：把“节点号 + 节点内局部自由度”映射到全局自由度编号。
// 2D 与 3D 内核共用这一套：二维梁每节点 3 自由度 [u,v,θ]，三维梁每节点
// 6 自由度 [u,v,w,θx,θy,θz]；纯轴向节点只有 3 个平动自由度。
struct DofMap {
    std::map<int, int> index;   // 节点号 -> 节点序号
    std::vector<int> nodeIds;   // 节点序号 -> 节点号
    std::vector<int> dofStart;  // 节点序号 -> 起始全局自由度编号
    std::vector<int> dofCount;  // 节点序号 -> 该节点自由度数
    int nDofs = 0;

    int count(int node) const { return dofCount[index.at(node)]; }
    int dof(int node, int local) const { return dofStart[index.at(node)] + local; }

    // 越界时返回 -1（例如纯轴向节点没有转动自由度）。
    int safeDof(int node, int local) const {
        const auto it = index.find(node);
        if (it == index.end()) return -1;
        return (local >= 0 && local < dofCount[it->second])
                   ? dofStart[it->second] + local
                   : -1;
    }
};

#ifdef FEM_HAS_SPECTRA
// 稀疏广义特征值 K φ = λ M φ：求前 nev 个最小特征值（M 正定、K 对称正定）。
// free 为自由自由度（已去掉约束/零刚度/零质量），nDofs 为总自由度数。
// 返回 eigenvalues（λ，升序）与 modes（全局位移向量，nDofs 维）。
struct SparseModalResult {
    std::vector<double> eigenvalues;
    std::vector<std::vector<double>> modes;
};

inline SparseModalResult solveSparseModal(const SparseMat& K, const SparseMat& M,
                                          const std::vector<int>& free,
                                          int nDofs, int nev) {
    SparseModalResult out;
    const int nf = static_cast<int>(free.size());
    if (nf == 0 || nev <= 0) return out;

    std::vector<int> pos(nDofs, -1);
    for (int i = 0; i < nf; ++i) pos[free[i]] = i;

    auto sub = [&](const SparseMat& S) {
        std::vector<Eigen::Triplet<double>> trips;
        for (int k = 0; k < S.outerSize(); ++k)
            for (SparseMat::InnerIterator it(S, k); it; ++it) {
                const int r = pos[it.row()], c = pos[it.col()];
                if (r >= 0 && c >= 0) trips.emplace_back(r, c, it.value());
            }
        SparseMat Sd(nf, nf);
        Sd.setFromTriplets(trips.begin(), trips.end());
        Sd.makeCompressed();
        return Sd;
    };
    const SparseMat Kd = sub(K);
    const SparseMat Md = sub(M);

    const int want = std::min(nev, nf);
    const int ncv = std::min(std::max(2 * want, 8), nf);
    if (ncv <= want) return out;   // 自由度太少，调用方回退稠密

    using OpType = Spectra::SymShiftInvert<double, Eigen::Sparse, Eigen::Sparse>;
    using BOpType = Spectra::SparseSymMatProd<double>;
    try {
        OpType op(Kd, Md);
        BOpType Bop(Md);
        Spectra::SymGEigsShiftSolver<OpType, BOpType, Spectra::GEigsMode::ShiftInvert>
            geigs(op, Bop, want, ncv, 0.0);
        geigs.init();
        // σ=0 的 shift-invert 将 Kφ=λMφ 化为 (K⁻¹M)φ=(1/λ)φ：
        // 最小 λ 对应最大 |ν|，故 selection 用 LargestMagn；最后按 λ 升序输出。
        geigs.compute(Spectra::SortRule::LargestMagn, 5000, 1e-8,
                      Spectra::SortRule::SmallestAlge);
        if (geigs.info() != Spectra::CompInfo::Successful) {
            std::cerr << "[Spectra] 模态特征求解未收敛（nf=" << nf
                      << "，迭代=" << geigs.num_iterations() << "），回退稠密\n";
            return out;
        }

        const Eigen::VectorXd evals = geigs.eigenvalues();
        const Eigen::MatrixXd evecs = geigs.eigenvectors();
        const int nout = std::min(want, static_cast<int>(evals.size()));
        for (int i = 0; i < nout; ++i) {
            out.eigenvalues.push_back(evals[i]);
            std::vector<double> mode(nDofs, 0.0);
            for (int a = 0; a < nf; ++a) mode[free[a]] = evecs(a, i);
            out.modes.push_back(std::move(mode));
        }
        return out;
    } catch (const std::exception& e) {
        std::cerr << "[Spectra] 模态特征求解异常（" << e.what() << "），回退稠密\n";
        return out;
    }
}

// 稀疏线性屈曲算子：A = L^{-1}·Kg·L^{-T}（K = L·L^T，Kg 为几何刚度）。
// 屈曲特征值问题 (K + λ·Kg)·φ = 0 化为 A·ψ = μ·ψ，屈曲因子 λ = -1/μ（μ<0）。
struct BucklingOp {
    using Scalar = double;
    using Index = Eigen::Index;
    using Vector = Eigen::VectorXd;
    using Matrix = Eigen::MatrixXd;

    Eigen::SimplicialLLT<SparseMat> llt;
    Eigen::PermutationMatrix<Eigen::Dynamic> P;   // P·K·Pᵀ = L·Lᵀ
    const SparseMat& Kg;
    Index n = 0;

    BucklingOp(const SparseMat& K, const SparseMat& Kgeom) : Kg(Kgeom) {
        n = K.rows();
        llt.compute(K);
        if (llt.info() == Eigen::Success) P = llt.permutationP();
    }
    Index rows() const { return n; }
    Index cols() const { return n; }
    void perform_op(const Scalar* x, Scalar* y) const {
        Eigen::Map<const Vector> xv(x, n);
        Eigen::Map<Vector> yv(y, n);
        // A = L_d^{-1}·Kg·L_d^{-T}，其中 L_d = Pᵀ·L 为未置换 Cholesky 因子：
        //   A·x = L^{-1}·(P·Kg·Pᵀ)·L^{-T}·x
        const Vector z = llt.matrixU().solve(xv);   // Lᵀ z = x  → z = L^{-T} x
        const Vector zp = P.transpose() * z;        // Pᵀ z
        yv = llt.matrixL().solve(P * (Kg * zp));    // L y = P·Kg·Pᵀ·z
    }
    Matrix operator*(const Eigen::Ref<const Matrix>& X) const {
        Matrix Y(n, X.cols());
        for (Index j = 0; j < X.cols(); ++j) {
            const Vector z = llt.matrixU().solve(X.col(j));
            const Vector zp = P.transpose() * z;
            Y.col(j) = llt.matrixL().solve(P * (Kg * zp));
        }
        return Y;
    }
};

inline std::vector<double> solveSparseBuckling(const SparseMat& K, const SparseMat& Kg,
                                               const std::vector<int>& free, int nDofs, int nev) {
    std::vector<double> out;
    const int nf = static_cast<int>(free.size());
    if (nf == 0 || nev <= 0) return out;

    std::vector<int> pos(nDofs, -1);
    for (int i = 0; i < nf; ++i) pos[free[i]] = i;

    auto sub = [&](const SparseMat& S) {
        std::vector<Eigen::Triplet<double>> trips;
        for (int k = 0; k < S.outerSize(); ++k)
            for (SparseMat::InnerIterator it(S, k); it; ++it) {
                const int r = pos[it.row()], c = pos[it.col()];
                if (r >= 0 && c >= 0) trips.emplace_back(r, c, it.value());
            }
        SparseMat Sd(nf, nf);
        Sd.setFromTriplets(trips.begin(), trips.end());
        Sd.makeCompressed();
        return Sd;
    };
    const SparseMat Kd = sub(K);
    const SparseMat Kgd = sub(Kg);

    try {
        BucklingOp op(Kd, Kgd);
        if (op.llt.info() != Eigen::Success) return out;
        const int want = std::min(2 * nev, nf - 1);   // 多要一些，过滤 μ>0 后仍够
        if (want < 1) return out;
        const int ncv = std::min(std::max(2 * want, 8), nf);
        if (ncv <= want) return out;
        Spectra::SymEigsSolver<BucklingOp> eigs(op, want, ncv);
        eigs.init();
        // LargestMagn 收敛到最大 |μ|（受压屈曲即最负 μ）；SmallestAlge 让最负的排最前。
        eigs.compute(Spectra::SortRule::LargestMagn, 5000, 1e-8,
                     Spectra::SortRule::SmallestAlge);
        if (eigs.info() != Spectra::CompInfo::Successful) return out;
        const Eigen::VectorXd mu = eigs.eigenvalues();
        for (int i = 0; i < mu.size() && static_cast<int>(out.size()) < nev; ++i) {
            const double m = mu[i];
            if (m < -1e-14 && std::isfinite(m)) out.push_back(-1.0 / m);
        }
    } catch (const std::exception& e) {
        std::cerr << "[Spectra] 屈曲特征求解异常（" << e.what() << "），回退稠密\n";
        return out;
    }
    return out;
}
#endif

// 可切换的求解后端。
enum class SolverType {
    SimplicialLDLT,     // 默认：对称正定直接法（LDL^T）
    SimplicialLLT,      // 对称正定直接法（Cholesky LL^T）
    SparseLU,           // 一般矩阵直接法（SuperLU）
    SparseQR,           // QR 分解（最小二乘 / 欠定 / 满秩均可）
    ConjugateGradient,  // 对称正定迭代法（Jacobi 预条件）
    BiCGSTAB,           // 一般矩阵迭代法（Jacobi 预条件）
    AMGCL,              // 代数多重网格 + BiCGStab（高性能，需 AMGCL 头文件）
    CHOLMOD             // SuiteSparse CHOLMOD 直接法（Cholesky）
};

namespace detail {

template <typename Solver>
inline DenseVec runSolver(Solver& solver, const SparseMat& K, const DenseVec& F) {
    solver.compute(K);
    if (solver.info() != Eigen::Success)
        throw std::runtime_error("求解器：分解/预处理失败");
    DenseVec u = solver.solve(F);
    if (solver.info() != Eigen::Success)
        throw std::runtime_error("求解器：求解失败（迭代法可能未收敛）");
    return u;
}

template <typename IterativeSolver>
inline void setIterativeDefaults(IterativeSolver& solver, const SparseMat& K) {
    solver.setTolerance(1e-12);
    int maxIter = 100 * static_cast<int>(K.rows());
    if (maxIter < 1000) maxIter = 1000;
    solver.setMaxIterations(maxIter);
}

} // namespace detail

#ifdef FEM_HAS_AMGCL
// AMGCL：代数多重网格预条件 + BiCGStab。
inline DenseVec solveAMGCL(const SparseMat& K, const DenseVec& F) {
    // 转成 AMGCL 需要的 CRS，并去掉显式零。
    SparseMat Kp = K;
    Kp.prune(0.0);
    Kp.makeCompressed();
    Eigen::SparseMatrix<double, Eigen::RowMajor> Kcsr(Kp);

    std::ptrdiff_t n = Kcsr.rows();
    std::vector<std::ptrdiff_t> ptr(Kcsr.outerIndexPtr(),
                                    Kcsr.outerIndexPtr() + n + 1);
    std::vector<std::ptrdiff_t> col(Kcsr.innerIndexPtr(),
                                    Kcsr.innerIndexPtr() + Kcsr.nonZeros());
    std::vector<double> val(Kcsr.valuePtr(),
                            Kcsr.valuePtr() + Kcsr.nonZeros());
    std::vector<double> rhs(F.data(), F.data() + n);
    std::vector<double> x(n, 0.0);

    auto A = std::tie(n, ptr, col, val);
    using Backend = amgcl::backend::builtin<double>;
    using Solver = amgcl::make_solver<
        amgcl::amg<Backend, amgcl::coarsening::smoothed_aggregation,
                   amgcl::relaxation::spai0>,
        amgcl::solver::bicgstab<Backend>>;
    Solver::params P;
    P.solver.maxiter = 1000;
    P.solver.tol = 1e-10;
    Solver solver(A, P);

    int iters = 0;
    double error = 0.0;
    std::tie(iters, error) = solver(A, rhs, x);
    std::cerr << "[AMGCL] 迭代次数 = " << iters
              << "，相对残差 = " << error << "\n";

    return Eigen::Map<DenseVec>(x.data(), n);
}
#endif

#ifdef FEM_HAS_CHOLMOD
// SuiteSparse CHOLMOD 封装：支持符号分解(analyze)复用、数值分解(factorize)复用，
// 以及单/多右端项求解。
//   CholmodSolver solver;
//   solver.analyzePattern(K0);   // 符号分解：同一结构只做一次
//   solver.factorize(K1);        // 数值分解：结构不变时复用符号分解
//   DenseVec u = solver.solve(f);
//   DenseMat U = solver.solve(B); // B 每列一个右端项
class CholmodSolver {
public:
    CholmodSolver() {
        cholmod_start(&common_);
        common_.itype = CHOLMOD_INT;
    }

    ~CholmodSolver() {
        clear();
        cholmod_finish(&common_);
    }

    CholmodSolver(const CholmodSolver&) = delete;
    CholmodSolver& operator=(const CholmodSolver&) = delete;

    // 符号分解：仅依赖矩阵非零结构，同一结构只调用一次。
    void analyzePattern(const SparseMat& K) {
        clear();
        common_.status = CHOLMOD_OK;
        n_ = static_cast<int>(K.rows());
        A_ = buildMatrix(K);
        L_ = cholmod_analyze(A_, &common_);
        if (!L_) {
            freeMatrix();
            throw std::runtime_error("CHOLMOD: 符号分解失败");
        }
    }

    // 数值分解：复用已完成的符号分解（结构不变时无需重新 analyze）。
    void factorize(const SparseMat& K) {
        if (!L_)
            throw std::runtime_error("CHOLMOD: 请先调用 analyzePattern()");
        freeMatrix();
        common_.status = CHOLMOD_OK;
        n_ = static_cast<int>(K.rows());
        A_ = buildMatrix(K);
        // CHOLMOD 的警告码（如 NOT_POSDEF=1）是正数；不能用 status < 0
        // 判断，否则非正定矩阵会带着警告被当作成功结果继续求解。
        if (!cholmod_factorize(A_, L_, &common_) || common_.status != CHOLMOD_OK) {
            const int status = common_.status;
            freeMatrix();
            freeFactor();
            throw std::runtime_error("CHOLMOD: 数值分解失败（矩阵可能非正定，status="
                                     + std::to_string(status) + "）");
        }
    }

    // 单右端项。
    DenseVec solve(const DenseVec& F) {
        requireReady();
        cholmod_dense* b = cholmod_allocate_dense(
            static_cast<size_t>(n_), 1, static_cast<size_t>(n_), CHOLMOD_REAL,
            &common_);
        std::copy(F.data(), F.data() + n_, static_cast<double*>(b->x));
        cholmod_dense* x = cholmod_solve(CHOLMOD_A, L_, b, &common_);
        cholmod_free_dense(&b, &common_);
        if (!x) throw std::runtime_error("CHOLMOD: 求解失败");
        DenseVec U(n_);
        std::copy(static_cast<double*>(x->x),
                  static_cast<double*>(x->x) + n_, U.data());
        cholmod_free_dense(&x, &common_);
        return U;
    }

    // 多右端项：B 为 n x k，返回 n x k 的解（每列对应一个右端项）。
    DenseMat solve(const DenseMat& B) {
        requireReady();
        const int k = static_cast<int>(B.cols());
        if (B.rows() != n_)
            throw std::runtime_error("CHOLMOD: 右端项行数与矩阵不匹配");
        cholmod_dense* b = cholmod_allocate_dense(
            static_cast<size_t>(n_), static_cast<size_t>(k),
            static_cast<size_t>(n_), CHOLMOD_REAL, &common_);
        std::copy(B.data(), B.data() + static_cast<long long>(n_) * k,
                  static_cast<double*>(b->x));
        cholmod_dense* x = cholmod_solve(CHOLMOD_A, L_, b, &common_);
        cholmod_free_dense(&b, &common_);
        if (!x) throw std::runtime_error("CHOLMOD: 求解失败");
        DenseMat X(n_, k);
        std::copy(static_cast<double*>(x->x),
                  static_cast<double*>(x->x) + static_cast<long long>(n_) * k,
                  X.data());
        cholmod_free_dense(&x, &common_);
        return X;
    }

    // 释放矩阵与因子（保留 cholmod_common，可再次 analyzePattern 重用）。
    void clear() {
        freeFactor();
        freeMatrix();
        n_ = 0;
    }

private:
    void requireReady() const {
        if (!A_ || !L_)
            throw std::runtime_error("CHOLMOD: 尚未完成分解");
    }

    cholmod_sparse* buildMatrix(const SparseMat& K) {
        SparseMat Kp = K;
        Kp.prune(0.0);
        Kp.makeCompressed();
        const int n = static_cast<int>(Kp.rows());

        std::vector<Eigen::Triplet<double>> lower;
        lower.reserve(Kp.nonZeros());
        for (int k = 0; k < Kp.outerSize(); ++k)
            for (SparseMat::InnerIterator it(Kp, k); it; ++it)
                if (!std::isfinite(it.value()))
                    throw std::runtime_error("CHOLMOD: 矩阵含非有限数值");
                else if (it.row() >= it.col())
                    lower.emplace_back(static_cast<int>(it.row()),
                                       static_cast<int>(it.col()), it.value());
        SparseMat Kl(n, n);
        Kl.setFromTriplets(lower.begin(), lower.end());
        Kl.makeCompressed();

        cholmod_sparse* A = cholmod_allocate_sparse(
            static_cast<size_t>(Kl.rows()), static_cast<size_t>(Kl.cols()),
            static_cast<size_t>(Kl.nonZeros()), true, true, -1, CHOLMOD_REAL,
            &common_);
        if (!A) throw std::runtime_error("CHOLMOD: 分配矩阵失败");
        std::copy(Kl.outerIndexPtr(), Kl.outerIndexPtr() + n + 1,
                  static_cast<int*>(A->p));
        std::copy(Kl.innerIndexPtr(), Kl.innerIndexPtr() + Kl.nonZeros(),
                  static_cast<int*>(A->i));
        std::copy(Kl.valuePtr(), Kl.valuePtr() + Kl.nonZeros(),
                  static_cast<double*>(A->x));
        return A;
    }

    void freeMatrix() {
        if (A_) {
            cholmod_free_sparse(&A_, &common_);
            A_ = nullptr;
        }
    }

    void freeFactor() {
        if (L_) {
            cholmod_free_factor(&L_, &common_);
            L_ = nullptr;
        }
    }

    cholmod_common common_;
    cholmod_sparse* A_ = nullptr;
    cholmod_factor* L_ = nullptr;
    int n_ = 0;
};

// 便捷的一次性求解：内部即 analyzePattern -> factorize -> solve。
inline DenseVec solveCHOLMOD(const SparseMat& K, const DenseVec& F) {
    CholmodSolver solver;
    solver.analyzePattern(K);
    solver.factorize(K);
    return solver.solve(F);
}
#endif

// 前向声明：数值健全性校验（定义在 solveSPD 之后）。
inline void validateSolution(const SparseMat& K, const DenseVec& F, const DenseVec& U,
                             const char* context = "求解");

// 通用求解接口：type 默认使用 SimplicialLDLT。
inline DenseVec solve(const SparseMat& K, const DenseVec& F,
                      SolverType type = SolverType::SimplicialLDLT) {
    DenseVec U;
    switch (type) {
        case SolverType::SimplicialLDLT: {
            Eigen::SimplicialLDLT<SparseMat> s;
            U = detail::runSolver(s, K, F);
            break;
        }
        case SolverType::SimplicialLLT: {
            Eigen::SimplicialLLT<SparseMat> s;
            U = detail::runSolver(s, K, F);
            break;
        }
        case SolverType::SparseLU: {
            Eigen::SparseLU<SparseMat> s;
            U = detail::runSolver(s, K, F);
            break;
        }
        case SolverType::SparseQR: {
            Eigen::SparseQR<SparseMat, Eigen::COLAMDOrdering<int>> s;
            U = detail::runSolver(s, K, F);
            break;
        }
        case SolverType::ConjugateGradient: {
            Eigen::ConjugateGradient<SparseMat, Eigen::Lower,
                                     Eigen::DiagonalPreconditioner<double>> s;
            detail::setIterativeDefaults(s, K);
            U = detail::runSolver(s, K, F);
            break;
        }
        case SolverType::BiCGSTAB: {
            Eigen::BiCGSTAB<SparseMat, Eigen::DiagonalPreconditioner<double>> s;
            detail::setIterativeDefaults(s, K);
            U = detail::runSolver(s, K, F);
            break;
        }
        case SolverType::AMGCL:
#ifdef FEM_HAS_AMGCL
            U = solveAMGCL(K, F);
            break;
#else
            throw std::runtime_error("AMGCL 后端未启用（缺少 AMGCL 头文件）");
#endif
        case SolverType::CHOLMOD:
#ifdef FEM_HAS_CHOLMOD
            U = solveCHOLMOD(K, F);
            break;
#else
            throw std::runtime_error("CHOLMOD 后端未启用（缺少 SuiteSparse 头文件）");
#endif
        default:
            throw std::runtime_error("未知的求解器类型");
    }
    validateSolution(K, F, U, "求解");
    return U;
}

// 向后兼容：默认仍使用 SimplicialLDLT。
inline DenseVec solveSPD(const SparseMat& K, const DenseVec& F) {
    return solve(K, F, SolverType::SimplicialLDLT);
}

// 数值健全性校验：NaN/Inf + 相对残差两级阈值。
// 相对残差 >1e-3 视为求解失败（矩阵奇异或约束不足）；
// >1e-6 仅警告（细长梁链等病态模型本身就会到这个量级）。
inline void validateSolution(const SparseMat& K, const DenseVec& F, const DenseVec& U,
                             const char* context) {
    if (!U.allFinite())
        throw std::runtime_error(std::string(context) + "失败：结果含 NaN/Inf，矩阵可能奇异或约束不足");
    const double fNorm = std::max(1.0, F.norm());
    const double rel = (K * U - F).norm() / fNorm;
    if (rel > 1e-3)
        throw std::runtime_error(std::string(context) + "：相对残差过大 (" + std::to_string(rel) +
                                 ")，矩阵可能奇异或约束不足");
    if (rel > 1e-6)
        std::cerr << "[警告] " << context << "相对残差 " << rel
                  << "：模型可能病态（细长梁单元过多或刚度比悬殊）\n";
}

// ==================== 可复用的求解器句柄 ====================
//
// 直接法的成本分成两半：符号分解（analyzePattern：AMD/COLAMD 排序 + 消去树 +
// 符号模式，只依赖非零结构）和数值分解（factorize：真正算因子，依赖数值）。
// 影响线扫描、Newton 迭代、施工阶段推进这三处，矩阵**结构完全不变、只有数值变**
// （或干脆数值也不变），却每次都走一遍 `compute()` = analyze + factorize。
//
// 这个类把两者拆开：结构指纹不变时只做 factorize，并支持多右端项一次回代。
// CHOLMOD 封装本来就有 analyzePattern/factorize 分离，但从来没有接到求解路径上
// （只在 example_cholmod.cpp 演示过一次），这里让它真正可用。
class ReusableSolver {
public:
    explicit ReusableSolver(SolverType type = SolverType::SimplicialLDLT)
        : type_(type),
          reusable_(type == SolverType::SimplicialLDLT ||
                    type == SolverType::SimplicialLLT ||
                    type == SolverType::SparseLU ||
                    type == SolverType::CHOLMOD)
#ifdef FEM_HAS_CHOLMOD
          , cholmod_(nullptr)
#endif
    {}

    SolverType type() const { return type_; }
    // 该后端是否支持 analyze/factorize 分离（迭代法与 AMGCL 不支持）。
    bool reusable() const { return reusable_; }
    int analyzeCount() const { return analyzeCount_; }
    int factorizeCount() const { return factorizeCount_; }
    // 结构未变却只做了 1 次符号分解 → 说明复用生效了（用于自检/统计）。
    bool patternReused() const { return factorizeCount_ > analyzeCount_; }

    // 结构指纹：行数 + 非零元数 + 列偏移 + 行索引。四项都相同才认为结构不变。
    bool samePattern(const SparseMat& K) const {
        if (!patternValid_ || !reusable_) return false;
        if (K.rows() != n_ || K.cols() != n_) return false;
        if (!K.isCompressed()) return false;
        if (K.nonZeros() != nnz_) return false;
        const int* outer = K.outerIndexPtr();
        const int* inner = K.innerIndexPtr();
        for (int i = 0; i <= n_; ++i)
            if (outer[i] != outer_[static_cast<std::size_t>(i)]) return false;
        for (int i = 0; i < nnz_; ++i)
            if (inner[i] != inner_[static_cast<std::size_t>(i)]) return false;
        return true;
    }

    // 符号分解：只在结构变化时需要。
    void analyze(const SparseMat& K) {
        if (!reusable_)
            throw std::runtime_error("该求解后端不支持符号分解复用");
        switch (type_) {
            case SolverType::SimplicialLDLT: ldlt_.analyzePattern(K); break;
            case SolverType::SimplicialLLT:  llt_.analyzePattern(K);  break;
            case SolverType::SparseLU:       lu_.analyzePattern(K);   break;
            case SolverType::CHOLMOD:
#ifdef FEM_HAS_CHOLMOD
                cholmod().analyzePattern(K);
#else
                throw std::runtime_error("CHOLMOD 后端未启用（缺少 SuiteSparse 头文件）");
#endif
                break;
            default:
                throw std::runtime_error("该求解后端不支持符号分解复用");
        }
        capturePattern(K);
        ++analyzeCount_;
    }

    // 数值分解：可反复调用，复用上一次的符号分解结果。
    void factorize(const SparseMat& K) {
        if (!reusable_) {
            Klast_ = K;                       // 迭代法/AMGCL 只能整体重来
            ++factorizeCount_;
            return;
        }
        if (factorizeCount_ == 0 && !patternValid_)
            analyze(K);
        switch (type_) {
            case SolverType::SimplicialLDLT:
                ldlt_.factorize(K);
                if (ldlt_.info() != Eigen::Success)
                    throw std::runtime_error("求解器：LDLT 数值分解失败");
                break;
            case SolverType::SimplicialLLT:
                llt_.factorize(K);
                if (llt_.info() != Eigen::Success)
                    throw std::runtime_error("求解器：LLT 数值分解失败");
                break;
            case SolverType::SparseLU:
                lu_.factorize(K);
                if (lu_.info() != Eigen::Success)
                    throw std::runtime_error("求解器：LU 数值分解失败");
                break;
            case SolverType::CHOLMOD:
#ifdef FEM_HAS_CHOLMOD
                cholmod().factorize(K);
#else
                throw std::runtime_error("CHOLMOD 后端未启用（缺少 SuiteSparse 头文件）");
#endif
                break;
            default:
                throw std::runtime_error("该求解后端不支持分解复用");
        }
        ++factorizeCount_;
    }

    // 便捷入口：结构不变则只 factorize，否则 analyze + factorize。
    void factorizeReuse(const SparseMat& K) {
        if (!samePattern(K)) analyze(K);
        factorize(K);
    }

    DenseVec solve(const DenseVec& F) const {
        if (!reusable_) {
            if (Klast_.rows() == 0)
                throw std::runtime_error("ReusableSolver：尚未 factorize");
            return fem::solve(Klast_, F, type_);
        }
        if (factorizeCount_ == 0)
            throw std::runtime_error("ReusableSolver：尚未 factorize");
        DenseVec u;
        switch (type_) {
            case SolverType::SimplicialLDLT: u = ldlt_.solve(F); break;
            case SolverType::SimplicialLLT:  u = llt_.solve(F);  break;
            case SolverType::SparseLU:       u = lu_.solve(F);   break;
            case SolverType::CHOLMOD:
#ifdef FEM_HAS_CHOLMOD
                if (!cholmod_) throw std::runtime_error("ReusableSolver：CHOLMOD 未初始化");
                u = cholmod_->solve(F);
#else
                throw std::runtime_error("CHOLMOD 后端未启用（缺少 SuiteSparse 头文件）");
#endif
                break;
            default:
                throw std::runtime_error("该求解后端不支持分解复用");
        }
        if (!u.allFinite())
            throw std::runtime_error("求解器：结果含 NaN/Inf");
        return u;
    }

    // 多右端项：B 的每一列一个右端项。CHOLMOD 原生支持；Eigen 逐列回代。
    DenseMat solveMulti(const DenseMat& B) const {
        const int k = static_cast<int>(B.cols());
        if (B.rows() != n_)
            throw std::runtime_error("ReusableSolver：右端项行数与矩阵不匹配");
#ifdef FEM_HAS_CHOLMOD
        if (reusable_ && type_ == SolverType::CHOLMOD && cholmod_)
            return cholmod_->solve(B);
#endif
        DenseMat X(n_, k);
        for (int c = 0; c < k; ++c)
            X.col(c) = solve(DenseVec(B.col(c)));
        return X;
    }

private:
    void capturePattern(const SparseMat& K) {
        n_ = static_cast<int>(K.rows());
        nnz_ = static_cast<int>(K.nonZeros());
        outer_.assign(K.outerIndexPtr(), K.outerIndexPtr() + n_ + 1);
        inner_.assign(K.innerIndexPtr(), K.innerIndexPtr() + nnz_);
        patternValid_ = K.isCompressed();
    }

#ifdef FEM_HAS_CHOLMOD
    CholmodSolver& cholmod() {
        if (!cholmod_) cholmod_ = std::make_unique<CholmodSolver>();
        return *cholmod_;
    }
#endif

    SolverType type_;
    bool reusable_;
    Eigen::SimplicialLDLT<SparseMat> ldlt_;
    Eigen::SimplicialLLT<SparseMat> llt_;
    Eigen::SparseLU<SparseMat> lu_;
#ifdef FEM_HAS_CHOLMOD
    std::unique_ptr<CholmodSolver> cholmod_;
#endif
    SparseMat Klast_;               // 仅非可复用后端需要
    std::vector<int> outer_, inner_;
    int n_ = 0, nnz_ = 0;
    bool patternValid_ = false;
    int analyzeCount_ = 0;
    int factorizeCount_ = 0;
};

// ==================== 单元 ====================

// 两节点杆/桁架单元，适用于 1D / 2D / 3D。
struct TrussElement {
    double E, A;
    int dim; // 1、2 或 3
    Eigen::Vector3d x0, x1;

    int dofsPerNode() const { return dim; }
    int numNodes() const { return 2; }

    DenseMat stiffness() const {
        Eigen::Vector3d d = x1 - x0;
        const double L = d.norm();
        if (L <= 0.0) throw std::runtime_error("桁架单元长度为零");
        const Eigen::Vector3d c = d / L;
        const Eigen::VectorXd dir = c.head(dim);
        const DenseMat T = dir * dir.transpose(); // 方向余弦外积
        DenseMat Ke = DenseMat::Zero(2 * dim, 2 * dim);
        Ke.topLeftCorner(dim, dim) = T;
        Ke.topRightCorner(dim, dim) = -T;
        Ke.bottomLeftCorner(dim, dim) = -T;
        Ke.bottomRightCorner(dim, dim) = T;
        return (E * A / L) * Ke;
    }
};

// 三节点常应变三角形（CST），二维平面应力。
struct TriangleCST {
    double E, nu, t; // t 为厚度
    Eigen::Vector2d x0, x1, x2;

    int dofsPerNode() const { return 2; }
    int numNodes() const { return 3; }

    DenseMat D() const { // 平面应力本构矩阵
        const double c = E / (1.0 - nu * nu);
        DenseMat Dm(3, 3);
        Dm << 1.0, nu, 0.0,
              nu, 1.0, 0.0,
              0.0, 0.0, (1.0 - nu) / 2.0;
        return c * Dm;
    }

    DenseMat B() const { // 应变-位移矩阵 (3 x 6)
        Eigen::Matrix2d J;
        J.col(0) = x0 - x2;
        J.col(1) = x1 - x2;
        if (J.determinant() == 0.0) throw std::runtime_error("退化三角形单元");
        const Eigen::Matrix2d JinvT = J.inverse().transpose();

        // 参考三角形：节点0=(1,0)，节点1=(0,1)，节点2=(0,0)
        const Eigen::Vector2d g[3] = {
            Eigen::Vector2d(1.0, 0.0),
            Eigen::Vector2d(0.0, 1.0),
            Eigen::Vector2d(-1.0, -1.0)};

        DenseMat B = DenseMat::Zero(3, 6);
        for (int a = 0; a < 3; ++a) {
            const Eigen::Vector2d p = JinvT * g[a];
            const double bx = p(0), by = p(1);
            B(0, 2 * a) = bx;
            B(1, 2 * a + 1) = by;
            B(2, 2 * a) = by;
            B(2, 2 * a + 1) = bx;
        }
        return B;
    }

    double area() const {
        Eigen::Matrix2d J;
        J.col(0) = x0 - x2;
        J.col(1) = x1 - x2;
        return 0.5 * std::abs(J.determinant());
    }

    DenseMat stiffness() const {
        const DenseMat Bm = B();
        return t * area() * Bm.transpose() * D() * Bm;
    }
};

// 四节点常应变四面体，三维各向同性实体。
struct Tetra4 {
    double E, nu;
    Eigen::Vector3d x0, x1, x2, x3;

    int dofsPerNode() const { return 3; }
    int numNodes() const { return 4; }

    DenseMat D() const { // 各向同性三维本构矩阵
        const double a = E * (1.0 - nu) / ((1.0 + nu) * (1.0 - 2.0 * nu));
        const double b = E * nu / ((1.0 + nu) * (1.0 - 2.0 * nu));
        const double g = E / (2.0 * (1.0 + nu));
        DenseMat Dm(6, 6);
        Dm << a, b, b, 0.0, 0.0, 0.0,
              b, a, b, 0.0, 0.0, 0.0,
              b, b, a, 0.0, 0.0, 0.0,
              0.0, 0.0, 0.0, g, 0.0, 0.0,
              0.0, 0.0, 0.0, 0.0, g, 0.0,
              0.0, 0.0, 0.0, 0.0, 0.0, g;
        return Dm;
    }

    DenseMat B() const { // 应变-位移矩阵 (6 x 12)
        Eigen::Matrix3d J;
        J.col(0) = x0 - x3;
        J.col(1) = x1 - x3;
        J.col(2) = x2 - x3;
        if (J.determinant() == 0.0) throw std::runtime_error("退化四面体单元");
        const Eigen::Matrix3d JinvT = J.inverse().transpose();

        // 参考四面体：节点0=(1,0,0)，节点1=(0,1,0)，节点2=(0,0,1)，节点3=(0,0,0)
        const Eigen::Vector3d g[4] = {
            Eigen::Vector3d(1.0, 0.0, 0.0),
            Eigen::Vector3d(0.0, 1.0, 0.0),
            Eigen::Vector3d(0.0, 0.0, 1.0),
            Eigen::Vector3d(-1.0, -1.0, -1.0)};

        DenseMat B = DenseMat::Zero(6, 12);
        for (int a = 0; a < 4; ++a) {
            const Eigen::Vector3d p = JinvT * g[a];
            const double bx = p(0), by = p(1), bz = p(2);
            const int c = 3 * a;
            B(0, c + 0) = bx;
            B(1, c + 1) = by;
            B(2, c + 2) = bz;
            B(3, c + 0) = by; B(3, c + 1) = bx; // gamma_xy
            B(4, c + 1) = bz; B(4, c + 2) = by; // gamma_yz
            B(5, c + 0) = bz; B(5, c + 2) = bx; // gamma_xz
        }
        return B;
    }

    double volume() const {
        Eigen::Matrix3d J;
        J.col(0) = x0 - x3;
        J.col(1) = x1 - x3;
        J.col(2) = x2 - x3;
        return std::abs(J.determinant()) / 6.0;
    }

    DenseMat stiffness() const {
        const DenseMat Bm = B();
        return volume() * Bm.transpose() * D() * Bm;
    }
};

// 两节点二维欧拉-伯努利梁（框架）单元。
// 局部自由度顺序：每节点 [u(轴向), v(横向), θ(转角)]，共 6 个。
struct EulerBeam2D {
    double E, A, I; // 弹性模量, 截面积, 截面惯性矩
    Eigen::Vector2d x0, x1;

    int dofsPerNode() const { return 3; }
    int numNodes() const { return 2; }

    // 局部刚度矩阵（轴向 + 弯曲），局部自由度 [u1,v1,θ1,u2,v2,θ2]。
    // Phi 为剪切参数 Φ=12EI/(G·As·L²)；Φ=0 退化为欧拉-伯努利梁。
    DenseMat localStiffness(double Phi = 0.0) const {
        const Eigen::Vector2d d = x1 - x0;
        const double L = d.norm();
        if (L <= 0.0) throw std::runtime_error("梁单元长度为零");
        const double k = E * I / (L * L * L * (1.0 + Phi)); // 弯曲主系数

        DenseMat Kl = DenseMat::Zero(6, 6);
        Kl << E * A / L, 0.0, 0.0, -E * A / L, 0.0, 0.0,
              0.0, 12.0 * k, 6.0 * k * L, 0.0, -12.0 * k, 6.0 * k * L,
              0.0, 6.0 * k * L, (4.0 + Phi) * k * L * L, 0.0, -6.0 * k * L, (2.0 - Phi) * k * L * L,
              -E * A / L, 0.0, 0.0, E * A / L, 0.0, 0.0,
              0.0, -12.0 * k, -6.0 * k * L, 0.0, 12.0 * k, -6.0 * k * L,
              0.0, 6.0 * k * L, (2.0 - Phi) * k * L * L, 0.0, -6.0 * k * L, (4.0 + Phi) * k * L * L;
        return Kl;
    }

    // 局部坐标 -> 全局坐标的变换矩阵：T（d_local = T * d_global）。
    DenseMat transformation() const {
        const Eigen::Vector2d d = x1 - x0;
        const double L = d.norm();
        if (L <= 0.0) throw std::runtime_error("梁单元长度为零");
        const double c = d(0) / L;
        const double s = d(1) / L;

        DenseMat T = DenseMat::Zero(6, 6);
        T << c, s, 0.0, 0.0, 0.0, 0.0,
             -s, c, 0.0, 0.0, 0.0, 0.0,
             0.0, 0.0, 1.0, 0.0, 0.0, 0.0,
             0.0, 0.0, 0.0, c, s, 0.0,
             0.0, 0.0, 0.0, -s, c, 0.0,
             0.0, 0.0, 0.0, 0.0, 0.0, 1.0;
        return T;
    }

    DenseMat stiffness(double Phi = 0.0) const {
        const DenseMat T = transformation();
        const DenseMat Kl = localStiffness(Phi);
        return T.transpose() * Kl * T;
    }

    // 一致质量矩阵（局部坐标 [u1,v1,θ1,u2,v2,θ2]），rhoA 为线质量密度 kg/m。
    DenseMat consistentMassMatrix(double rhoA) const {
        const double L = (x1 - x0).norm();
        const double m = rhoA * L;
        const double c = m / 420.0;
        DenseMat Me = DenseMat::Zero(6, 6);
        Me << 140.0,   0.0,    0.0,     70.0,    0.0,      0.0,
               0.0, 156.0,  22.0 * L,   0.0,   54.0,  -13.0 * L,
               0.0,  22.0 * L, 4.0 * L * L, 0.0, 13.0 * L, -3.0 * L * L,
              70.0,   0.0,    0.0,    140.0,    0.0,      0.0,
               0.0,  54.0,  13.0 * L,   0.0,  156.0,  -22.0 * L,
               0.0, -13.0 * L, -3.0 * L * L, 0.0, -22.0 * L, 4.0 * L * L;
        return c * Me;
    }

    DenseMat consistentMassMatrixGlobal(double rhoA) const {
        const DenseMat T = transformation();
        const DenseMat Me = consistentMassMatrix(rhoA);
        return T.transpose() * Me * T;
    }
};

// 2D 桁架单元一致质量矩阵（局部/全局相同，dof [u1,v1,u2,v2]）。
inline DenseMat truss2DConsistentMassMatrix(double rhoA, double L) {
    const double m = rhoA * L;
    const double c = m / 6.0;
    DenseMat Me = DenseMat::Zero(4, 4);
    Me << 2.0 * c, 0.0, 1.0 * c, 0.0,
          0.0, 2.0 * c, 0.0, 1.0 * c,
          1.0 * c, 0.0, 2.0 * c, 0.0,
          0.0, 1.0 * c, 0.0, 2.0 * c;
    return Me;
}

// 2D 梁几何刚度矩阵（一致式），轴力 N（受拉为正），杆长 L。
// 局部自由度 [u1,v1,θ1,u2,v2,θ2]；仅横向 v/θ 自由度非零，用于 P-Δ / 屈曲。
// 该矩阵与 EulerBeam2D::localStiffness 叠加后即为一阶 P-Δ 切线刚度。
inline DenseMat beamGeometricStiffness2D(double N, double L) {
    DenseMat Kg = DenseMat::Zero(6, 6);
    const double a = N / L;
    Kg(1, 1) = Kg(4, 4) = 6.0 / 5.0 * a;
    Kg(1, 2) = Kg(2, 1) = L / 10.0 * a;
    Kg(1, 4) = Kg(4, 1) = -6.0 / 5.0 * a;
    Kg(1, 5) = Kg(5, 1) = L / 10.0 * a;
    Kg(2, 2) = Kg(5, 5) = 2.0 * L * L / 15.0 * a;
    Kg(2, 4) = Kg(4, 2) = -L / 10.0 * a;
    Kg(2, 5) = Kg(5, 2) = -L * L / 30.0 * a;
    Kg(4, 5) = Kg(5, 4) = -L / 10.0 * a;
    return Kg;
}

// ==================== 统一梁单元（2D/3D 内核合并的地基） ====================
//
// 一个 12 自由度三维框架梁单元（欧拉-伯努利；PhiY/PhiZ 非零时对应平面的弯曲退化为
// Timoshenko 剪切梁）。局部自由度顺序：
//     [u1, v1, w1, θx1, θy1, θz1, u2, v2, w2, θx2, θy2, θz2]
//
// 二维梁是它的特例：梁位于 x-y 平面内（z=0）、仅绕 z 轴弯曲，
//   2D 的 I -> Iz，2D 的剪切参数 Phi -> PhiZ，且 Iy=J=0。
// 与 fem_3d.hpp 的 beam3DLocalStiffness/beam3DTransformation 在 PhiY=PhiZ=0 时
// 逐元素一致；与 EulerBeam2D 在平面内 (u,v,θz) 子空间逐元素一致。
struct BeamElement {
    double E = 0.0, A = 0.0;
    double Iy = 0.0, Iz = 0.0;      // 绕局部 y/z 轴的截面惯性矩
    double J = 0.0, G = 0.0;        // 扭转常数、剪切模量
    double Ip = 0.0;                // 极惯性矩（仅用于扭转质量/几何刚度）
    double PhiY = 0.0, PhiZ = 0.0;  // 剪切参数 Φ=12EI/(G·As·L²)，0=欧拉-伯努利
    Eigen::Vector3d x0 = Eigen::Vector3d::Zero();
    Eigen::Vector3d x1 = Eigen::Vector3d::Zero();

    int dofsPerNode() const { return 6; }
    int numNodes() const { return 2; }
    double length() const { return (x1 - x0).norm(); }

    DenseMat localStiffness() const {
        const double L = length();
        if (L <= 0.0) throw std::runtime_error("梁单元长度为零");
        DenseMat K = DenseMat::Zero(12, 12);
        const double EAL = E * A / L;
        const double kz = E * Iz / (L * L * L * (1.0 + PhiZ));
        const double ky = E * Iy / (L * L * L * (1.0 + PhiY));
        const double GJL = G * J / L;

        K(0, 0) = EAL;  K(0, 6) = -EAL;
        K(6, 0) = -EAL; K(6, 6) = EAL;

        // 绕 z 轴弯曲（v, θz）——符号与 EulerBeam2D 的 (v, θ) 一致
        K(1, 1) = 12.0 * kz; K(1, 5) = 6.0 * kz * L; K(1, 7) = -12.0 * kz; K(1, 11) = 6.0 * kz * L;
        K(5, 1) = 6.0 * kz * L; K(5, 5) = (4.0 + PhiZ) * kz * L * L; K(5, 7) = -6.0 * kz * L; K(5, 11) = (2.0 - PhiZ) * kz * L * L;
        K(7, 1) = -12.0 * kz; K(7, 5) = -6.0 * kz * L; K(7, 7) = 12.0 * kz; K(7, 11) = -6.0 * kz * L;
        K(11, 1) = 6.0 * kz * L; K(11, 5) = (2.0 - PhiZ) * kz * L * L; K(11, 7) = -6.0 * kz * L; K(11, 11) = (4.0 + PhiZ) * kz * L * L;

        // 绕 y 轴弯曲（w, θy）——耦合项符号与绕 z 轴相反（右手系约定）
        K(2, 2) = 12.0 * ky; K(2, 4) = -6.0 * ky * L; K(2, 8) = -12.0 * ky; K(2, 10) = -6.0 * ky * L;
        K(4, 2) = -6.0 * ky * L; K(4, 4) = (4.0 + PhiY) * ky * L * L; K(4, 8) = 6.0 * ky * L; K(4, 10) = (2.0 - PhiY) * ky * L * L;
        K(8, 2) = -12.0 * ky; K(8, 4) = 6.0 * ky * L; K(8, 8) = 12.0 * ky; K(8, 10) = 6.0 * ky * L;
        K(10, 2) = -6.0 * ky * L; K(10, 4) = (2.0 - PhiY) * ky * L * L; K(10, 8) = 6.0 * ky * L; K(10, 10) = (4.0 + PhiY) * ky * L * L;

        K(3, 3) = GJL; K(3, 9) = -GJL;
        K(9, 3) = -GJL; K(9, 9) = GJL;
        return K;
    }

    // 局部 -> 全局坐标变换，与 beam3DTransformation 一致。
    DenseMat transformation() const {
        Eigen::Vector3d ex = x1 - x0;
        const double L = std::max(ex.norm(), 1e-12);
        ex /= L;
        Eigen::Vector3d ez(0.0, 0.0, 1.0);
        if (std::abs(ex.dot(ez)) > 0.999) ez = Eigen::Vector3d(0.0, 1.0, 0.0);
        Eigen::Vector3d ey = ez.cross(ex); ey.normalize();
        ez = ex.cross(ey); ez.normalize();
        Eigen::Matrix3d R;
        R.col(0) = ex; R.col(1) = ey; R.col(2) = ez;
        DenseMat T = DenseMat::Zero(12, 12);
        for (int b = 0; b < 4; ++b) T.block<3, 3>(3 * b, 3 * b) = R.transpose();
        return T;
    }

    DenseMat stiffness() const {
        const DenseMat T = transformation();
        const DenseMat Kl = localStiffness();
        return T.transpose() * Kl * T;
    }

    // 局部杆端力：fl = Kl · (T · ug)，ug 为 12 个全局自由度位移。
    // 与 fem_3d.hpp 的 beam3DLocalEndForces 等价（该函数内部也是 Kl·(T·ug)）。
    Eigen::Matrix<double, 12, 1> localEndForces(const Eigen::Matrix<double, 12, 1>& ug) const {
        return localStiffness() * (transformation() * ug);
    }

    // 一致质量矩阵（12×12），rhoA 为线质量密度 kg/m。
    DenseMat consistentMassMatrix(double rhoA) const {
        const double L = length();
        const double c = rhoA * L / 420.0;
        DenseMat Me = DenseMat::Zero(12, 12);
        Me(0, 0) = 140.0; Me(0, 6) = 70.0; Me(6, 0) = 70.0; Me(6, 6) = 140.0;

        // v-θz（1,5,7,11）
        Me(1, 1) = 156.0; Me(1, 5) = 22.0 * L; Me(1, 7) = 54.0; Me(1, 11) = -13.0 * L;
        Me(5, 1) = 22.0 * L; Me(5, 5) = 4.0 * L * L; Me(5, 7) = 13.0 * L; Me(5, 11) = -3.0 * L * L;
        Me(7, 1) = 54.0; Me(7, 5) = 13.0 * L; Me(7, 7) = 156.0; Me(7, 11) = -22.0 * L;
        Me(11, 1) = -13.0 * L; Me(11, 5) = -3.0 * L * L; Me(11, 7) = -22.0 * L; Me(11, 11) = 4.0 * L * L;

        // w-θy（2,4,8,10）——耦合项符号与 v-θz 相反
        Me(2, 2) = 156.0; Me(2, 4) = -22.0 * L; Me(2, 8) = 54.0; Me(2, 10) = 13.0 * L;
        Me(4, 2) = -22.0 * L; Me(4, 4) = 4.0 * L * L; Me(4, 8) = -13.0 * L; Me(4, 10) = -3.0 * L * L;
        Me(8, 2) = 54.0; Me(8, 4) = -13.0 * L; Me(8, 8) = 156.0; Me(8, 10) = 22.0 * L;
        Me(10, 2) = 13.0 * L; Me(10, 4) = -3.0 * L * L; Me(10, 8) = 22.0 * L; Me(10, 10) = 4.0 * L * L;

        // 扭转 θx（3,9）——质量 ∝ ρIp = rhoA·(Ip/A)
        if (A > 0.0 && Ip > 0.0) {
            const double s = Ip / A;
            Me(3, 3) = 140.0 * s; Me(3, 9) = 70.0 * s;
            Me(9, 3) = 70.0 * s; Me(9, 9) = 140.0 * s;
        }
        return c * Me;
    }

    // 几何刚度矩阵（一致式），轴力 N（受拉为正），用于 P-Δ / 屈曲。
    DenseMat geometricStiffness(double N) const {
        const double L = length();
        DenseMat Kg = DenseMat::Zero(12, 12);
        const double a = N / L;

        // v-θz（1,5,7,11）
        Kg(1, 1) = Kg(7, 7) = 6.0 / 5.0 * a;
        Kg(1, 5) = Kg(5, 1) = L / 10.0 * a;
        Kg(1, 7) = Kg(7, 1) = -6.0 / 5.0 * a;
        Kg(1, 11) = Kg(11, 1) = L / 10.0 * a;
        Kg(5, 5) = Kg(11, 11) = 2.0 * L * L / 15.0 * a;
        Kg(5, 7) = Kg(7, 5) = -L / 10.0 * a;
        Kg(5, 11) = Kg(11, 5) = -L * L / 30.0 * a;
        Kg(7, 11) = Kg(11, 7) = -L / 10.0 * a;

        // w-θy（2,4,8,10）——混合项符号与 v-θz 相反（θy = -dw/dx）
        Kg(2, 2) = Kg(8, 8) = 6.0 / 5.0 * a;
        Kg(2, 4) = Kg(4, 2) = -L / 10.0 * a;
        Kg(2, 8) = Kg(8, 2) = -6.0 / 5.0 * a;
        Kg(2, 10) = Kg(10, 2) = -L / 10.0 * a;
        Kg(4, 4) = Kg(10, 10) = 2.0 * L * L / 15.0 * a;
        Kg(4, 8) = Kg(8, 4) = L / 10.0 * a;
        Kg(4, 10) = Kg(10, 4) = -L * L / 30.0 * a;
        Kg(8, 10) = Kg(10, 8) = L / 10.0 * a;

        // 扭转 θx（3,9）——N·Ip/(A·L)
        if (A > 0.0 && Ip > 0.0) {
            const double t = N * Ip / (A * L);
            Kg(3, 3) = Kg(9, 9) = t;
            Kg(3, 9) = Kg(9, 3) = -t;
        }
        return Kg;
    }
};

} // namespace fem
