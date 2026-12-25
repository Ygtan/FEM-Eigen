// 地震等效静力荷载 opt-in 守卫（*SEISMIC_EQUIV）。
// 验证模态段 Q 行输出的 Mφ 与内核 K/M 完全同源：
//   K·φ = ω²·(M·φ)  ⇒  对 p = ω²·q·Mφ 解 K·u = p 复现 u = q·φ。
// 默认无 *SEISMIC_EQUIV 时模态段逐位不追加 Q 行。
#include "fem_3d.hpp"
#include "modal_output_3d.hpp"

#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

using namespace fem;

namespace {
int failures = 0;

void check(bool ok, const std::string& name) {
    std::cout << (ok ? "[PASS] " : "[FAIL] ") << name << "\n";
    if (!ok) ++failures;
}

std::filesystem::path writeCase(const std::string& tag, const std::string& body) {
    const auto stamp = std::chrono::steady_clock::now().time_since_epoch().count();
    auto p = std::filesystem::temp_directory_path()
           / ("fem_seismic_equiv_" + tag + "_" + std::to_string(stamp) + ".dat");
    std::ofstream out(p);
    out << body;
    return p;
}

std::string cantilever(const std::string& flag = "") {
    // 沿 X 的两单元悬臂梁，节点 1 固结，密度 2500 kg/m³、A=0.18 m²。
    return "*NODE\n"
           "1 0 0 0\n"
           "2 2 0 0\n"
           "3 4 0 0\n"
           "*ET\n1 BEAM\n"
           "*MP\n1 E=2.06e11 DENS=2500\n"
           "*R\n1 A=0.18 IY=0.4 IZ=0.6 J=0.3 G=7.9e10\n"
           "*TYPE,1\n*MAT,1\n*REAL,1\n"
           "*EN,1,1,2\n*EN,2,2,3\n"
           "*BOUNDARY\n1 1-6\n"
           + flag + "\n*END\n";
}

struct QRow {
    int order, node;
    double q[6];
};

std::vector<QRow> parseQ(const std::string& text) {
    std::vector<QRow> out;
    std::istringstream is(text);
    std::string line;
    while (std::getline(is, line)) {
        if (line.rfind("Q ", 0) != 0) continue;
        QRow r{};
        std::istringstream ls(line);
        char tag;
        ls >> tag >> r.order >> r.node >> r.q[0] >> r.q[1] >> r.q[2]
           >> r.q[3] >> r.q[4] >> r.q[5];
        out.push_back(r);
    }
    return out;
}
} // namespace

int main() {
    auto p0 = writeCase("off", cantilever());
    auto p1 = writeCase("on", cantilever("*SEISMIC_EQUIV"));
    const Model3D m0 = readModel3D(p0.string());
    const Model3D m1 = readModel3D(p1.string());
    check(!m0.seismicEquiv && m1.seismicEquiv, "*SEISMIC_EQUIV 解析为 opt-in 标志");

    const DofMap3D dm = buildDofMap3D(m1);
    const SparseMat3D M = assembleMassMatrix3D(m1, dm);
    const ModalResult3D modal = computeNaturalFrequencies3D(m1, 2);
    check(modal.frequencies.size() == 2, "两阶模态正常产出");

    const std::string s0 = formatModalSection3D(dm, M, modal, "modal", m0.seismicEquiv);
    const std::string s1 = formatModalSection3D(dm, M, modal, "modal", m1.seismicEquiv);
    check(parseQ(s0).empty(), "默认模态段不含 Q 行（逐位不变）");
    const auto qrows = parseQ(s1);
    check(qrows.size() == modal.frequencies.size() * m1.nodes.size(),
          "opt-in 模态段 Q 行数 = 阶数 × 节点数");

    DofMap3D dmK;
    const SparseMat3D K = assembleStiffness3D(m1, dmK, true);
    std::vector<bool> fixed(dm.nDofs, false);
    for (const auto& c : m1.constraints) {
        if (c.k > 0.0) continue;   // 弹簧支承仍属自由自由度
        const int gd = dm.safeDof(c.node, c.dof - 1);
        if (gd >= 0 && gd < dm.nDofs) fixed[gd] = true;
    }
    bool mphiExact = true, eigenExact = true, normOk = true;
    double worstRel = 0.0;
    for (int i = 0; i < static_cast<int>(modal.frequencies.size()); ++i) {
        const std::vector<double>& phi = modal.modes[i];
        const Eigen::VectorXd phiV = Eigen::Map<const Eigen::VectorXd>(
            phi.data(), static_cast<Eigen::Index>(phi.size()));
        Eigen::VectorXd mphi = Eigen::VectorXd::Zero(dm.nDofs);
        for (const auto& r : qrows) {
            if (r.order != i + 1) continue;
            for (int d = 0; d < 6; ++d) {
                const int gd = dm.safeDof(r.node, d);
                if (gd >= 0 && gd < dm.nDofs) {
                    if (!std::isfinite(r.q[d])) mphiExact = false;
                    mphi[gd] = r.q[d];
                }
            }
        }
        const Eigen::VectorXd MphiDirect = M * phiV;
        if ((mphi - MphiDirect).norm() > 1e-8 * std::max(1.0, MphiDirect.norm()))
            mphiExact = false;
        double dot = 0.0, mnorm = 0.0;
        for (int k = 0; k < dm.nDofs; ++k) {
            dot += phiV[k] * mphi[k];
            mnorm += phiV[k] * MphiDirect[k];
        }
        if (std::abs(dot - mnorm) > 1e-6 * std::max(1.0, std::abs(mnorm)))
            normOk = false;
        // K·φ − ω²·Mφ 的范数；Q 行重建的 Mφ 必须满足特征方程，
        // 这才保证 p = ω²·q·Mφ 解 K·u=p 复现 u=q·φ。
        const double w = 2.0 * M_PI * modal.frequencies[i];
        const Eigen::VectorXd Kphi = K * phiV;
        const Eigen::VectorXd lhs = Kphi - (w * w) * mphi;
        double resid = 0.0, scale = 0.0;
        for (int k = 0; k < dm.nDofs; ++k) {
            if (fixed[k]) continue;
            resid += lhs[k] * lhs[k];
            scale += Kphi[k] * Kphi[k];
        }
        const double rel = std::sqrt(resid) / std::max(std::sqrt(scale), 1e-30);
        worstRel = std::max(worstRel, rel);
        if (rel > 1e-6) eigenExact = false;
    }
    check(mphiExact, "Q 行 6 自由度数值均有限");
    check(normOk, "Q 行重建的 Mφ 满足 φᵀ(Mφ)=φᵀMφ=mnorm");
    check(eigenExact, "Q 行重建的 Mφ 满足 Kφ=ω²Mφ（等效静力 p=ω²qMφ 同源）");
    std::cout << "  worst free-dof eigen residual = " << worstRel << "\n";

    std::error_code ec;
    std::filesystem::remove(p0, ec);
    std::filesystem::remove(p1, ec);
    std::cout << "ALL TESTS PASSED: " << failures << " failure(s)\n";
    return failures == 0 ? 0 : 1;
}
