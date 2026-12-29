// ============================================================
// 3D 几何非线性（共转列式 CR）解析解断言测试
//
// 这些用例是 P3 的"地基"：CR 的 B 矩阵与几何刚度一旦写错，
// 静力精度、成桥态索力、屈曲临界荷载会一起错，而且错得不明显。
// 因此这里全部对标**闭式解**，而不是"跑通不崩"。
// ============================================================

#include "fem_3d_nl.hpp"
#include "test_common.hpp"

#include <cmath>
#include <cstdio>
#include <ctime>
#include <string>
#include <vector>

using namespace fem;

namespace {

constexpr double PI = 3.14159265358979323846;

// 单根梁的最小模型（供单元级测试用）
Model3D oneBeam(const Vec3& p1, const Vec3& p2, double E, double A,
                double Iy, double Iz, double J, double G) {
    Model3D m;
    m.nodes[1] = p1;
    m.nodes[2] = p2;
    Element3D e;
    e.id = 1; e.type = "BEAM";
    e.E = E; e.A = A; e.Iy = Iy; e.Iz = Iz; e.J = J; e.G = G;
    e.n1 = 1; e.n2 = 2;
    m.elements.push_back(e);
    return m;
}

// ---------------------------------------------------------------
// 1. CR 切线刚度在参考态必须等于线性刚度（验证 B 矩阵推导）
//    取斜梁：一旦坐标变换或 B 的符号写反，这里立刻暴露。
// ---------------------------------------------------------------
void testCRTangentEqualsLinear() {
    std::printf("\n[CR 切线刚度 = 线性刚度（斜梁）]\n");
    const Vec3 p1(0.0, 0.0, 0.0), p2(3.0, 4.0, 5.0);
    const double E = 2.1e11, A = 0.02, Iy = 3e-4, Iz = 2e-4, J = 5e-4, G = 8.1e10;
    Model3D m = oneBeam(p1, p2, E, A, Iy, Iz, J, G);
    const DofMap3D dm = buildDofMap3D(m);
    const CRElemData ed = crMakeElemData(m, m.elements[0], dm);

    Eigen::Matrix<double, 14, 1> ue = Eigen::Matrix<double, 14, 1>::Zero();
    Eigen::Matrix<double, 14, 1> fe;
    Eigen::Matrix<double, 14, 14> Ke;
    crElementInternal(ed, ue, fe, true, &Ke);

    const double L = (p2 - p1).norm();
    const Eigen::Matrix<double, 12, 12> Kl =
        beam3DLocalStiffness(E, A, Iy, Iz, J, G, L);
    const Eigen::Matrix<double, 12, 12> T = beam3DTransformation(p1, p2);
    const Eigen::Matrix<double, 12, 12> Klin = T.transpose() * Kl * T;

    const Eigen::Matrix<double, 12, 12> dif = Ke.topLeftCorner<12, 12>() - Klin;
    const double scale = Klin.cwiseAbs().maxCoeff();
    check("CR 切线(u=0) 与线性刚度最大相对差",
          dif.cwiseAbs().maxCoeff() / scale, 0.0, 1e-8);
    // 参考态内力必须为零（以 EA 归一，消除刚度量级带来的量纲影响）
    check("CR 参考态内力范数/EA", fe.head<12>().norm() / (E * A), 0.0, 1e-12);
}

// ---------------------------------------------------------------
// 2. 刚体运动（平动 + 任意大转动）下内力恒为零
//    这是 CR 的立身之本：刚体运动必须从位移场里被精确剔除。
// ---------------------------------------------------------------
void testCRRigidBody() {
    std::printf("\n[CR 刚体运动不变性]\n");
    const Vec3 p1(0.0, 0.0, 0.0), p2(2.5, 1.0, -0.5);
    const double E = 2.1e11, A = 0.02, Iy = 3e-4, Iz = 2e-4, J = 5e-4, G = 8.1e10;
    Model3D m = oneBeam(p1, p2, E, A, Iy, Iz, J, G);
    const DofMap3D dm = buildDofMap3D(m);
    const CRElemData ed = crMakeElemData(m, m.elements[0], dm);

    const Vec3 psi(0.7, -0.4, 0.9);          // 约 66° 的有限转动
    const Eigen::Matrix3d R = expMapRot(psi);
    const Vec3 t(0.3, -0.2, 0.15);           // 附加刚体平动

    Eigen::Matrix<double, 14, 1> ue = Eigen::Matrix<double, 14, 1>::Zero();
    // 刚体运动：u_i = (R - I) p_i + t，两节点转角向量同为 ψ
    const Vec3 u1 = (R - Eigen::Matrix3d::Identity()) * p1 + t;
    const Vec3 u2 = (R - Eigen::Matrix3d::Identity()) * p2 + t;
    ue.segment<3>(0) = u1;
    ue.segment<3>(3) = psi;
    ue.segment<3>(6) = u2;
    ue.segment<3>(9) = psi;

    Eigen::Matrix<double, 14, 1> fe;
    crElementInternal(ed, ue, fe, false);
    const double fscale = E * A;              // 内力自然量级
    check("刚体平动+有限转动：内力范数/EA", fe.head<12>().norm() / fscale, 0.0, 1e-8);
}

// ---------------------------------------------------------------
// 3. 纯扭转刚体运动：绕自身轴任意转动，内力为零
// ---------------------------------------------------------------
void testCRRigidTorsion() {
    std::printf("\n[CR 刚体扭转不变性]\n");
    const Vec3 p1(0.0, 0.0, 0.0), p2(0.0, 0.0, 4.0);   // 竖直梁，轴 = z
    const double E = 2.1e11, A = 0.02, Iy = 3e-4, Iz = 2e-4, J = 5e-4, G = 8.1e10;
    Model3D m = oneBeam(p1, p2, E, A, Iy, Iz, J, G);
    const DofMap3D dm = buildDofMap3D(m);
    const CRElemData ed = crMakeElemData(m, m.elements[0], dm);

    Eigen::Matrix<double, 14, 1> ue = Eigen::Matrix<double, 14, 1>::Zero();
    const double alpha = 1.3;                 // 74.5° 自转
    const Vec3 psi(0.0, 0.0, alpha);
    ue.segment<3>(3) = psi;                   // 节点 1 转角
    ue.segment<3>(9) = psi;                   // 节点 2 转角（与节点 1 相同 → 刚体）

    Eigen::Matrix<double, 14, 1> fe;
    crElementInternal(ed, ue, fe, false);
    check("刚体扭转：内力范数/EA", fe.head<12>().norm() / (E * A), 0.0, 1e-8);
}

// ---------------------------------------------------------------
// 4. 轴压梁柱 P-Δ：与 Timoshenko 精确解对比
//    y_max = (Q/(2Pk))·(tan(kL/2) - kL/2)， k = √(P/EI)
//    这是桥梁"梁柱效应"最直接的解析标尺。
// ---------------------------------------------------------------
void testCRBeamColumn() {
    std::printf("\n[CR 梁柱效应 P-Δ vs Timoshenko 精确解]\n");
    const double Lx = 10.0;
    // A 取大值：Timoshenko 梁柱解假定轴线不可伸长，轴向压缩使梁变短会让
    // Pcr 略微提高（本内核含此效应，故更精确）。实测残差 = 0.85/n² + C(A)，
    // C ∝ 1/A；取 A=0.2 时 C≈1.4e-4，可让"精确解"名副其实。
    const double E = 2.1e11, A = 0.2;
    const double Iz = 2e-4;        // 面内弯曲（x-y 平面）
    const double Iy = 5e-2;        // 面外弯曲刚度放大，避免面外屈曲混入
    const double J = 1e-3, G = 8.1e10;
    const int n = 32;              // 离散误差 ≈ 0.85/n² ≈ 8e-4

    Model3D m;
    for (int i = 0; i <= n; ++i) m.nodes[i + 1] = Vec3(i * Lx / n, 0.0, 0.0);
    for (int i = 0; i < n; ++i) {
        Element3D e;
        e.id = i + 1; e.type = "BEAM";
        e.E = E; e.A = A; e.Iy = Iy; e.Iz = Iz; e.J = J; e.G = G;
        e.n1 = i + 1; e.n2 = i + 2;
        m.elements.push_back(e);
    }
    // 支座：左端铰（含 θx 抗扭约束），右端滚动（uy/uz 约束，ux 自由以施加轴压）
    for (int d = 1; d <= 4; ++d) m.constraints.push_back({1, d, 0.0, 0.0});   // ux,uy,uz,θx
    m.constraints.push_back({n + 1, 2, 0.0, 0.0});
    m.constraints.push_back({n + 1, 3, 0.0, 0.0});

    const double Pcr = PI * PI * E * Iz / (Lx * Lx);
    const double P = 0.5 * Pcr;
    const double Q = 2.0e4;
    m.loads.push_back({n + 1, 1, -P});                 // 轴压（右端向 -x 推）
    const int mid = n / 2 + 1;
    m.loads.push_back({mid, 2, -Q});                   // 跨中横向力

    NonlinearOptions3D opt;
    opt.loadSteps = 6;
    opt.maxIter = 30;
    opt.tolForce = 1e-10;
    const NonlinearResult3D r = solveModel3DNonlinear(m, opt);

    const DofMap3D dm = buildDofMap3D(m);
    const double wy = r.u[dm.dof(mid, 1)];             // 跨中 y 位移（dof 2 → index 1）

    const double k = std::sqrt(P / (E * Iz));
    const double yex = (Q / (2.0 * P * k)) * (std::tan(k * Lx / 2.0) - k * Lx / 2.0);
    const double ylin = Q * Lx * Lx * Lx / (48.0 * E * Iz);

    check("梁柱：跨中挠度（含 P-Δ 放大）", -wy, yex, 2e-3);
    check("梁柱：放大系数（相对线性解）", -wy / ylin, yex / ylin, 2e-3);
    // 几何刚度若缺失，放大系数会退化到 1.0
    check("梁柱：放大系数显著大于 1", -wy / ylin, yex / ylin, 2e-3);

    // 轴力与外荷载平衡（偏差为单元倾斜的二阶几何效应）
    double sumN = 0.0;
    for (std::size_t i = 0; i < r.axial.size(); ++i) sumN += r.axial[i];
    check("梁柱：单元平均轴力 = -P", sumN / n, -P, 1e-3);
}

// ---------------------------------------------------------------
// 5. 悬臂梁端部弯矩卷成整圆（经典 CR benchmark）
//    M = 2πEI/L 时，梁应闭合成整圆：尖端回到根部，尖端转角 = 2π。
// ---------------------------------------------------------------
void testCRCantileverCircle() {
    std::printf("\n[CR 悬臂梁端弯矩 2πEI/L 卷成整圆]\n");
    const double Lx = 10.0;
    const double E = 2.1e11, A = 0.02, Iy = 5e-2, Iz = 2e-4, J = 1e-2, G = 8.1e10;
    const int n = 8;

    Model3D m;
    for (int i = 0; i <= n; ++i) m.nodes[i + 1] = Vec3(i * Lx / n, 0.0, 0.0);
    for (int i = 0; i < n; ++i) {
        Element3D e;
        e.id = i + 1; e.type = "BEAM";
        e.E = E; e.A = A; e.Iy = Iy; e.Iz = Iz; e.J = J; e.G = G;
        e.n1 = i + 1; e.n2 = i + 2;
        m.elements.push_back(e);
    }
    for (int d = 1; d <= 6; ++d) m.constraints.push_back({1, d, 0.0, 0.0});   // 固定端

    const double M = 2.0 * PI * E * Iz / Lx;
    m.loads.push_back({n + 1, 6, M});                  // 尖端绕 z 的弯矩

    NonlinearOptions3D opt;
    opt.loadSteps = 40;
    opt.maxIter = 40;
    opt.tolForce = 1e-8;
    const NonlinearResult3D r = solveModel3DNonlinear(m, opt);

    const DofMap3D dm = buildDofMap3D(m);
    const int tip = n + 1;
    const Vec3 utip(r.u[dm.dof(tip, 0)], r.u[dm.dof(tip, 1)], r.u[dm.dof(tip, 2)]);
    const double rot = r.u[dm.dof(tip, 5)];
    const Vec3 pos = Vec3(Lx, 0.0, 0.0) + utip;        // 尖端变形后位置

    check("卷圆：尖端回到根部（位置范数）", pos.norm(), 0.0, 5e-3);
    check("卷圆：尖端 x 位移 = -L", utip.x(), -Lx, 5e-3);
    check("卷圆：尖端 y 位移 = 0", utip.y(), 0.0, 5e-3);
    check("卷圆：尖端转角 = 2π", std::abs(rot), 2.0 * PI, 5e-3);
    // 内力矩应与外加弯矩平衡
    double mom = 0.0;
    for (std::size_t i = 0; i < r.localForces.size(); ++i)
        mom = r.localForces[i][11];                     // 单元 j 端绕 z 的局部弯矩
    check("卷圆：单元内力矩 = 2πEI/L", std::abs(mom), M, 1e-2);
}

// ---------------------------------------------------------------
// 6. 小荷载退化：CR 结果必须收敛到线性解
// ---------------------------------------------------------------
void testCRSmallLoadMatchesLinear() {
    std::printf("\n[CR 小荷载退化到线性解]\n");
    const double Lx = 6.0;
    const double E = 2.1e11, A = 0.02, Iy = 5e-2, Iz = 3e-4, J = 1e-2, G = 8.1e10;
    const int n = 6;

    Model3D m;
    for (int i = 0; i <= n; ++i) m.nodes[i + 1] = Vec3(i * Lx / n, 0.0, 0.0);
    for (int i = 0; i < n; ++i) {
        Element3D e;
        e.id = i + 1; e.type = "BEAM";
        e.E = E; e.A = A; e.Iy = Iy; e.Iz = Iz; e.J = J; e.G = G;
        e.n1 = i + 1; e.n2 = i + 2;
        m.elements.push_back(e);
    }
    for (int d = 1; d <= 6; ++d) m.constraints.push_back({1, d, 0.0, 0.0});
    const double Pt = 5.0e3;                            // 小集中力
    m.loads.push_back({n + 1, 2, -Pt});

    NonlinearOptions3D opt;
    opt.loadSteps = 3;
    opt.maxIter = 20;
    opt.tolForce = 1e-10;
    const NonlinearResult3D r = solveModel3DNonlinear(m, opt);
    const std::vector<double> ulin = solveModel3D(m);

    const DofMap3D dm = buildDofMap3D(m);
    const int tip = n + 1;
    const double wtip = r.u[dm.dof(tip, 1)];
    const double wlin = ulin[dm.dof(tip, 1)];
    const double wth = -Pt * Lx * Lx * Lx / (3.0 * E * Iz);

    check("小荷载：CR 尖端挠度 vs 线性内核", wtip, wlin, 1e-5);
    check("小荷载：CR 尖端挠度 vs 悬臂理论解", wtip, wth, 1e-4);
}

// ---------------------------------------------------------------
// 7. 索单元：无应力长度 L0 与"只受拉"行为
//    （成桥态索长迭代的基础：给定 L0 才能得到正确的成桥索力）
// ---------------------------------------------------------------
void testCableUnstrainedLength() {
    std::printf("\n[索单元：无应力长度与只受拉]\n");
    const double E = 1.95e11, A = 1.0e-3, Lg = 20.0;

    auto run = [&](const std::string& type, double L0) {
        Model3D m;
        m.nodes[1] = Vec3(0.0, 0.0, 0.0);
        m.nodes[2] = Vec3(Lg, 0.0, 0.0);
        Element3D e;
        e.id = 1; e.type = type; e.E = E; e.A = A; e.L0 = L0;
        e.n1 = 1; e.n2 = 2;
        m.elements.push_back(e);
        for (int d = 1; d <= 3; ++d) {
            m.constraints.push_back({1, d, 0.0, 0.0});
            m.constraints.push_back({2, d, 0.0, 0.0});
        }
        NonlinearOptions3D opt;
        opt.loadSteps = 1; opt.maxIter = 10; opt.tolForce = 1e-10;
        return solveModel3DNonlinear(m, opt).axial[0];
    };

    // L0 = 0.9L：索被预拉（无应力长度短于几何长度 → 张紧）
    const double Nten = run("CABLE", 0.9 * Lg);
    check("索：L0=0.9L 张紧轴力 = EA·(L/L0-1)", Nten, E * A * (1.0 / 0.9 - 1.0), 1e-6);
    // L0 = 1.1L：松弛 → 只受拉单元不传力
    const double Nslack = run("CABLE", 1.1 * Lg);
    check("索：L0=1.1L 松弛轴力 = 0", Nslack, 0.0, 1e-9);
    // 对照：TRUSS 同样 L0 会受压（说明只受拉逻辑确实是 CABLE 专属）
    const double Ntruss = run("TRUSS", 1.1 * Lg);
    check("桁架：L0=1.1L 轴力为压（对照）", Ntruss, E * A * (1.0 - 1.1) / 1.1, 1e-6);
}

// ---------------------------------------------------------------
// 8. 缆索垂度：与**精确悬链线**独立对照（不是用近似验近似）
//    不可伸长时：弧长 s = (2H/w)·sinh(w·Lh/(2H))
//    可伸长时：弧长 s = L0·(1 + H/(EA))，再代入上式
// ---------------------------------------------------------------
void testCableSagVsExactCatenary() {
    std::printf("\n[缆索垂度 vs 精确悬链线]\n");
    // 精确悬链线：由弧长 s 与水平投影 Lh 反解水平力 H（两端等高时弦 = Lh）
    auto exactH = [](double s, double Lh, double w) {
        // g(H) = (2H/w)·sinh(w·Lh/(2H)) - s = 0，H ∈ (0, ∞)
        double H = w * Lh * Lh / (8.0 * std::sqrt(3.0 * Lh * std::max(s - Lh, 1e-9) / 8.0));
        if (!(H > 0.0) || !std::isfinite(H)) H = w * Lh;
        for (int it = 0; it < 200; ++it) {
            const double u = w * Lh / (2.0 * H);
            const double g = (2.0 * H / w) * std::sinh(u) - s;
            const double gp = (2.0 / w) * std::sinh(u) - (Lh / H) * std::cosh(u);
            const double step = g / gp;
            H -= step;
            if (H < 1e-6) H = 1e-6;
            if (std::abs(step) <= 1e-14 * std::max(1.0, H)) break;
        }
        return H;
    };

    const double Lh = 100.0, w = 100.0;         // 水平跨 100m，重度 100 N/m
    // (a) 近似不可伸长：EA 极大 → 弧长≈L0
    {
        const double L0 = 100.001;              // 弧长比弦长长 1mm → 垂度 ≈ 0.19m
        const double EA = 1e15;
        const double T = cableTensionFromChord(Lh, L0, EA, w, Lh);
        const double Hex = exactH(L0, Lh, w);
        check("索：垂度索力 vs 精确悬链线（不可伸长）", T, Hex, 2e-3);
        // 与抛物线手算式 H = wLh²/(8f)、f = √(3Lh(s-Lh)/8) 对照
        const double f0 = std::sqrt(3.0 * Lh * (L0 - Lh) / 8.0);
        check("索：垂度索力 vs 抛物线公式", T, w * Lh * Lh / (8.0 * f0), 1e-2);
    }
    // (b) 可伸长：EA 有限，弧长 = L0(1 + H/EA)，与代入拉伸弧长的精确悬链线对照
    {
        const double L0 = 100.02, EA = 2.0e8;
        const double T = cableTensionFromChord(Lh, L0, EA, w, Lh);
        // 精确弹性悬链线：g(H) = (2H/w)·sinh(wLh/(2H)) - L0(1+H/EA) = 0
        auto gElas = [&](double hh) {
            return (2.0 * hh / w) * std::sinh(w * Lh / (2.0 * hh))
                   - L0 * (1.0 + hh / EA);
        };
        double lo = 1.0e3, hi = 1.0e7;            // g(lo) > 0 > g(hi)
        for (int i = 0; i < 200; ++i) {
            const double mid = 0.5 * (lo + hi);
            if (gElas(mid) > 0.0) lo = mid; else hi = mid;
        }
        const double H = 0.5 * (lo + hi);
        check("索：垂度索力 vs 精确悬链线（可伸长）", T, H, 5e-3);
    }
    // (c) Ernst 等效模量 = 力-伸长关系的切线（保证内力与切线共轭）
    {
        const double L0 = 100.01, EA = 2.0e8, Ac = 1.0e-3, E = EA / Ac;
        const double T = cableTensionFromChord(Lh, L0, EA, w, Lh);
        // 固定水平投影 Lh、只变弦长 Ln 求偏导（这正是 Ernst 式的定义）
        // 步长取 1e-6：T(Ln) 曲率极大，截断误差 ~36·h²（相对），
        // 与舍入误差 ~1e-11/h 平衡点在 h≈7e-7，故 1e-6 是最佳量级。
        const double h = 1e-6;
        const double dTdL = (cableTensionFromChord(Lh + h, L0, EA, w, Lh)
                             - cableTensionFromChord(Lh - h, L0, EA, w, Lh)) / (2.0 * h);
        const double Eeq = cableErnstModulus(E, Ac, w, Lh, T, L0);
        check("索：Ernst 模量 = 力-伸长切线", Eeq * Ac / L0, dTdL, 1e-7);
        // 垂度必须让索"变软"：Eeq < E
        check("索：Ernst 模量小于 E（垂度软化）", Eeq < E ? 1.0 : 0.0, 1.0, 0.0);
        std::printf("        Eeq=%.6g Pa < E=%.6g Pa（垂度使索软化 %.1f%%）\n",
                    Eeq, E, 100.0 * (1.0 - Eeq / E));
    }
}

// ---------------------------------------------------------------
// 9. 成桥态：无应力索长迭代（双索，各索目标索力不同）
//    两根竖索 + 悬臂主梁（一维体系，收敛后有闭式解）：
//      梁端竖向平衡：索力 T1+T2 向上，恒载 P 与索自重 wi·L0i/2 向下
//        v = (T1 + T2 - P - Σwi·L0i/2)/kb，  kb = 3EI/L³（悬臂梁端刚度）
//      竖索无水平投影 → 无垂度：Ti = EA·(Hi - v - L0i)/L0i
//    联立即得各索 L0i 与 v 的闭式解，逐项与迭代结果对照。
// ---------------------------------------------------------------
void testCableLengthIteration() {
    std::printf("\n[成桥态：无应力索长迭代（双索）]\n");
    const double Eb = 3.45e10, Ab = 8.0, Ib = 6.0;       // 主梁：A=8m²，I=6m^4
    const double Ec = 1.95e11, Ac = 5.0e-3, wc = 46.0;   // 拉索（竖直 → 无垂度）
    const double Lb = 30.0;                              // 悬臂 30m
    const double H1 = 40.0, H2 = 35.0;                   // 两索索高
    const double T1 = 1.5e6, T2 = 1.0e6;                 // 目标成桥索力
    const double P = 2.45e6;                             // 梁端恒载 2450 kN

    Model3D m;
    m.nodes[1] = Vec3(0.0, 0.0, 0.0);        // 梁根（固结）
    m.nodes[2] = Vec3(Lb, 0.0, 0.0);         // 梁端 = 两索下锚点
    m.nodes[3] = Vec3(Lb, 0.0, H1);          // 索 1 上锚点（固结）
    m.nodes[4] = Vec3(Lb, 0.0, H2);          // 索 2 上锚点（固结）
    {
        Element3D g; g.id = 1; g.type = "BEAM";
        g.E = Eb; g.A = Ab; g.Iy = Ib; g.Iz = Ib; g.J = 12.0; g.G = 1.4e10;
        g.n1 = 1; g.n2 = 2; m.elements.push_back(g);
        Element3D c1; c1.id = 10; c1.type = "CABLE";
        c1.E = Ec; c1.A = Ac; c1.w = wc; c1.n1 = 2; c1.n2 = 3;
        m.elements.push_back(c1);
        Element3D c2; c2.id = 11; c2.type = "CABLE";
        c2.E = Ec; c2.A = Ac; c2.w = wc; c2.n1 = 2; c2.n2 = 4;
        m.elements.push_back(c2);
    }
    for (int d = 1; d <= 6; ++d) {
        m.constraints.push_back({1, d, 0.0, 0.0});
        m.constraints.push_back({3, d, 0.0, 0.0});
        m.constraints.push_back({4, d, 0.0, 0.0});
    }
    m.loads.push_back({2, 3, -P});

    // ---- 闭式解（索自重是 L0 的一阶小量，代入后直接解出 v）----
    const double kb = 3.0 * Eb * Ib / (Lb * Lb * Lb);     // 悬臂梁端刚度
    const double EAc = Ec * Ac;
    const double a1 = 1.0 + T1 / EAc, a2 = 1.0 + T2 / EAc;
    const double vth = (T1 + T2 - P - wc * H1 / (2.0 * a1) - wc * H2 / (2.0 * a2))
                       / (kb + wc / (2.0 * a1) + wc / (2.0 * a2));
    const double L01th = (H1 - vth) / a1;
    const double L02th = (H2 - vth) / a2;

    CableLengthOptions3D co;
    co.maxIter = 40;
    co.tolTension = 1e-8;
    co.nl.loadSteps = 4;
    co.nl.maxIter = 30;
    co.nl.tolForce = 1e-11;
    const CableLengthResult3D cl =
        iterateCableUnstrainedLengths(m, {{10, T1}, {11, T2}}, co);

    check("索长迭代：收敛", cl.converged ? 1.0 : 0.0, 1.0, 0.0);

    const DofMap3D dm = buildDofMap3D(m);
    const double vz = cl.u[dm.dof(2, 2)];                 // 梁端竖向位移
    const double Tt[2] = {T1, T2};
    const double Hh[2] = {H1, H2};
    const double L0th[2] = {L01th, L02th};
    for (int i = 0; i < 2; ++i) {
        check("索长迭代：成桥索力 = 目标索力", cl.tension[i], Tt[i], 1e-7);
        check("索长迭代：无应力索长 vs 闭式解", cl.L0[i], L0th[i], 1e-8);
        check("索长迭代：弦长 = 索高 - 梁端上挠", cl.chord[i], Hh[i] - vth, 1e-8);
        // 本构自检：竖索 T = EA·(Ln - L0)/L0
        check("索长迭代：竖索本构 T = EA(Ln-L0)/L0",
              EAc * (cl.chord[i] - cl.L0[i]) / cl.L0[i], Tt[i], 1e-7);
        // 无应力索长必须短于弦长（索被张拉）
        check("索长迭代：无应力索长 < 弦长（已张拉）",
              cl.L0[i] < cl.chord[i] ? 1.0 : 0.0, 1.0, 0.0);
    }
    check("索长迭代：梁端竖向位移 vs 闭式解", vz, vth, 1e-7);
    std::printf("  %d 轮（首轮含 1 次差分探测），索力误差=%.2e\n"
                "  索1：L0=%.5f m，弦长=%.5f m；索2：L0=%.5f m，弦长=%.5f m\n"
                "  梁端上挠=%.4f mm（预抬高迭代的一阶估计）\n",
                cl.iterations, cl.maxTensionErr,
                cl.L0[0], cl.chord[0], cl.L0[1], cl.chord[1], 1.0e3 * vz);
}

// ---------------------------------------------------------------
// 10. 刚性支承连续梁法：自动定目标成桥索力
//     两跨等跨连续梁（跨长 L），各跨跨中一个集中力 P，三处竖索（两端 + 中支
//     点）。把索换成刚性竖向支承后即标准的"两跨连续梁"，反力有教科书闭式解
//     （三弯矩方程 / 力法，两种推导互相印证）：
//        M_B = -3PL/16，  R_B = 11P/8，  R_A = R_C = 5P/16
//     竖索的竖向分量就是索力本身，故 T = R。
//     再叠加一条严格的整体平衡：ΣT = 2P（梁竖向无其他支承）。
// ---------------------------------------------------------------
namespace {
// 三索 + 两跨连续梁（每跨 2 个单元），L 为单跨跨长，H 为索高
Model3D makeThreeCableBeam(double L, double H, double Eb, double A, double I,
                           double Ec, double Ac, double P) {
    Model3D m;
    m.nodes[1] = Vec3(0.0, 0.0, 0.0);
    m.nodes[2] = Vec3(0.5 * L, 0.0, 0.0);
    m.nodes[3] = Vec3(L, 0.0, 0.0);
    m.nodes[4] = Vec3(1.5 * L, 0.0, 0.0);
    m.nodes[5] = Vec3(2.0 * L, 0.0, 0.0);
    m.nodes[6] = Vec3(0.0, 0.0, H);
    m.nodes[7] = Vec3(L, 0.0, H);
    m.nodes[8] = Vec3(2.0 * L, 0.0, H);
    for (int i = 1; i <= 4; ++i) {
        Element3D g; g.id = i; g.type = "BEAM";
        g.E = Eb; g.A = A; g.Iy = I; g.Iz = I; g.J = 2.0 * I; g.G = 1.4e10;
        g.n1 = i; g.n2 = i + 1; m.elements.push_back(g);
    }
    const int cn[3] = {1, 3, 5};
    for (int k = 0; k < 3; ++k) {
        Element3D c; c.id = 10 + k; c.type = "CABLE";
        c.E = Ec; c.A = Ac; c.w = 0.0;      // 竖索：无垂度、无自重
        c.n1 = cn[k]; c.n2 = 6 + k;
        m.elements.push_back(c);
    }
    // 约束：A 处水平定位 + 防扭转；面外（y、θz）全约束；塔顶锚点固结
    m.constraints.push_back({1, 1, 0.0, 0.0});
    m.constraints.push_back({1, 4, 0.0, 0.0});
    for (int n = 1; n <= 5; ++n) {
        m.constraints.push_back({n, 2, 0.0, 0.0});
        m.constraints.push_back({n, 6, 0.0, 0.0});
    }
    for (int n = 6; n <= 8; ++n)
        for (int d = 1; d <= 6; ++d) m.constraints.push_back({n, d, 0.0, 0.0});
    m.loads.push_back({2, 3, -P});
    m.loads.push_back({4, 3, -P});
    return m;
}
}  // namespace

void testRigidSupportCableTension() {
    std::printf("\n[刚性支承连续梁法：自动定目标索力]\n");
    const double L = 30.0, H = 40.0, P = 1.0e6;
    const Model3D m = makeThreeCableBeam(L, H, 3.45e10, 6.0, 4.0, 1.95e11, 5.0e-3, P);

    const std::vector<double> T =
        cableTensionsRigidSupport(m, {{10, 1}, {11, 3}, {12, 5}});

    // 闭式解（三弯矩方程）：R_A = R_C = 5P/16，R_M = 11P/8
    check("刚性支承法：中支点索力 = 11P/8", T[1], 11.0 * P / 8.0, 1e-9);
    check("刚性支承法：端支点索力 = 5P/16", T[0], 5.0 * P / 16.0, 1e-9);
    check("刚性支承法：另一端索力 = 5P/16", T[2], 5.0 * P / 16.0, 1e-9);
    check("刚性支承法：索力之和 = 总恒载 2P", T[0] + T[1] + T[2], 2.0 * P, 1e-9);
    std::printf("  T端=%.6g kN，T中=%.6g kN，ΣT=%.6g kN（恒载 %.6g kN）\n",
                T[0] / 1e3, T[1] / 1e3, (T[0] + T[1] + T[2]) / 1e3, 2.0 * P / 1e3);
}

// ---------------------------------------------------------------
// 10b. 最小弯曲能量法：成桥索力优化
//      体系：悬臂主梁（kb = 3EI/L³）+ 锚点竖向弹性支承（kt，代表塔顶柔性），
//      一根竖索把梁端吊到锚点。
//        变形协调（索不可伸长 ⇒ 两端锚点沿索向相对位移为 0）：
//            v2 = v3   ⇒   (P - T)/kb = T/kt   ⇒   T = P·kt/(kb + kt)
//        计入索自身伸长（v2 - v3 = T·L/EA）：
//            T = (P/kb) / (1/kb + 1/kt + L/EA)
//      对照：刚性支承连续梁法把锚点竖向位移压成 0 ⇒ T = P（塔当无限刚），
//      这正是在"塔柔"时给出偏差的根源。
//      再加一条**不依赖任何推导**的检验：以索力为变量算全桥应变能，它是 T 的
//      二次函数，三点抛物线拟合的极小点必须正好落在内核算出的索力上。
// ---------------------------------------------------------------
namespace {
// 独立路径求"裸结构（去索）+ 索力对 + 恒载"的总应变能 ½uᵀK u。
// 刻意不复用内核的柔度矩阵 F = LdᵀK⁻¹Ld，以免"用同一个式子验证自己"。
double bareStructureEnergy(const Model3D& m, const std::vector<CableAnchor3D>& ca,
                           const std::vector<double>& T) {
    Model3D mc = m;
    std::vector<Element3D> keep;
    for (const auto& e : mc.elements) {
        bool tgt = false;
        for (const auto& c : ca) if (c.elem == e.id) { tgt = true; break; }
        if (!tgt) keep.push_back(e);
    }
    mc.elements = keep;
    DofMap3D dm = buildDofMap3D(mc);
    const int nd = dm.nDofs;
    SparseMat3D K0 = assembleStiffness3D(mc, dm);
    Eigen::VectorXd F = Eigen::VectorXd::Zero(nd);
    for (const auto& [node, dof, val] : mc.loads) {
        const int d = dm.safeDof(node, dof - 1);
        if (d >= 0) F(d) += val;
    }
    // 弹性支承刚度已由 assembleStiffness3D 计入（其末尾把 k>0 的约束加到对角），
    // 这里只补 k·value 的等效荷载项——重复加 k 会让弹簧刚度翻倍，能量极小点
    // 偏移（本算例会从 947 kN 漂到 1358 kN），与内核修复前犯的是同一个错。
    for (const auto& c : mc.constraints) {
        if (c.k <= 0.0) continue;
        const int d = dm.safeDof(c.node, c.dof - 1);
        if (d < 0) continue;
        F(d) += c.k * c.value;
    }
    for (std::size_t k = 0; k < ca.size(); ++k) {
        const Element3D* e = nullptr;
        for (const auto& q : m.elements) if (q.id == ca[k].elem) { e = &q; break; }
        const int A = ca[k].anchorNode;
        const int B = (e->n1 == A) ? e->n2 : e->n1;
        const Vec3 ev = (m.nodes.at(B) - m.nodes.at(A)).normalized();
        const int sA = dm.dofStart[dm.index.at(A)], sB = dm.dofStart[dm.index.at(B)];
        for (int a = 0; a < 3; ++a) {          // 张力对：锚点拉向另端
            F(sA + a) += T[k] * ev[a];
            F(sB + a) -= T[k] * ev[a];
        }
    }
    SparseMat3D K = K0;
    std::vector<int> cd;
    std::vector<double> cv;
    for (const auto& c : mc.constraints) {
        if (c.k > 0.0) continue;
        const int d = dm.safeDof(c.node, c.dof - 1);
        if (d < 0) continue;
        cd.push_back(d);
        cv.push_back(c.value);
    }
    applyDirichlet(K, F, cd, cv);
    const Eigen::VectorXd u = solveSparse3D(K, F);
    return 0.5 * u.dot(K0 * u);
}

// 悬臂梁 + 锚点竖向弹性支承 kt + 竖索
Model3D makeSpringAnchoredCantilever(double Lb, double Hc, double Eb, double Ab,
                                     double Ib, double Ec, double Ac, double kt,
                                     double P) {
    Model3D m;
    m.nodes[1] = Vec3(0.0, 0.0, 0.0);       // 梁根（固结）
    m.nodes[2] = Vec3(Lb, 0.0, 0.0);        // 梁端 = 索下锚点
    m.nodes[3] = Vec3(Lb, 0.0, Hc);         // 索上锚点（竖向弹性支承 = 塔顶柔性）
    Element3D g; g.id = 1; g.type = "BEAM";
    g.E = Eb; g.A = Ab; g.Iy = Ib; g.Iz = Ib; g.J = 2.0 * Ib; g.G = 1.4e10;
    g.n1 = 1; g.n2 = 2; m.elements.push_back(g);
    Element3D c; c.id = 10; c.type = "CABLE";
    c.E = Ec; c.A = Ac; c.w = 0.0;
    c.n1 = 2; c.n2 = 3; m.elements.push_back(c);
    for (int d = 1; d <= 6; ++d) m.constraints.push_back({1, d, 0.0, 0.0});
    for (int d = 1; d <= 6; ++d)
        if (d != 3) m.constraints.push_back({3, d, 0.0, 0.0});
    m.constraints.push_back({3, 3, 0.0, kt});       // 竖向弹性支承
    m.loads.push_back({2, 3, -P});
    return m;
}

// 悬臂梁 + 真实悬臂桥塔 + 斜索（几何更接近实桥，用于最优性检验）
Model3D makeTowerCableModel(double Lb, double Ht, double Eb, double Ab, double Ib,
                            double Et, double At, double It, double Ec, double Ac,
                            double P) {
    Model3D m;
    m.nodes[1] = Vec3(0.0, 0.0, 0.0);       // 梁根
    m.nodes[2] = Vec3(Lb, 0.0, 0.0);        // 梁端（索下锚点）
    m.nodes[3] = Vec3(0.0, 0.0, Ht);        // 塔顶（索上锚点）
    m.nodes[4] = Vec3(0.0, 0.0, 0.0);       // 塔底
    Element3D g; g.id = 1; g.type = "BEAM";
    g.E = Eb; g.A = Ab; g.Iy = Ib; g.Iz = Ib; g.J = 2.0 * Ib; g.G = 1.4e10;
    g.n1 = 1; g.n2 = 2; m.elements.push_back(g);
    Element3D t; t.id = 2; t.type = "BEAM";
    t.E = Et; t.A = At; t.Iy = It; t.Iz = It; t.J = 2.0 * It; t.G = 1.4e10;
    t.n1 = 4; t.n2 = 3; m.elements.push_back(t);
    Element3D c; c.id = 10; c.type = "CABLE";
    c.E = Ec; c.A = Ac; c.w = 0.0;
    c.n1 = 2; c.n2 = 3; m.elements.push_back(c);
    for (int d = 1; d <= 6; ++d) {
        m.constraints.push_back({1, d, 0.0, 0.0});
        m.constraints.push_back({4, d, 0.0, 0.0});
    }
    m.loads.push_back({2, 3, -P});
    return m;
}
}  // namespace

void testMinEnergyCableForce() {
    std::printf("\n[最小弯曲能量法：成桥索力 vs 闭式解]\n");
    const double Eb = 3.45e10, Ab = 6.0, Ib = 6.0;
    const double Ec = 1.95e11, Ac = 6.0e-3;
    const double Lb = 30.0, Hc = 40.0, P = 2.4e6, kt = 1.5e7;

    const Model3D m = makeSpringAnchoredCantilever(Lb, Hc, Eb, Ab, Ib, Ec, Ac, kt, P);
    const double kb = 3.0 * Eb * Ib / (Lb * Lb * Lb);
    const double EA = Ec * Ac;

    // (a) 索不可伸长（经典法）
    const std::vector<double> Tr =
        cableTensionsMinBendingEnergy(m, {{10, 2}}, CableForceOptions3D{});
    const double Texact = P * kt / (kb + kt);
    check("最小弯曲能量：T = P·kt/(kb+kt)", Tr[0], Texact, 1e-9);

    // (b) 计入索自身伸长：T = (P/kb)/(1/kb + 1/kt + L/EA)
    CableForceOptions3D fo;
    fo.rigidCables = false;
    const std::vector<double> Ts = cableTensionsMinBendingEnergy(m, {{10, 2}}, fo);
    const double TexactS = (P / kb) / (1.0 / kb + 1.0 / kt + Hc / EA);
    check("最小弯曲能量（计索伸长）：T = (P/kb)/Σ柔度", Ts[0], TexactS, 1e-9);
    check("计索伸长后索力更小（索变软）", Ts[0] < Tr[0] ? 1.0 : 0.0, 1.0, 0.0);

    // (c) 对照：刚性支承连续梁法把锚点竖向位移压成 0 ⇒ T = P（塔当无限刚）
    const std::vector<double> Trs = cableTensionsRigidSupport(m, {{10, 2}});
    check("对照：刚性支承法把塔当无限刚 ⇒ T = P", Trs[0], P, 1e-9);

    // (d) 不依赖推导的检验：应变能是 T 的二次函数，三点抛物线的极小点 = T*
    const double h = 0.2 * Tr[0];
    const double U0 = bareStructureEnergy(m, {{10, 2}}, {Tr[0] - h});
    const double U1 = bareStructureEnergy(m, {{10, 2}}, {Tr[0]});
    const double U2 = bareStructureEnergy(m, {{10, 2}}, {Tr[0] + h});
    const double vertex = Tr[0] + h * (U0 - U2) / (2.0 * (U0 - 2.0 * U1 + U2));
    check("应变能抛物线极小点 = 内核索力", vertex, Tr[0], 1e-8);
    check("应变能在 T* 处取极小（左）", U1 < U0 ? 1.0 : 0.0, 1.0, 0.0);
    check("应变能在 T* 处取极小（右）", U1 < U2 ? 1.0 : 0.0, 1.0, 0.0);
    std::printf("  T=%.6g kN（刚性支承法 %.6g kN），应变能 U*=%.6g J\n",
                Tr[0] / 1e3, Trs[0] / 1e3, U1);
}

void testMinEnergyOptimality() {
    std::printf("\n[最小弯曲能量法：真实桥塔模型的最优性检验]\n");
    const double Eb = 3.45e10, Ab = 6.0, Ib = 6.0;
    const double Et = 3.45e10, At = 8.0, It = 20.0;
    const double Ec = 1.95e11, Ac = 6.0e-3;
    const double Lb = 30.0, Ht = 40.0, P = 2.4e6;

    const Model3D m = makeTowerCableModel(Lb, Ht, Eb, Ab, Ib, Et, At, It, Ec, Ac, P);
    const std::vector<double> T =
        cableTensionsMinBendingEnergy(m, {{10, 2}}, CableForceOptions3D{});
    check("桥塔模型：索力为正", T[0] > 0.0 ? 1.0 : 0.0, 1.0, 0.0);

    const double h = 0.1 * T[0];
    const double U0 = bareStructureEnergy(m, {{10, 2}}, {T[0] - h});
    const double U1 = bareStructureEnergy(m, {{10, 2}}, {T[0]});
    const double U2 = bareStructureEnergy(m, {{10, 2}}, {T[0] + h});
    const double vertex = T[0] + h * (U0 - U2) / (2.0 * (U0 - 2.0 * U1 + U2));
    check("桥塔模型：抛物线极小点 = 内核索力", vertex, T[0], 1e-7);
    check("桥塔模型：T* 处应变能最低（左）", U1 < U0 ? 1.0 : 0.0, 1.0, 0.0);
    check("桥塔模型：T* 处应变能最低（右）", U1 < U2 ? 1.0 : 0.0, 1.0, 0.0);

    // 与刚性支承法对比：后者把梁端竖向位移压成 0 ⇒ 索力偏大、应变能更高
    const std::vector<double> Trs = cableTensionsRigidSupport(m, {{10, 2}});
    const double Urs = bareStructureEnergy(m, {{10, 2}}, Trs);
    check("桥塔模型：最小弯曲能量法的应变能更低",
          U1 < Urs ? 1.0 : 0.0, 1.0, 0.0);
    std::printf("  T=%.6g kN，刚性支承法 %.6g kN；U=%.6g vs %.6g J（低 %.1f%%）\n",
                T[0] / 1e3, Trs[0] / 1e3, U1, Urs, 100.0 * (1.0 - U1 / Urs));
}

// ---------------------------------------------------------------
// 11. 成桥态闭环：单索悬臂梁（有完整闭式解）
//     梁根固结、梁端竖向恒载 P、竖索到上方固定点，目标成桥索力 T*。
//       · 下料索长：L0 = Hc/(1 + T*/EA)（竖索无垂度，闭式）
//       · 梁端平衡：T* + kb·z_m - P = 0，kb = 3EI/L³
//         ⇒ 预抬高 z_m = (P - T*)/kb   （索力偏大 → 制造时把梁端放低）
//     收敛后成桥位置必须回到设计线形：弦长 = Hc、索力 = T*。
// ---------------------------------------------------------------
void testCompletionStateSingleCable() {
    std::printf("\n[成桥态闭环：单索悬臂梁 vs 闭式解]\n");
    const double Eb = 3.45e10, Ab = 6.0, Ib = 6.0;
    const double Ec = 1.95e11, Ac = 5.0e-3;
    const double Lb = 30.0, Hc = 40.0;
    const double P = 2.4e6, Tt = 2.5e6;

    Model3D m;
    m.nodes[1] = Vec3(0.0, 0.0, 0.0);
    m.nodes[2] = Vec3(Lb, 0.0, 0.0);
    m.nodes[3] = Vec3(Lb, 0.0, Hc);
    {
        Element3D g; g.id = 1; g.type = "BEAM";
        g.E = Eb; g.A = Ab; g.Iy = Ib; g.Iz = Ib; g.J = 12.0; g.G = 1.4e10;
        g.n1 = 1; g.n2 = 2; m.elements.push_back(g);
        Element3D c; c.id = 10; c.type = "CABLE";
        c.E = Ec; c.A = Ac; c.w = 0.0;
        c.n1 = 2; c.n2 = 3; m.elements.push_back(c);
    }
    for (int d = 1; d <= 6; ++d) {
        m.constraints.push_back({1, d, 0.0, 0.0});
        m.constraints.push_back({3, d, 0.0, 0.0});
    }
    m.loads.push_back({2, 3, -P});

    CompletionStateOptions3D co;
    co.maxIter = 20;
    co.tolClosure = 1e-10;
    co.nl.loadSteps = 2;
    co.nl.maxIter = 40;
    co.nl.tolForce = 1e-11;
    const CompletionStateResult3D cs = solveCompletionState3D(m, {{10, 2, Tt}}, co);

    check("成桥态：收敛（几何闭合）", cs.converged ? 1.0 : 0.0, 1.0, 0.0);

    const DofMap3D dm = buildDofMap3D(m);
    const int dz = dm.dof(2, 2);                 // 梁端竖向自由度
    const double kb = 3.0 * Eb * Ib / (Lb * Lb * Lb);
    const double zm = (P - Tt) / kb;             // 闭式预抬高

    check("成桥态：成桥索力 = 目标索力", cs.tension[0], Tt, 1e-8);
    check("成桥态：成桥弦长 = 设计弦长（几何闭合）", cs.chord[0], Hc, 1e-9);
    check("成桥态：下料索长 = Hc/(1+T*/EA)", cs.L0[0], Hc / (1.0 + Tt / (Ec * Ac)), 1e-12);
    check("成桥态：预抬高 vs 闭式解 (P-T*)/kb", cs.camber[dz], zm, 1e-6);
    // 位移与预抬高严格反号：制造线形 + 位移 = 设计线形
    check("成桥态：预抬高 + 位移 = 0", cs.camber[dz] + cs.u[dz], 0.0, 1e-10);
    check("成桥态：下料索长 < 设计弦长（已张拉）",
          cs.L0[0] < cs.Ltarget[0] ? 1.0 : 0.0, 1.0, 0.0);
    std::printf("  %d 轮几何迭代；L0=%.5f m，弦长=%.5f m，"
                "梁端预抬高=%.4f mm（闭式 %.4f mm）\n",
                cs.iterations, cs.L0[0], cs.chord[0],
                1.0e3 * cs.camber[dz], 1.0e3 * zm);
}

// ---------------------------------------------------------------
// 12. 成桥态闭环：三索两跨连续梁（索力自动 + 预抬高）
//     索力由刚性支承连续梁法自动给定，再解制造线形。独立检验两条：
//       · 几何闭合（成桥位置 = 设计线形，弦长回到设计值）
//       · 整体平衡：梁竖向无其他支承，故 ΣT = 2P 必须在成桥态仍成立
// ---------------------------------------------------------------
void testCompletionStateThreeCable() {
    std::printf("\n[成桥态闭环：三索两跨连续梁（自动定索力）]\n");
    const double L = 30.0, H = 40.0, P = 1.0e6;
    Model3D m = makeThreeCableBeam(L, H, 3.45e10, 6.0, 4.0, 1.95e11, 5.0e-3, P);

    CompletionStateOptions3D co;
    co.maxIter = 20;
    co.tolClosure = 1e-10;
    co.nl.loadSteps = 2;
    co.nl.maxIter = 40;
    co.nl.tolForce = 1e-11;
    // 这个模型的竖向支承**全部由索提供**（梁在两个端节点之外没有竖向支座），
    // 去掉索后就是机构，柔度矩阵不存在 ⇒ 最小弯曲能量法在这里不适用（内核会
    // 明确报错）。纯索承体系只能用刚性支承法：把索当作支承求反力。
    co.cableForce = CompletionStateOptions3D::CableForceMethod::RigidSupport;
    // tension = 0 → 由所选方法自动定
    const CompletionStateResult3D cs =
        solveCompletionState3D(m, {{10, 1, 0.0}, {11, 3, 0.0}, {12, 5, 0.0}}, co);

    check("三索成桥态：收敛", cs.converged ? 1.0 : 0.0, 1.0, 0.0);
    check("三索成桥态：索力 = 刚性支承法目标值",
          cs.tension[1], 11.0 * P / 8.0, 1e-7);
    check("三索成桥态：整体平衡 ΣT = 2P",
          cs.tension[0] + cs.tension[1] + cs.tension[2], 2.0 * P, 1e-7);
    for (int k = 0; k < 3; ++k)
        check("三索成桥态：弦长回到设计值（索 " + std::to_string(k + 1) + "）",
              cs.chord[k], cs.Ltarget[k], 1e-9);
    std::printf("  %d 轮；T=(%.4g, %.4g, %.4g) kN，闭合误差=%.2e m\n",
                cs.iterations, cs.tension[0] / 1e3, cs.tension[1] / 1e3,
                cs.tension[2] / 1e3, cs.maxClosureErr);
}

// ---------------------------------------------------------------
// 13. 索影响矩阵：解析式 J = M·D 必须等于"逐根扰动 + 完整重算"的黄金标准。
//     这条是用以确保"提速不损失正确性"的硬约束：P3 提速把建立 J 的代价从
//     nc 次非线性求解降为 1 次分解 + nc 次回代，二者必须给出同一个 J。
//     三索模型索间耦合最强（中索一动，两根边索都跟着变），是理想试金石。
// ---------------------------------------------------------------
void testCableInfluenceMatrix() {
    std::printf("\n[索影响矩阵：解析 J = M·D vs 逐根扰动重算]\n");
    const double L = 30.0, H = 40.0, P = 1.0e6;
    Model3D m = makeThreeCableBeam(L, H, 3.45e10, 6.0, 4.0, 1.95e11, 5.0e-3, P);
    const std::vector<int> ids = {10, 11, 12};
    const std::vector<double> Ttar = {5.0 * P / 16.0, 11.0 * P / 8.0, 5.0 * P / 16.0};
    for (std::size_t k = 0; k < 3; ++k) {
        for (auto& e : m.elements) {
            if (e.id != ids[k]) continue;
            const Vec3 d3 = m.nodes.at(e.n2) - m.nodes.at(e.n1);
            e.L0 = cableUnstrainedLengthForTension(d3.norm(), Ttar[k], e.E * e.A, e.w,
                                                   std::sqrt(d3.x() * d3.x() + d3.y() * d3.y()));
        }
    }

    NonlinearOptions3D nl;
    nl.loadSteps = 2; nl.maxIter = 40; nl.tolForce = 1e-11;
    NLTangent3D tan;
    const NonlinearResult3D r0 = solveModel3DNonlinear(m, nl, &tan);
    std::vector<double> T0(3, 0.0);
    for (int k = 0; k < 3; ++k) {
        std::size_t i = 0;
        while (r0.elemIds[i] != ids[k]) ++i;
        T0[k] = r0.axial[i];
    }

    const DofMap3D dm = buildDofMap3D(m);
    const int nd = dm.nDofs;
    std::vector<char> isC(nd, 0), isT(nd, 0);
    for (const auto& c : m.constraints) {
        if (c.k > 0.0) continue;
        const int d = dm.safeDof(c.node, c.dof - 1);
        if (d >= 0) isC[d] = 1;
    }
    for (std::size_t i = 0; i < dm.nodeIds.size(); ++i)
        for (int a = 0; a < std::min(dm.dofCount[i], 3); ++a) isT[dm.dofStart[i] + a] = 1;
    for (int d = 0; d < nd; ++d) if (isC[d]) isT[d] = 0;

    const CableSensitivity3D s = cableSensitivity3D(m, dm, ids, r0.u, T0, isT, tan);
    const Eigen::MatrixXd J = s.M * s.D.asDiagonal();

    // 黄金标准：逐根扰动 L0_j，完整重算，取 (T_i(L0_j+δ) - T_i)/δ
    const double relp = 1e-4;
    double maxRel = 0.0;
    for (int j = 0; j < 3; ++j) {
        Model3D mj = m;
        double dL = 0.0;
        for (auto& e : mj.elements)
            if (e.id == ids[j]) { dL = -relp * e.L0; e.L0 += dL; break; }
        const NonlinearResult3D rj = solveModel3DNonlinear(mj, nl, nullptr);
        for (int i = 0; i < 3; ++i) {
            std::size_t q = 0;
            while (rj.elemIds[q] != ids[i]) ++q;
            const double Jnum = (rj.axial[q] - T0[i]) / dL;
            const double den = std::max(std::abs(Jnum), std::abs(J(i, j)));
            maxRel = std::max(maxRel, std::abs(Jnum - J(i, j)) / std::max(den, 1e-12));
        }
    }
    // 一阶影响矩阵：扰动量 1e-4 下的二阶残差应在 1e-3 以内
    check("影响矩阵：解析 J = M·D vs 扰动重算（最大相对差）", maxRel, 0.0, 2e-3);
    // 对角元必须是 dT/dL0 的量级且为负（索做短 → 索力增大）
    check("影响矩阵：对角元为负（L0 缩短 → 索力增大）",
          (J(0, 0) < 0.0 && J(1, 1) < 0.0 && J(2, 2) < 0.0) ? 1.0 : 0.0, 1.0, 0.0);
    // 非对角元非零 = 索间耦合确实存在（否则退化成对角割线，收敛会变慢）
    check("影响矩阵：非对角元非零（索间耦合）",
          std::abs(J(0, 1)) > 1e-8 * std::abs(J(1, 1)) ? 1.0 : 0.0, 1.0, 0.0);
    std::printf("  J 对角=(%.4g, %.4g, %.4g) N/m；最大相对差=%.2e\n",
                J(0, 0), J(1, 1), J(2, 2), maxRel);
}

// ---------------------------------------------------------------
// 11. 切线刚度活载影响线（活载梁内力包络的底层）
//
// 几何非线性结构的活载影响线必须在成桥态切线刚度上线性化。本测试用
// **简支梁（纯梁、无索）**——此时无非线性，切线刚度必须退化为线性弹性
// 刚度，于是：
//   1. 切线影响线 == 线性 scanLane3D 影响线（验证扫描/提取实现正确）；
//   2. 跨中弯矩影响线命中手算 x(L-x)/L（节点 x=0,5,10 → 0, 2.5, 0）；
//   3. 两端支座节点的 z 自由度被约束，单位荷载直接由支座承担 → 竖标为 0
//      （验证"约束自由度跳过"逻辑，否则对角置 1 会把单位荷载回代成位移 1）。
// ---------------------------------------------------------------
void testCableLiveInfluence() {
    std::printf("\n[活载影响线：切线刚度 vs 线性装配 + 手算]\n");
    Model3D m;
    m.nodes[1] = Vec3(0.0, 0.0, 0.0);
    m.nodes[2] = Vec3(5.0, 0.0, 0.0);
    m.nodes[3] = Vec3(10.0, 0.0, 0.0);
    for (int i = 1; i <= 2; ++i) {
        Element3D g; g.id = i; g.type = "BEAM";
        g.E = 2.0e11; g.A = 0.01; g.Iy = 8.333e-6; g.Iz = 8.333e-6;
        g.J = 2.0 * 8.333e-6; g.G = 7.7e10;
        g.n1 = i; g.n2 = i + 1; m.elements.push_back(g);
    }
    // 简支：左端铰支、右端滚支；面外（θz）与扭转（θx）约束保持平面内弯曲
    m.constraints.push_back({1, 1, 0.0, 0.0});
    m.constraints.push_back({1, 2, 0.0, 0.0});
    m.constraints.push_back({1, 3, 0.0, 0.0});
    m.constraints.push_back({3, 2, 0.0, 0.0});
    m.constraints.push_back({3, 3, 0.0, 0.0});
    for (int n = 1; n <= 3; ++n) {
        m.constraints.push_back({n, 4, 0.0, 0.0});
        m.constraints.push_back({n, 6, 0.0, 0.0});
    }
    Model3D::Lane3D lane;
    lane.nodes = {1, 2, 3}; lane.dof = 3; lane.q = 0.0; lane.p = 1.0;
    m.lanes.push_back(lane);

    NonlinearOptions3D nl; nl.loadSteps = 1; nl.maxIter = 5; nl.tolForce = 1e-12;
    NLTangent3D tan;
    const NonlinearResult3D r = solveModel3DNonlinear(m, nl, &tan);
    check("活载影响线：非线性求解收敛", r.converged ? 1.0 : 0.0, 1.0, 0.0);

    const DofMap3D dm = buildDofMap3D(m);
    std::vector<char> isC(dm.nDofs, 0);
    for (const auto& c : m.constraints) {
        if (c.k > 0.0) continue;
        const int d = dm.safeDof(c.node, c.dof - 1);
        if (d >= 0) isC[d] = 1;
    }
    const Factorization3D fac(tan.K, SolverType::SimplicialLDLT, false);

    auto ext = [](const BeamEndForces& f, const Element3D&) { return f.My; };
    const std::vector<double> etaTan =
        tangentBeamResponseInfluence(m, fac, dm, isC, 1, 2, ext, lane.nodes, lane.dof);
    const std::vector<double> etaLin =
        compute3DBeamMomentInfluence(m, 1, "MY", 2, lane);

    // 手算：简支梁跨中弯矩影响线 η(x)=x(L-x)/L，节点 x=0,5,10 → 0, 2.5, 0
    const double expect[3] = {0.0, 2.5, 0.0};
    for (int k = 0; k < 3; ++k) {
        const std::string tag = "节点 " + std::to_string(k + 1);
        check("切线影响线命中手算（" + tag + "）", std::abs(etaTan[k]), expect[k], 1e-6);
        check("切线影响线 == 线性影响线（" + tag + "）", etaTan[k], etaLin[k], 1e-9);
    }
}

// ---------------------------------------------------------------
// 10. 解析切线 vs 差分切线（黄金基线）
//
// 解析式（P3 提速）必须与"逐自由度中心差分"逐元素一致，否则 Newton 的
// 二次收敛就没了——而且这种错误不会体现在任何静力结果里，只体现在迭代
// 次数上，极难察觉。因此把它钉成断言，三种单元各比一次：
//   · BEAM(12)   —— 材料项 + 几何项（含平分三元组的自旋 ω）
//   · BEAM7(14)  —— 14 维材料项（翘曲—扭转耦合不能靠嵌入代替）
//   · CABLE(6)   —— 含垂度，N = N(Ln, Lh) 的两个偏导
// 比较状态取**有限变形**（弯曲 + 扭转 + 轴向），此时几何刚度非零。
// ---------------------------------------------------------------
namespace {

// 解析 vs 差分：返回最大相对差，同时回填两侧最大绝对量级
double tangentGap(const CRElemData& ed, const Eigen::Matrix<double, 14, 1>& ue,
                  int n, double* scaleOut = nullptr) {
    Eigen::Matrix<double, 14, 1> fe;
    Eigen::Matrix<double, 14, 14> Ka, Kf;
    crElementInternal(ed, ue, fe, true, &Ka, nullptr, nullptr, false);
    crElementInternal(ed, ue, fe, true, &Kf, nullptr, nullptr, true);   // 差分
    double md = 0.0, sc = 0.0;
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j) {
            md = std::max(md, std::abs(Ka(i, j) - Kf(i, j)));
            sc = std::max(sc, std::abs(Kf(i, j)));
        }
    if (scaleOut) *scaleOut = sc;
    return md / std::max(sc, 1e-30);
}

}  // namespace

void testAnalyticTangentVsFD() {
    std::printf("\n[解析切线 vs 差分切线（黄金基线）]\n");
    const double E = 2.1e11, A = 0.02, Iy = 3e-4, Iz = 2e-4, J = 5e-4, G = 8.1e10;
    const Vec3 p1(0.0, 0.0, 0.0), p2(3.0, 4.0, 5.0);

    // 有限变形的位移场（弯曲 5e-2 rad、扭转 2e-3 rad、轴向 1.2e-2 m）
    Eigen::Matrix<double, 14, 1> u = Eigen::Matrix<double, 14, 1>::Zero();
    u[0] = 1.2e-2; u[1] = 3.0e-3; u[2] = -2.0e-3;
    u[3] = 2.0e-3; u[4] = 5.0e-2; u[5] = -3.0e-2;
    u[6] = -8.0e-3; u[7] = 5.0e-3; u[8] = 4.0e-3;
    u[9] = -3.0e-3; u[10] = 5.5e-2; u[11] = 2.5e-2;

    // (a) 参考态：切线必须等于线性刚度，解析式与差分都必须命中
    {
        Model3D m = oneBeam(p1, p2, E, A, Iy, Iz, J, G);
        const DofMap3D dm = buildDofMap3D(m);
        const CRElemData ed = crMakeElemData(m, m.elements[0], dm);
        Eigen::Matrix<double, 14, 1> z = Eigen::Matrix<double, 14, 1>::Zero();
        check("解析切线：参考态 vs 差分", tangentGap(ed, z, 12), 0.0, 1e-8);
    }

    // (b) BEAM(12) 有限变形
    {
        Model3D m = oneBeam(p1, p2, E, A, Iy, Iz, J, G);
        const DofMap3D dm = buildDofMap3D(m);
        const CRElemData ed = crMakeElemData(m, m.elements[0], dm);
        double sc = 0.0;
        const double gap = tangentGap(ed, u, 12, &sc);
        check("解析切线：BEAM(12) 大变形 vs 差分", gap, 0.0, 1e-8);
    }

    // (c) BEAM7(14) 有限变形（含翘曲自由度）
    {
        Model3D m = oneBeam(p1, p2, E, A, Iy, Iz, J, G);
        m.elements[0].type = "BEAM7";
        m.elements[0].Iw = 1.0e-8;
        const DofMap3D dm = buildDofMap3D(m);
        const CRElemData ed = crMakeElemData(m, m.elements[0], dm);
        Eigen::Matrix<double, 14, 1> u7 = Eigen::Matrix<double, 14, 1>::Zero();
        for (int i = 0; i < 6; ++i) { u7[i] = u[i]; u7[7 + i] = u[6 + i]; }
        u7[6] = 1.0e-3;
        u7[13] = -1.5e-3;
        check("解析切线：BEAM7(14) 大变形 vs 差分", tangentGap(ed, u7, 14), 0.0, 1e-8);
    }

    // (d) 含垂度的索（N = N(Ln, Lh)，切线含 k2 = ∂N/∂Lh）
    {
        Model3D m;
        m.nodes[1] = Vec3(0.0, 0.0, 0.0);
        m.nodes[2] = Vec3(100.0, 0.0, 40.0);
        Element3D e;
        e.id = 1; e.type = "CABLE"; e.E = 1.95e11; e.A = 6.0e-3; e.w = 50.0;
        e.L0 = 105.0; e.n1 = 1; e.n2 = 2;
        m.elements.push_back(e);
        const DofMap3D dm = buildDofMap3D(m);
        const CRElemData ed = crMakeElemData(m, m.elements[0], dm);
        Eigen::Matrix<double, 14, 1> uc = Eigen::Matrix<double, 14, 1>::Zero();
        uc[0] = 1e-2; uc[1] = -2e-2; uc[2] = 1e-2;
        uc[3] = -1e-3; uc[4] = 2e-3; uc[5] = 1e-3;
        check("解析切线：垂度索 vs 差分", tangentGap(ed, uc, 6), 0.0, 1e-8);
    }
}

// ---------------------------------------------------------------
// 11. 解析切线的提速效果（自检：解析路径不得慢于差分路径）
//     这里是粗粒度计时，只用于防止"优化变慢"的回归；
//     正式对标见 bench/nl_bench。
// ---------------------------------------------------------------
void testAnalyticTangentSpeed() {
    std::printf("\n[解析切线 vs 差分切线（单元级耗时）]\n");
    const double E = 2.1e11, A = 0.02, Iy = 3e-4, Iz = 2e-4, J = 5e-4, G = 8.1e10;
    Model3D m = oneBeam(Vec3(0, 0, 0), Vec3(3, 4, 5), E, A, Iy, Iz, J, G);
    const DofMap3D dm = buildDofMap3D(m);
    const CRElemData ed = crMakeElemData(m, m.elements[0], dm);
    Eigen::Matrix<double, 14, 1> ue = Eigen::Matrix<double, 14, 1>::Zero();
    ue[0] = 1.2e-2; ue[4] = 5.0e-2; ue[10] = 5.5e-2;

    const int N = 20000;
    double sink = 0.0;
    auto timeIt = [&](bool byFD) {
        Eigen::Matrix<double, 14, 1> fe;
        Eigen::Matrix<double, 14, 14> Ke;
        const clock_t t0 = std::clock();
        for (int k = 0; k < N; ++k) {
            crElementInternal(ed, ue, fe, true, &Ke, nullptr, nullptr, byFD);
            sink += Ke(0, 0);
        }
        return static_cast<double>(std::clock() - t0) / CLOCKS_PER_SEC / N * 1e6;
    };
    const double tA = timeIt(false);
    const double tF = timeIt(true);
    if (sink == 1.2345) std::printf("");
    std::printf("  解析 %.2f µs / 差分 %.2f µs → %.1fx\n", tA, tF, tF / tA);
    // 门限放宽（CI 机器噪声大），只要求解析路径不慢于差分的一半
    check("解析切线：单元级耗时 ≤ 差分的一半", tA / tF, 0.0, 0.5);
}

// 两阶段：先是悬臂梁受端部力，再激活一根竖向索并命中目标索力。
// 位移是各阶段的全量平衡，不是线性内核那种可相加的增量。
void testNonlinearStageCable() {
    std::printf("\n[非线性施工阶段：悬臂 + 索力命中]\n");
    const double E = 3.0e10, A = 0.5, Iy = 1.0e-3, Iz = 1.0e-3, J = 1.0e-3, G = 1.2e10;
    const double L = 10.0, P = -5000.0;
    Model3D m;
    m.nodes[1] = Vec3(0, 0, 0);
    m.nodes[2] = Vec3(L, 0, 0);
    m.nodes[3] = Vec3(L, 0, 8);
    Element3D beam;
    beam.id = 1; beam.type = "BEAM";
    beam.E = E; beam.A = A; beam.Iy = Iy; beam.Iz = Iz; beam.J = J; beam.G = G;
    beam.n1 = 1; beam.n2 = 2;
    Element3D cable;
    cable.id = 2; cable.type = "CABLE";
    cable.E = 1.95e11; cable.A = 2.0e-4; cable.n1 = 2; cable.n2 = 3;
    m.elements = {beam, cable};
    for (int d = 1; d <= 6; ++d) m.constraints.push_back({1, d, 0.0, 0.0});
    for (int d = 1; d <= 6; ++d) m.constraints.push_back({3, d, 0.0, 0.0});

    Model3D::Stage3D s1;
    s1.id = 1;
    s1.activate = {1};
    s1.loads = {{2, 3, P}};
    Model3D::Stage3D s2;
    s2.id = 2;
    s2.activate = {2};
    s2.tensions = {{2, 20000.0}};
    m.stages = {s1, s2};

    NonlinearOptions3D nl;
    nl.loadSteps = 4;
    nl.maxIter = 25;
    const auto rs = solveModel3DStagesNonlinear(m, nl);
    check("两个阶段都收敛", (rs.size() == 2 && rs[0].converged && rs[1].converged) ? 0.0 : 1.0,
          0.0, 0.0);

    const int dz = rs[0].dm.safeDof(2, 2);
    const double uz1 = rs[0].u[dz];
    const double uzEuler = P * L * L * L / (3.0 * E * Iy);
    check("阶段 1 端部挠度 / 欧拉解", uz1 / uzEuler, 1.0, 0.02);

    const int dz2 = rs[1].dm.safeDof(2, 2);
    const double uz2 = rs[1].u[dz2];
    const double T = rs[1].cableForce.at(2);
    check("阶段 2 索力命中目标", T / 20000.0, 1.0, 0.01);
    check("索把梁端往上拉", (uz2 > uz1) ? 0.0 : 1.0, 0.0, 0.0);
    std::printf("  uz1=%.4f m  uz2=%.4f m  T=%.1f kN\n", uz1, uz2, T / 1e3);
}

void testNonlinearStagePrestress() {
    std::printf("\n[非线性施工阶段：预应力等效荷载]\n");
    const double E = 2.0e11, A = 0.01, I = 0.01, Pe = 1.0e6;
    NonlinearOptions3D nl;
    nl.loadSteps = 2;
    nl.maxIter = 20;

    Model3D axial;
    axial.nodes[1] = Vec3(0, 0, 0);
    axial.nodes[2] = Vec3(10, 0, 0);
    Element3D b;
    b.id = 1; b.type = "BEAM"; b.E = E; b.A = A;
    b.Iy = b.Iz = I; b.J = 1e-4; b.G = 8.0e10; b.n1 = 1; b.n2 = 2;
    axial.elements.push_back(b);
    axial.constraints.push_back({1, 1, 0.0, 0.0});
    axial.constraints.push_back({1, 2, 0.0, 0.0});
    axial.constraints.push_back({1, 3, 0.0, 0.0});
    axial.constraints.push_back({1, 4, 0.0, 0.0});
    axial.constraints.push_back({1, 6, 0.0, 0.0});
    axial.constraints.push_back({2, 2, 0.0, 0.0});
    axial.constraints.push_back({2, 3, 0.0, 0.0});
    axial.constraints.push_back({2, 4, 0.0, 0.0});
    axial.constraints.push_back({2, 6, 0.0, 0.0});
    Model3D::Stage3D s1; s1.id = 1; s1.activate = {1};
    Model3D::Prestress3D ps; ps.id = 1; ps.elems = {1}; ps.P = Pe; ps.e = -0.5; ps.loss = 1.0;
    s1.prestresses.push_back(ps);
    axial.stages = {s1};
    {
        Model3D rel = axial;
        rel.elements[0].releases = {10};
        bool threwStatic = false, threwStage = false;
        try { (void)solveModel3DNonlinear(rel, nl); }
        catch (const std::exception&) { threwStatic = true; }
        try { (void)solveModel3DStagesNonlinear(rel, nl); }
        catch (const std::exception&) { threwStage = true; }
        check("三维非线性静力拒绝梁端释放",
              threwStatic ? 1.0 : 0.0, 1.0, 0.0);
        check("三维非线性阶段拒绝梁端释放",
              threwStage ? 1.0 : 0.0, 1.0, 0.0);
    }
    const auto ra = solveModel3DStagesNonlinear(axial, nl);
    const double ux = ra[0].u[ra[0].dm.safeDof(2, 0)];
    check("直线束轴压位移 = −Pe·L/(EA)", ux, -Pe * 10.0 / (E * A), 1e-6);

    Model3D curved;
    curved.nodes[1] = Vec3(0, 0, 0);
    curved.nodes[2] = Vec3(5, 0, 0);
    curved.nodes[3] = Vec3(10, 0, 0);
    b.id = 1; b.n1 = 1; b.n2 = 2; curved.elements.push_back(b);
    b.id = 2; b.n1 = 2; b.n2 = 3; curved.elements.push_back(b);
    curved.constraints.push_back({1, 1, 0.0, 0.0});
    curved.constraints.push_back({1, 2, 0.0, 0.0});
    curved.constraints.push_back({1, 3, 0.0, 0.0});
    curved.constraints.push_back({1, 4, 0.0, 0.0});
    curved.constraints.push_back({1, 6, 0.0, 0.0});
    curved.constraints.push_back({3, 2, 0.0, 0.0});
    curved.constraints.push_back({3, 3, 0.0, 0.0});
    curved.constraints.push_back({3, 4, 0.0, 0.0});
    curved.constraints.push_back({3, 6, 0.0, 0.0});
    curved.constraints.push_back({2, 2, 0.0, 0.0});
    curved.constraints.push_back({2, 4, 0.0, 0.0});
    curved.constraints.push_back({2, 6, 0.0, 0.0});
    const double sag = -0.3, L = 10.0;
    Model3D::Stage3D c1; c1.id = 1; c1.activate = {1, 2};
    Model3D::Prestress3D pc; pc.id = 1; pc.elems = {1, 2};
    pc.P = Pe; pc.e = 0.0; pc.s = sag; pc.loss = 1.0;
    c1.prestresses.push_back(pc);
    Model3D::Stage3D c2; c2.id = 2;   // 不再写这束，等效荷载仍须留在平衡里
    curved.stages = {c1, c2};
    const auto rc = solveModel3DStagesNonlinear(curved, nl);
    const double want = -Pe * sag * L * L / (12.0 * E * I);
    const double uz1 = rc[0].u[rc[0].dm.safeDof(2, 2)];
    const double uz2 = rc[1].u[rc[1].dm.safeDof(2, 2)];
    check("曲线束跨中上拱 = −Pe·s·L²/(12EI)", uz1, want, 1e-5);
    check("下一阶段仍保留预加力", uz2, want, 1e-5);
    std::printf("  uz1=%.6f mm  uz2=%.6f mm  闭式=%.6f mm\n",
                uz1 * 1e3, uz2 * 1e3, want * 1e3);

    // 三维非线性阶段 STAGEEVOL=1：全量平衡保留当前总 Pe，不重复加初值。
    Model3D aged = axial;
    PrestressLossInput eli;
    eli.sigmaCon = 1395e6; eli.Ep = 1.95e11; eli.Ec = 3.45e10; eli.fpk = 1860e6;
    eli.tendonLength = 30.0; eli.psi = 0.0; eli.zeta = 0.3;
    eli.sigmaPc6 = 8e6; eli.rho = 0.005; eli.rhoPs = 1.0;
    eli.c2d = 1; eli.finalEffective = 1; eli.stageEvolve = 1;
    eli.eps0 = 0.529e-3; eli.phi0 = 2.0; eli.cRh = 55.0; eli.cH = 100.0;
    eli.cT0 = 7.0; eli.cTs = 3.0; eli.cT = 100.0;
    aged.prestressLosses[1] = eli;
    Model3D::Prestress3D aps;
    aps.id = 1; aps.elems = {1}; aps.P = Pe; aps.e = 0.0; aps.loss = 1.0; aps.lossRef = 1;
    Model3D::Stage3D a1, a2;
    a1.id = 1; a1.activate = {1}; a1.time = 7.0; a1.prestresses = {aps};
    a2.id = 2; a2.time = 100.0;
    aged.stages = {a1, a2};
    resolvePrestressLosses3D(aged);
    const auto rev = solveModel3DStagesNonlinear(aged, nl);
    const double r100 = 0.9448365205744942;
    check("三维非线性 STAGEEVOL 两阶段均收敛",
          rev.size() == 2 && rev[0].converged && rev[1].converged ? 1.0 : 0.0,
          1.0, 0.0);
    if (rev.size() == 2) {
        const double u1 = rev[0].u[rev[0].dm.safeDof(2, 0)];
        const double u2 = rev[1].u[rev[1].dm.safeDof(2, 0)];
        check("三维非线性 STAGEEVOL 阶段1 位移为 t0 即时值",
              u1, -Pe * 10.0 / (E * A), 1e-6);
        check("三维非线性 STAGEEVOL 阶段2 位移按 t=100 演化",
              u2, -Pe * r100 * 10.0 / (E * A), 1e-5);
        check("三维非线性 STAGEEVOL 阶段2 状态历史 Pe/σl6",
              rev[1].prestressStates.size() == 1
                  ? rev[1].prestressStates[0].Pe : -1.0,
              Pe * r100, 1e-9);
    }
    Model3D agedBad = aged;
    Model3D::Stage3D b1 = a1;
    b1.prestresses.clear(); b1.time = 100.0;
    Model3D::Stage3D b2 = a1;
    b2.id = 2; b2.time = 7.0;
    Model3D::Stage3D b3 = a2;
    b3.id = 3; b3.time = 50.0;
    agedBad.stages = {b1, b2, b3};
    bool badTimeThrew = false;
    try { (void)solveModel3DStagesNonlinear(agedBad, nl); }
    catch (const std::exception&) { badTimeThrew = true; }
    check("三维非线性 STAGEEVOL TIME 全局倒退报错", badTimeThrew ? 1.0 : 0.0, 1.0, 0.0);

    // 非线性正装的全量平衡也支持固定有效系数阶段束放张/重新激活：
    // psKeep 中保留原 +Pe，放张追加 -Pe、重新激活再追加 +Pe。
    Model3D nlLife = axial;
    Model3D::Prestress3D psLife = ps;
    psLife.id = 0;                 // 程序化构造默认束号，验证按阶段顺序规范化
    psLife.e = 0.0;
    psLife.loss = 1.0;
    Model3D::Stage3D l1; l1.id = 1; l1.activate = {1}; l1.prestresses = {psLife};
    Model3D::Stage3D l2; l2.id = 2; l2.prestressRelease = {{1, 1}};
    Model3D::Stage3D l3; l3.id = 3; l3.prestressReactivate = {{1, 1}};
    nlLife.stages = {l1, l2, l3};
    const auto rl = solveModel3DStagesNonlinear(nlLife, nl);
    check("三维非线性正装生命周期三阶段均收敛",
          rl.size() == 3 && rl[0].converged && rl[1].converged && rl[2].converged
              ? 1.0 : 0.0, 1.0, 0.0);
    if (rl.size() == 3) {
        const double u1 = rl[0].u[rl[0].dm.safeDof(2, 0)];
        const double u2 = rl[1].u[rl[1].dm.safeDof(2, 0)];
        const double u3 = rl[2].u[rl[2].dm.safeDof(2, 0)];
        const double wantU = -Pe * 10.0 / (E * A);
        check("三维非线性生命周期首阶段轴压位移", u1, wantU, 1e-6);
        check("三维非线性生命周期放张后位移归零", u2, 0.0, 1e-6);
        check("三维非线性生命周期重新激活恢复位移", u3, u1, 1e-6);
    }

    // 曲线筋同样在非线性全量平衡中放张/重新激活，上拱恢复。
    Model3D curvedLife = curved;
    Model3D::Stage3D cl2; cl2.id = 2; cl2.prestressRelease = {{1, 1}};
    Model3D::Stage3D cl3; cl3.id = 3; cl3.prestressReactivate = {{1, 1}};
    curvedLife.stages = {c1, cl2, cl3};
    const auto rcl = solveModel3DStagesNonlinear(curvedLife, nl);
    check("三维非线性曲线束生命周期三阶段收敛",
          rcl.size() == 3 && rcl[2].converged ? 1.0 : 0.0, 1.0, 0.0);
    if (rcl.size() == 3) {
        const int uz = rcl[0].dm.safeDof(2, 2);
        const double uz1 = rcl[0].u[uz];
        const double uz2 = rcl[1].u[uz];
        const double uz3 = rcl[2].u[uz];
        check("三维非线性曲线束放张后上拱归零", std::abs(uz2), 0.0, 1e-5);
        check("三维非线性曲线束重新激活恢复上拱", uz3, uz1, 1e-5);
    }

    // 逐节点 PROFILE 在非线性全量平衡中同样可放张/重新激活。
    {
        Model3D profLife = curved;
        Model3D::Prestress3D ppl;
        ppl.id = 1; ppl.elems = {1, 2}; ppl.P = Pe; ppl.loss = 1.0;
        ppl.profile = {0.0, -0.3, 0.0};
        Model3D::Stage3D pl1;
        pl1.id = 1; pl1.activate = {1, 2}; pl1.prestresses = {ppl};
        Model3D::Stage3D pl2; pl2.id = 2; pl2.prestressRelease = {{1, 1}};
        Model3D::Stage3D pl3; pl3.id = 3; pl3.prestressReactivate = {{1, 1}};
        profLife.stages = {pl1, pl2, pl3};
        const auto rpl = solveModel3DStagesNonlinear(profLife, nl);
        check("三维非线性 PROFILE 生命周期三阶段均收敛",
              rpl.size() == 3 && rpl[0].converged && rpl[1].converged
                  && rpl[2].converged ? 1.0 : 0.0, 1.0, 0.0);
        if (rpl.size() == 3) {
            const int uz = rpl[0].dm.safeDof(2, 2);
            const double u1 = rpl[0].u[uz];
            const double u2 = rpl[1].u[uz];
            const double u3 = rpl[2].u[uz];
            check("三维非线性 PROFILE 放张后上拱归零",
                  std::abs(u2), 0.0, 1e-5);
            check("三维非线性 PROFILE 重新激活恢复上拱",
                  std::abs(u1) > 1e-7 && std::abs(u3 - u1) < 1e-5
                      ? 1.0 : 0.0, 1.0, 0.0);
        }
    }

    // 三维非线性 STAGEEVOL + PROFILE + 生命周期：放张时保留理论龄期状态，
    // 重新激活按 t=200 当前有效力恢复全量平衡。
    {
        Model3D ageProf = curved;
        PrestressLossInput eli2;
        eli2.sigmaCon = 1395e6; eli2.Ep = 1.95e11; eli2.Ec = 3.45e10;
        eli2.fpk = 1860e6; eli2.tendonLength = 30.0; eli2.psi = 0.0;
        eli2.zeta = 0.3; eli2.sigmaPc6 = 8e6; eli2.rho = 0.005;
        eli2.rhoPs = 1.0; eli2.c2d = 1; eli2.finalEffective = 1;
        eli2.stageEvolve = 1; eli2.eps0 = 0.529e-3; eli2.phi0 = 2.0;
        eli2.cRh = 55.0; eli2.cH = 100.0; eli2.cT0 = 7.0;
        eli2.cTs = 3.0; eli2.cT = 100.0;
        ageProf.prestressLosses[1] = eli2;
        Model3D::Prestress3D psp;
        psp.id = 1; psp.elems = {1, 2}; psp.P = Pe; psp.loss = 1.0;
        psp.lossRef = 1; psp.profile = {0.0, -0.3, 0.0};
        Model3D::Stage3D as1, as2, as3;
        as1.id = 1; as1.activate = {1, 2}; as1.time = 7.0;
        as1.prestresses = {psp};
        as2.id = 2; as2.time = 100.0; as2.prestressRelease = {{1, 1}};
        as3.id = 3; as3.time = 200.0; as3.prestressReactivate = {{1, 1}};
        ageProf.stages = {as1, as2, as3};
        resolvePrestressLosses3D(ageProf);
        const auto ragp = solveModel3DStagesNonlinear(ageProf, nl);
        const double ratio200 = computePrestressLossesAtAge(
            eli2, 7.0, 200.0).sigmaPe / eli2.sigmaCon;
        Model3D finalRef = curved;
        Model3D::Prestress3D pfinal;
        pfinal.id = 1; pfinal.elems = {1, 2}; pfinal.P = Pe * ratio200;
        pfinal.loss = 1.0; pfinal.profile = {0.0, -0.3, 0.0};
        Model3D::Stage3D f1;
        f1.id = 1; f1.activate = {1, 2}; f1.prestresses = {pfinal};
        finalRef.stages = {f1};
        const auto rfinal = solveModel3DStagesNonlinear(finalRef, nl);
        double dFinal = 0.0;
        if (ragp.size() == 3 && !rfinal.empty()) {
            const int uz = ragp[2].dm.safeDof(2, 2);
            dFinal = std::abs(ragp[2].u[uz] - rfinal[0].u[uz]);
        }
        check("三维非线性 STAGEEVOL+PROFILE 生命周期三阶段均收敛",
              ragp.size() == 3 && ragp[0].converged && ragp[1].converged
                  && ragp[2].converged ? 1.0 : 0.0, 1.0, 0.0);
        check("三维非线性 STAGEEVOL+PROFILE 放张后上拱归零",
              ragp.size() == 3
                  && std::abs(ragp[1].u[ragp[1].dm.safeDof(2, 2)]) < 1e-5
                  ? 1.0 : 0.0, 1.0, 0.0);
        check("三维非线性 STAGEEVOL+PROFILE 重新激活按 t=200 恢复",
              ragp.size() == 3 && !rfinal.empty() && dFinal < 1e-5
                  && ragp[2].prestressStates.size() == 1
                  && ragp[2].prestressStates[0].active
                  && ragp[2].prestressStates[0].tensionStage == 1
                  && std::abs(ragp[2].prestressStates[0].t0 - 7.0) < 1e-12
                  && std::abs(ragp[2].prestressStates[0].t - 200.0) < 1e-12
                  ? 1.0 : 0.0, 1.0, 0.0);
    }

    // 非线性全量平衡的逐节点 PROFILE：与手工节点荷载、旧 E= 路径对拍。
    auto cantilever = []() {
        Model3D m;
        m.nodes[1] = Vec3(0.0, 0.0, 0.0);
        m.nodes[2] = Vec3(10.0, 0.0, 0.0);
        Element3D b;
        b.id = 1; b.type = "BEAM"; b.E = 2.0e11; b.A = 0.01;
        b.Iy = b.Iz = 0.01; b.J = 1e-4; b.G = 8.0e10; b.n1 = 1; b.n2 = 2;
        m.elements.push_back(b);
        for (int d = 1; d <= 6; ++d) m.constraints.push_back({1, d, 0.0, 0.0});
        return m;
    };
    const double e0 = 0.2, e1 = -0.3;
    const Vec3 p0(0.0, 0.0, e0), p1(10.0, 0.0, e1);
    const Vec3 dv = p1 - p0;
    const Vec3 u = dv / dv.norm();
    const Vec3 f = u * Pe;
    const Vec3 r0(0.0, 0.0, e0), r1(0.0, 0.0, e1);
    const Vec3 m0 = r0.cross(f), m1 = r1.cross(-f);
    Model3D profM = cantilever();
    Model3D::Stage3D sp;
    sp.id = 1; sp.activate = {1};
    Model3D::Prestress3D psp;
    psp.elems = {1}; psp.P = Pe; psp.loss = 1.0; psp.profile = {e0, e1};
    sp.prestresses.push_back(psp);
    profM.stages = {sp};
    Model3D manM = cantilever();
    Model3D::Stage3D sm;
    sm.id = 1; sm.activate = {1};
    sm.loads = {
        {1, 1, f.x()}, {1, 2, f.y()}, {1, 3, f.z()},
        {1, 4, m0.x()}, {1, 5, m0.y()}, {1, 6, m0.z()},
        {2, 1, -f.x()}, {2, 2, -f.y()}, {2, 3, -f.z()},
        {2, 4, m1.x()}, {2, 5, m1.y()}, {2, 6, m1.z()},
    };
    manM.stages = {sm};
    const auto rprof = solveModel3DStagesNonlinear(profM, nl);
    const auto rman = solveModel3DStagesNonlinear(manM, nl);
    double dprof = 0.0;
    for (std::size_t k = 0; k < rprof[0].u.size() && k < rman[0].u.size(); ++k)
        dprof = std::max(dprof, std::abs(rprof[0].u[k] - rman[0].u[k]));
    check("三维非线性 PROFILE 位移与手工节点荷载一致",
          rprof[0].converged && rman[0].converged ? dprof : 99.0, 0.0, 1e-9);

    Model3D legM = cantilever();
    Model3D::Stage3D sl;
    sl.id = 1; sl.activate = {1};
    Model3D::Prestress3D psl;
    psl.elems = {1}; psl.P = Pe; psl.e = -0.5; psl.loss = 1.0;
    sl.prestresses.push_back(psl);
    legM.stages = {sl};
    Model3D cpM = cantilever();
    Model3D::Stage3D sc;
    sc.id = 1; sc.activate = {1};
    Model3D::Prestress3D psc;
    psc.elems = {1}; psc.P = Pe; psc.loss = 1.0;
    psc.profile = {-0.5, -0.5};
    sc.prestresses.push_back(psc);
    cpM.stages = {sc};
    const auto rleg = solveModel3DStagesNonlinear(legM, nl);
    const auto rcp = solveModel3DStagesNonlinear(cpM, nl);
    double dconst = 0.0;
    for (std::size_t k = 0; k < rleg[0].u.size() && k < rcp[0].u.size(); ++k)
        dconst = std::max(dconst, std::abs(rleg[0].u[k] - rcp[0].u[k]));
    check("三维非线性常量 PROFILE 与旧 E= 位移一致",
          rleg[0].converged && rcp[0].converged ? dconst : 99.0, 0.0, 1e-11);

    // 非线性全量平衡的多单元非共线 PROFILE：与逐段手算节点荷载一致。
    auto bent = []() {
        Model3D m;
        m.nodes[1] = Vec3(0.0, 0.0, 0.0);
        m.nodes[2] = Vec3(4.0, 0.4, 0.3);
        m.nodes[3] = Vec3(10.0, 1.0, 0.8);
        Element3D b1, b2;
        b1.id = 1; b1.type = "BEAM"; b1.E = 2.0e11; b1.A = 0.01;
        b1.Iy = b1.Iz = 0.01; b1.J = 1e-4; b1.G = 8.0e10;
        b1.n1 = 1; b1.n2 = 2;
        b2 = b1; b2.id = 2; b2.n1 = 3; b2.n2 = 2;
        m.elements = {b1, b2};
        for (int d = 1; d <= 6; ++d) m.constraints.push_back({1, d, 0.0, 0.0});
        return m;
    };
    const std::vector<double> ep{0.15, -0.25, 0.05};
    const std::array<int, 3> chain{1, 2, 3};
    Model3D bp = bent();
    Model3D::Stage3D sbp;
    sbp.id = 1; sbp.activate = {1, 2};
    Model3D::Prestress3D psp2;
    psp2.elems = {1, 2}; psp2.P = Pe; psp2.loss = 1.0; psp2.profile = ep;
    sbp.prestresses.push_back(psp2);
    bp.stages = {sbp};
    std::map<int, std::array<double, 6>> acc;
    auto addBent = [&](int nd, const Vec3& fv, const Vec3& mv) {
        auto& a = acc[nd];
        a[0] += fv.x(); a[1] += fv.y(); a[2] += fv.z();
        a[3] += mv.x(); a[4] += mv.y(); a[5] += mv.z();
    };
    for (std::size_t k = 0; k < 2; ++k) {
        const Vec3 p = bp.nodes.at(chain[k]) + Vec3(0, 0, ep[k]);
        const Vec3 q = bp.nodes.at(chain[k + 1]) + Vec3(0, 0, ep[k + 1]);
        const Vec3 d = q - p;
        const Vec3 fv = d / d.norm() * Pe;
        const Vec3 r0(0, 0, ep[k]), r1(0, 0, ep[k + 1]);
        addBent(chain[k], fv, r0.cross(fv));
        addBent(chain[k + 1], -fv, r1.cross(-fv));
    }
    Model3D bm = bent();
    Model3D::Stage3D sbm;
    sbm.id = 1; sbm.activate = {1, 2};
    for (const auto& [nd, vals] : acc)
        for (int d = 0; d < 6; ++d)
            if (std::abs(vals[static_cast<std::size_t>(d)]) > 1e-18)
                sbm.loads.push_back({nd, d + 1, vals[static_cast<std::size_t>(d)]});
    bm.stages = {sbm};
    const auto rbp = solveModel3DStagesNonlinear(bp, nl);
    const auto rbm = solveModel3DStagesNonlinear(bm, nl);
    double dbent = 0.0;
    for (std::size_t k = 0; k < rbp[0].u.size() && k < rbm[0].u.size(); ++k)
        dbent = std::max(dbent, std::abs(rbp[0].u[k] - rbm[0].u[k]));
    check("三维非线性非共线多单元 PROFILE 与手工节点荷载一致",
          rbp[0].converged && rbm[0].converged ? dbent : 99.0, 0.0, 1e-8);

    auto nlThrow = [&](Model3D bad, const std::string& name) {
        bool threw = false;
        try { (void)solveModel3DStagesNonlinear(bad, nl); }
        catch (const std::exception&) { threw = true; }
        check(name, threw ? 1.0 : 0.0, 1.0, 0.0);
    };
    {
        Model3D bad = nlLife; bad.stages[1].prestressRelease = {{2, 1}};
        nlThrow(bad, "三维非线性生命周期·未来/同阶段引用报错");
    }
    {
        Model3D bad = nlLife; bad.stages[1].prestressRelease = {{1, 2}};
        nlThrow(bad, "三维非线性生命周期·不存在束号报错");
    }
    {
        Model3D bad = nlLife;
        Model3D::Stage3D extra; extra.id = 4; extra.prestressRelease = {{1, 1}};
        bad.stages = {l1, l2, extra};   // 连续两次放张（中间无重新激活）
        nlThrow(bad, "三维非线性生命周期·重复放张报错");
    }
    {
        Model3D bad = nlLife;
        Model3D::Stage3D on; on.id = 3; on.prestressReactivate = {{1, 1}};
        bad.stages = {l1, on};
        nlThrow(bad, "三维非线性生命周期·未放张激活报错");
    }
    {
        Model3D bad = nlLife;
        bad.stages[1].deactivate = {1};
        nlThrow(bad, "三维非线性生命周期·放张时束单元未激活报错");
    }
    {
        Model3D agedLife = aged;
        Model3D::Stage3D ar2;
        ar2.id = 2; ar2.time = 100.0; ar2.prestressRelease = {{1, 1}};
        Model3D::Stage3D ar3;
        ar3.id = 3; ar3.time = 200.0; ar3.prestressReactivate = {{1, 1}};
        agedLife.stages = {a1, ar2, ar3};
        resolvePrestressLosses3D(agedLife);
        const auto rag = solveModel3DStagesNonlinear(agedLife, nl);
        const double rr200 = computePrestressLossesAtAge(eli, 7.0, 200.0).sigmaPe
                           / eli.sigmaCon;
        check("三维非线性 STAGEEVOL+生命周期三阶段均收敛",
              rag.size() == 3 && rag[0].converged && rag[1].converged
                  && rag[2].converged ? 1.0 : 0.0, 1.0, 0.0);
        if (rag.size() == 3) {
            const double u1 = rag[0].u[rag[0].dm.safeDof(2, 0)];
            const double u2 = rag[1].u[rag[1].dm.safeDof(2, 0)];
            const double u3 = rag[2].u[rag[2].dm.safeDof(2, 0)];
            check("三维非线性 STAGEEVOL+生命周期放张后位移归零",
                  u2, 0.0, 1e-6);
            check("三维非线性 STAGEEVOL+生命周期放张保留理论 Pe 且 inactive",
                  rag[1].prestressStates.size() == 1
                      && !rag[1].prestressStates[0].active
                      && std::abs(rag[1].prestressStates[0].Pe - Pe * r100)
                             <= 1e-9 * Pe ? 1.0 : 0.0, 1.0, 0.0);
            check("三维非线性 STAGEEVOL+生命周期重新激活按 t=200 恢复",
                  u3, -Pe * rr200 * 10.0 / (E * A), 1e-5);
            check("三维非线性 STAGEEVOL+生命周期重新激活保持 t0",
                  rag[2].prestressStates.size() == 1
                      && rag[2].prestressStates[0].active
                      && rag[2].prestressStates[0].tensionStage == 1
                      && std::abs(rag[2].prestressStates[0].t0 - 7.0) < 1e-12
                      && std::abs(rag[2].prestressStates[0].t - 200.0) < 1e-12
                      ? 1.0 : 0.0, 1.0, 0.0);
            check("三维非线性 STAGEEVOL+生命周期首阶段仍为 t0 即时值",
                  u1, -Pe * 10.0 / (E * A), 1e-6);
        }
    }

    bool nlBackwardThrew = false;
    try { (void)solveModel3DStagesBackwardNonlinear(nlLife, nl); }
    catch (const std::exception&) { nlBackwardThrew = true; }
    check("三维非线性倒拆·放张/重新激活明确拒绝",
          nlBackwardThrew ? 1.0 : 0.0, 1.0, 0.0);
}

void testNonlinearTemperatureProfile() {
    std::printf("\n[CR 温度梯度：共转列式初始应变/曲率 + 阶段保持]\n");
    const double h = 2.0, bw = 8.0, tw = 0.4, tf = 0.25;
    const double E_c = 3.45e10, alpha = 1.0e-5, L = 10.0;
    const double A = bw * h - (bw - 2.0 * tw) * (h - 2.0 * tf);
    const double I = bw * h * h * h / 12.0
                   - (bw - 2.0 * tw) * std::pow(h - 2.0 * tf, 3) / 12.0;
    const int nref = 20000;
    double nInt = 0.0, mInt = 0.0;
    const double dz = 0.30 / nref;
    for (int i = 0; i < nref; ++i) {
        const double z = (i + 0.5) * dz;
        const double T = z <= 0.10 ? 14.0 + (5.5 - 14.0) * z / 0.10
                                   : 5.5 * (0.30 - z) / 0.20;
        const double w = (z <= tf || z >= h - tf) ? bw : 2.0 * tw;
        nInt += w * T * dz;
        mInt += w * T * (h / 2.0 - z) * dz;
    }
    const double N_th = E_c * alpha * nInt;
    const double M_th = E_c * alpha * mInt;

    Model3D m;
    m.nodes[1] = Vec3(0, 0, 0);
    m.nodes[2] = Vec3(L, 0, 0);
    Element3D e;
    e.id = 1; e.type = "BEAM"; e.n1 = 1; e.n2 = 2; e.realId = 1;
    e.E = E_c; e.A = A; e.Iy = I; e.Iz = I; e.G = E_c / 2.6; e.J = 20.0;
    e.alpha = alpha; e.h = h;
    m.elements.push_back(e);
    m.tempSectionWidths[1] = {{0, bw}, {tf, bw}, {tf, 2 * tw},
                              {h - tf, 2 * tw}, {h - tf, bw}, {h, bw}};
    Model3D::TempProfile3D tp;
    tp.all = true; tp.T1 = 14.0; tp.T2 = 5.5;
    tp.A = 0.10; tp.B = 0.30; tp.H = h;
    m.tempProfiles = {tp};

    // 两端固结：共转链必须给出与线性链同号的约束轴力/弯矩。
    for (int d = 1; d <= 6; ++d) {
        m.constraints.push_back({1, d, 0.0, 0.0});
        m.constraints.push_back({2, d, 0.0, 0.0});
    }
    NonlinearOptions3D opt;
    opt.loadSteps = 1;
    const auto rf = solveModel3DNonlinear(m, opt);
    check("共转温度梯度收敛", rf.converged ? 1.0 : 0.0, 1.0, 0.0);
    const auto& qf = rf.localForces.front();
    check("共转固结热轴力 q0=+N_th（内部轴力 -N_th 受压）", qf[0], N_th, 2e-5);
    check("共转固结热弯矩 q4=+M_th", qf[4], M_th, 2e-5);

    // 悬臂阶段：第一阶段施加温度，第二阶段不再写温度也应保持既有变形；
    // 自由热变形不产生截面内力（端力≈0）。
    Model3D mc = m;
    mc.constraints.clear();
    for (int d = 1; d <= 6; ++d) mc.constraints.push_back({1, d, 0.0, 0.0});
    mc.tempProfiles.clear();
    Model3D::Stage3D s1, s2;
    s1.id = 1; s1.activate = {1}; s1.tempProfiles = {tp};
    s2.id = 2;
    mc.stages = {s1, s2};
    opt.loadSteps = 2;
    const auto rs = solveModel3DStagesNonlinear(mc, opt);
    check("共转温度阶段两阶段均收敛",
          rs.size() == 2 && rs[0].converged && rs[1].converged ? 1.0 : 0.0,
          1.0, 0.0);
    if (rs.size() == 2) {
        const int ux = rs[0].dm.safeDof(2, 0);
        const int uz = rs[0].dm.safeDof(2, 2);
        const int ry = rs[0].dm.safeDof(2, 4);
        check("共转温度阶段：自由热伸长/曲率产生非零位移",
              std::abs(rs[0].u[ux]) + std::abs(rs[0].u[uz]) + std::abs(rs[0].u[ry]) > 1e-6
              ? 1.0 : 0.0, 1.0, 0.0);
        check("共转温度阶段：下一阶段保留温度变形",
              rs[1].u[ux], rs[0].u[ux], 1e-9);
        check("共转温度阶段：下一阶段保留曲率变形",
              rs[1].u[ry], rs[0].u[ry], 1e-9);
        const auto& be = rs[0].beamEnds.at(1);
        check("共转温度阶段：自由热变形端轴力≈0",
              std::abs(be.first.N) / std::max(1.0, N_th), 0.0, 1e-6);
        check("共转温度阶段：自由热变形端弯矩≈0",
              std::abs(be.first.My) / std::max(1.0, M_th), 0.0, 1e-6);
    }
}

void testNonlinearStageElementLoad() {
    std::printf("\n[非线性阶段分布荷载 + 单元卸荷]\n");
    Model3D m;
    m.nodes[1] = Vec3(0.0, 0.0, 0.0);
    m.nodes[2] = Vec3(10.0, 0.0, 0.0);
    Element3D e;
    e.id = 1; e.type = "BEAM"; e.n1 = 1; e.n2 = 2;
    e.E = 3.0e10; e.A = 0.25; e.Iy = 1.0; e.Iz = 1.0;
    e.J = 0.1; e.G = 1.25e10;
    m.elements.push_back(e);
    for (int d = 1; d <= 6; ++d) m.constraints.push_back({1, d, 0.0, 0.0});
    Model3D::Stage3D s;
    s.id = 1; s.activate = {1};
    s.elemLoads.push_back({1, 1, "GZ", -1000.0, -1000.0});
    m.stages = {s};

    const double q = -1000.0, L = 10.0, EI = 3.0e10 * 1.0;
    const double wExact = q * std::pow(L, 4) / (8.0 * EI);
    const auto lin = solveModel3DStages(m);
    const auto nl = solveModel3DStagesNonlinear(m);
    const double wLin = lin[0].U[lin[0].dm.safeDof(2, 2)];
    const double wNl = nl[0].u[nl[0].dm.safeDof(2, 2)];
    const auto rel = [](double got, double exact) {
        return std::abs(got - exact) / std::max(std::abs(exact), 1e-30);
    };
    check("共转阶段分布荷载：端挠度=qL⁴/(8EI)", rel(wNl, wExact), 0.0, 2e-4);
    check("共转阶段分布荷载：与线性阶段同口径", rel(wNl, wLin), 0.0, 2e-4);

    Model3D mu = m;
    Model3D::Stage3D s2;
    s2.id = 2; s2.unloadElems.push_back(1);
    mu.stages.push_back(s2);
    const auto nlu = solveModel3DStagesNonlinear(mu);
    check("共转阶段 ELEM= 卸荷：全量平衡挠度归零",
          std::abs(nlu[1].u[nlu[1].dm.safeDof(2, 2)]), 0.0, 1e-9);
    bool back = false;
    try { back = solveModel3DStagesBackwardNonlinear(m).size() == 1; }
    catch (const std::exception&) {}
    check("共转倒拆支持阶段分布荷载与 ELEM= 卸荷", back ? 1.0 : 0.0, 1.0, 0.0);
}

void testNonlinearStageGravity() {
    std::printf("\n[非线性阶段重力/自重]\n");
    const double g = 9.81, L = 10.0, EI = 3.0e10 * 1.0;
    const double wExact = -(2500.0 * 0.25 * g) * std::pow(L, 4) / (8.0 * EI);
    const auto rel = [](double got, double exact) {
        return std::abs(got - exact) / std::max(std::abs(exact), 1e-30);
    };

    Model3D m;
    m.nodes[1] = Vec3(0.0, 0.0, 0.0);
    m.nodes[2] = Vec3(L, 0.0, 0.0);
    Element3D e;
    e.id = 1; e.type = "BEAM"; e.n1 = 1; e.n2 = 2;
    e.E = 3.0e10; e.A = 0.25; e.Iy = 1.0; e.Iz = 1.0;
    e.J = 0.1; e.G = 1.25e10; e.dens = 2500.0;
    m.elements.push_back(e);
    for (int d = 1; d <= 6; ++d) m.constraints.push_back({1, d, 0.0, 0.0});
    Model3D::Stage3D s;
    s.id = 1; s.activate = {1};
    s.hasGravity = true; s.gravity = Vec3(0.0, 0.0, -g);
    m.stages = {s};
    const auto lin = solveModel3DStages(m);
    const auto nl = solveModel3DStagesNonlinear(m);
    check("共转阶段 *STAGE_GRAVITY：端挠度=wL⁴/(8EI)",
          rel(nl[0].u[nl[0].dm.safeDof(2, 2)], wExact), 0.0, 2e-4);
    check("共转阶段 *STAGE_GRAVITY：与线性阶段同口径",
          rel(nl[0].u[nl[0].dm.safeDof(2, 2)], lin[0].U[lin[0].dm.safeDof(2, 2)]),
          0.0, 2e-4);

    Model3D msw = m;
    msw.elements[0].dens = 0.0;   // 关掉自动密度自重，只留显式 RHO 自重
    Model3D::SelfWeight3D sw;
    sw.all = true; sw.rule = "RHO"; sw.value = 2500.0;
    msw.stages[0].selfWeights.push_back(sw);
    const auto nsw = solveModel3DStagesNonlinear(msw);
    check("共转阶段 *STAGE_SELF_WEIGHT RHO：与自动密度自重一致",
          rel(nsw[0].u[nsw[0].dm.safeDof(2, 2)], wExact), 0.0, 2e-4);
    bool back = false;
    try { back = solveModel3DStagesBackwardNonlinear(m).size() == 1; }
    catch (const std::exception&) {}
    check("共转倒拆支持阶段重力/自重", back ? 1.0 : 0.0, 1.0, 0.0);
}

void testNonlinearStageTemperature() {
    std::printf("\n[非线性阶段均匀/逐单元温度]\n");
    const double alpha = 1.0e-5, h = 2.0, L = 10.0;
    const double dT = 15.0;
    const double uExact = alpha * dT * L;
    const auto rel = [](double got, double exact) {
        return std::abs(got - exact) / std::max(std::abs(exact), 1e-30);
    };

    Model3D m;
    m.nodes[1] = Vec3(0.0, 0.0, 0.0);
    m.nodes[2] = Vec3(L, 0.0, 0.0);
    Element3D e;
    e.id = 1; e.type = "BEAM"; e.n1 = 1; e.n2 = 2;
    e.E = 3.0e10; e.A = 0.25; e.Iy = 1.0; e.Iz = 1.0;
    e.J = 0.1; e.G = 1.25e10; e.alpha = alpha; e.h = h;
    m.elements.push_back(e);
    for (int d = 1; d <= 6; ++d) m.constraints.push_back({1, d, 0.0, 0.0});
    Model3D::Stage3D s;
    s.id = 1; s.activate = {1};
    s.hasUniformTemp = true; s.uniformTemp = dT;
    m.stages = {s};
    const auto lin = solveModel3DStages(m);
    const auto nl = solveModel3DStagesNonlinear(m);
    const double uxLin = lin[0].U[lin[0].dm.safeDof(2, 0)];
    const double uxNl = nl[0].u[nl[0].dm.safeDof(2, 0)];
    check("共转阶段 *STAGE_TEMPERATURE：自由热伸长=αΔTL",
          rel(uxNl, uExact), 0.0, 2e-4);
    check("共转阶段 *STAGE_TEMPERATURE：与线性阶段同口径",
          rel(uxNl, uxLin), 0.0, 2e-4);
    check("共转阶段 *STAGE_TEMPERATURE：自由热变形端轴力≈0",
          std::abs(nl[0].beamEnds.at(1).first.N) / (3.0e10 * 0.25), 0.0, 1e-6);

    Model3D me = m;
    me.stages[0].hasUniformTemp = false;
    me.stages[0].elemTemps.push_back({1, "GRADIENT", 5.0});
    const auto le = solveModel3DStages(me);
    const auto ne = solveModel3DStagesNonlinear(me);
    check("共转阶段 GRADIENT 温度：与线性阶段端挠度同口径",
          rel(ne[0].u[ne[0].dm.safeDof(2, 2)], le[0].U[le[0].dm.safeDof(2, 2)]),
          0.0, 2e-4);
    check("共转阶段 GRADIENT 温度：自由热曲率端弯矩≈0",
          std::abs(ne[0].beamEnds.at(1).first.My) / (3.0e10 * 1.0), 0.0, 1e-6);
    bool back = false;
    try { (void)solveModel3DStagesBackwardNonlinear(m); }
    catch (const std::exception& err) {
        back = std::string(err.what()).find("阶段温度") != std::string::npos;
    }
    check("共转倒拆仍显式拒绝阶段温度（时变不可逆）", back ? 1.0 : 0.0, 1.0, 0.0);
}

void testNonlinearStageUnload() {
    std::printf("\n[非线性阶段卸荷]\n");
    Model3D m;
    m.nodes[1] = Vec3(0.0, 0.0, 0.0);
    m.nodes[2] = Vec3(5.0, 0.0, 0.0);
    m.nodes[3] = Vec3(10.0, 0.0, 0.0);
    for (int i = 1; i <= 2; ++i) {
        Element3D e;
        e.id = i; e.type = "BEAM"; e.n1 = i; e.n2 = i + 1;
        e.E = 3.0e10; e.A = 0.25; e.Iy = 1.0; e.Iz = 1.0;
        e.J = 0.1; e.G = 1.25e10;
        m.elements.push_back(e);
    }
    for (int d = 1; d <= 6; ++d) m.constraints.push_back({1, d, 0.0, 0.0});
    Model3D::Stage3D s1;
    s1.id = 1; s1.activate = {1, 2};
    s1.loads.push_back({3, 3, -1000.0});
    Model3D::Stage3D s2;
    s2.id = 2;
    s2.unloadNodeDofs.push_back({3, 3});
    m.stages = {s1, s2};
    NonlinearOptions3D opt;
    opt.loadSteps = 4;
    const auto rs = solveModel3DStagesNonlinear(m, opt);
    const int d0 = rs[0].dm.safeDof(3, 2);
    const int d1 = rs[1].dm.safeDof(3, 2);
    const double u0 = d0 >= 0 ? rs[0].u[d0] : 0.0;
    const double u1 = d1 >= 0 ? rs[1].u[d1] : 0.0;
    check("非线性阶段卸荷：阶段1有位移、阶段2卸载后收敛回零",
          rs.size() == 2 && rs[0].converged && rs[1].converged
          && std::abs(u0) > 1e-7 && std::abs(u1) < 1e-8 ? 1.0 : 0.0,
          1.0, 0.0);

    const auto rb = solveModel3DStagesBackwardNonlinear(m, opt);
    const int db0 = rb[0].dm.safeDof(3, 2);
    const int db1 = rb[1].dm.safeDof(3, 2);
    const double ub0 = db0 >= 0 ? rb[0].U[db0] : 1e9;
    const double ub1 = db1 >= 0 ? rb[1].U[db1] : 0.0;
    check("非线性倒拆消费阶段卸荷：成桥态回零、加载态恢复",
          rb.size() == 2 && rb[0].stage == 2 && rb[1].stage == 1
          && std::abs(ub0) < 1e-8 && std::abs(ub1 - u0) < 1e-8 ? 1.0 : 0.0,
          1.0, 0.0);
}

void testNonlinearStageBoundary() {
    std::printf("\n[非线性阶段支座增减]\n");
    Model3D m;
    m.nodes[1] = Vec3(0.0, 0.0, 0.0);
    m.nodes[2] = Vec3(5.0, 0.0, 0.0);
    m.nodes[3] = Vec3(10.0, 0.0, 0.0);
    for (int i = 1; i <= 2; ++i) {
        Element3D e;
        e.id = i; e.type = "BEAM"; e.n1 = i; e.n2 = i + 1;
        e.E = 3.0e10; e.A = 0.25; e.Iy = 1.0; e.Iz = 1.0;
        e.J = 0.1; e.G = 1.25e10;
        m.elements.push_back(e);
    }
    for (int d = 1; d <= 6; ++d) m.constraints.push_back({1, d, 0.0, 0.0});
    Model3D::Stage3D st;
    st.id = 1; st.activate = {1, 2};
    st.addedConstraints.push_back({2, 3, -0.001, 0.0});
    m.stages = {st};
    NonlinearOptions3D opt;
    opt.loadSteps = 4;
    const auto rs = solveModel3DStagesNonlinear(m, opt);
    const int d2 = rs[0].dm.safeDof(2, 2);
    const double uz = (d2 >= 0) ? rs[0].u[d2] : 0.0;
    check("非线性阶段新增支座：位移=VALUE 且收敛",
          rs[0].converged && std::abs(uz + 0.001) < 1e-8 ? 1.0 : 0.0,
          1.0, 0.0);

    Model3D mr = m;
    mr.stages.clear();
    mr.constraints.push_back({2, 3, 0.0, 0.0});
    Model3D::Stage3D sr;
    sr.id = 1; sr.activate = {1, 2};
    sr.removedConstraints.push_back({2, 3});
    sr.loads.push_back({3, 3, -1000.0});
    mr.stages = {sr};
    const auto rr = solveModel3DStagesNonlinear(mr, opt);
    const int dr = rr[0].dm.safeDof(2, 2);
    const double uzr = (dr >= 0) ? rr[0].u[dr] : 0.0;
    check("非线性阶段解除支座：节点2竖向释放且收敛",
          rr[0].converged && std::abs(uzr) > 1e-8 ? 1.0 : 0.0,
          1.0, 0.0);
}

void testNonlinearStageCombinedLoads() {
    std::printf("\n[非线性阶段温度+重力累计与顶层荷载拒绝]\n");
    const double L = 10.0, E = 3.0e10, A = 0.25, I = 1.0;
    const double alpha = 1.0e-5, h = 2.0, dT = 15.0;
    const double dens = 2500.0, g = 9.81;
    Model3D m;
    m.nodes[1] = Vec3(0.0, 0.0, 0.0);
    m.nodes[2] = Vec3(L, 0.0, 0.0);
    Element3D e;
    e.id = 1; e.type = "BEAM"; e.n1 = 1; e.n2 = 2;
    e.E = E; e.A = A; e.Iy = I; e.Iz = I;
    e.J = 0.1; e.G = 1.25e10; e.alpha = alpha; e.h = h; e.dens = dens;
    m.elements.push_back(e);
    for (int d = 1; d <= 6; ++d) m.constraints.push_back({1, d, 0.0, 0.0});
    Model3D::Stage3D s1, s2;
    s1.id = 1; s1.activate = {1};
    s1.hasUniformTemp = true; s1.uniformTemp = dT;
    s2.id = 2; s2.hasGravity = true; s2.gravity = Vec3(0.0, 0.0, -g);
    m.stages = {s1, s2};
    NonlinearOptions3D opt;
    opt.loadSteps = 4;
    const auto rs = solveModel3DStagesNonlinear(m, opt);
    const int ux = rs[1].dm.safeDof(2, 0);
    const int uz = rs[1].dm.safeDof(2, 2);
    const double exactUx = alpha * dT * L;
    const double q = dens * A * g;
    const double exactUz = -q * std::pow(L, 4) / (8.0 * E * I);
    const auto rel = [](double got, double want) {
        return std::abs(got - want) / std::max(std::abs(want), 1e-30);
    };
    check("非线性两阶段温度+重力均收敛",
          rs.size() == 2 && rs[0].converged && rs[1].converged ? 1.0 : 0.0,
          1.0, 0.0);
    check("阶段2保留阶段1均匀温度并叠加本阶段重力挠度",
          rel(rs[1].u[ux], exactUx), 0.0, 2e-4);
    check("阶段2重力挠度命中 qL^4/(8EI)",
          rel(rs[1].u[uz], exactUz), 0.0, 5e-4);

    Model3D bad;
    bad.nodes = m.nodes;
    bad.elements = m.elements;
    bad.constraints = m.constraints;
    Model3D::Stage3D s3;
    s3.id = 1; s3.activate = {1};
    bad.stages = {s3};
    bad.loads.push_back({2, 3, -1000.0});
    bool fwdRejected = false, backRejected = false;
    std::string fwdWhat, backWhat;
    try { (void)solveModel3DStagesNonlinear(bad, opt); }
    catch (const std::exception& ex) { fwdRejected = true; fwdWhat = ex.what(); }
    try { (void)solveModel3DStagesBackwardNonlinear(bad, opt); }
    catch (const std::exception& ex) { backRejected = true; backWhat = ex.what(); }
    check("非线性正/倒拆拒绝顶层 *CLOAD，不静默丢弃",
          fwdRejected && backRejected
          && fwdWhat.find("顶层 *CLOAD") != std::string::npos
          && backWhat.find("顶层 *CLOAD") != std::string::npos
          ? 1.0 : 0.0, 1.0, 0.0);
}

}  // namespace

int main() {
    setupConsoleUTF8();
    std::setvbuf(stdout, nullptr, _IONBF, 0);
    std::printf("========== 3D 几何非线性（共转列式）解析解断言测试 ==========\n");
    try {
        testCRTangentEqualsLinear();
        testCRRigidBody();
        testCRRigidTorsion();
        testCRBeamColumn();
        testCRCantileverCircle();
        testCRSmallLoadMatchesLinear();
        testCableUnstrainedLength();
        testCableSagVsExactCatenary();
        testCableLengthIteration();
        testRigidSupportCableTension();
        testMinEnergyCableForce();
        testMinEnergyOptimality();
        testCompletionStateSingleCable();
        testCompletionStateThreeCable();
        testAnalyticTangentVsFD();
        testAnalyticTangentSpeed();
        testCableInfluenceMatrix();
        testCableLiveInfluence();
        testNonlinearStageCable();
        testNonlinearStagePrestress();
        testNonlinearTemperatureProfile();
        testNonlinearStageElementLoad();
        testNonlinearStageGravity();
        testNonlinearStageTemperature();
        testNonlinearStageUnload();
        testNonlinearStageBoundary();
        testNonlinearStageCombinedLoads();
    } catch (const std::exception& e) {
        std::printf("\n[ERROR] 异常: %s\n", e.what());
        ++g_fail;
    }

    std::printf("\n====================================\n");
    std::printf("通过 %d 项，失败 %d 项\n", g_pass, g_fail);
    if (g_fail != 0) {
        std::printf("结果：FAIL —— 数值结果与解析解不符\n");
        return 1;
    }
    std::printf("结果：ALL PASS —— 数值结果与解析解一致\n");
    return 0;
}
