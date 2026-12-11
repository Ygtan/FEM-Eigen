// 3D 施工阶段**倒拆**（无应力状态法口径），独立入口。
//
// 为什么单独一个可执行文件：原有正装入口 example_3d_stage.exe 与
// example_3d_stage_nl.exe 的输入输出口径一律不动，倒拆只作为新增选项存在。
//
// 与正装的关键差别（看结果时会踩的坑）：
//   输出文件里 **第一个 STAGE 是成桥态**，之后按阶段号递减。
//   正装是 stages.back() 为成桥态，倒拆是 stages.front()，取错位置会拿到
//   初始态并且看起来"位移全是 0"。
//
// 用法::
//   example_3d_stage_backward <model.dat>          # 线性口径
//   example_3d_stage_backward <model.dat> --nl     # 非线性口径（索承体系用这个）
//   example_3d_stage_backward <model.dat> --nl --prec=17   # 提高结果文件精度
//
//   产出 <model.dat>.backward.txt（线性）
//        <model.dat>.backward_nl.txt（非线性）
//
// .dat 里阶段必须用 `L0=` 给下料长度；写 `TENSION=` 会直接报错（它要迭代 L0，
// 与倒拆方向相反）——先用正装求出 L0，再改写成 L0= 即可。
//
// `--prec=N` 默认不启用：不带它时输出与历史版本逐字节相同。倒拆没有 TENSION=
// 调索这一层，所以不需要 `--tol-tension`。
#include "fem_3d.hpp"
#include "fem_3d_nl.hpp"

#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>

using namespace fem;

int main(int argc, char** argv) {
    setupConsoleUTF8();
    std::string path;
    bool nonlinear = false;
    int prec = 0;                 // 0 = 不设置，保持内核默认流精度
    for (int i = 1; i < argc; ++i) {
        const std::string a = argv[i];
        if (a == "--nl") nonlinear = true;
        else if (a.rfind("--prec=", 0) == 0) {
            prec = std::atoi(a.c_str() + 7);
            if (prec < 0 || prec > 17) {
                std::cerr << "--prec 取值 0..17\n";
                return 2;
            }
        } else if (a.rfind("--", 0) == 0) {
            std::cerr << "未知选项 " << a << "\n";
            return 2;
        } else if (path.empty()) path = a;
        else {
            std::cerr << "多余参数 " << a << "\n";
            return 2;
        }
    }
    if (path.empty()) {
        std::cerr << "用法: example_3d_stage_backward <model.dat> [--nl] [--prec=N]\n";
        return 2;
    }
    try {
        const Model3D m = readModel3D(path);
        const auto stages = nonlinear ? solveModel3DStagesBackwardNonlinear(m)
                                      : solveModel3DStagesBackward(m);
        if (stages.empty()) {
            std::cerr << "没有阶段结果\n";
            return 1;
        }

        const std::string outPath = path + (nonlinear ? ".backward_nl.txt"
                                                      : ".backward.txt");
        std::ofstream out(outPath);
        if (!out) throw std::runtime_error("无法写出 " + outPath);
        out << "# 3D backward (" << (nonlinear ? "nonlinear" : "linear")
            << "); stages are in REVERSE order (first = completed bridge)\n";
        out << "# L0 held constant across stages (unstressed-state assumption)\n";
        if (prec > 0) out << "# output precision: " << prec << " significant digits\n";
        out << "NSTAGES " << stages.size() << "\n";
        if (prec > 0) out << std::setprecision(prec);
        for (const auto& s : stages) {
            out << "STAGE " << s.stage << " ndof=" << s.U.size() << "\n";
            out << "[U]\n";
            for (std::size_t i = 0; i < s.dm.nodeIds.size(); ++i) {
                const int node = s.dm.nodeIds[i];
                const int n = std::min(s.dm.dofCount[i], 3);
                for (int k = 0; k < n; ++k) {
                    const int d = s.dm.dofStart[i] + k;
                    if (d < 0 || d >= static_cast<int>(s.U.size())) continue;
                    out << node << " " << (k + 1) << " " << s.U[d] << "\n";
                }
            }
            out << "[CABLE]\n";
            for (const auto& c : s.cables)
                out << c.elem << " " << c.T << " " << c.L0 << "\n";
            out << "[ENDSTAGE]\n";
        }
        std::cout << "wrote " << outPath << " stages=" << stages.size()
                  << " (" << (nonlinear ? "nonlinear" : "linear")
                  << ", reverse order: first = completed bridge)\n";
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "错误: " << e.what() << "\n";
        return 1;
    }
}
