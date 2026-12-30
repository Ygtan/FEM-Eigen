// 非线性施工阶段的文件接口。
// 读入与线性阶段相同的 .dat，调用 solveModel3DStagesNonlinear。
// 每个阶段的位移是当前结构的全量平衡，不能按线性增量累加。
//
// 结果写出与 fem_eigen_c_solve_3d_nonlinear 共用 nlstage_output_3d.hpp，
// 保证 exe 与 C ABI 两条入口逐字节一致。
//
// 用法::
//   example_3d_stage_nl <model.dat>                     # 默认口径（与既有归档逐字节一致）
//   example_3d_stage_nl <model.dat> --prec=17           # 结果文件用 17 位有效数字
//   example_3d_stage_nl <model.dat> --tol-tension=1e-8  # 收紧 TENSION= 外层调索容差
//
// 两个开关都**默认关闭**：不带参数时的输出与历史版本逐字节相同，45 个归档的
// 严格哈希基线不受影响。开 `--prec` 是为了让反演/灵敏度迭代能读到 1e-9 m 级
// 位移（默认流精度只有 6 位有效数字，1e-2 m 量级的位移只能读到 1e-7 m）。
#include "fem_3d_nl.hpp"
#include "nlstage_output_3d.hpp"   // .nlstage.txt 唯一写出真源（与 C ABI 共用）

#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>

using namespace fem;

int main(int argc, char** argv) {
    setupConsoleUTF8();
    std::string path;
    int prec = 0;                 // 0 = 不设置，保持内核默认流精度
    double tolTension = -1.0;     // <0 = 不覆盖，保持 NonlinearOptions3D 默认
    for (int i = 1; i < argc; ++i) {
        const std::string a = argv[i];
        if (a.rfind("--prec=", 0) == 0) {
            prec = std::atoi(a.c_str() + 7);
            if (prec < 0 || prec > 17) {
                std::cerr << "--prec 取值 0..17\n";
                return 2;
            }
        } else if (a.rfind("--tol-tension=", 0) == 0) {
            tolTension = std::atof(a.c_str() + 14);
            if (!(tolTension > 0.0)) {
                std::cerr << "--tol-tension 必须为正\n";
                return 2;
            }
        } else if (a.rfind("--", 0) == 0) {
            std::cerr << "未知选项 " << a << "\n";
            return 2;
        } else if (path.empty()) {
            path = a;
        } else {
            std::cerr << "多余参数 " << a << "\n";
            return 2;
        }
    }
    if (path.empty()) {
        std::cerr << "用法: example_3d_stage_nl <model.dat>"
                     " [--prec=N] [--tol-tension=X]\n";
        return 2;
    }
    try {
        Model3D m = readModel3D(path);
        NonlinearOptions3D nl;
        nl.loadSteps = 4;
        nl.maxIter = 25;
        if (tolTension > 0.0) nl.tolTensionStage = tolTension;
        const auto stages = solveModel3DStagesNonlinear(m, nl);
        const std::string outPath = writeNLStageResult(path + ".nlstage.txt",
                                                       m, stages, prec);
        std::cout << "wrote " << outPath << " stages=" << stages.size() << "\n";
        return 0;
    } catch (const std::exception& e) {
        std::cerr << e.what() << "\n";
        return 1;
    }
}
