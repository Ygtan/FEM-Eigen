#include "fem_2d.hpp"
#include "prestress_loss_output_2d.hpp"

#include <algorithm>
#include <cctype>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>

using namespace fem;

static SolverType parseSolver(const std::string& name) {
    std::string s = name;
    for (char& c : s) c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
    if (s == "LDLT" || s == "SIMPLICIAL_LDLT") return SolverType::SimplicialLDLT;
    if (s == "LLT" || s == "SIMPLICIAL_LLT") return SolverType::SimplicialLLT;
    if (s == "LU" || s == "SPARSE_LU") return SolverType::SparseLU;
    if (s == "QR" || s == "SPARSE_QR") return SolverType::SparseQR;
    if (s == "CG" || s == "CONJUGATE_GRADIENT") return SolverType::ConjugateGradient;
    if (s == "BICGSTAB" || s == "BICG") return SolverType::BiCGSTAB;
    if (s == "AMGCL") return SolverType::AMGCL;
    if (s == "CHOLMOD") return SolverType::CHOLMOD;
    throw std::runtime_error("未知求解器: " + name);
}

static std::string baseName(const std::string& path) {
    std::string b = path;
    const std::size_t p = b.rfind(".dat");
    if (p != std::string::npos && p + 4 == b.size()) b = b.substr(0, p);
    return b;
}

static void writeStageResults(const std::string& path,
                              const Model2D& model,
                              const std::vector<StageResult>& stages) {
    std::ofstream out(path);
    if (!out) throw std::runtime_error("无法写入施工阶段结果: " + path);
    out << std::setprecision(12);
    out << "# 施工阶段正装分析结果\n";
    out << "# 模型: " << (model.title.empty() ? "未命名" : model.title) << "\n\n";

    for (const auto& sr : stages) {
        out << "STAGE " << sr.stage << "\n";
        out << "节点位移\n节点\tu\tv\ttheta\n";
        std::map<int, int> index;
        int n = 0;
        for (const auto& [id, c] : model.nodes) index[id] = n++;
        for (const auto& [id, c] : model.nodes) {
            const int d = 3 * index[id];
            out << id << '\t' << sr.U(d) << '\t' << sr.U(d + 1) << '\t' << sr.U(d + 2) << '\n';
        }

        out << "单元内力\n单元\t类型\tN1\tN2\tV1\tM1\tV2\tM2\n";
        for (const auto& f : sr.forces) {
            if (isRigid(f.type)) continue;
            out << f.id << '\t' << f.type << '\t' << f.N1 << '\t' << f.N2;
            if (f.type == "BEAM")
                out << '\t' << f.V1 << '\t' << f.M1 << '\t' << f.V2 << '\t' << f.M2;
            else
                out << "\t0\t0\t0\t0";
            out << '\n';
        }
        out << "\n";
    }
}

static void writeCamberResults(const std::string& path,
                               const std::vector<CamberResult>& cambers) {
    std::ofstream out(path);
    if (!out) throw std::runtime_error("无法写入预拱度结果: " + path);
    out << std::setprecision(12);
    out << "node\tdof\toriginal\tfinal_displacement\tcamber\tinstallation\n";
    for (const auto& c : cambers)
        out << c.node << '\t' << c.dof << '\t' << c.original << '\t'
            << c.finalDisplacement << '\t' << c.camber << '\t' << c.installation << '\n';
}

int main(int argc, char** argv) {
    setupConsoleUTF8();
    try {
        std::string path = "bridge_tied_arch_80m.dat";
        SolverType solver = SolverType::SimplicialLDLT;
        bool backward = false;
        bool iterate = false;
        bool camberIterate = false;
        bool feedback = false;
        bool stageLossDetail = false;
        bool stagePrestressForce = false;
        bool stagePrestressState = false;
        for (int i = 1; i < argc; ++i) {
            const std::string a = argv[i];
            if (a == "--solver" && i + 1 < argc) solver = parseSolver(argv[++i]);
            else if (a == "--backward") backward = true;
            else if (a == "--iterate") iterate = true;
            else if (a == "--camber-iterate") camberIterate = true;
            else if (a == "--feedback") feedback = true;
            else if (a == "--stage-loss-detail") stageLossDetail = true;
            else if (a == "--stage-prestress-force") stagePrestressForce = true;
            else if (a == "--stage-prestress-state") stagePrestressState = true;
            else path = a;
        }

        const Model2D model = readModel2D(path);
        if (feedback) {
            const auto fc = computeFeedbackCorrection(model, solver);
            std::cout << "反馈修正：当前响应=" << fc.current
                      << " 灵敏度=" << fc.derivative
                      << " 修正量=" << fc.correction << "\n";
            // 机读版本：前处理不再解析中文控制台，只读这个文件。
            // 只在 --feedback 下写出，默认路径不产生任何新文件。
            const std::string fbPath = baseName(path) + "_feedback.txt";
            std::ofstream fbOut(fbPath);
            if (!fbOut) throw std::runtime_error("无法写入反馈修正结果: " + fbPath);
            fbOut << std::setprecision(12);
            fbOut << "# 2D 实测反馈修正（*FEEDBACK + *STAGE_CONTROL）\n";
            fbOut << "NODE\t" << model.feedbacks.front().node << "\n";
            fbOut << "DOF\t" << model.feedbacks.front().dof << "\n";
            fbOut << "MEASURED\t" << model.feedbacks.front().measured << "\n";
            fbOut << "CURRENT\t" << fc.current << "\n";
            fbOut << "DERIVATIVE\t" << fc.derivative << "\n";
            fbOut << "CORRECTION\t" << fc.correction << "\n";
            std::cout << "已写入反馈修正结果: " << fbPath << "\n";
        } else if (camberIterate) {
            const auto it = iterateCamber(model, solver);
            const std::string outPath = baseName(path) + "_stages_camber_iterated.txt";
            writeStageResults(outPath, model, it.stages);
            std::cout << "已写入非线性预拱度迭代结果: " << outPath << "\n";
            // 机读版本：逐节点预拱度 + 收敛后总位移 + 迭代次数。
            const std::string cbPath = baseName(path) + "_camber_iterated.txt";
            std::ofstream cbOut(cbPath);
            if (!cbOut) throw std::runtime_error("无法写入预拱度迭代结果: " + cbPath);
            cbOut << std::setprecision(12);
            cbOut << "# 2D 非线性预拱度迭代（*CAMBER；目标=成桥总位移）\n";
            cbOut << "ITER\t" << it.iterations << "\n";
            cbOut << "node\tdof\tcamber\tfinal_displacement\ttarget\n";
            for (int k = 0; k < it.cambers.size(); ++k)
                cbOut << model.cambers[k].node << '\t' << model.cambers[k].dof
                      << '\t' << it.cambers(k) << '\t'
                      << it.finalDisplacements(k) << '\t'
                      << model.cambers[k].value << '\n';
            std::cout << "已写入预拱度迭代机读结果: " << cbPath << "\n";
            for (int k = 0; k < it.cambers.size(); ++k)
                std::cout << "节点 " << model.cambers[k].node
                          << " dof " << model.cambers[k].dof
                          << " 预拱度=" << it.cambers(k)
                          << " 最终位移=" << it.finalDisplacements(k) << "\n";
            std::cout << "迭代次数=" << it.iterations << "\n";
        } else if (iterate) {
            const auto it = iterateStagePrestress(model, solver);
            const std::string outPath = baseName(path) + "_stages_iterated.txt";
            writeStageResults(outPath, model, it.stages);
            std::cout << "已写入迭代后施工阶段结果: " << outPath << "\n";
            // 机读版本：控制变量缩放系数与目标响应终值。
            const std::string itPath = baseName(path) + "_iterate.txt";
            std::ofstream itOut(itPath);
            if (!itOut) throw std::runtime_error("无法写入正装-倒拆迭代结果: " + itPath);
            itOut << std::setprecision(12);
            itOut << "# 2D 正装-倒拆迭代（*STAGE_CONTROL + *STAGE_TARGET）\n";
            itOut << "ITER\t" << it.iterations << "\n";
            itOut << "SCALES\t" << it.scales.size() << "\n";
            for (int k = 0; k < it.scales.size(); ++k)
                itOut << "CONTROL\t" << (k + 1) << '\t' << it.scales(k) << '\n';
            itOut << "TARGETS\t" << it.finalValues.size() << "\n";
            for (int j = 0; j < it.finalValues.size(); ++j)
                itOut << "TARGET\t" << (j + 1) << '\t' << it.finalValues(j) << '\n';
            std::cout << "已写入正装-倒拆迭代机读结果: " << itPath << "\n";
            for (int k = 0; k < it.scales.size(); ++k)
                std::cout << "控制变量 " << (k + 1) << " 缩放系数=" << it.scales(k) << "\n";
            for (int j = 0; j < it.finalValues.size(); ++j)
                std::cout << "目标 " << (j + 1) << " 响应=" << it.finalValues(j) << "\n";
            std::cout << "迭代次数=" << it.iterations << "\n";
        } else {
            const auto stages = backward ? solveModel2DStagesBackward(model, solver)
                                         : solveModel2DStages(model, solver);
            const std::string outPath = baseName(path) + (backward ? "_stages_backward.txt" : "_stages.txt");
            writeStageResults(outPath, model, stages);
            std::cout << "已写入施工阶段结果: " << outPath << "\n";
            // 第二十五次 opt-in：阶段分项损失明细写独立文件，默认不写。
            // 与 example_mixed 的 <stem>.loss.txt（全局非阶段段）不同名，
            // 两者互不覆盖、互不混行；.result / 控制台默认输出逐位不变。
            if (stageLossDetail) {
                const std::string lossPath = baseName(path) + ".stage.loss.txt";
                std::ofstream lossOut(lossPath);
                if (!lossOut)
                    throw std::runtime_error("无法写入阶段分项损失明细: " + lossPath);
                lossOut << formatStagePrestressLossSection2D(stages);
                std::cout << "已写入阶段分项损失明细: " << lossPath << "\n";
            }
            // 第二十七次 opt-in：阶段有效预加力明细，独立文件、默认不写。
            // 与上面 .stage.loss.txt 分开：一个报「损失怎么算出来的」，
            // 一个报「每阶段每束实际还剩多少预加力」，互不覆盖。
            if (stagePrestressForce) {
                const std::string forcePath = baseName(path) + ".stage.force.txt";
                std::ofstream forceOut(forcePath);
                if (!forceOut)
                    throw std::runtime_error("无法写入阶段有效预加力明细: " + forcePath);
                forceOut << formatStagePrestressForceSection2D(stages);
                std::cout << "已写入阶段有效预加力明细: " << forcePath << "\n";
            }
            // STAGEEVOL=1 opt-in：逐阶段当前有效状态历史，独立文件。
            if (stagePrestressState) {
                const std::string statePath = baseName(path) + ".stage.state.txt";
                std::ofstream stateOut(statePath);
                if (!stateOut)
                    throw std::runtime_error("无法写入阶段预应力演化状态: " + statePath);
                stateOut << formatStagePrestressStateSection2D(stages);
                std::cout << "已写入阶段预应力演化状态: " << statePath << "\n";
            }
            for (const auto& sr : stages) {
                double maxAbs = 0.0;
                for (int i = 0; i < sr.U.size(); ++i) maxAbs = std::max(maxAbs, std::abs(sr.U(i)));
                std::cout << "STAGE " << sr.stage << " 最大绝对位移=" << maxAbs << "\n";
            }
            if (!backward) {
                // 倒拆不消费阶段预应力放张/重新激活生命周期；带生命周期的
                // 正装是有效求解，此时跳过仅作诊断的正装-倒拆残差，不能反过来
                // 让诊断路径把已经完成的正装求解判失败。
                bool hasLifecycle = false;
                for (const auto& st : model.stages)
                    if (!st.prestressRelease.empty() || !st.prestressReactivate.empty()) {
                        hasLifecycle = true;
                        break;
                    }
                if (!hasLifecycle) {
                    const double res = forwardBackwardStageResidual(model, solver);
                    std::cout << "正装-倒拆状态残差范数=" << res << "\n";
                }
            }
            if (!model.cambers.empty()) {
                const auto cambers = computeCamber(model, solver);
                const std::string camberPath = baseName(path) + "_camber.txt";
                writeCamberResults(camberPath, cambers);
                std::cout << "已写入预拱度结果: " << camberPath << "\n";
                for (const auto& c : cambers)
                    std::cout << "节点 " << c.node << " dof " << c.dof
                              << " 预拱度=" << c.camber
                              << " 安装标高=" << c.installation << "\n";
            }
        }
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "错误: " << e.what() << "\n";
        return 1;
    }
}
