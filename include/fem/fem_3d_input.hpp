#pragma once

// 输入文件读取（含受限四则表达式求值器）。2026-12-28 自 fem_3d.hpp 拆出（内容逐行未改）。
#include "fem_3d_live.hpp"

namespace fem {

// ==================== 输入文件读取 ====================

// ---- 压缩输入支持：受限四则表达式求值器 ----
// 导出的 .dat 允许把规则排列的单元写成循环（见 BridgeStudio 的
// write_self_input_file / 手册 §7 的“紧凑输出”约定）：
//
//     *DO I 9001 9048
//     *EN,I,2001+I-9000,1001+I-9000
//     *ENDDO
//
// 以及把等间距节点写成起止两点 + *FILL：
//
//     1001 0 0 0
//     1051 200 0 0
//     *FILL 1001 1051
//
// 之所以只做“整数 + 单变量 + 四则运算”的受限求值，而不是塞一个通用脚本
// 引擎：这些表达式完全由导出器生成（形态只有 k*I+c 的几种变体），需要的
// 是可读的报错，不是图灵完备。解析失败必须报出原始文本，绝不静默跳过——
// 静默少一个单元，比报错难查一个数量级。
inline double crEvalSum(const std::string& s, std::size_t& pos,
                        const std::string& var, double varVal, bool& ok);
inline double crEvalProduct(const std::string& s, std::size_t& pos,
                            const std::string& var, double varVal, bool& ok);

inline double crEvalAtom(const std::string& s, std::size_t& pos,
                         const std::string& var, double varVal, bool& ok) {
    while (pos < s.size() && (s[pos] == ' ' || s[pos] == '\t')) ++pos;
    if (pos >= s.size()) { ok = false; return 0.0; }
    if (s[pos] == '(') {
        ++pos;
        const double v = crEvalSum(s, pos, var, varVal, ok);
        if (!ok) return 0.0;
        while (pos < s.size() && (s[pos] == ' ' || s[pos] == '\t')) ++pos;
        if (pos >= s.size() || s[pos] != ')') { ok = false; return 0.0; }
        ++pos;
        return v;
    }
    if (std::isalpha(static_cast<unsigned char>(s[pos]))) {
        const std::size_t b = pos;
        while (pos < s.size() &&
               (std::isalnum(static_cast<unsigned char>(s[pos])) || s[pos] == '_'))
            ++pos;
        if (s.compare(b, pos - b, var) != 0) { ok = false; return 0.0; }
        return varVal;
    }
    char* endp = nullptr;
    const double v = std::strtod(s.c_str() + pos, &endp);
    if (endp == s.c_str() + pos) { ok = false; return 0.0; }
    pos = static_cast<std::size_t>(endp - s.c_str());
    return v;
}

inline double crEvalProduct(const std::string& s, std::size_t& pos,
                            const std::string& var, double varVal, bool& ok) {
    double v = crEvalAtom(s, pos, var, varVal, ok);
    while (ok) {
        while (pos < s.size() && (s[pos] == ' ' || s[pos] == '\t')) ++pos;
        if (pos >= s.size() || (s[pos] != '*' && s[pos] != '/')) break;
        const char op = s[pos++];
        const double r = crEvalAtom(s, pos, var, varVal, ok);
        if (!ok) return 0.0;
        if (op == '*') v *= r;
        else {
            if (r == 0.0) { ok = false; return 0.0; }
            v /= r;
        }
    }
    return v;
}

inline double crEvalSum(const std::string& s, std::size_t& pos,
                        const std::string& var, double varVal, bool& ok) {
    double v = crEvalProduct(s, pos, var, varVal, ok);
    while (ok) {
        while (pos < s.size() && (s[pos] == ' ' || s[pos] == '\t')) ++pos;
        if (pos >= s.size() || (s[pos] != '+' && s[pos] != '-')) break;
        const char op = s[pos++];
        const double r = crEvalProduct(s, pos, var, varVal, ok);
        if (!ok) return 0.0;
        v = (op == '+') ? v + r : v - r;
    }
    return v;
}

// 单个整数记号：字面量或含循环变量的表达式。结果的整性不强制（导出器保证），
// 但要求整个 token 被完整消费，避免 "1000abc" 这类被截断后当 1000 用。
inline bool crEvalToken(const std::string& tok, const std::string& var,
                        double varVal, long long& out) {
    std::size_t pos = 0;
    bool ok = true;
    const double v = crEvalSum(tok, pos, var, varVal, ok);
    if (!ok) return false;
    while (pos < tok.size() && (tok[pos] == ' ' || tok[pos] == '\t')) ++pos;
    if (pos != tok.size()) return false;
    out = static_cast<long long>(std::llround(v));
    return true;
}

// 把 LOSSREF=<编号> 解析成有效/张拉比 loss，并记录 σl1~σl6 明细。
//
// 整份输入读完后才调用，因此 *PRESTRESS_LOSS 写在 *STAGE 前后都行。
// 幂等：已解析过的束（hasLossDetail）直接跳过，重复调用不会二次改写。
// 只给 LOSS= 或不写损失的束完全不进这条路径，数值逐位不变。
inline void resolvePrestressLosses3D(Model3D& m) {
    for (auto& st : m.stages) {
        for (auto& ps : st.prestresses) {
            if (ps.lossRef <= 0 || ps.hasLossDetail || ps.stageEvolveConfigured) continue;
            const std::string ptag = "*STAGE 阶段 " + std::to_string(st.id)
                                   + " 的 PRESTRESS 束 " + std::to_string(ps.id);
            if (ps.lossGiven)
                throw std::runtime_error(ptag + " 的 LOSS 与 LOSSREF 只能指定一个");
            const auto it = m.prestressLosses.find(ps.lossRef);
            if (it == m.prestressLosses.end())
                throw std::runtime_error(ptag + " 的 LOSSREF="
                    + std::to_string(ps.lossRef) + " 引用了不存在的 *PRESTRESS_LOSS 编号");
            const PrestressLossInput& li = it->second;
            if (li.sigmaCon <= 0.0)
                throw std::runtime_error("*PRESTRESS_LOSS 编号 "
                    + std::to_string(ps.lossRef) + " 的 SIGMA_CON 必须 > 0");
            if (li.stageEvolve != 0) {
                if (li.finalEffective == 0 || li.c2d == 0)
                    throw std::runtime_error(
                        "STAGEEVOL=1 需要 FINAL=1 且 C2D=1（阶段束 "
                        + std::to_string(ps.id) + "）");
                if (li.cSkip != 0)
                    throw std::runtime_error("STAGEEVOL=1 不能与 C_SKIP=1 同时启用");
                // 有效比必须等到各阶段 TIME 才能确定（t0=首次张拉阶段）。
                // 这里只标记已解析，阶段求解器会按 computePrestressLossesAtAge 算。
                ps.loss = 1.0;
                ps.hasLossDetail = false;
                ps.stageEvolveConfigured = true;
                continue;
            }
            const PrestressLossResult d = computePrestressLosses(li);
            const double ratio = d.sigmaPe / li.sigmaCon;
            if (!(ratio > 0.0 && ratio <= 1.0))
                throw std::runtime_error(ptag + " 分项算得 σpe/σcon="
                    + std::to_string(ratio) + " 不在 (0,1]；检查 σl1/σl2/σl4 是否过大，"
                    + "或该损失表是否适用于这束筋");
            ps.loss = ratio;
            ps.lossDetail = d;
            ps.hasLossDetail = true;
        }
    }
}

inline Model3D readModel3D(const std::string& path) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("无法打开三维输入文件: " + path);
    Model3D m;
    std::map<int, std::string> types;
    std::map<int, double> mats;
    std::map<int, double> areas;
    std::map<int, double> realIy, realIz, realJ, realG, realHth;
    // 3D 温度 opt-in：*R 的 ALPHA=（1/℃）与 H=（截面高度 m），默认缺席 → 0。
    std::map<int, double> realAlpha, realSectionH;
    std::map<int, double> realIstrn;
    std::map<int, double> mpDens, realAddmass;
    std::map<int,double> realWtop, realWbot, realWy, realWt, realIw;
    // 第四十七次 B3：有效剪切面积（ASY/ASZ）与剪切修正系数（KY/KZ）。
    std::map<int,double> realAsY, realAsZ, realKY, realKZ;
    // 第二十一次力学③：材料非线性 opt-in 键（*R 段；默认全部缺席 → ELASTIC）
    std::map<int,std::string> realMatKind;
    std::map<int,double> realMatFy, realMatFt;
    std::map<int,int> realMatNfy, realMatNfz;
    // 索参数（CABLE 用）：W= 单位长度重量 N/m（垂度），L0= 无应力索长 m
    std::map<int,double> realCableW, realCableL0;
    int activeType = 0, activeMat = 0, activeReal = 0;
    // *DO 循环状态（压缩单元定义）。loopBody 缓存 *DO 与 *ENDDO 之间的原始行，
    // 到 *ENDDO 才对每个循环值重放一遍——不这么做就只能展开第一轮。
    bool loopOn = false;
    std::string loopVar = "I";
    long long loopBegin = 0, loopEnd = 0, loopVal = 0;
    std::vector<std::string> loopBody;
    std::set<int> seenElementIds;
    std::map<int, std::vector<int>> pendingReleases;
    std::string section;
    std::string line;

    // *EN 解析（含 W=/L0= 覆盖）。直接写的单元与 *DO 展开的单元共用这一份逻辑，
    // 否则"循环展开"和"手写"两条路径迟早行为不一致。
    auto parseElementLine = [&](const std::string& rawArgs) {
        std::string args = rawArgs;
        std::replace(args.begin(), args.end(), ',', ' ');
        std::istringstream ss(args);
        std::string tId, t1, t2;
        if (!(ss >> tId >> t1 >> t2)) {
            std::cerr << "[警告] *EN 需要 id,n1,n2: " << rawArgs << "\n";
            return;
        }
        long long id = 0, n1 = 0, n2 = 0;
        const double iv = static_cast<double>(loopVal);
        if (!crEvalToken(tId, loopVar, iv, id) ||
            !crEvalToken(t1, loopVar, iv, n1) ||
            !crEvalToken(t2, loopVar, iv, n2)) {
            std::cerr << "[警告] *EN 的编号无法解析: " << rawArgs << "\n";
            return;
        }
        Element3D e;
        e.id = static_cast<int>(id);
        e.type = types[activeType]; e.E = mats[activeMat]; e.A = areas[activeReal];
        e.n1 = static_cast<int>(n1); e.n2 = static_cast<int>(n2);
        e.Iy = realIy[activeReal]; e.Iz = realIz[activeReal];
        e.J = realJ[activeReal];   e.G = realG[activeReal];
        e.istrn = realIstrn[activeReal];
        e.dens = mpDens[activeMat]; e.addmass = realAddmass[activeReal];
        e.Wtop = realWtop[activeReal]; e.Wbot = realWbot[activeReal];
        e.Wy = realWy[activeReal];     e.Wt = realWt[activeReal];
        e.Iw = realIw[activeReal];
        e.asY = realAsY[activeReal]; e.asZ = realAsZ[activeReal];
        e.kY = realKY[activeReal];   e.kZ = realKZ[activeReal];
        e.w = realCableW[activeReal];  e.L0 = realCableL0[activeReal];
        e.hTheory = realHth[activeReal];
        // 3D 温度 opt-in：从 *R 的 ALPHA=/H= 继承（*EN 可再覆盖）。
        e.alpha = realAlpha[activeReal];
        e.h = realSectionH[activeReal];
        e.realId = activeReal;
        // 第二十一次力学③：opt-in 材料非线性（默认字段缺席 → ELASTIC/0/0）
        {
            const auto itk = realMatKind.find(activeReal);
            if (itk != realMatKind.end()) e.matKind = itk->second;
            const auto itfy = realMatFy.find(activeReal);
            if (itfy != realMatFy.end()) e.matFy = itfy->second;
            const auto itft = realMatFt.find(activeReal);
            if (itft != realMatFt.end()) e.matFt = itft->second;
            const auto itnfy = realMatNfy.find(activeReal);
            if (itnfy != realMatNfy.end()) e.matNfy = itnfy->second;
            const auto itnfz = realMatNfz.find(activeReal);
            if (itnfz != realMatNfz.end()) e.matNfz = itnfz->second;
        }
        // 单元级覆盖：*EN,id,n1,n2 W=<N/m> L0=<m>
        // 每根索的 W/L0 本来就各不相同（下料长度是逐根量），只靠 *R 共享
        // 一份会逼得同类索拆成多个实常数。
        std::string kv;
        while (ss >> kv) {
            if (kv.rfind("W=", 0) == 0) e.w = std::stod(kv.substr(2));
            else if (kv.rfind("L0=", 0) == 0) e.L0 = std::stod(kv.substr(3));
            // 3D 温度 opt-in：单元级覆盖 *R 的 ALPHA=/H=。
            else if (kv.rfind("ALPHA=", 0) == 0) {
                e.alpha = std::stod(kv.substr(6));
                if (!std::isfinite(e.alpha))
                    throw std::runtime_error("*EN 单元 " + std::to_string(e.id)
                        + " 的 ALPHA 不是有限数");
            }
            else if (kv.rfind("H=", 0) == 0) {
                e.h = std::stod(kv.substr(2));
                if (!std::isfinite(e.h) || e.h < 0.0)
                    throw std::runtime_error("*EN 单元 " + std::to_string(e.id)
                        + " 的 H（梁高）必须为非负有限数");
            }
            // 第二十六次 opt-in：成桥态无应力曲率（1/m），默认不写 = 0 = 现行为。
            else if (kv.rfind("K0Y=", 0) == 0) {
                e.k0y = std::stod(kv.substr(4));
                if (!std::isfinite(e.k0y))
                    throw std::runtime_error("*EN 单元 " + std::to_string(e.id)
                        + " 的 K0Y 不是有限数");
            }
            else if (kv.rfind("K0Z=", 0) == 0) {
                e.k0z = std::stod(kv.substr(4));
                if (!std::isfinite(e.k0z))
                    throw std::runtime_error("*EN 单元 " + std::to_string(e.id)
                        + " 的 K0Z 不是有限数");
            }
            // B2c opt-in：该单元 κ0 的施加龄期（天）。默认 0 = 模型 K0T/creepT0。
            else if (kv.rfind("K0T=", 0) == 0) {
                e.k0Age = std::stod(kv.substr(4));
                if (!std::isfinite(e.k0Age) || e.k0Age < 0.0)
                    throw std::runtime_error("*EN 单元 " + std::to_string(e.id)
                        + " 的 K0T 必须是非负有限数");
            }
            // B3 opt-in：单元级剪切面积/修正系数覆盖实常数（0 = 未给）。
            else if (kv.rfind("ASY=", 0) == 0 || kv.rfind("ASZ=", 0) == 0 ||
                     kv.rfind("KY=", 0) == 0 || kv.rfind("KZ=", 0) == 0 ||
                     kv.rfind("K=", 0) == 0) {
                const std::size_t eq = kv.find('=');
                const std::string key = kv.substr(0, eq);
                const double v = std::stod(kv.substr(eq + 1));
                if (!std::isfinite(v) || v <= 0.0)
                    throw std::runtime_error("*EN 单元 " + std::to_string(e.id)
                        + " 的 " + key + " 必须是正的有限数");
                if (key == "ASY") e.asY = v;
                else if (key == "ASZ") e.asZ = v;
                else if (key == "KY") e.kY = v;
                else if (key == "KZ") e.kZ = v;
                else { e.kY = v; e.kZ = v; }
            }
            // S1/S2 离散单元：SK=弹簧刚度，SM=点质量，SC=阻尼，BI=惯容，SD=作用自由度。
            // 用 SK/SM/SC/BI/SD 而非 K/MASS，避免与 B3 剪切修正 K= 及 *R MASS 规则冲突。
            else if (kv.rfind("SK=", 0) == 0) e.springK = std::stod(kv.substr(3));
            else if (kv.rfind("SM=", 0) == 0) e.pointMass = std::stod(kv.substr(3));
            else if (kv.rfind("SC=", 0) == 0) e.dampC = std::stod(kv.substr(3));
            else if (kv.rfind("BI=", 0) == 0) e.inerterB = std::stod(kv.substr(3));
            else if (kv.rfind("SD=", 0) == 0) {
                e.edof = static_cast<int>(std::stoi(kv.substr(3)));
            }
            else std::cerr << "[警告] *EN 未知关键字: " << kv << "\n";
        }
        // S1 离散单元自检：缺参数/非法自由度显式拒绝，不静默按零处理。
        if (isDiscrete3D(e)) {
            if (e.edof < 0 || e.edof > 6)
                throw std::runtime_error("*EN 离散单元 " + std::to_string(e.id)
                    + " 的 SD 必须是 0~6（0=默认）");
            if (e.type != "MASS" && e.edof == 0) e.edof = 2;   // 默认竖向 UY
            const double val = (e.type == "SPRING") ? e.springK
                             : (e.type == "MASS") ? e.pointMass
                             : (e.type == "DAMP") ? e.dampC : e.inerterB;
            if (!std::isfinite(val) || val <= 0.0)
                throw std::runtime_error("*EN 离散单元 " + std::to_string(e.id)
                    + " 缺少正的有限参数（SK=/SM=/SC=/BI=）");
            if (e.type != "MASS" && e.n1 == e.n2)
                throw std::runtime_error("*EN 离散单元 " + std::to_string(e.id)
                    + " 的两端节点不能相同（接地请连至一个全约束的接地节点）");
        }
        // 无应力曲率是梁的弯曲属性：非 BEAM 单元给了就显式拒绝，不静默丢弃。
        if ((e.k0y != 0.0 || e.k0z != 0.0) && e.type != "BEAM")
            throw std::runtime_error("*EN 单元 " + std::to_string(e.id)
                + " 的类型是 " + e.type + "，无应力曲率 K0Y/K0Z 只支持 BEAM 单元");
        if (!seenElementIds.insert(e.id).second) {
            throw std::runtime_error("*EN 重复单元编号 " + std::to_string(e.id)
                + "；同一编号不能让程序静默叠加刚度");
        }
        m.elements.push_back(e);
    };
    // *SHEAR3D 支持三种等价写法：*SHEAR3D / ENABLE=1、*SHEAR3D ENABLE=1、
    // *SHEAR3D=1。不写或 ENABLE=0 一律 false，旧 .dat 逐位不变。
    auto applyShear3DToken = [&](const std::string& tok) {
        if (tok == "ENABLE=1" || tok == "1" || tok == "ON" || tok == "YES")
            m.shear3d = true;
        else if (tok == "ENABLE=0" || tok == "0" || tok == "OFF" || tok == "NO")
            m.shear3d = false;
        else
            std::cerr << "[警告] *SHEAR3D 未知关键字: " << tok << "\n";
    };

    while (std::getline(in, line)) {
        if (line.empty() || line[0] == '#' || line[0] == '!') continue;
        if (line[0] == '*') {
            const std::size_t sep = line.find_first_of(", \t");
            const std::string kw = (sep == std::string::npos) ? line : line.substr(0, sep);
            if (kw == "*DO") {
                std::string args = (sep == std::string::npos) ? "" : line.substr(sep + 1);
                std::replace(args.begin(), args.end(), ',', ' ');
                std::istringstream ss(args);
                std::string var;
                long long a = 0, b = 0;
                if (!(ss >> var >> a >> b))
                    throw std::runtime_error("*DO 语法应为 *DO <变量> <起> <止>: " + line);
                if (b < a)
                    throw std::runtime_error("*DO 终止值小于起始值: " + line);
                constexpr long long maxDoIterations = 100000;
                if (b - a + 1 > maxDoIterations)
                    throw std::runtime_error("*DO 展开次数超过上限 "
                        + std::to_string(maxDoIterations) + ": " + line);
                loopOn = true; loopVar = var; loopBegin = a; loopEnd = b;
                loopBody.clear();
                continue;
            }
            if (kw == "*ENDDO") {
                if (!loopOn)
                    throw std::runtime_error("多余的 *ENDDO（无匹配的 *DO）");
                // 重放循环体。*DO 只压缩"编号按等差排列"的规律段，体内常规只有
                // *EN；出现别的关键字一律报错，不猜测语义——猜错就是静默少单元。
                for (long long v = loopBegin; v <= loopEnd; ++v) {
                    loopVal = v;
                    for (const std::string& body : loopBody) {
                        if (body.empty() || body[0] == '#' || body[0] == '!') continue;
                        if (body[0] != '*') continue;
                        const std::size_t p2 = body.find_first_of(", \t");
                        const std::string kw2 =
                            (p2 == std::string::npos) ? body : body.substr(0, p2);
                        if (kw2 == "*EN")
                            parseElementLine(p2 == std::string::npos ? "" : body.substr(p2 + 1));
                        else
                            throw std::runtime_error("*DO 循环体只支持 *EN，拒绝: " + body);
                    }
                }
                loopOn = false;
                loopBody.clear();
                continue;
            }
            if (loopOn) {                      // 循环体先缓存，*ENDDO 时统一重放
                loopBody.push_back(line);
                continue;
            }
            if (kw == "*FILL") {
                std::string args = (sep == std::string::npos) ? "" : line.substr(sep + 1);
                std::replace(args.begin(), args.end(), ',', ' ');
                std::istringstream ss(args);
                int a = 0, b = 0;
                if (!(ss >> a >> b)) {
                    std::cerr << "[警告] *FILL 语法应为 *FILL <首节点> <末节点>: " << line << "\n";
                } else if (a == b) {
                    // 单点，无需填充
                } else {
                    const auto ia = m.nodes.find(a), ib = m.nodes.find(b);
                    if (ia == m.nodes.end() || ib == m.nodes.end()) {
                        std::cerr << "[警告] *FILL 引用了未定义的端点节点: " << line << "\n";
                    } else if (b - a < 2) {
                        std::cerr << "[警告] *FILL 端点号不连续（需 b > a+1）: " << line << "\n";
                    } else {
                        // 等间距线性插值。导出器只在"三点以上共线且等距"时才写
                        // *FILL，故按等差数列补中间点即可，不必再做曲率判断。
                        const Vec3 pa = ia->second, pb = ib->second;
                        const int nseg = b - a;
                        for (int k = 1; k < nseg; ++k) {
                            if (m.nodes.find(a + k) != m.nodes.end())
                                throw std::runtime_error("*FILL 试图重复定义节点 "
                                    + std::to_string(a + k)
                                    + "；编号必须唯一");
                            m.nodes.emplace(a + k, pa + (pb - pa) * (static_cast<double>(k) / nseg));
                        }
                    }
                }
                continue;
            }
            if (kw == "*EN") {
                parseElementLine(sep == std::string::npos ? "" : line.substr(sep + 1));
                continue;
            }
            if (kw.rfind("*SHEAR3D", 0) == 0) {
                section = "*SHEAR3D";
                std::string args = (sep == std::string::npos) ? "" : line.substr(sep + 1);
                if (sep == std::string::npos && kw.size() > 8) args = kw.substr(8);
                std::replace(args.begin(), args.end(), ',', ' ');
                if (!args.empty() && args[0] == '=') args.erase(args.begin());
                std::istringstream as(args);
                std::string tok;
                while (as >> tok) applyShear3DToken(tok);
                continue;
            }
            if (kw == "*TYPE" || kw == "*MAT" || kw == "*REAL") {
                std::string args = (sep == std::string::npos) ? "" : line.substr(sep + 1);
                std::replace(args.begin(), args.end(), ',', ' ');
                std::istringstream ss(args);
                if (kw == "*TYPE") ss >> activeType;
                else if (kw == "*MAT") ss >> activeMat;
                else ss >> activeReal;
                continue;
            }
            if (kw == "*CREEP" || kw == "*SHRINKAGE") {
                std::string args = (sep == std::string::npos) ? "" : line.substr(sep + 1);
                std::replace(args.begin(), args.end(), ',', ' ');
                std::istringstream ss(args);
                std::string kv;
                while (ss >> kv) {
                    if (kw == "*CREEP") {
                        if (kv.rfind("PHI0=",0)==0) m.creepPhi0=std::stod(kv.substr(5));
                        else if (kv.rfind("PHI=",0)==0) m.creepPhi=std::stod(kv.substr(4));
                        else if (kv.rfind("CHI=",0)==0) m.creepChi=std::stod(kv.substr(4));
                        else if (kv.rfind("K0COUPLE=",0)==0)
                            m.k0CreepCouple=std::stod(kv.substr(9)) != 0.0;
                        else if (kv.rfind("K0_CREEP=",0)==0)
                            m.k0CreepCouple=std::stod(kv.substr(9)) != 0.0;
                        else if (kv.rfind("K0T=",0)==0) m.k0CreepT=std::stod(kv.substr(4));
                        else if (kv.rfind("T0=",0)==0) m.creepT0=std::stod(kv.substr(3));
                        else if (kv.rfind("BETAH=",0)==0) m.creepBetaH=std::stod(kv.substr(6));
                        else if (kv.rfind("POWER=",0)==0) m.creepPower=std::stod(kv.substr(6));
                        else if (kv.rfind("RH=",0)==0) m.creepRh=std::stod(kv.substr(3));
                        else if (kv.rfind("H=",0)==0) m.creepH=std::stod(kv.substr(2));
                        else if (kv.rfind("FCM=",0)==0) m.creepFcm=std::stod(kv.substr(4));
                        else if (kv.rfind("TS=",0)==0) m.shrinkageTs=std::stod(kv.substr(3));
                    } else {
                        if (kv.rfind("ECS=",0)==0) m.shrinkageEcs=std::stod(kv.substr(4));
                    }
                }
                continue;
            }
            if (kw == "*PRESTRESS_LOSS") {
                // 段头统一写成规范名，避免行尾带注释时 section 与比较串不等。
                section = "*PRESTRESS_LOSS";
                continue;
            }
            if (kw == "*CABLE_TENSION_ONLY") {
                m.cableTensionOnly = true;
                std::string args = (sep == std::string::npos) ? "" : line.substr(sep + 1);
                std::replace(args.begin(), args.end(), ',', ' ');
                std::istringstream as(args);
                std::string kv;
                while (as >> kv) {
                    if (kv.rfind("MAX_ITER=", 0) == 0) {
                        m.cableTensionOnlyMaxIter = std::stoi(kv.substr(9));
                        if (m.cableTensionOnlyMaxIter <= 0 || m.cableTensionOnlyMaxIter > 200)
                            throw std::runtime_error("*CABLE_TENSION_ONLY MAX_ITER 必须在 1~200");
                    } else if (kv.rfind("TOL=", 0) == 0) {
                        m.cableTensionOnlyTol = std::stod(kv.substr(4));
                        if (!std::isfinite(m.cableTensionOnlyTol) || m.cableTensionOnlyTol < 0.0)
                            throw std::runtime_error("*CABLE_TENSION_ONLY TOL 必须为非负有限值");
                    } else {
                        throw std::runtime_error("*CABLE_TENSION_ONLY 不支持字段: " + kv);
                    }
                }
                continue;
            }
            if (kw == "*SEISMIC_EQUIV") {
                m.seismicEquiv = true;
                continue;
            }
            if (kw == "*CE_PARAMETER") {
                std::string args = (sep == std::string::npos) ? "" : line.substr(sep + 1);
                std::replace(args.begin(), args.end(), ',', ' ');
                std::istringstream ss(args);
                std::string kv;
                while (ss >> kv) {
                    if (kv.rfind("PENALTY=", 0) == 0) m.cePenalty = std::stod(kv.substr(8));
                    else if (kv.rfind("ALPHA=", 0) == 0) m.cePenalty = std::stod(kv.substr(6));
                }
                if (m.cePenalty <= 0.0)
                    throw std::runtime_error("*CE_PARAMETER PENALTY 必须大于 0");
                continue;
            }
            if (kw == "*CE") {
                section = "*CE";
                continue;
            }
            if (kw == "*RELEASE") {
                section = "*RELEASE";
                continue;
            }
            if (kw == "*TEMPERATURE") {
                // 同行写法 *TEMPERATURE <dT ℃>：有值直接读；无值回退到段式
                // （section = 本行，下一行给 dT），与 2D 的两种写法一致。
                std::string args = (sep == std::string::npos) ? "" : line.substr(sep + 1);
                std::istringstream ts(args);
                double dT = 0.0;
                if (ts >> dT) { m.uniformTemp = dT; continue; }
                section = line;   // 段式：交给下方 section.rfind("*TEMPERATURE") 分支
                continue;
            }
            if (kw == "*INFLUENCE_3D" || kw == "*LANE_3D" || kw == "*LANE_SURFACE_3D" || kw == "*ELEMENT_INFLUENCE_3D") {
                section = line;
                continue;
            }
            section = line;
            continue;
        }
        std::istringstream ss(line);
        if (section == "*SHEAR3D") {
            std::string tok;
            while (ss >> tok) applyShear3DToken(tok);
            continue;
        }
        if (section == "*NODE") {
            int id; double x,y,z;
            if (ss >> id >> x >> y >> z) {
                if (!std::isfinite(x) || !std::isfinite(y) || !std::isfinite(z))
                    throw std::runtime_error("*NODE 节点 " + std::to_string(id)
                        + " 含非有限坐标");
                if (m.nodes.find(id) != m.nodes.end())
                    throw std::runtime_error("*NODE 重复节点编号 " + std::to_string(id)
                        + "；后定义曾会静默覆盖前定义");
                m.nodes.emplace(id, Vec3(x,y,z));
            } else {
                throw std::runtime_error("*NODE 行无法解析为 id x y z：" + line);
            }
        } else if (section == "*ET") {
            int id; std::string t;
            if (ss >> id >> t) types[id] = t;
        } else if (section == "*MP") {
            int id; std::string kv;
            ss >> id;
            double E=0, dens=0;
            while (ss >> kv) {
                if (kv.rfind("E=",0)==0) E=std::stod(kv.substr(2));
                else if (kv.rfind("DENS=",0)==0) dens=std::stod(kv.substr(5));
                else if (kv.rfind("DENSITY=",0)==0) dens=std::stod(kv.substr(8));   // DENSITY 为 DENS 别名
                else std::cerr << "[警告] *MP 未知关键字: " << kv << "\n";
            }
            mats[id]=E; mpDens[id]=dens;
        } else if (section == "*R") {
            int id; std::string kv;
            ss >> id;
            double A=0, Iy=0, Iz=0, J=0, G=0, addmass=0;
            while (ss >> kv) {
                if (kv.rfind("A=",0)==0) A=std::stod(kv.substr(2));
                else if (kv.rfind("IY=",0)==0) Iy=std::stod(kv.substr(3));
                else if (kv.rfind("IZ=",0)==0) Iz=std::stod(kv.substr(3));
                else if (kv.rfind("J=",0)==0) J=std::stod(kv.substr(2));
                else if (kv.rfind("G=",0)==0) G=std::stod(kv.substr(2));
                else if (kv.rfind("ADDMASS=",0)==0) addmass=std::stod(kv.substr(8));
                else if (kv.rfind("ISTRN=",0)==0) realIstrn[id]=std::stod(kv.substr(6));
                else if (kv.rfind("WT=",0)==0) realWtop[id]=std::stod(kv.substr(3));
                else if (kv.rfind("WB=",0)==0) realWbot[id]=std::stod(kv.substr(3));
                else if (kv.rfind("WY=",0)==0) realWy[id]=std::stod(kv.substr(3));
                else if (kv.rfind("WTORS=",0)==0) realWt[id]=std::stod(kv.substr(7));
                else if (kv.rfind("IW=",0)==0) realIw[id]=std::stod(kv.substr(3));
                // B3 opt-in：ASY/ASZ 有效剪切面积 m²；KY/KZ 剪切修正系数；K 双向同值。
                else if (kv.rfind("ASY=",0)==0 || kv.rfind("ASZ=",0)==0 ||
                         kv.rfind("KY=",0)==0 || kv.rfind("KZ=",0)==0 ||
                         kv.rfind("K=",0)==0) {
                    const std::size_t eq = kv.find('=');
                    const std::string key = kv.substr(0, eq);
                    const double v = std::stod(kv.substr(eq + 1));
                    if (!std::isfinite(v) || v <= 0.0)
                        throw std::runtime_error("*R " + std::to_string(id)
                            + " 的 " + key + " 必须是正的有限数");
                    if (key == "ASY") realAsY[id]=v;
                    else if (key == "ASZ") realAsZ[id]=v;
                    else if (key == "KY") realKY[id]=v;
                    else if (key == "KZ") realKZ[id]=v;
                    else { realKY[id]=v; realKZ[id]=v; }
                }
                // 索参数：W 单位线重 N/m（垂度/Ernst 用），L0 无应力索长 m。
                // 注意 "W=" 与 "WT=/WB=/WY=/WTORS=" 前缀不同，靠精确前两位区分。
                else if (kv.rfind("W=",0)==0) realCableW[id]=std::stod(kv.substr(2));
                else if (kv.rfind("L0=",0)==0) realCableL0[id]=std::stod(kv.substr(3));
                else if (kv.rfind("HTH=",0)==0) realHth[id]=std::stod(kv.substr(4));
                // 3D 温度 opt-in：ALPHA= 线膨胀系数 1/℃，H= 截面高度 m（梯度用）。
                else if (kv.rfind("ALPHA=",0)==0) realAlpha[id]=std::stod(kv.substr(6));
                else if (kv.rfind("H=",0)==0) realSectionH[id]=std::stod(kv.substr(2));
                // 第二十一次力学③：材料非线性 opt-in（MATKIND 为字符串，其余数值）
                else if (kv.rfind("MATKIND=",0)==0) realMatKind[id]=kv.substr(8);
                else if (kv.rfind("MATFY=",0)==0) realMatFy[id]=std::stod(kv.substr(6));
                else if (kv.rfind("MATFT=",0)==0) realMatFt[id]=std::stod(kv.substr(6));
                else if (kv.rfind("MATNFY=",0)==0) realMatNfy[id]=static_cast<int>(std::stod(kv.substr(7)));
                else if (kv.rfind("MATNFZ=",0)==0) realMatNfz[id]=static_cast<int>(std::stod(kv.substr(7)));
                else std::cerr << "[警告] *R 未知关键字: " << kv << "\n";
            }
            areas[id]=A;
            realIy[id]=Iy; realIz[id]=Iz; realJ[id]=J; realG[id]=G;
            realAddmass[id]=addmass;
        } else if (section == "*BOUNDARY") {
            // 格式：<节点> <dof 或 a-b> [指定位移值]
            // 第三列可选，缺省 0；非零即支座沉降 / 强制位移。
            // 第四列可选：K=<弹簧刚度>，>0 即弹性支承。
            int node; std::string ds; double val = 0.0, k = 0.0;
            if (ss >> node >> ds) {
                ss >> val;
                std::string extra;
                if (ss >> extra) {
                    if (extra.rfind("K=",0)==0) extra = extra.substr(2);
                    k = std::stod(extra);
                }
                if (ds.find('-') != std::string::npos) {
                    int a=std::stoi(ds.substr(0,ds.find('-'))); int b=std::stoi(ds.substr(ds.find('-')+1));
                    for (int d=a; d<=b; ++d) m.constraints.push_back({node,d,val,k});
                } else m.constraints.push_back({node,std::stoi(ds),val,k});
            }
        } else if (section == "*RELEASE") {
            std::string es, endTok;
            if (!(ss >> es >> endTok))
                throw std::runtime_error("三维 *RELEASE 行需要 <单元区间> I|J <分量...>");
            const std::string endU = upperAscii3(endTok);
            int off = 0;
            if (endU == "I" || endU == "1") off = 0;
            else if (endU == "J" || endU == "2") off = 6;
            else throw std::runtime_error(
                "三维 *RELEASE 的端部必须是 I/J（或 1/2），收到「" + endTok + "」");
            std::vector<int> dofs;
            std::string tok;
            while (ss >> tok) {
                const std::string t = upperAscii3(tok);
                int base = -1;
                if (t == "N" || t == "FX") base = 0;
                else if (t == "VY" || t == "FY") base = 1;
                else if (t == "VZ" || t == "FZ") base = 2;
                else if (t == "T" || t == "MX") base = 3;
                else if (t == "MY") base = 4;
                else if (t == "MZ") base = 5;
                else throw std::runtime_error(
                    "三维 *RELEASE 未知释放分量「" + tok
                    + "」（支持 N/VY/VZ/T/MY/MZ，或 FX/FY/FZ/MX/MY/MZ）");
                dofs.push_back(off + base);
            }
            if (dofs.empty())
                throw std::runtime_error("三维 *RELEASE 至少需要一个释放分量");
            for (int eid : parseElemRange3(es))
                for (int d : dofs) {
                    auto& v = pendingReleases[eid];
                    if (std::find(v.begin(), v.end(), d) == v.end())
                        v.push_back(d);
                }
        } else if (section == "*CLOAD") {
            int node,dof; double val; if (ss >> node >> dof >> val) m.loads.push_back({node,dof,val});
        } else if (section.rfind("*ELEMENT_LOAD", 0) == 0) {
            // <单元号|区间|逗号列表> <方向> <q1> <q2>，q 单位 N/m，沿 dir 指向 i/j 端。
            std::string es, dir; double q1 = 0.0, q2 = 0.0;
            if (!(ss >> es >> dir >> q1 >> q2))
                throw std::runtime_error("3D *ELEMENT_LOAD 行格式错误: " + line);
            for (int id : parseElemRange3(es))
                m.elemLoads.push_back({id, id, upperAscii3(dir), q1, q2});
        } else if (section.rfind("*TEMPERATURE", 0) == 0) {
            // 段式：整行如 "*TEMPERATURE 20" 时 "20" 已在 ss 之前被吞掉（见下方
            // 命令式分支）；这里只处理下一行单独给值的 *TEMPERATURE 段写法。
            double dT = 0.0;
            if (!(ss >> dT))
                throw std::runtime_error("3D *TEMPERATURE 行格式错误: " + line);
            m.uniformTemp = dT;
        } else if (section.rfind("*ELEMENT_TEMPERATURE", 0) == 0) {
            // <单元号|区间|逗号列表> <UNIFORM|GRADIENT> <dT ℃>。kind 与 2D 同。
            std::string es, kind; double dT = 0.0;
            if (!(ss >> es >> kind >> dT))
                throw std::runtime_error("3D *ELEMENT_TEMPERATURE 行格式错误: " + line);
            const std::string kk = upperAscii3(kind);
            if (kk != "UNIFORM" && kk != "GRADIENT")
                throw std::runtime_error("3D *ELEMENT_TEMPERATURE 未知 kind: " + kind);
            for (int id : parseElemRange3(es))
                m.elemTemps.push_back({id, kk, dT});
        } else if (section.rfind("*GRAVITY", 0) == 0) {
            // <gx> <gy> <gz>，第三列可省略（默认 0）。默认 0 表示关闭自重。
            double gx = 0.0, gy = 0.0, gz = 0.0;
            if (!(ss >> gx >> gy))
                throw std::runtime_error("3D *GRAVITY 行格式错误: " + line);
            ss >> gz;
            m.g = Vec3(gx, gy, gz);
        } else if (section.rfind("*SELF_WEIGHT", 0) == 0) {
            // <ALL|单元号> <RHO|MASS> <value>，旧格式兼容，与自动自重叠加。
            std::string who, rule; double val = 0.0;
            if (!(ss >> who >> rule >> val))
                throw std::runtime_error("3D *SELF_WEIGHT 行格式错误: " + line);
            Model3D::SelfWeight3D sw;
            sw.rule = upperAscii3(rule);
            sw.value = val;
            if (upperAscii3(who) == "ALL") sw.all = true;
            else sw.elem = std::stoi(who);
            m.selfWeights.push_back(sw);
        } else if (section == "*PRESTRESS_LOSS") {
            // 键名映射与 2D 共用 parsePrestressLossLine（唯一来源）。
            const auto [id, li] = parsePrestressLossLine(line);
            m.prestressLosses[id] = li;
        } else if (section == "*STAGE") {
            int id; if (ss >> id) {
                Model3D::Stage3D st; st.id=id;
                std::string kv;
                while (ss >> kv) {
                    if (kv.rfind("ACTIVE=",0)==0) {
                        std::string list=kv.substr(7);
                        std::stringstream ls(list); std::string tok;
                        while(std::getline(ls,tok,',')) st.activate.push_back(std::stoi(tok));
                    } else if (kv.rfind("DEACTIVE=",0)==0) {
                        std::string list=kv.substr(9);
                        std::stringstream ls(list); std::string tok;
                        while(std::getline(ls,tok,',')) st.deactivate.push_back(std::stoi(tok));
                    } else if (kv.rfind("DPHI=",0)==0) {
                        st.creepDphi = std::stod(kv.substr(5));
                    } else if (kv.rfind("TIME=",0)==0) {
                        st.time = std::stod(kv.substr(5));
                    } else if (kv.rfind("SECONDARY=",0)==0) {
                        const int v = std::stoi(kv.substr(10));
                        if (v != 0 && v != 1)
                            throw std::runtime_error(
                                "三维 *STAGE 的 SECONDARY= 只接受 0 或 1，收到「"
                                + kv.substr(10) + "」");
                        st.secondary = (v == 1);
                    } else if (kv.rfind("COUPLE=",0)==0) {
                        const int v = std::stoi(kv.substr(7));
                        if (v != 0 && v != 1)
                            throw std::runtime_error(
                                "三维 *STAGE 的 COUPLE= 只接受 0 或 1，收到「"
                                + kv.substr(7) + "」");
                        st.couple = (v == 1);
                    } else if (kv.rfind("BOND=",0)==0) {
                        const int v = std::stoi(kv.substr(5));
                        if (v != 0 && v != 1)
                            throw std::runtime_error(
                                "三维 *STAGE 的 BOND= 只接受 0 或 1，收到「"
                                + kv.substr(5) + "」");
                        st.bond = (v == 1);
                    } else if (kv.rfind("BONDL=",0)==0) {
                        st.bondL = std::stod(kv.substr(6));
                    } else if (kv.rfind("BONDS0=",0)==0) {
                        st.bondS0 = std::stod(kv.substr(7));
                    } else if (kv.rfind("BONDSU=",0)==0) {
                        st.bondSu = std::stod(kv.substr(7));
                    } else if (kv.rfind("CRACKHIST=",0)==0) {
                        const int v = std::stoi(kv.substr(10));
                        if (v != 0 && v != 1)
                            throw std::runtime_error(
                                "三维 *STAGE 的 CRACKHIST= 只接受 0 或 1，收到「"
                                + kv.substr(10) + "」");
                        st.crackHist = (v == 1);
                    } else if (kv.rfind("CE=",0)==0) {
                        // 分级顶推：CE=<id>:<δ>,<id>:<δ>;... 逐对「CE编号:数值」。
                        // 分隔符 ',' 与 ';' 都接受（规格允许 ';' 分隔多组），':'
                        // 分 id 与值。语义：线性 stage 写增量 δ；非线性 stage 由
                        // 内核累加为累计 Δ（见 solveModel3DStagesNonlinear）。
                        const std::string body = kv.substr(3);
                        std::string norm;
                        for (char ch : body) norm += (ch == ';') ? ',' : ch;
                        std::stringstream ls(norm); std::string pair;
                        while (std::getline(ls, pair, ',')) {
                            if (pair.empty()) continue;
                            const std::size_t c = pair.find(':');
                            if (c == std::string::npos)
                                throw std::runtime_error(
                                    "三维 *STAGE 的 CE= 需要写成 <CE编号>:<数值>，收到「"
                                    + pair + "」");
                            const int cid = std::stoi(pair.substr(0, c));
                            const double b = std::stod(pair.substr(c + 1));
                            st.ceConstants.push_back({cid, b});
                        }
                    } else if (kv.rfind("TENSION=",0)==0 || kv.rfind("L0=",0)==0) {
                        // TENSION=12:3.2e6,13:3.1e6
                        // L0=12:10.234,13:10.301
                        // 逐对"单元号:数值"。写成逗号分隔是为了让一行能表达
                        // "本阶段同时张拉这一对索"——斜拉桥对称悬臂施工的标准
                        // 动作，也是这个键存在的理由。
                        const bool isL0 = (kv.rfind("L0=",0)==0);
                        const std::string body = kv.substr(isL0 ? 3 : 8);
                        std::stringstream ls(body); std::string pair;
                        while (std::getline(ls, pair, ',')) {
                            if (pair.empty()) continue;
                            const std::size_t c = pair.find(':');
                            if (c == std::string::npos)
                                throw std::runtime_error(
                                    "三维 *STAGE 的 " + std::string(isL0 ? "L0=" : "TENSION=")
                                    + " 需要写成 <单元号>:<数值>，收到「" + pair + "」");
                            const int eid = std::stoi(pair.substr(0, c));
                            const double v = std::stod(pair.substr(c + 1));
                            if (isL0) st.unstrained.push_back({eid, v});
                            else      st.tensions.push_back({eid, v});
                        }
                    } else if (kv.rfind("PRESTRESS=",0)==0) {
                        // 两种写法（同一束只取其一，由值段是否含 '=' 自动判定）：
                        //   位置模式（直线筋，向后兼容）：
                        //     PRESTRESS=<elems>:<P>:<e>[:<loss>]
                        //   关键字模式（曲线筋用；S 为矢高，S=0 亦退化为直线筋）：
                        //     PRESTRESS=<elems>:P=<P>:E=<e>[:S=<矢高>][:LOSS=<loss>|:LOSSREF=<编号>][:AP=<m²>:EP=<Pa>][:EY=<m>|:EYPROFILE=<y0,y1,...>]
                        //     PRESTRESS=<elems>:P=<P>:PROFILE=<e0,e1,...>[:LOSS=...|:LOSSREF=...][:AP=<m²>:EP=<Pa>][:EY=<m>|:EYPROFILE=<y0,y1,...>]
                        //   AP=/EP= 必须成对给出（*STAGE COUPLE=1 组合截面协同刚度）；
                        //   *STAGE 另支持 COUPLE=0/1，默认 0（等价荷载口径，逐位不变）。
                        //   EY=/EYPROFILE= 为 B-6c 水平向偏心（局部 y 轴，m），
                        //   仅关键字模式支持且必须配合 COUPLE=1 与 AP=/EP=。
                        //   LOSS= 与 LOSSREF= 互斥：前者把总损失打包成一个比值，
                        //   后者引用 *PRESTRESS_LOSS 表按 JTG 3362-2018 §6.2 分项算。
                        //   elems：a-b 范围或逗号列表（连续梁单元，首尾即锚固端）
                        //   P：张拉控制力 N（正）；e：端部偏心 m（形心上方为正）
                        //   S：矢高 = 跨中偏心 − 端部偏心（向上为正；S<0 → 上拱）
                        //   loss：有效/张拉比，可选，缺省 1.0
                        // 一束一个 PRESTRESS=，束号按本阶段内出现顺序自动编。
                        const std::string body = kv.substr(10);
                        const std::size_t c1 = body.find(':');
                        if (c1 == std::string::npos)
                            throw std::runtime_error(
                                "三维 *STAGE 的 PRESTRESS= 需要写成 "
                                "<单元列表>:<P>:<e>[:<loss>] 或 "
                                "<单元列表>:P=...:(E=...[:S=...]|PROFILE=...)"
                                "[:LOSS=...|:LOSSREF=...]，收到「"
                                + body + "」");
                        const std::string elemsStr = body.substr(0, c1);
                        const std::string valStr = body.substr(c1 + 1);
                        Model3D::Prestress3D ps;
                        ps.id = static_cast<int>(st.prestresses.size()) + 1;
                        if (valStr.find('=') == std::string::npos) {
                            // 位置模式：<P>:<e>[:<loss>]
                            std::vector<std::string> parts;
                            std::stringstream ps2(valStr); std::string t;
                            while (std::getline(ps2, t, ':')) parts.push_back(t);
                            if (parts.size() < 2 || parts.size() > 3)
                                throw std::runtime_error(
                                    "三维 *STAGE 的 PRESTRESS= 位置模式需要 2~3 个数值 "
                                    "(<P>:<e>[:<loss>])，收到「" + valStr + "」");
                            ps.P = std::stod(parts[0]);
                            ps.e = std::stod(parts[1]);
                            ps.loss = (parts.size() == 3) ? std::stod(parts[2]) : 1.0;
                            ps.lossGiven = (parts.size() == 3);
                        } else {
                            // 关键字模式：P=...:(E=...[S=...] | PROFILE=...)[...]
                            std::stringstream vs(valStr); std::string tok;
                            bool hasP = false, hasE = false, hasS = false;
                            bool hasProfile = false, hasLossRef = false;
                            bool hasAp = false, hasEp = false;
                            bool hasEy = false, hasEyProfile = false;
                            while (std::getline(vs, tok, ':')) {
                                if (tok.empty()) continue;
                                const std::size_t eq = tok.find('=');
                                if (eq == std::string::npos)
                                    throw std::runtime_error(
                                        "三维 *STAGE 的 PRESTRESS= 关键字段需写成 "
                                        "KEY=VALUE，收到「" + tok + "」");
                                const std::string key = tok.substr(0, eq);
                                const std::string val = tok.substr(eq + 1);
                                if (key == "LOSSREF") {
                                    ps.lossRef = std::stoi(val);
                                    hasLossRef = true;
                                    continue;
                                }
                                if (key == "AP" || key == "EP") {
                                    const double v = std::stod(val);
                                    if (!std::isfinite(v) || v <= 0.0)
                                        throw std::runtime_error(
                                            "三维 *STAGE 的 PRESTRESS= 的 "
                                            + key + " 必须为正有限数");
                                    if (key == "AP") { ps.Ap = v; hasAp = true; }
                                    else { ps.Ep = v; hasEp = true; }
                                    continue;
                                }
                                if (key == "PROFILE") {
                                    if (hasProfile)
                                        throw std::runtime_error(
                                            "三维 *STAGE 的 PRESTRESS= 的 PROFILE 只能给一次");
                                    if (val.empty() || val.front() == ',' || val.back() == ',')
                                        throw std::runtime_error(
                                            "三维 *STAGE 的 PRESTRESS= 的 PROFILE 含空值");
                                    std::stringstream pv(val);
                                    std::string part;
                                    while (std::getline(pv, part, ',')) {
                                        if (part.empty())
                                            throw std::runtime_error(
                                                "三维 *STAGE 的 PRESTRESS= 的 PROFILE 含空值");
                                        const double ev = std::stod(part);
                                        if (!std::isfinite(ev))
                                            throw std::runtime_error(
                                                "三维 *STAGE 的 PRESTRESS= 的 PROFILE 含非有限偏心距");
                                        ps.profile.push_back(ev);
                                    }
                                    if (ps.profile.empty())
                                        throw std::runtime_error(
                                            "三维 *STAGE 的 PRESTRESS= 的 PROFILE 不能为空");
                                    hasProfile = true;
                                    continue;
                                }
                                if (key == "EYPROFILE") {
                                    if (hasEyProfile)
                                        throw std::runtime_error(
                                            "三维 *STAGE 的 PRESTRESS= 的 EYPROFILE 只能给一次");
                                    if (val.empty() || val.front() == ',' || val.back() == ',')
                                        throw std::runtime_error(
                                            "三维 *STAGE 的 PRESTRESS= 的 EYPROFILE 含空值");
                                    std::stringstream pv(val);
                                    std::string part;
                                    while (std::getline(pv, part, ',')) {
                                        if (part.empty())
                                            throw std::runtime_error(
                                                "三维 *STAGE 的 PRESTRESS= 的 EYPROFILE 含空值");
                                        const double ev = std::stod(part);
                                        if (!std::isfinite(ev))
                                            throw std::runtime_error(
                                                "三维 *STAGE 的 PRESTRESS= 的 EYPROFILE 含非有限偏心距");
                                        ps.eyProfile.push_back(ev);
                                    }
                                    if (ps.eyProfile.empty())
                                        throw std::runtime_error(
                                            "三维 *STAGE 的 PRESTRESS= 的 EYPROFILE 不能为空");
                                    ps.eyGiven = true;
                                    hasEyProfile = true;
                                    continue;
                                }
                                if (key == "EY") {
                                    const double v = std::stod(val);
                                    if (!std::isfinite(v))
                                        throw std::runtime_error(
                                            "三维 *STAGE 的 PRESTRESS= 的 EY 必须为有限数");
                                    ps.ey = v;
                                    ps.eyGiven = true;
                                    hasEy = true;
                                    continue;
                                }
                                const double v = std::stod(val);
                                if (key == "P")      { ps.P = v; hasP = true; }
                                else if (key == "E") { ps.e = v; hasE = true; }
                                else if (key == "S") { ps.s = v; hasS = true; }
                                else if (key == "LOSS") { ps.loss = v; ps.lossGiven = true; }
                                else throw std::runtime_error(
                                    "三维 *STAGE 的 PRESTRESS= 未知关键字「" + key
                                    + "」（支持 P/E/S/PROFILE/LOSS/LOSSREF/AP/EP/EY/EYPROFILE）");
                            }
                            if (hasAp != hasEp)
                                throw std::runtime_error(
                                    "三维 *STAGE 的 PRESTRESS= 的 AP= 与 EP= "
                                    "必须同时给出（组合截面协同刚度）");
                            if (!hasP || (!hasE && !hasProfile))
                                throw std::runtime_error(
                                    "三维 *STAGE 的 PRESTRESS= 关键字模式必须含 P= 与 E= 或 PROFILE=");
                            if (hasProfile && (hasE || hasS))
                                throw std::runtime_error(
                                    "三维 *STAGE 的 PRESTRESS= 的 PROFILE 与 E/S 互斥");
                            if (ps.lossGiven && hasLossRef)
                                throw std::runtime_error(
                                    "三维 *STAGE 的 PRESTRESS= 的 LOSS 与 LOSSREF "
                                    "只能指定一个（前者是总损失比，后者是分项损失表编号）");
                            if (hasLossRef && ps.lossRef <= 0)
                                throw std::runtime_error(
                                    "三维 *STAGE 的 PRESTRESS= 的 LOSSREF 必须为正整数");
                            if (hasEy && hasEyProfile)
                                throw std::runtime_error(
                                    "三维 *STAGE 的 PRESTRESS= 的 EY 与 EYPROFILE 只能指定一个");
                        }
                        std::stringstream es(elemsStr); std::string tok;
                        while (std::getline(es, tok, ',')) {
                            if (tok.empty()) continue;
                            const std::size_t d = tok.find('-');
                            if (d != std::string::npos) {
                                const int a = std::stoi(tok.substr(0, d));
                                const int b = std::stoi(tok.substr(d + 1));
                                for (int v = a; v <= b; ++v) ps.elems.push_back(v);
                            } else {
                                ps.elems.push_back(std::stoi(tok));
                            }
                        }
                        if (ps.elems.empty())
                            throw std::runtime_error(
                                "三维 *STAGE 的 PRESTRESS= 缺少有效单元列表");
                        if (!ps.profile.empty()
                                && ps.profile.size() != ps.elems.size() + 1)
                            throw std::runtime_error(
                                "三维 *STAGE 的 PRESTRESS= 的 PROFILE 点数必须等于"
                                " ELEM 链节点数（单元数+1）");
                        if (!ps.eyProfile.empty()
                                && ps.eyProfile.size() != ps.elems.size() + 1)
                            throw std::runtime_error(
                                "三维 *STAGE 的 PRESTRESS= 的 EYPROFILE 点数必须等于"
                                " ELEM 链节点数（单元数+1）");
                        st.prestresses.push_back(ps);
                    } else if (kv.rfind("PRESTRESS_OFF=",0)==0
                            || kv.rfind("PRESTRESS_ON=",0)==0) {
                        const bool isOff = (kv.rfind("PRESTRESS_OFF=",0)==0);
                        const std::string key = isOff ? "PRESTRESS_OFF" : "PRESTRESS_ON";
                        const std::string body = kv.substr(kv.find('=') + 1);
                        std::stringstream ls(body);
                        std::string pair;
                        while (std::getline(ls, pair, ',')) {
                            if (pair.empty()) continue;
                            const std::size_t c = pair.find(':');
                            if (c == std::string::npos)
                                throw std::runtime_error(
                                    "三维 *STAGE 的 " + key
                                    + " 需要写成 <张拉阶段>:<束号>，收到「" + pair + "」");
                            const int ts = std::stoi(pair.substr(0, c));
                            const int tid = std::stoi(pair.substr(c + 1));
                            if (ts <= 0 || tid <= 0)
                                throw std::runtime_error(
                                    "三维 *STAGE 的 " + key + " 阶段号与束号必须为正整数");
                            auto& dst = isOff ? st.prestressRelease : st.prestressReactivate;
                            const auto ref = std::make_pair(ts, tid);
                            if (std::find(dst.begin(), dst.end(), ref) != dst.end())
                                throw std::runtime_error(
                                    "三维 *STAGE 的 " + key + " 重复引用阶段束 " + pair);
                            dst.push_back(ref);
                        }
                    }
                }
                m.stages.push_back(st);
            }
        } else if (section == "*STAGE_BOUNDARY") {
            int stageId = 0;
            if (!(ss >> stageId))
                throw std::runtime_error("3D *STAGE_BOUNDARY 行格式错误: " + line);
            auto sit = std::find_if(m.stages.begin(), m.stages.end(),
                                    [stageId](const Model3D::Stage3D& s) { return s.id == stageId; });
            if (sit == m.stages.end())
                throw std::runtime_error("3D *STAGE_BOUNDARY 引用了不存在的阶段 "
                                         + std::to_string(stageId));
            int node = 0, d1 = 0, d2 = 0;
            double value = 0.0;
            bool hasNode = false, hasDof = false;
            std::string kv;
            while (ss >> kv) {
                if (kv.rfind("NODE=", 0) == 0) {
                    node = std::stoi(kv.substr(5)); hasNode = true;
                } else if (kv.rfind("DOF=", 0) == 0) {
                    const std::string ds = kv.substr(4);
                    const std::size_t dash = ds.find('-');
                    if (dash == std::string::npos) d1 = d2 = std::stoi(ds);
                    else { d1 = std::stoi(ds.substr(0, dash)); d2 = std::stoi(ds.substr(dash + 1)); }
                    hasDof = true;
                } else if (kv.rfind("VALUE=", 0) == 0) {
                    value = std::stod(kv.substr(6));
                    if (!std::isfinite(value))
                        throw std::runtime_error("3D *STAGE_BOUNDARY 的 VALUE 必须为有限数");
                } else {
                    throw std::runtime_error("3D *STAGE_BOUNDARY 未知字段: " + kv);
                }
            }
            if (!hasNode || !hasDof)
                throw std::runtime_error("3D *STAGE_BOUNDARY 需要 NODE= 与 DOF=");
            if (d1 <= 0 || d2 < d1 || d2 > 7)
                throw std::runtime_error("3D *STAGE_BOUNDARY 的 DOF 只允许 1~7");
            for (int d = d1; d <= d2; ++d)
                sit->addedConstraints.push_back({node, d, value, 0.0});
        } else if (section == "*STAGE_UNBOUNDARY") {
            int stageId = 0;
            if (!(ss >> stageId))
                throw std::runtime_error("3D *STAGE_UNBOUNDARY 行格式错误: " + line);
            auto sit = std::find_if(m.stages.begin(), m.stages.end(),
                                    [stageId](const Model3D::Stage3D& s) { return s.id == stageId; });
            if (sit == m.stages.end())
                throw std::runtime_error("3D *STAGE_UNBOUNDARY 引用了不存在的阶段 "
                                         + std::to_string(stageId));
            int node = 0, d1 = 0, d2 = 0;
            bool hasNode = false, hasDof = false;
            std::string kv;
            while (ss >> kv) {
                if (kv.rfind("NODE=", 0) == 0) {
                    node = std::stoi(kv.substr(5)); hasNode = true;
                } else if (kv.rfind("DOF=", 0) == 0) {
                    const std::string ds = kv.substr(4);
                    const std::size_t dash = ds.find('-');
                    if (dash == std::string::npos) d1 = d2 = std::stoi(ds);
                    else { d1 = std::stoi(ds.substr(0, dash)); d2 = std::stoi(ds.substr(dash + 1)); }
                    hasDof = true;
                } else {
                    throw std::runtime_error("3D *STAGE_UNBOUNDARY 未知字段: " + kv);
                }
            }
            if (!hasNode || !hasDof)
                throw std::runtime_error("3D *STAGE_UNBOUNDARY 需要 NODE= 与 DOF=");
            if (d1 <= 0 || d2 < d1 || d2 > 7)
                throw std::runtime_error("3D *STAGE_UNBOUNDARY 的 DOF 只允许 1~7");
            for (int d = d1; d <= d2; ++d)
                sit->removedConstraints.push_back({node, d});
        } else if (section == "*STAGE_UNLOAD") {
            int stageId = 0;
            if (!(ss >> stageId))
                throw std::runtime_error("3D *STAGE_UNLOAD 行格式错误: " + line);
            auto sit = std::find_if(m.stages.begin(), m.stages.end(),
                                    [stageId](const Model3D::Stage3D& s) { return s.id == stageId; });
            if (sit == m.stages.end())
                throw std::runtime_error("3D *STAGE_UNLOAD 引用了不存在的阶段 "
                                         + std::to_string(stageId));
            int node = 0, d1 = 0, d2 = 0;
            bool hasNode = false, hasDof = false, hasElem = false;
            std::vector<int> unloadElems;
            std::string kv;
            while (ss >> kv) {
                if (kv.rfind("NODE=", 0) == 0) {
                    node = std::stoi(kv.substr(5)); hasNode = true;
                } else if (kv.rfind("DOF=", 0) == 0) {
                    const std::string ds = kv.substr(4);
                    const std::size_t dash = ds.find('-');
                    if (dash == std::string::npos) d1 = d2 = std::stoi(ds);
                    else { d1 = std::stoi(ds.substr(0, dash)); d2 = std::stoi(ds.substr(dash + 1)); }
                    hasDof = true;
                } else if (kv.rfind("ELEM=", 0) == 0) {
                    unloadElems = parseElemRange3(kv.substr(5));
                    hasElem = true;
                } else {
                    throw std::runtime_error("3D *STAGE_UNLOAD 未知字段: " + kv);
                }
            }
            if (hasElem) {
                if (hasNode || hasDof)
                    throw std::runtime_error(
                        "3D *STAGE_UNLOAD 的 ELEM= 与 NODE=/DOF= 只能取一");
                if (unloadElems.empty())
                    throw std::runtime_error("3D *STAGE_UNLOAD 的 ELEM= 不能为空");
                for (int id : unloadElems) sit->unloadElems.push_back(id);
            } else {
                if (!hasNode || !hasDof)
                    throw std::runtime_error("3D *STAGE_UNLOAD 需要 NODE=/DOF= 或 ELEM=");
                if (d1 <= 0 || d2 < d1 || d2 > 7)
                    throw std::runtime_error("3D *STAGE_UNLOAD 的 DOF 只允许 1~7");
                for (int d = d1; d <= d2; ++d)
                    sit->unloadNodeDofs.push_back({node, d});
            }
        } else if (section == "*TEMP_SECTION") {
            int rid = 0; double z = 0.0, w = 0.0;
            if (!(ss >> rid >> z >> w))
                throw std::runtime_error("3D *TEMP_SECTION 行格式应为 <REAL号> <z> <width>: " + line);
            if (!std::isfinite(z) || !std::isfinite(w) || w < 0.0)
                throw std::runtime_error("3D *TEMP_SECTION 含非有限或负宽度: " + line);
            m.tempSectionWidths[rid].push_back({z, w});
        } else if (section == "*TEMP_PROFILE") {
            std::string who;
            if (!(ss >> who))
                throw std::runtime_error("3D *TEMP_PROFILE 行格式错误: " + line);
            Model3D::TempProfile3D tp;
            if (upperAscii3(who) == "ALL") tp.all = true;
            else tp.elems = parseElemRange3(who);
            std::string kv;
            while (ss >> kv) {
                const std::size_t eq = kv.find('=');
                if (eq == std::string::npos) continue;
                const std::string k = upperAscii3(kv.substr(0, eq));
                const double v = std::stod(kv.substr(eq + 1));
                if (!std::isfinite(v)) throw std::runtime_error("3D *TEMP_PROFILE 含非有限数");
                if (k == "T1") tp.T1 = v;
                else if (k == "T2") tp.T2 = v;
                else if (k == "A") tp.A = v;
                else if (k == "B") tp.B = v;
                else if (k == "H") tp.H = v;
            }
            if (tp.A <= 0.0 || (tp.B > 0.0 && tp.B < tp.A) || tp.H < 0.0)
                throw std::runtime_error("3D *TEMP_PROFILE 参数非法（需 A>0、B>=A、H>=0）");
            m.tempProfiles.push_back(tp);
        } else if (section == "*STAGE_TEMP_PROFILE") {
            int stageId = 0; std::string who;
            if (!(ss >> stageId >> who))
                throw std::runtime_error("3D *STAGE_TEMP_PROFILE 行格式错误: " + line);
            if (stageId < 1 || stageId > static_cast<int>(m.stages.size()))
                throw std::runtime_error("3D *STAGE_TEMP_PROFILE 引用了不存在的阶段 "
                                         + std::to_string(stageId));
            Model3D::TempProfile3D tp;
            if (upperAscii3(who) == "ALL") tp.all = true;
            else tp.elems = parseElemRange3(who);
            std::string kv;
            while (ss >> kv) {
                const std::size_t eq = kv.find('=');
                if (eq == std::string::npos) continue;
                const std::string k = upperAscii3(kv.substr(0, eq));
                const double v = std::stod(kv.substr(eq + 1));
                if (!std::isfinite(v)) throw std::runtime_error("3D *STAGE_TEMP_PROFILE 含非有限数");
                if (k == "T1") tp.T1 = v;
                else if (k == "T2") tp.T2 = v;
                else if (k == "A") tp.A = v;
                else if (k == "B") tp.B = v;
                else if (k == "H") tp.H = v;
            }
            if (tp.A <= 0.0 || (tp.B > 0.0 && tp.B < tp.A) || tp.H < 0.0)
                throw std::runtime_error("3D *STAGE_TEMP_PROFILE 参数非法（需 A>0、B>=A、H>=0）");
            m.stages[stageId - 1].tempProfiles.push_back(tp);
        } else if (section == "*STAGE_LOAD") {
            int stageId; std::string kv; ss >> stageId;
            int node=0,dof=0; double val=0;
            while (ss >> kv) {
                if (kv.rfind("NODE=",0)==0) node=std::stoi(kv.substr(5));
                else if (kv.rfind("DOF=",0)==0) dof=std::stoi(kv.substr(4));
                else if (kv.rfind("VALUE=",0)==0) val=std::stod(kv.substr(6));
            }
            if (stageId>=1 && stageId<=static_cast<int>(m.stages.size()))
                m.stages[stageId-1].loads.push_back({node,dof,val});
        } else if (section == "*STAGE_ELEMENT_LOAD") {
            // <阶段号> ELEM=<n|a-b|列表> DIR=<GX/GY/GZ/LX/LY/LZ> Q1=<N/m> Q2=<N/m>
            int stageId = 0;
            if (!(ss >> stageId))
                throw std::runtime_error("3D *STAGE_ELEMENT_LOAD 行格式错误: " + line);
            auto sit = std::find_if(m.stages.begin(), m.stages.end(),
                                    [stageId](const Model3D::Stage3D& s) { return s.id == stageId; });
            if (sit == m.stages.end())
                throw std::runtime_error("3D *STAGE_ELEMENT_LOAD 引用了不存在的阶段 "
                                         + std::to_string(stageId));
            std::string es, dir;
            double q1 = 0.0, q2 = 0.0;
            bool hasElem = false, hasDir = false, hasQ1 = false, hasQ2 = false;
            std::string kv;
            while (ss >> kv) {
                if (kv.rfind("ELEM=", 0) == 0) {
                    es = kv.substr(5); hasElem = true;
                } else if (kv.rfind("DIR=", 0) == 0) {
                    dir = upperAscii3(kv.substr(4)); hasDir = true;
                } else if (kv.rfind("Q1=", 0) == 0) {
                    q1 = std::stod(kv.substr(3)); hasQ1 = true;
                } else if (kv.rfind("Q2=", 0) == 0) {
                    q2 = std::stod(kv.substr(3)); hasQ2 = true;
                } else {
                    throw std::runtime_error("3D *STAGE_ELEMENT_LOAD 未知字段: " + kv);
                }
            }
            if (!hasElem || !hasDir || !hasQ1 || !hasQ2)
                throw std::runtime_error(
                    "3D *STAGE_ELEMENT_LOAD 需要 ELEM=、DIR=、Q1=、Q2=");
            if (!std::isfinite(q1) || !std::isfinite(q2))
                throw std::runtime_error("3D *STAGE_ELEMENT_LOAD 的 Q1/Q2 必须为有限数");
            if (dir != "GX" && dir != "GY" && dir != "GZ" &&
                dir != "LX" && dir != "LY" && dir != "LZ")
                throw std::runtime_error("3D *STAGE_ELEMENT_LOAD 的 DIR 不支持: " + dir +
                                         "（仅支持 GX/GY/GZ/LX/LY/LZ）");
            const auto elems = parseElemRange3(es);
            if (elems.empty())
                throw std::runtime_error("3D *STAGE_ELEMENT_LOAD 的 ELEM= 不能为空");
            for (int id : elems)
                sit->elemLoads.push_back({id, id, dir, q1, q2});
        } else if (section == "*STAGE_GRAVITY") {
            // <阶段号> GX=<gx> GY=<gy> GZ=<gz>（m/s^2；自本阶段起生效并延续）。
            int stageId = 0;
            if (!(ss >> stageId))
                throw std::runtime_error("3D *STAGE_GRAVITY 行格式错误: " + line);
            auto sit = std::find_if(m.stages.begin(), m.stages.end(),
                                    [stageId](const Model3D::Stage3D& s) { return s.id == stageId; });
            if (sit == m.stages.end())
                throw std::runtime_error("3D *STAGE_GRAVITY 引用了不存在的阶段 "
                                         + std::to_string(stageId));
            if (sit->hasGravity)
                throw std::runtime_error("3D *STAGE_GRAVITY 阶段 " + std::to_string(stageId)
                                         + " 重复定义");
            double gx = 0.0, gy = 0.0, gz = 0.0;
            bool hasGx = false, hasGy = false, hasGz = false;
            std::string kv;
            while (ss >> kv) {
                if (kv.rfind("GX=", 0) == 0) {
                    gx = std::stod(kv.substr(3)); hasGx = true;
                } else if (kv.rfind("GY=", 0) == 0) {
                    gy = std::stod(kv.substr(3)); hasGy = true;
                } else if (kv.rfind("GZ=", 0) == 0) {
                    gz = std::stod(kv.substr(3)); hasGz = true;
                } else {
                    throw std::runtime_error("3D *STAGE_GRAVITY 未知字段: " + kv);
                }
            }
            if (!hasGx || !hasGy || !hasGz)
                throw std::runtime_error("3D *STAGE_GRAVITY 需要 GX=、GY=、GZ=");
            if (!std::isfinite(gx) || !std::isfinite(gy) || !std::isfinite(gz))
                throw std::runtime_error("3D *STAGE_GRAVITY 含非有限数");
            sit->hasGravity = true;
            sit->gravity = Vec3(gx, gy, gz);
        } else if (section == "*STAGE_SELF_WEIGHT") {
            // <阶段号> ELEM=<ALL|n|a-b|列表> RULE=<RHO|MASS> VALUE=<value>
            int stageId = 0;
            if (!(ss >> stageId))
                throw std::runtime_error("3D *STAGE_SELF_WEIGHT 行格式错误: " + line);
            auto sit = std::find_if(m.stages.begin(), m.stages.end(),
                                    [stageId](const Model3D::Stage3D& s) { return s.id == stageId; });
            if (sit == m.stages.end())
                throw std::runtime_error("3D *STAGE_SELF_WEIGHT 引用了不存在的阶段 "
                                         + std::to_string(stageId));
            std::string es, rule;
            double value = 0.0;
            bool hasElem = false, hasRule = false, hasValue = false;
            std::string kv;
            while (ss >> kv) {
                if (kv.rfind("ELEM=", 0) == 0) {
                    es = kv.substr(5); hasElem = true;
                } else if (kv.rfind("RULE=", 0) == 0) {
                    rule = upperAscii3(kv.substr(5)); hasRule = true;
                } else if (kv.rfind("VALUE=", 0) == 0) {
                    value = std::stod(kv.substr(6)); hasValue = true;
                } else {
                    throw std::runtime_error("3D *STAGE_SELF_WEIGHT 未知字段: " + kv);
                }
            }
            if (!hasElem || !hasRule || !hasValue)
                throw std::runtime_error(
                    "3D *STAGE_SELF_WEIGHT 需要 ELEM=、RULE=、VALUE=");
            if (!std::isfinite(value))
                throw std::runtime_error("3D *STAGE_SELF_WEIGHT 的 VALUE 必须为有限数");
            if (rule != "RHO" && rule != "MASS")
                throw std::runtime_error("3D *STAGE_SELF_WEIGHT 的 RULE 不支持: " + rule
                                         + "（仅支持 RHO/MASS）");
            Model3D::SelfWeight3D sw;
            sw.rule = rule;
            sw.value = value;
            if (upperAscii3(es) == "ALL") {
                sw.all = true;
                sit->selfWeights.push_back(sw);
            } else {
                const auto elems = parseElemRange3(es);
                if (elems.empty())
                    throw std::runtime_error("3D *STAGE_SELF_WEIGHT 的 ELEM= 不能为空");
                std::set<int> seen;
                for (int id : elems) {
                    if (id <= 0)
                        throw std::runtime_error(
                            "3D *STAGE_SELF_WEIGHT 的单元号必须为正整数");
                    if (!seen.insert(id).second)
                        throw std::runtime_error(
                            "3D *STAGE_SELF_WEIGHT 的 ELEM= 含重复单元 "
                            + std::to_string(id));
                    sw.all = false;
                    sw.elem = id;
                    sit->selfWeights.push_back(sw);
                }
            }
        } else if (section == "*STAGE_TEMPERATURE") {
            // <阶段号> DT=<dT ℃>：本阶段均匀温度增量（作用于本阶段已激活单元）。
            int stageId = 0;
            if (!(ss >> stageId))
                throw std::runtime_error("3D *STAGE_TEMPERATURE 行格式错误: " + line);
            auto sit = std::find_if(m.stages.begin(), m.stages.end(),
                                    [stageId](const Model3D::Stage3D& s) { return s.id == stageId; });
            if (sit == m.stages.end())
                throw std::runtime_error("3D *STAGE_TEMPERATURE 引用了不存在的阶段 "
                                         + std::to_string(stageId));
            if (sit->hasUniformTemp)
                throw std::runtime_error("3D *STAGE_TEMPERATURE 阶段 " + std::to_string(stageId)
                                         + " 重复定义");
            double dT = 0.0;
            bool hasDT = false;
            std::string kv;
            while (ss >> kv) {
                if (kv.rfind("DT=", 0) == 0) {
                    dT = std::stod(kv.substr(3)); hasDT = true;
                } else {
                    throw std::runtime_error("3D *STAGE_TEMPERATURE 未知字段: " + kv);
                }
            }
            if (!hasDT)
                throw std::runtime_error("3D *STAGE_TEMPERATURE 需要 DT=");
            if (!std::isfinite(dT))
                throw std::runtime_error("3D *STAGE_TEMPERATURE 含非有限数");
            sit->hasUniformTemp = true;
            sit->uniformTemp = dT;
        } else if (section == "*STAGE_ELEMENT_TEMPERATURE") {
            // <阶段号> ELEM=<单元/区间/列表> KIND=<UNIFORM|GRADIENT> DT=<dT ℃>
            int stageId = 0;
            if (!(ss >> stageId))
                throw std::runtime_error("3D *STAGE_ELEMENT_TEMPERATURE 行格式错误: " + line);
            auto sit = std::find_if(m.stages.begin(), m.stages.end(),
                                    [stageId](const Model3D::Stage3D& s) { return s.id == stageId; });
            if (sit == m.stages.end())
                throw std::runtime_error("3D *STAGE_ELEMENT_TEMPERATURE 引用了不存在的阶段 "
                                         + std::to_string(stageId));
            std::string es, kind;
            double dT = 0.0;
            bool hasElem = false, hasKind = false, hasDT = false;
            std::string kv;
            while (ss >> kv) {
                if (kv.rfind("ELEM=", 0) == 0) {
                    es = kv.substr(5); hasElem = true;
                } else if (kv.rfind("KIND=", 0) == 0) {
                    kind = upperAscii3(kv.substr(5)); hasKind = true;
                } else if (kv.rfind("DT=", 0) == 0) {
                    dT = std::stod(kv.substr(3)); hasDT = true;
                } else {
                    throw std::runtime_error("3D *STAGE_ELEMENT_TEMPERATURE 未知字段: " + kv);
                }
            }
            if (!hasElem || !hasKind || !hasDT)
                throw std::runtime_error(
                    "3D *STAGE_ELEMENT_TEMPERATURE 需要 ELEM=、KIND=、DT=");
            if (!std::isfinite(dT))
                throw std::runtime_error("3D *STAGE_ELEMENT_TEMPERATURE 的 DT 必须为有限数");
            if (kind != "UNIFORM" && kind != "GRADIENT")
                throw std::runtime_error("3D *STAGE_ELEMENT_TEMPERATURE 的 KIND 不支持: "
                                         + kind + "（仅 UNIFORM/GRADIENT）");
            if (upperAscii3(es) == "ALL")
                throw std::runtime_error(
                    "3D *STAGE_ELEMENT_TEMPERATURE 的 ELEM= 不支持 ALL；"
                    "全单元均匀温度请用 *STAGE_TEMPERATURE");
            const auto elems = parseElemRange3(es);
            if (elems.empty())
                throw std::runtime_error("3D *STAGE_ELEMENT_TEMPERATURE 的 ELEM= 不能为空");
            std::set<int> seen;
            for (int id : elems) {
                if (id <= 0)
                    throw std::runtime_error(
                        "3D *STAGE_ELEMENT_TEMPERATURE 的单元号必须为正整数");
                if (!seen.insert(id).second)
                    throw std::runtime_error(
                        "3D *STAGE_ELEMENT_TEMPERATURE 的 ELEM= 含重复单元 "
                        + std::to_string(id));
                sit->elemTemps.push_back({id, kind, dT});
            }
        } else if (section == "*INFLUENCE_3D") {
            int node,dof; if (ss >> node >> dof) m.influences.push_back({node,dof});
        } else if (section == "*ELEMENT_INFLUENCE_3D") {
            int elem; if (ss >> elem) m.elementInfluences.push_back({elem});
        } else if (section == "*CE") {
            Model3D::ConstraintEquation ce;
            if (!(ss >> ce.id >> ce.constant))
                throw std::runtime_error("CE 行格式错误: " + line);
            int node = 0, dof = 0;
            double coef = 0.0;
            while (ss >> node >> dof >> coef) {
                if (dof < 1 || dof > 6)
                    throw std::runtime_error("CE 自由度必须在 1~6 之间");
                ce.terms.push_back({node, dof, coef});
            }
            if (ce.terms.empty())
                throw std::runtime_error("CE 至少需要一个自由度项");
            m.ces.push_back(ce);
        } else if (section == "*LANE_3D") {
            std::string kv;
            std::string nodes;
            Model3D::Lane3D lane;
            while (ss >> kv) {
                if (kv.rfind("NODES=",0)==0) nodes=kv.substr(6);
                else if (kv.rfind("Q=",0)==0) lane.q=std::stod(kv.substr(2));
                else if (kv.rfind("P=",0)==0) lane.p=std::stod(kv.substr(2));
                else if (kv.rfind("DOF=",0)==0) lane.dof=std::stoi(kv.substr(4));
                else if (kv.rfind("REDUCTION=",0)==0) lane.reduction=std::stod(kv.substr(10));
                else if (kv.rfind("IMPACT=",0)==0) lane.impact=std::stod(kv.substr(7));
                else if (kv.rfind("CODE=",0)==0) lane.autoCode = (kv.substr(5)=="JTG_D60");
                else if (kv.rfind("LANE_COUNT=",0)==0) lane.laneCount=std::stoi(kv.substr(11));
                else if (kv.rfind("ECCENTRICITY=",0)==0) lane.eccentricity=std::stod(kv.substr(13));
            }
            std::stringstream ns(nodes); std::string tok;
            while(std::getline(ns,tok,',')) if(!tok.empty()) lane.nodes.push_back(std::stoi(tok));
            m.lanes.push_back(lane);
        } else if (section == "*LANE_SURFACE_3D") {
            std::string kv, xn, yn;
            while (ss >> kv) {
                if (kv.rfind("X_NODES=",0)==0) xn=kv.substr(8);
                else if (kv.rfind("Y_NODES=",0)==0) yn=kv.substr(8);
                else if (kv.rfind("Q=",0)==0) m.laneSurface.q=std::stod(kv.substr(2));
                else if (kv.rfind("P=",0)==0) m.laneSurface.p=std::stod(kv.substr(2));
                else if (kv.rfind("DOF=",0)==0) m.laneSurface.dof=std::stoi(kv.substr(4));
                else if (kv.rfind("REDUCTION=",0)==0) m.laneSurface.reduction=std::stod(kv.substr(10));
                else if (kv.rfind("LANE_COUNT=",0)==0) m.laneSurface.laneCount=std::stoi(kv.substr(11));
                else if (kv.rfind("IMPACT=",0)==0) m.laneSurface.impact=std::stod(kv.substr(7));
                else if (kv.rfind("CODE=",0)==0) m.laneSurface.autoCode = (kv.substr(5)=="JTG_D60");
            }
            auto fill=[&](const std::string& s, std::vector<int>& out){
                std::stringstream ls(s); std::string tok;
                while(std::getline(ls,tok,',')) if(!tok.empty()) out.push_back(std::stoi(tok));
            };
            fill(xn,m.laneSurface.xNodes); fill(yn,m.laneSurface.yNodes);
        }
    }
    // 整份文件读完后才把 LOSSREF 换成有效比，使 *PRESTRESS_LOSS 写在
    // *STAGE 之前或之后都能引用。只给 LOSS= 的束不进这条路径。
    //
    // 阶段增量法用 solveModel3DStages 手工构造 mc（只拷贝 loads = st.loads），
    // 新荷载字段不会自动带过去。这里显式拒绝，避免"写进去了却静默不生效"——
    // 这是 3D 内核历史上最坑的一类问题。需要阶段荷载时请用 *STAGE_LOAD。
    // 只受拉与阶段的冲突优先于顶层荷载检查：即使模型同时带了顶层
    // *CLOAD，也应直接提示改走 cable_stayed 共转列式内核，而不是先报
    // 顶层荷载混用。
    if (m.cableTensionOnly && !m.stages.empty())
        throw std::runtime_error(
            "*CABLE_TENSION_ONLY 只适用于无阶段静力线性模型；"
            "施工阶段张拉/成桥态请走 cable_stayed 共转列式内核");

    if (!m.stages.empty() &&
        (!m.loads.empty() || !m.elemLoads.empty() || !m.selfWeights.empty() ||
         m.g.squaredNorm() > 0.0 ||
         m.uniformTemp != 0.0 || !m.elemTemps.empty() || !m.tempProfiles.empty()))
        throw std::runtime_error(
            "3D 阶段求解不接受顶层 *CLOAD / *ELEMENT_LOAD / *GRAVITY / *SELF_WEIGHT / *TEMPERATURE / "
            "*ELEMENT_TEMPERATURE / 顶层 *TEMP_PROFILE；阶段分布荷载请用逐阶段 "
            "*STAGE_LOAD / *STAGE_ELEMENT_LOAD，阶段重力/自重请用 *STAGE_GRAVITY / *STAGE_SELF_WEIGHT，"
            "阶段温度请用 *STAGE_TEMPERATURE / *STAGE_ELEMENT_TEMPERATURE，"
            "温度梯度请用 *STAGE_TEMP_PROFILE 按阶段表达");
    for (auto& [eid, dofs] : pendingReleases) {
        auto it = std::find_if(m.elements.begin(), m.elements.end(),
            [eid](const Element3D& e) { return e.id == eid; });
        if (it == m.elements.end())
            throw std::runtime_error(
                "三维 *RELEASE 引用了不存在的单元 " + std::to_string(eid));
        if (it->type != "BEAM")
            throw std::runtime_error(
                "三维 *RELEASE 仅支持 BEAM 单元（BEAM7 暂不支持）；单元 "
                + std::to_string(eid) + " 是 " + it->type);
        std::sort(dofs.begin(), dofs.end());
        it->releases = dofs;
    }
    // 阶段支座增减：按内核阶段局部语义校核节点/DOF/重复项，解除项必须命中
    // 基础 *BOUNDARY，新增项不得与未解除的基础约束冲突（同阶段先解除再新增允许）。
    {
        std::set<int> beam7Nodes;
        for (const auto& e : m.elements)
            if (e.type == "BEAM7") { beam7Nodes.insert(e.n1); beam7Nodes.insert(e.n2); }
        auto maxDof = [&](int node) { return beam7Nodes.count(node) ? 7 : 6; };
        std::set<std::pair<int, int>> baseDofs;
        for (const auto& c : m.constraints) baseDofs.insert({c.node, c.dof});
        for (const auto& st : m.stages) {
            std::set<std::pair<int, int>> removed, added;
            for (const auto& p : st.removedConstraints) {
                if (!m.nodes.count(p.first))
                    throw std::runtime_error("三维 *STAGE_UNBOUNDARY 引用了不存在的节点 "
                                             + std::to_string(p.first));
                if (p.second < 1 || p.second > maxDof(p.first))
                    throw std::runtime_error("三维 *STAGE_UNBOUNDARY 的 DOF 超出节点自由度范围");
                if (!removed.insert(p).second)
                    throw std::runtime_error("三维 *STAGE_UNBOUNDARY 重复解除节点 "
                                             + std::to_string(p.first) + " DOF"
                                             + std::to_string(p.second));
                if (!baseDofs.count(p))
                    throw std::runtime_error(
                        "三维 *STAGE_UNBOUNDARY 解除的约束不存在于基础 *BOUNDARY；"
                        "*STAGE_BOUNDARY 仅本阶段有效，临时支墩应先写入基础约束");
            }
            for (const auto& c : st.addedConstraints) {
                if (!m.nodes.count(c.node))
                    throw std::runtime_error("三维 *STAGE_BOUNDARY 引用了不存在的节点 "
                                             + std::to_string(c.node));
                if (c.dof < 1 || c.dof > maxDof(c.node))
                    throw std::runtime_error("三维 *STAGE_BOUNDARY 的 DOF 超出节点自由度范围");
                if (!std::isfinite(c.value))
                    throw std::runtime_error("三维 *STAGE_BOUNDARY 的 VALUE 必须为有限数");
                const std::pair<int, int> p{c.node, c.dof};
                if (!added.insert(p).second)
                    throw std::runtime_error("三维 *STAGE_BOUNDARY 重复新增节点 "
                                             + std::to_string(c.node) + " DOF"
                                             + std::to_string(c.dof));
                if (baseDofs.count(p) && !removed.count(p))
                    throw std::runtime_error(
                        "三维 *STAGE_BOUNDARY 新增约束已存在于基础 *BOUNDARY；"
                        "如需替换请在同一阶段同时加入 *STAGE_UNBOUNDARY");
            }
            std::set<std::pair<int, int>> unloaded;
            for (const auto& p : st.unloadNodeDofs) {
                if (!m.nodes.count(p.first))
                    throw std::runtime_error("三维 *STAGE_UNLOAD 引用了不存在的节点 "
                                             + std::to_string(p.first));
                if (p.second < 1 || p.second > maxDof(p.first))
                    throw std::runtime_error("三维 *STAGE_UNLOAD 的 DOF 超出节点自由度范围");
                if (!unloaded.insert(p).second)
                    throw std::runtime_error("三维 *STAGE_UNLOAD 重复卸荷节点 "
                                             + std::to_string(p.first) + " DOF"
                                             + std::to_string(p.second));
            }
            std::set<int> unloadedElems;
            for (int eid : st.unloadElems) {
                auto it = std::find_if(
                    m.elements.begin(), m.elements.end(),
                    [eid](const Element3D& e) { return e.id == eid; });
                if (it == m.elements.end())
                    throw std::runtime_error(
                        "三维 *STAGE_UNLOAD ELEM= 引用了不存在的单元 "
                        + std::to_string(eid));
                if (!unloadedElems.insert(eid).second)
                    throw std::runtime_error(
                        "三维 *STAGE_UNLOAD 重复卸荷单元 " + std::to_string(eid));
            }
            for (const auto& rawEl : st.elemLoads) {
                if (!std::isfinite(rawEl.q1) || !std::isfinite(rawEl.q2))
                    throw std::runtime_error(
                        "三维 *STAGE_ELEMENT_LOAD 的 Q1/Q2 必须为有限数");
                const std::string d = upperAscii3(rawEl.dir);
                if (d != "GX" && d != "GY" && d != "GZ" &&
                    d != "LX" && d != "LY" && d != "LZ")
                    throw std::runtime_error(
                        "三维 *STAGE_ELEMENT_LOAD 的 DIR 不支持: " + rawEl.dir);
                const int lo = std::min(rawEl.e1, rawEl.e2);
                const int hi = std::max(rawEl.e1, rawEl.e2);
                if (lo <= 0)
                    throw std::runtime_error(
                        "三维 *STAGE_ELEMENT_LOAD 的单元号必须为正整数");
                for (int eid = lo; eid <= hi; ++eid) {
                    auto it = std::find_if(
                        m.elements.begin(), m.elements.end(),
                        [eid](const Element3D& e) { return e.id == eid; });
                    if (it == m.elements.end())
                        throw std::runtime_error(
                            "三维 *STAGE_ELEMENT_LOAD 引用了不存在的单元 "
                            + std::to_string(eid));
                    if (it->type != "BEAM" && it->type != "TRUSS" &&
                        it->type != "CABLE")
                        throw std::runtime_error(
                            "三维 *STAGE_ELEMENT_LOAD 仅支持 BEAM/TRUSS/CABLE 单元；单元 "
                            + std::to_string(eid) + " 是 " + it->type);
                }
            }
        }
    }
    // 阶段重力/自重引用完整性：显式自重的单元必须存在、为可分布加载的
    // BEAM/TRUSS/CABLE 且在本阶段已激活；显式自重规则必须有非零当前重力。
    {
        std::map<int, std::size_t> eIdx;
        for (std::size_t i = 0; i < m.elements.size(); ++i)
            eIdx[m.elements[i].id] = i;
        std::vector<char> active(m.elements.size(), 0);
        Vec3 curG(0.0, 0.0, 0.0);
        for (const auto& st : m.stages) {
            for (int id : st.activate) {
                auto it = eIdx.find(id);
                if (it != eIdx.end()) active[it->second] = 1;
            }
            for (int id : st.deactivate) {
                auto it = eIdx.find(id);
                if (it != eIdx.end()) active[it->second] = 0;
            }
            if (st.hasGravity) curG = st.gravity;
            for (const auto& sw : st.selfWeights) {
                if (sw.rule != "RHO" && sw.rule != "MASS")
                    throw std::runtime_error(
                        "三维 *STAGE_SELF_WEIGHT 的 RULE 不支持: " + sw.rule);
                if (!std::isfinite(sw.value))
                    throw std::runtime_error("三维 *STAGE_SELF_WEIGHT 的 VALUE 必须为有限数");
                if (sw.all) continue;
                if (sw.elem <= 0)
                    throw std::runtime_error("三维 *STAGE_SELF_WEIGHT 的单元号必须为正整数");
                auto it = eIdx.find(sw.elem);
                if (it == eIdx.end())
                    throw std::runtime_error("三维 *STAGE_SELF_WEIGHT 引用了不存在的单元 "
                                             + std::to_string(sw.elem));
                const Element3D& e = m.elements[it->second];
                if (e.type != "BEAM" && e.type != "TRUSS" && e.type != "CABLE")
                    throw std::runtime_error(
                        "三维 *STAGE_SELF_WEIGHT 仅支持 BEAM/TRUSS/CABLE 单元；单元 "
                        + std::to_string(sw.elem) + " 是 " + e.type);
                if (!active[it->second])
                    throw std::runtime_error(
                        "三维 *STAGE_SELF_WEIGHT 引用了本阶段未激活的单元 "
                        + std::to_string(sw.elem));
            }
            if (!st.selfWeights.empty() && !(curG.norm() > 0.0))
                throw std::runtime_error(
                    "三维 *STAGE_SELF_WEIGHT 需要在本阶段或更早阶段给出非零 *STAGE_GRAVITY");
            if (st.hasUniformTemp) {
                if (!std::isfinite(st.uniformTemp))
                    throw std::runtime_error("三维 *STAGE_TEMPERATURE 的 DT 必须为有限数");
                if (st.uniformTemp != 0.0) {
                    for (std::size_t i = 0; i < m.elements.size(); ++i)
                        if (active[i] && m.elements[i].type == "BEAM7"
                                && m.elements[i].alpha != 0.0)
                            throw std::runtime_error(
                                "三维 *STAGE_TEMPERATURE 暂不支持 BEAM7 单元 "
                                + std::to_string(m.elements[i].id));
                }
            }
            for (const auto& et : st.elemTemps) {
                const std::string kk = upperAscii3(et.kind);
                if (kk != "UNIFORM" && kk != "GRADIENT")
                    throw std::runtime_error(
                        "三维 *STAGE_ELEMENT_TEMPERATURE 未知 KIND: " + et.kind);
                if (!std::isfinite(et.dT))
                    throw std::runtime_error(
                        "三维 *STAGE_ELEMENT_TEMPERATURE 的 DT 必须为有限数");
                if (et.elem <= 0)
                    throw std::runtime_error(
                        "三维 *STAGE_ELEMENT_TEMPERATURE 的单元号必须为正整数");
                auto it = eIdx.find(et.elem);
                if (it == eIdx.end())
                    throw std::runtime_error(
                        "三维 *STAGE_ELEMENT_TEMPERATURE 引用了不存在的单元 "
                        + std::to_string(et.elem));
                const Element3D& e = m.elements[it->second];
                if (e.type != "BEAM" && e.type != "TRUSS" && e.type != "CABLE")
                    throw std::runtime_error(
                        "三维 *STAGE_ELEMENT_TEMPERATURE 仅支持 BEAM/TRUSS/CABLE；单元 "
                        + std::to_string(et.elem) + " 是 " + e.type);
                if (kk == "GRADIENT" && e.type != "BEAM")
                    throw std::runtime_error(
                        "三维 *STAGE_ELEMENT_TEMPERATURE 的 GRADIENT 只支持 BEAM 单元；单元 "
                        + std::to_string(et.elem) + " 是 " + e.type);
                if (!active[it->second])
                    throw std::runtime_error(
                        "三维 *STAGE_ELEMENT_TEMPERATURE 引用了本阶段未激活的单元 "
                        + std::to_string(et.elem));
            }
        }
    }
    // 温度梯度选择器引用完整性（阶段内/顶层都检查）并拒绝非 BEAM 的显式选择。
    auto validateProfiles = [&](const std::vector<Model3D::TempProfile3D>& list) {
        for (const auto& tp : list) {
            if (tp.all) continue;
            for (int id : tp.elems) {
                const auto it = std::find_if(m.elements.begin(), m.elements.end(),
                    [id](const Element3D& e) { return e.id == id; });
                if (it == m.elements.end())
                    throw std::runtime_error("3D *TEMP_PROFILE 引用了不存在的单元 " + std::to_string(id));
                if (it->type != "BEAM")
                    throw std::runtime_error("3D *TEMP_PROFILE 只支持 BEAM 单元；单元 "
                                             + std::to_string(id) + " 是 " + it->type);
            }
        }
    };
    if (loopOn)
        throw std::runtime_error("*DO 缺少匹配的 *ENDDO");
    validateProfiles(m.tempProfiles);
    for (const auto& st : m.stages) validateProfiles(st.tempProfiles);
    resolvePrestressLosses3D(m);
    applyJtgD60LaneLoads(m);
    if (m.k0CreepCouple) {
        bool hasK0 = false;
        for (const auto& e : m.elements)
            if (e.k0y != 0.0 || e.k0z != 0.0) { hasK0 = true; break; }
        if (!hasK0)
            throw std::runtime_error(
                "K0COUPLE=1 要求至少有一个 BEAM 单元给了 K0Y/K0Z，否则没有可耦合的 κ0");
    }
    if (m.cableTensionOnly) {
        bool anyCable = false;
        for (const auto& e : m.elements) {
            if (e.type != "CABLE") continue;
            anyCable = true;
            if (e.w > 0.0 || e.L0 > 0.0)
                throw std::runtime_error(
                    "*CABLE_TENSION_ONLY 不接受带垂度 W= / 无应力索长 L0= 的 CABLE 单元 "
                    + std::to_string(e.id) + "：线性只受拉路径无垂度/Ernst 等效模量，"
                    "请走 cable_stayed 共转列式内核");
        }
        if (!anyCable)
            throw std::runtime_error("*CABLE_TENSION_ONLY 要求模型至少含一根 CABLE 单元");
    }

    // B-6d：*STAGE BOND=1 完整性校验（默认 BOND=0 时完全不进入）。
    for (const auto& st : m.stages) {
        const std::string stag = "三维 *STAGE " + std::to_string(st.id) + " ";
        if (!st.bond) {
            if (st.bondL != 0.0 || st.bondS0 != 0.0 || st.bondSu != 0.0)
                throw std::runtime_error(stag + "给出 BONDL/BONDS0/BONDSU 但未开启 BOND=1");
            if (st.crackHist)
                throw std::runtime_error(stag
                    + "CRACKHIST=1 必须与 BOND=1 同时使用（累计开裂比只作用于"
                    "粘结滑移链路）");
            continue;
        }
        if (st.crackHist && st.id <= 1)
            throw std::runtime_error(stag
                + "CRACKHIST=1 需要至少一个先行阶段提供累计开裂历史"
                "（首个阶段没有历史可累计，用 BOND=1 即可）");
        if (!st.couple)
            throw std::runtime_error(stag + "BOND=1 必须与 COUPLE=1 同时使用");
        if (!(st.bondL > 0.0) || !std::isfinite(st.bondL)
                || !(st.bondS0 > 0.0) || !std::isfinite(st.bondS0)
                || !(st.bondSu > st.bondS0) || !std::isfinite(st.bondSu))
            throw std::runtime_error(stag
                + "BOND=1 需要 BONDL>0 且 0<BONDS0<BONDSU（均为有限数）");
    }
    if (std::any_of(m.stages.begin(), m.stages.end(),
            [](const Model3D::Stage3D& s) { return s.bond; })) {
        bool hasCrackConcrete = false;
        for (const auto& e : m.elements)
            if ((e.type == "BEAM" || e.type == "BEAM7")
                    && e.matKind == "CONCRETE" && e.matFt > 0.0) {
                hasCrackConcrete = true;
                break;
            }
        if (!hasCrackConcrete)
            throw std::runtime_error(
                "三维 *STAGE BOND=1 要求至少一根梁单元给出 MATKIND=CONCRETE 与 MATFT>0"
                "（开裂本构判据）");
    }

    return m;
}

} // namespace fem
