// plating_solver.cpp
//
// 停镀再上电实镀量求解器：无量纲一维扩散方程  dc/dt = d2c/dx2
//
// 域: x in (0,1)。x=0 为电极表面（沉积侧），x=1 为补液侧（固定 c_R=1）。
// 物理参数全部无量纲化为 1：液层厚度 L=1、扩散系数 D=1、初浓度 c0=1、
// 补液侧固定浓度 c_R=1。
//
// 电极边界的互补（obstacle / Signorini）条件：
//   - 表面“有料”（表面浓度 c_s > 0）时按设定通量 J_set 沉积：
//       -D dc/dx|x=0 = J_set            （Neumann）
//   - 表面“耗尽”（c_s = 0）时按扩散能供给的极限通量沉积：
//       c(0,t) = 0, 实际 J = -D dc/dx   （Dirichlet，必有 J <= J_set）
//   且全程 0 <= J_actual <= J_set，浓度全程非负。
//
// 数值方法：单元中心有限体积 + 隐式 Euler，每步解三对角方程组（Thomas）。
// N 个等宽全单元铺满 [0,1]，dx=1/N，单元 i 中心 (i+0.5)dx；两端单元的
// 外侧面即物理边界，中心到边界面距离 dx/2。时间步长按网格分档：粗网格
// (N<256) 取 dt=dx^2/4（r=0.25），细网格固定 dt=1e-4。隐式 Euler 对
// 任意 r 的系数矩阵均为 M 矩阵，离散极值原理保证浓度全程非负。
//
// 离散方程（单位面积，D=1，体积均为 dx）：
//   内部 i    : (1+2r)c_i - r c_{i-1} - r c_{i+1} = old_i
//   左 Neumann: (1+ r)c_0 - r c_1 = old_0 - r*dx*J_set
//   左 c_s=0  : (1+3r)c_0 - r c_1 = old_0，实际 J = 2 c_0/dx
//   右 c_R=1  : (1+3r)c_{N-1} - r c_{N-2} = old_{N-1} + 2r，
//               补液进入通量 J_R = 2(1 - c_{N-1})/dx
// N 行求和即离散物料守恒：dx*sum(c' - c) = (J_R - J_左)*dt。
// 表面浓度由单元 0 中心值与表面通量线性重构：
//   c_s = c_0 - 0.5*dx*J （O(dx^2) 表面定位精度）。
//
// 输入：stdin 单个 JSON 对象
//   {"grid": <32|64|128|8192>,
//    "segments": [{"flux": 0..4, "duration": 0.01..0.2}, ... 1..4 段]}
// 输出：stdout 单个 JSON 对象，字段见 main() 末尾。
//
// 发布构建: g++ -std=c++17 -O2 -DNDEBUG -o plating_solver plating_solver.cpp
// ASan 构建: g++ -std=c++17 -O1 -g -fsanitize=address,undefined
//            -fno-omit-frame-pointer -o plating_solver_asan plating_solver.cpp

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

namespace {

// ----------------------------- 最小 JSON 解析 -----------------------------

struct JsonValue {
    enum Type { Null, Bool, Number, String, Array, Object } type = Null;
    bool boolean = false;
    double number = 0.0;
    std::string str;
    std::vector<JsonValue> arr;
    std::vector<std::pair<std::string, JsonValue>> obj;

    const JsonValue* find(const std::string& key) const {
        for (const auto& kv : obj)
            if (kv.first == key) return &kv.second;
        return nullptr;
    }
};

struct JsonParser {
    const std::string& s;
    size_t i = 0;
    explicit JsonParser(const std::string& src) : s(src) {}

    [[noreturn]] void fail(const std::string& msg) const {
        throw std::runtime_error("JSON 解析失败于偏移 " + std::to_string(i) +
                                 "：" + msg);
    }

    void skipWs() {
        while (i < s.size() &&
               (s[i] == ' ' || s[i] == '\t' || s[i] == '\n' || s[i] == '\r'))
            ++i;
    }

    JsonValue parse() {
        skipWs();
        JsonValue v = parseValue();
        skipWs();
        if (i != s.size()) fail("尾部存在多余字符");
        return v;
    }

    JsonValue parseValue() {
        skipWs();
        if (i >= s.size()) fail("意外结束");
        char c = s[i];
        if (c == '{') return parseObject();
        if (c == '[') return parseArray();
        if (c == '"') {
            JsonValue v;
            v.type = JsonValue::String;
            v.str = parseString();
            return v;
        }
        if (c == 't' || c == 'f') return parseBool();
        if (c == 'n') {
            if (s.compare(i, 4, "null") != 0) fail("非法字面量");
            i += 4;
            return JsonValue{};
        }
        return parseNumber();
    }

    JsonValue parseObject() {
        JsonValue v;
        v.type = JsonValue::Object;
        ++i;  // '{'
        skipWs();
        if (i < s.size() && s[i] == '}') { ++i; return v; }
        while (true) {
            skipWs();
            if (i >= s.size() || s[i] != '"') fail("对象键应为字符串");
            std::string key = parseString();
            skipWs();
            if (i >= s.size() || s[i] != ':') fail("缺少冒号");
            ++i;
            v.obj.emplace_back(key, parseValue());
            skipWs();
            if (i >= s.size()) fail("对象未闭合");
            if (s[i] == ',') { ++i; continue; }
            if (s[i] == '}') { ++i; return v; }
            fail("对象中缺少逗号或闭括号");
        }
    }

    JsonValue parseArray() {
        JsonValue v;
        v.type = JsonValue::Array;
        ++i;  // '['
        skipWs();
        if (i < s.size() && s[i] == ']') { ++i; return v; }
        while (true) {
            v.arr.push_back(parseValue());
            skipWs();
            if (i >= s.size()) fail("数组未闭合");
            if (s[i] == ',') { ++i; continue; }
            if (s[i] == ']') { ++i; return v; }
            fail("数组中缺少逗号或闭括号");
        }
    }

    std::string parseString() {
        ++i;  // opening quote
        std::string out;
        while (i < s.size() && s[i] != '"') {
            char c = s[i++];
            if (c == '\\') {
                if (i >= s.size()) fail("转义未闭合");
                char e = s[i++];
                switch (e) {
                    case '"': out.push_back('"'); break;
                    case '\\': out.push_back('\\'); break;
                    case '/': out.push_back('/'); break;
                    case 'b': out.push_back('\b'); break;
                    case 'f': out.push_back('\f'); break;
                    case 'n': out.push_back('\n'); break;
                    case 'r': out.push_back('\r'); break;
                    case 't': out.push_back('\t'); break;
                    case 'u': {
                        if (i + 4 > s.size()) fail("\\u 转义过短");
                        unsigned code = 0;
                        for (int k = 0; k < 4; ++k) {
                            char h = s[i++];
                            code <<= 4;
                            if (h >= '0' && h <= '9') code |= unsigned(h - '0');
                            else if (h >= 'a' && h <= 'f') code |= unsigned(h - 'a' + 10);
                            else if (h >= 'A' && h <= 'F') code |= unsigned(h - 'A' + 10);
                            else fail("\\u 非法十六进制位");
                        }
                        if (code < 0x80) out.push_back(char(code));
                        else if (code < 0x800) {
                            out.push_back(char(0xC0 | (code >> 6)));
                            out.push_back(char(0x80 | (code & 0x3F)));
                        } else {
                            out.push_back(char(0xE0 | (code >> 12)));
                            out.push_back(char(0x80 | ((code >> 6) & 0x3F)));
                            out.push_back(char(0x80 | (code & 0x3F)));
                        }
                        break;
                    }
                    default: fail("非法转义字符");
                }
            } else {
                out.push_back(c);
            }
        }
        if (i >= s.size()) fail("字符串未闭合");
        ++i;  // closing quote
        return out;
    }

    JsonValue parseBool() {
        JsonValue v;
        v.type = JsonValue::Bool;
        if (s.compare(i, 4, "true") == 0) { v.boolean = true; i += 4; }
        else if (s.compare(i, 5, "false") == 0) { v.boolean = false; i += 5; }
        else fail("非法字面量");
        return v;
    }

    JsonValue parseNumber() {
        size_t start = i;
        if (s[i] == '-' || s[i] == '+') ++i;
        while (i < s.size() &&
               (std::isdigit(static_cast<unsigned char>(s[i])) || s[i] == '.' ||
                s[i] == 'e' || s[i] == 'E' || s[i] == '+' || s[i] == '-'))
            ++i;
        std::string token = s.substr(start, i - start);
        JsonValue v;
        v.type = JsonValue::Number;
        try {
            v.number = std::stod(token);
        } catch (...) {
            fail("非法数值 " + token);
        }
        return v;
    }
};

// ----------------------------- JSON 输出工具 -----------------------------

std::string jsonEscape(const std::string& in) {
    std::string out;
    out.reserve(in.size() + 2);
    for (char c : in) {
        switch (c) {
            case '"': out += "\\\""; break;
            case '\\': out += "\\\\"; break;
            case '\b': out += "\\b"; break;
            case '\f': out += "\\f"; break;
            case '\n': out += "\\n"; break;
            case '\r': out += "\\r"; break;
            case '\t': out += "\\t"; break;
            default:
                if (static_cast<unsigned char>(c) < 0x20) {
                    char buf[8];
                    std::snprintf(buf, sizeof(buf), "\\u%04x",
                                  static_cast<unsigned char>(c));
                    out += buf;
                } else {
                    out.push_back(c);
                }
        }
    }
    return out;
}

// 17 位有效数字 round-trip；非有限值输出 null
std::string num(double x) {
    if (!std::isfinite(x)) return "null";
    char buf[64];
    std::snprintf(buf, sizeof(buf), "%.17g", x);
    return std::string(buf);
}

// ----------------------------- 求解器 -----------------------------

struct SegmentInput {
    double flux;
    double duration;
};

struct Interval {
    double start;
    double end;
};

struct SegmentResult {
    int index;
    double fluxSet;
    double duration;
    double actualDeposition;   // 本段实镀量（实际通量对时间积分）
    double underplatingTime;   // 本段欠镀总时长
    double replenishment;      // 本段经补液侧补入量
    std::vector<Interval> underIntervals;  // 欠镀时段（全局时间坐标）
};

struct SolveResult {
    int grid;
    double dt;
    long long totalSteps;
    std::vector<SegmentResult> segments;
    double totalDeposition;
    double totalReplenishment;
    double finalResidual;      // 终态域内余量（初始域内质量 = 1）
    double massBalanceError;
    double minConcentration;   // 全程最小浓度（非负性自检）
};

// 标准 Thomas 算法，a/b/c/d 为工作数组（就地改写），解写入 u。
// 约定 a[0]=0、c[n-1]=0。
void thomasSolve(std::vector<double>& a, std::vector<double>& b,
                 std::vector<double>& c, std::vector<double>& d,
                 std::vector<double>& u) {
    const int n = static_cast<int>(b.size());
    a[0] = 0.0;
    c[n - 1] = 0.0;
    c[0] /= b[0];
    d[0] /= b[0];
    for (int i = 1; i < n; ++i) {
        double denom = b[i] - a[i] * c[i - 1];
        if (i < n - 1) c[i] /= denom;
        d[i] = (d[i] - a[i] * d[i - 1]) / denom;
    }
    u[n - 1] = d[n - 1];
    for (int i = n - 2; i >= 0; --i) u[i] = d[i] - c[i] * u[i + 1];
}

// ------------------------ 一槽水连续漂洗（新增） ------------------------
//
// 每件镀完的工件带一层液膜入槽。液膜厚度/面积归一为 1（膜体积 = 1），
// 膜内初始浓度为电镀终态剖面 c(x,0)=U(x)。漂洗期间：
//   - x=0 工件侧无通量（Neumann J=0）；
//   - x=1 膜外缘与混匀槽液等浓度（Dirichlet c=C_tank）。
// 槽液体积 V（即“单件液膜体积的倍数”），初始清水 C=0，槽液与液膜
// 每步严格交换并留给下一件。
//
// 每步（隐式 Euler）对槽液浓度作解析消元：设 M 为本步系数矩阵，
// s1 = M^{-1} e（e 仅末元 2r），s0 = M^{-1} u。则
//   u' = s0 + C' s1，膜内质量 m' = m0 + m1 C'，
//   C' = (V C + m_old - m0) / (V + m1)
// 其中 m1 = dx*sum(s1)。该式由 m_old + V C = m' + V C' 精确得出，
// 因而液膜+槽液的总金属量逐步守恒。
//
// 整个漂洗关于入槽槽液浓度 C0 是仿射映射：入槽液膜剖面每件相同，
// 故只需从同一 U 出发算 C0=0 与 C0=1 两组标量响应
//   C_out(C0) = alpha + beta C0，带出量 m_out(C0) = m0 + m_slope C0，
// 之后每件 O(1) 递推，64 件与 1 件耗时同量级。

struct RinseTrial {
    std::vector<double> u;  // 出槽时液膜浓度剖面
    double conc;            // 出槽时槽液浓度
    double mass;            // 出槽时液膜内金属量（带出量）
};

// 单次漂洗推进：给定入槽剖面 u0 与初始槽液浓度 c0。
RinseTrial runRinseTrial(int N, const std::vector<double>& u0,
                         double tankVolume, double duration, double c0) {
    const double dx = 1.0 / N;
    // 与电镀求解同一套时间步长分档，保证两段物理一致。
    const double targetDt = (N >= 256) ? 1e-4 : 0.25 * dx * dx;
    long long steps = std::llround(duration / targetDt);
    steps = std::max(steps, 1LL);
    const double dt = duration / static_cast<double>(steps);
    const double r = dt / (dx * dx);

    std::vector<double> aT(N), bT(N), cT(N);
    std::vector<double> a(N), b(N), c(N), d(N), s0(N), s1(N);
    for (int i = 0; i < N; ++i) {
        aT[i] = (i > 0) ? -r : 0.0;
        bT[i] = 1.0 + 2.0 * r;
        cT[i] = (i < N - 1) ? -r : 0.0;
    }
    bT[0] = 1.0 + r;            // 左 Neumann J=0（工件侧无通量）
    bT[N - 1] = 1.0 + 3.0 * r;  // 右 Dirichlet c=C_tank

    // 单位响应 s1：M s1 = e，e 仅末元 2r（对应 c_R=1）。
    std::vector<double> e(N, 0.0);
    e[N - 1] = 2.0 * r;
    a = aT;
    b = bT;
    c = cT;
    thomasSolve(a, b, c, e, s1);
    double slope = 0.0;
    for (double v : s1) slope += v;
    slope *= dx;

    std::vector<double> u = u0;
    double conc = c0;
    double mass = 0.0;
    for (double v : u) mass += v;
    mass *= dx;

    for (long long k = 0; k < steps; ++k) {
        a = aT;
        b = bT;
        c = cT;
        d = u;
        thomasSolve(a, b, c, d, s0);
        double m0 = 0.0;
        for (double v : s0) m0 += v;
        m0 *= dx;
        double concNew = (tankVolume * conc + mass - m0) / (tankVolume + slope);
        for (int i = 0; i < N; ++i) u[i] = s0[i] + concNew * s1[i];
        mass = m0 + concNew * slope;
        conc = concNew;
    }
    return {std::move(u), conc, mass};
}

struct RinsePieceResult {
    int index;
    double carryout;         // 该件出槽时带走的金属量（膜内余量）
    double tankConcentration;  // 该件出槽时槽液浓度（留给下一件）
    bool withinLimit;
    double massBalanceError;   // 累计带入-累计带出-槽内存量
};

struct RinseBatchResult {
    int grid;
    double dt;
    long long stepsPerPiece;
    double tankVolume;
    double rinseDuration;
    double carryoutLimit;
    double inputMass;        // 每件带入金属量（电镀终态膜内总量）
    double platingDeposition;
    double platingReplenishment;
    double platingResidual;
    double platingBalance;
    std::vector<RinsePieceResult> pieces;
    int consecutiveWithin;
    double maxMassBalanceError;
    double finalTankConcentration;
};

SolveResult solve(int N, const std::vector<SegmentInput>& segsIn,
                  std::vector<double>* finalProfile = nullptr) {
    if (N <= 0) throw std::runtime_error("网格数必须为正");
    if (segsIn.empty() || segsIn.size() > 4)
        throw std::runtime_error("段数必须在 1..4 之间");

    const double dx = 1.0 / N;
    // 目标步长：粗网格（N<256）取 dt=dx^2/4（r=0.25，高精度，已按容差
    // 验证）；细网格取固定物理步长 1e-4，避免 dt 随 dx^2 塌缩导致步数爆炸。
    // 隐式 Euler 系数矩阵对任意 r=dt/dx^2 均为 M 矩阵（对角 1+2r 恒严格
    // 占优），非负性与守恒性不依赖 r 的大小。每段步数就近取整，段边界
    // 恰好落在时间格上。
    const double targetDt = (N >= 256) ? 1e-4 : 0.25 * dx * dx;

    SolveResult res;
    res.grid = N;
    res.minConcentration = 1.0;

    std::vector<double> u(N, 1.0);  // 初始均匀浓度 c(x,0)=1
    // 模板系数（每段组装一次，段内不变）与 Thomas 工作数组
    std::vector<double> aT(N), bT(N), cT(N);
    std::vector<double> a(N), b(N), c(N), d(N), uOld(N);

    long long globalStep = 0;
    double simTime = 0.0;
    long double totalDep = 0.0L;
    long double totalRepl = 0.0L;

    // 表面浓度重构：c_s = c_0 - 0.5 dx J（D=1）
    auto surfaceConc = [&](double c0, double flux) {
        return c0 - 0.5 * dx * flux;
    };
    auto openInterval = [](std::vector<Interval>& ivs, double t) {
        if (!ivs.empty() && ivs.back().end < 0.0) return;
        ivs.push_back(Interval{t, -1.0});
    };
    auto closeInterval = [](std::vector<Interval>& ivs, double t) {
        if (!ivs.empty() && ivs.back().end < 0.0) ivs.back().end = t;
    };

    for (size_t si = 0; si < segsIn.size(); ++si) {
        const double Jset = segsIn[si].flux;
        const double duration = segsIn[si].duration;
        if (!(Jset >= 0.0 && Jset <= 4.0))
            throw std::runtime_error("通量超出 [0,4]");
        if (!(duration >= 0.01 && duration <= 0.2))
            throw std::runtime_error("段时长超出 [0.01,0.2]");

        long long steps = std::llround(duration / targetDt);
        steps = std::max(steps, 1LL);
        const double dt = duration / static_cast<double>(steps);
        const double r = dt / (dx * dx);
        if (si == 0) res.dt = dt;

        SegmentResult sr;
        sr.index = static_cast<int>(si);
        sr.fluxSet = Jset;
        sr.duration = duration;
        long double segDep = 0.0L;
        long double segRepl = 0.0L;

        // 每段只组装一次内部模板系数；步内复制到工作数组后仅覆盖两个
        // 边界行（Thomas 会就地改写工作数组，模板保持不变）。
        for (int i = 0; i < N; ++i) {
            aT[i] = (i > 0) ? -r : 0.0;
            bT[i] = 1.0 + 2.0 * r;
            cT[i] = (i < N - 1) ? -r : 0.0;
        }
        auto loadTemplate = [&]() {
            a = aT;
            b = bT;
            c = cT;
        };

        bool underActive = false;
        double csOld = surfaceConc(u[0], Jset);

        for (long long k = 0; k < steps; ++k) {
            const double tStart = simTime;
            const double tEnd = simTime + dt;
            double J = 0.0;

            if (Jset <= 0.0) {
                // 停镀：左零通量（无源），右 c_R=1
                loadTemplate();
                d = u;
                b[0] = 1.0 + r;            // 左 Neumann J=0
                b[N - 1] = 1.0 + 3.0 * r;  // 右 Dirichlet c_R=1
                d[N - 1] += 2.0 * r;
                thomasSolve(a, b, c, d, u);
                J = 0.0;
            } else {
                // 先尝试设定通量 Neumann 步
                loadTemplate();
                uOld = u;
                d = u;
                b[0] = 1.0 + r;                 // 左 Neumann
                d[0] -= r * dx * Jset;          // 沉积（质量损失）
                b[N - 1] = 1.0 + 3.0 * r;       // 右 c_R=1
                d[N - 1] += 2.0 * r;
                thomasSolve(a, b, c, d, u);

                double csTrial = surfaceConc(u[0], Jset);
                if (csTrial < 0.0) {
                    // 本步内表面耗尽：回退，改 Dirichlet(c_s=0) 步
                    loadTemplate();
                    u = uOld;
                    d = uOld;
                    b[0] = 1.0 + 3.0 * r;       // 左 c_s=0
                    b[N - 1] = 1.0 + 3.0 * r;   // 右 c_R=1
                    d[N - 1] += 2.0 * r;
                    thomasSolve(a, b, c, d, u);
                    double flux = 2.0 * u[0] / dx;
                    J = std::min(std::max(flux, 0.0), Jset);
                } else {
                    J = Jset;
                }
            }

            // 补液侧进入通量 J_R = 2(1 - c_{N-1})/dx
            double Jright = 2.0 * (1.0 - u[N - 1]) / dx;
            if (Jright < 0.0) Jright = 0.0;  // 数值保护：补液只进不出

            // 非负性跟踪（隐式 Euler M 矩阵理论上保证，这里留证）
            for (double v : u)
                if (v < res.minConcentration) res.minConcentration = v;

            // 欠镀状态机 + 首次耗尽时刻线性插值
            bool underNow = (Jset > 0.0) && (J < Jset);
            double csNew = surfaceConc(u[0], J);
            if (underNow) {
                if (!underActive) {
                    double tDep;
                    if (csOld > csNew && csOld > 0.0) {
                        double frac = csOld / (csOld - csNew);
                        frac = std::min(std::max(frac, 0.0), 1.0);
                        tDep = tStart + frac * dt;
                    } else {
                        tDep = tStart;
                    }
                    openInterval(sr.underIntervals, tDep);
                    underActive = true;
                }
            } else if (underActive) {
                closeInterval(sr.underIntervals, tStart);
                underActive = false;
            }
            csOld = csNew;

            segDep += static_cast<long double>(J) * dt;
            segRepl += static_cast<long double>(Jright) * dt;
            simTime = tEnd;
            ++globalStep;
        }

        if (underActive) closeInterval(sr.underIntervals, simTime);

        sr.actualDeposition = static_cast<double>(segDep);
        sr.replenishment = static_cast<double>(segRepl);
        long double underTime = 0.0L;
        for (const auto& iv : sr.underIntervals)
            underTime += static_cast<long double>(iv.end - iv.start);
        sr.underplatingTime = static_cast<double>(underTime);

        totalDep += segDep;
        totalRepl += segRepl;
        res.segments.push_back(std::move(sr));
    }
    res.totalSteps = globalStep;

    // 终态余量：全单元等宽 dx，M = dx * sum(c_i)；初值均匀 1 时 M0 = 1。
    long double finalMass = 0.0L;
    for (double v : u) finalMass += static_cast<long double>(v) * dx;

    res.totalDeposition = static_cast<double>(totalDep);
    res.totalReplenishment = static_cast<double>(totalRepl);
    res.finalResidual = static_cast<double>(finalMass);
    // 物料平衡：初质量 + 补入 - 沉积 - 终态余量
    long double balance = 1.0L + totalRepl - totalDep - finalMass;
    res.massBalanceError = static_cast<double>(std::fabs(balance));
    if (finalProfile) *finalProfile = u;
    return res;
}

// 一槽水连续漂洗：先按给定配方（flux/duration 段）电镀求出终态剖面，
// 作为每件液膜的入槽浓度分布；再按仿射响应逐件递推槽液浓度与带出量。
RinseBatchResult solveRinseBatch(int N, const std::vector<SegmentInput>& segs,
                                 double tankVolume, double rinseDuration,
                                 int pieceCount, double carryoutLimit) {
    if (N <= 0) throw std::runtime_error("网格数必须为正");
    if (segs.empty() || segs.size() > 4)
        throw std::runtime_error("段数必须在 1..4 之间");
    if (!(tankVolume >= 0.25 && tankVolume <= 16.0))
        throw std::runtime_error("槽容超出 [0.25,16]");
    if (!(rinseDuration >= 0.02 && rinseDuration <= 0.2))
        throw std::runtime_error("漂洗时长超出 [0.02,0.2]");
    if (pieceCount < 1 || pieceCount > 64)
        throw std::runtime_error("件数超出 [1,64]");
    if (!(carryoutLimit >= 0.0 && carryoutLimit <= 1.0))
        throw std::runtime_error("带出金属量限值超出 [0,1]");

    std::vector<double> profile;
    SolveResult pr = solve(N, segs, &profile);

    const double dx = 1.0 / N;
    long long stepsPerPiece = std::llround(rinseDuration /
        ((N >= 256) ? 1e-4 : 0.25 * dx * dx));
    stepsPerPiece = std::max(stepsPerPiece, 1LL);

    double inputMass = 0.0;
    for (double v : profile) inputMass += v;
    inputMass *= dx;

    // 仿射端元：入槽槽液浓度 C0=0 与 C0=1。
    RinseTrial lo = runRinseTrial(N, profile, tankVolume, rinseDuration, 0.0);
    RinseTrial hi = runRinseTrial(N, profile, tankVolume, rinseDuration, 1.0);
    const double alpha = lo.conc;                 // C_out 常数项
    double beta = hi.conc - lo.conc;              // C_out 对 C0 的斜率
    const double baseCarryout = lo.mass;          // 带出量常数项
    const double carryoutSlope = hi.mass - lo.mass;
    beta = std::clamp(beta, 0.0, 1.0);            // 物理上 C_out 单调不减

    RinseBatchResult out;
    out.grid = N;
    out.dt = (N >= 256) ? 1e-4 : 0.25 * dx * dx;
    out.stepsPerPiece = stepsPerPiece;
    out.tankVolume = tankVolume;
    out.rinseDuration = rinseDuration;
    out.carryoutLimit = carryoutLimit;
    out.inputMass = inputMass;
    out.platingDeposition = pr.totalDeposition;
    out.platingReplenishment = pr.totalReplenishment;
    out.platingResidual = pr.finalResidual;
    out.platingBalance = pr.massBalanceError;

    // 累计量（槽内初始清水 C=0，存量 0）。
    long double cumIn = 0.0L;   // 累计带入
    long double cumOut = 0.0L;  // 累计带出
    double tankConc = 0.0;      // 入槽前槽液浓度
    int consecutive = 0;
    bool stillCounting = true;
    double maxBalanceErr = 0.0;

    for (int i = 1; i <= pieceCount; ++i) {
        double carryout = baseCarryout + carryoutSlope * tankConc;
        double concOut = alpha + beta * tankConc;
        bool within = carryout <= carryoutLimit + 1e-15;
        if (stillCounting && within) {
            consecutive = i;
        } else {
            stillCounting = false;
        }

        cumIn += static_cast<long double>(inputMass);
        cumOut += static_cast<long double>(carryout);
        double modeled = tankVolume * concOut;
        double balanceErr = static_cast<double>(
            std::fabs((cumIn - cumOut) - modeled));
        if (balanceErr > maxBalanceErr) maxBalanceErr = balanceErr;

        RinsePieceResult p;
        p.index = i;
        p.carryout = carryout;
        p.tankConcentration = concOut;
        p.withinLimit = within;
        p.massBalanceError = balanceErr;
        out.pieces.push_back(p);
        tankConc = concOut;
    }
    out.consecutiveWithin = consecutive;
    out.maxMassBalanceError = maxBalanceErr;
    out.finalTankConcentration = tankConc;
    return out;
}

// ----------------------------- JSON 输出 -----------------------------

void writeRinseJson(const RinseBatchResult& r) {
    std::ostringstream os;
    os << "{\n";
    os << "  \"grid\": " << r.grid << ",\n";
    os << "  \"dt\": " << num(r.dt) << ",\n";
    os << "  \"steps_per_piece\": " << r.stepsPerPiece << ",\n";
    os << "  \"tank_volume\": " << num(r.tankVolume) << ",\n";
    os << "  \"rinse_duration\": " << num(r.rinseDuration) << ",\n";
    os << "  \"carryout_limit\": " << num(r.carryoutLimit) << ",\n";
    os << "  \"input_mass\": " << num(r.inputMass) << ",\n";
    os << "  \"plating_deposition\": " << num(r.platingDeposition) << ",\n";
    os << "  \"plating_replenishment\": " << num(r.platingReplenishment)
       << ",\n";
    os << "  \"plating_residual\": " << num(r.platingResidual) << ",\n";
    os << "  \"plating_balance\": " << num(r.platingBalance) << ",\n";
    os << "  \"consecutive_within_limit\": " << r.consecutiveWithin << ",\n";
    os << "  \"max_mass_balance_error\": " << num(r.maxMassBalanceError)
       << ",\n";
    os << "  \"final_tank_concentration\": " << num(r.finalTankConcentration)
       << ",\n";
    os << "  \"pieces\": [\n";
    for (size_t i = 0; i < r.pieces.size(); ++i) {
        const RinsePieceResult& p = r.pieces[i];
        os << "    {\"index\": " << p.index
           << ", \"carryout\": " << num(p.carryout)
           << ", \"tank_concentration\": " << num(p.tankConcentration)
           << ", \"within_limit\": " << (p.withinLimit ? "true" : "false")
           << ", \"mass_balance_error\": " << num(p.massBalanceError)
           << "}" << (i + 1 < r.pieces.size() ? "," : "") << "\n";
    }
    os << "  ]\n";
    os << "}\n";
    std::cout << os.str();
}

void writeResultJson(const SolveResult& r) {
    std::ostringstream os;
    os << "{\n";
    os << "  \"grid\": " << r.grid << ",\n";
    os << "  \"dt\": " << num(r.dt) << ",\n";
    os << "  \"total_steps\": " << r.totalSteps << ",\n";
    os << "  \"min_concentration\": " << num(r.minConcentration) << ",\n";
    os << "  \"segments\": [\n";
    for (size_t i = 0; i < r.segments.size(); ++i) {
        const SegmentResult& s = r.segments[i];
        os << "    {\n";
        os << "      \"index\": " << s.index << ",\n";
        os << "      \"flux_set\": " << num(s.fluxSet) << ",\n";
        os << "      \"duration\": " << num(s.duration) << ",\n";
        os << "      \"actual_deposition\": " << num(s.actualDeposition)
           << ",\n";
        os << "      \"underplating_time\": " << num(s.underplatingTime)
           << ",\n";
        os << "      \"replenishment\": " << num(s.replenishment) << ",\n";
        os << "      \"underplating_intervals\": [";
        for (size_t j = 0; j < s.underIntervals.size(); ++j) {
            if (j) os << ", ";
            os << "[" << num(s.underIntervals[j].start) << ", "
               << num(s.underIntervals[j].end) << "]";
        }
        os << "]\n";
        os << "    }" << (i + 1 < r.segments.size() ? "," : "") << "\n";
    }
    os << "  ],\n";
    os << "  \"total_deposition\": " << num(r.totalDeposition) << ",\n";
    os << "  \"total_replenishment\": " << num(r.totalReplenishment)
       << ",\n";
    os << "  \"final_residual\": " << num(r.finalResidual) << ",\n";
    os << "  \"mass_balance_error\": " << num(r.massBalanceError) << "\n";
    os << "}\n";
    std::cout << os.str();
}

}  // namespace

int main() {
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);
    std::ostringstream buf;
    buf << std::cin.rdbuf();
    std::string input = buf.str();

    try {
        JsonParser parser(input);
        JsonValue root = parser.parse();
        if (root.type != JsonValue::Object)
            throw std::runtime_error("顶层必须为 JSON 对象");

        const JsonValue* gv = root.find("grid");
        if (!gv || gv->type != JsonValue::Number)
            throw std::runtime_error("缺少数值字段 grid");

        int grid = static_cast<int>(gv->number);

        // 漂洗请求：含 tank_volume 字段时按连续漂洗模式求解。
        const JsonValue* tv = root.find("tank_volume");
        if (tv) {
            if (grid != 32 && grid != 64 && grid != 128 && grid != 8192)
                throw std::runtime_error("grid 仅支持 32/64/128/8192");
            if (tv->type != JsonValue::Number)
                throw std::runtime_error("tank_volume 必须为数值");
            auto needNum = [&](const char* key) -> double {
                const JsonValue* v = root.find(key);
                if (!v || v->type != JsonValue::Number)
                    throw std::runtime_error(std::string("缺少数值字段 ") + key);
                return v->number;
            };
            auto needInt = [&](const char* key) -> int {
                const JsonValue* v = root.find(key);
                if (!v || v->type != JsonValue::Number)
                    throw std::runtime_error(std::string("缺少数值字段 ") + key);
                double x = v->number;
                int iv = static_cast<int>(std::llround(x));
                if (static_cast<double>(iv) != x)
                    throw std::runtime_error(std::string(key) + " 必须为整数");
                return iv;
            };
            double tankVolume = tv->number;
            double rinseDuration = needNum("rinse_duration");
            int pieces = needInt("pieces");
            double carryoutLimit = needNum("carryout_limit");

            const JsonValue* sv = root.find("segments");
            if (!sv || sv->type != JsonValue::Array)
                throw std::runtime_error("缺少数组字段 segments");
            std::vector<SegmentInput> segs;
            for (const JsonValue& item : sv->arr) {
                if (item.type != JsonValue::Object)
                    throw std::runtime_error("segments 元素必须为对象");
                const JsonValue* f = item.find("flux");
                const JsonValue* d = item.find("duration");
                if (!f || f->type != JsonValue::Number || !d ||
                    d->type != JsonValue::Number)
                    throw std::runtime_error("每段需含数值 flux 与 duration");
                segs.push_back({f->number, d->number});
            }

            RinseBatchResult r = solveRinseBatch(grid, segs, tankVolume,
                                                 rinseDuration, pieces,
                                                 carryoutLimit);
            writeRinseJson(r);
            return 0;
        }

        if (grid != 32 && grid != 64 && grid != 128 && grid != 8192)
            throw std::runtime_error("grid 仅支持 32/64/128/8192");

        const JsonValue* sv = root.find("segments");
        if (!sv || sv->type != JsonValue::Array)
            throw std::runtime_error("缺少数组字段 segments");

        std::vector<SegmentInput> segs;
        for (const JsonValue& item : sv->arr) {
            if (item.type != JsonValue::Object)
                throw std::runtime_error("segments 元素必须为对象");
            const JsonValue* f = item.find("flux");
            const JsonValue* d = item.find("duration");
            if (!f || f->type != JsonValue::Number || !d ||
                d->type != JsonValue::Number)
                throw std::runtime_error("每段需含数值 flux 与 duration");
            segs.push_back({f->number, d->number});
        }

        SolveResult r = solve(grid, segs);
        writeResultJson(r);
    } catch (const std::exception& e) {
        std::cout << "{\"error\": \"" << jsonEscape(e.what()) << "\"}\n";
        return 1;
    }
    return 0;
}
