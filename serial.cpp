// ============================================================================
//  SmogCast  --  CC425 Parallel and Distributed Computing, Fall 2026
//  Phase 1 / Activity A1.3 : verified SERIAL baseline (reference program)
//  Group: Aima Idrees (F2023266216), Alishba Shahid (F2023266234)
//
//  Model  : dC/dt + u dC/dx + v dC/dy = K lap(C) - lambda*C + S(x,y,t)
//  Scheme : explicit Euler, 5-point stencil, first-order upwind advection
//           C^{n+1}_{ij} = C^n_{ij} + dt*[ K(Ce+Cw+Cn+Cs-4C)/dx^2 - A - lambda*C + S ]
//  Buffers: current_grid is only READ, next_grid is only WRITTEN, then swapped
//           (double buffering -> every cell update is independent in a step).
//  Boundary: zero-gradient (ghost cell = nearest edge cell) on all four sides.
//
//  NOTE ON INPUT DATA: the instructor's synthetic generator / file format has
//  not been announced.  generate_inputs() below is a clearly-marked STAND-IN
//  that builds the same kinds of fields (emissions, hourly winds for up to 32
//  members, 9-district mask, population grid) deterministically from a seed.
//  When the real files are released, only generate_inputs() has to be replaced.
//
//  Build : g++ -O2 -std=c++17 serial.cpp -o serial
//  Run   : ./serial config/tierS.cfg            (key=value overrides allowed)
//          ./serial selftest=1                  (verification checks)
// ============================================================================
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <functional>
#include <map>
#include <queue>
#include <random>
#include <string>
#include <vector>
using namespace std;
using Clock = chrono::steady_clock;
static double secs(Clock::time_point a, Clock::time_point b) { return chrono::duration<double>(b - a).count(); }

// ------------------------------------------------------------------ config
struct Config {
    string tier = "S";          // S=1km, M=250m, L=100m, XL=50m
    int    N = 120;             // grid is N x N
    double dx = 1000.0;         // metres
    double region = 120000.0;   // 120 km x 120 km
    int    members = 1;         // ensemble members (1..32)
    int    hours = 48;          // forecast length
    double K = 50.0;            // diffusion coefficient  [m^2/s]
    double lambda = 2.0e-5;     // decay rate             [1/s]
    double umax = 3.0, vmax = 3.0;  // wind bound [m/s]
    double c0 = 50.0;           // initial background PM2.5 [ug/m3]
    double thr1 = 150.0, thr2 = 250.0;  // advisory thresholds [ug/m3]
    unsigned seed = 42;         // fixed seed -> reproducible inputs
    string outdir = "output";
    int    selftest = 0;
    int    write_prob = 1;      // write 1 km exceedance-probability map
};
static void apply_tier(Config& c) {
    if (c.tier == "S")       { c.N = 120;  c.dx = 1000; }
    else if (c.tier == "M")  { c.N = 480;  c.dx = 250;  }
    else if (c.tier == "L")  { c.N = 1200; c.dx = 100;  }
    else if (c.tier == "XL") { c.N = 2400; c.dx = 50;   }
    else { fprintf(stderr, "unknown tier %s\n", c.tier.c_str()); exit(1); }
}
static void set_kv(Config& c, const string& k, const string& v) {
    if (k == "tier") { c.tier = v; apply_tier(c); }
    else if (k == "members") c.members = stoi(v);
    else if (k == "hours") c.hours = stoi(v);
    else if (k == "K") c.K = stod(v);
    else if (k == "lambda") c.lambda = stod(v);
    else if (k == "c0") c.c0 = stod(v);
    else if (k == "thr1") c.thr1 = stod(v);
    else if (k == "thr2") c.thr2 = stod(v);
    else if (k == "seed") c.seed = (unsigned)stoul(v);
    else if (k == "outdir") c.outdir = v;
    else if (k == "selftest") c.selftest = stoi(v);
    else if (k == "write_prob") c.write_prob = stoi(v);
    else fprintf(stderr, "warning: unknown key '%s' ignored\n", k.c_str());
}
static void parse_args(Config& c, int argc, char** argv) {
    for (int a = 1; a < argc; a++) {
        string s = argv[a];
        auto load_line = [&](string line) {
            auto h = line.find('#'); if (h != string::npos) line = line.substr(0, h);
            auto e = line.find('='); if (e == string::npos) return;
            auto trim = [](string t) { size_t b = t.find_first_not_of(" \t\r"), z = t.find_last_not_of(" \t\r");
                                       return b == string::npos ? string() : t.substr(b, z - b + 1); };
            set_kv(c, trim(line.substr(0, e)), trim(line.substr(e + 1)));
        };
        if (s.find('=') != string::npos) load_line(s);
        else { ifstream f(s); if (!f) { fprintf(stderr, "cannot open config %s\n", s.c_str()); exit(1); }
               string line; while (getline(f, line)) load_line(line); }
    }
}

// ------------------------------------------------------------------ inputs
struct Inputs {
    vector<double> S_static;   // traffic + industry + kilns   [ug/m3/s]
    vector<double> band_mask;  // crop-burning band (east edge), 0..1
    vector<double> pop;        // population weight per cell
    vector<int>    district;   // 0..8
    vector<double> U, V;       // winds [member*hours + hour]
    vector<double> band_amp;   // band emission amplitude per hour
};
static const int NDIST = 9;

// ---- STAND-IN for the instructor-supplied synthetic generator -------------
static Inputs generate_inputs(const Config& c) {
    Inputs in; const int N = c.N; const double dx = c.dx;
    in.S_static.assign((size_t)N * N, 0.0); in.band_mask.assign((size_t)N * N, 0.0);
    in.pop.assign((size_t)N * N, 0.0);      in.district.assign((size_t)N * N, 0);
    mt19937 rng(c.seed);
    uniform_real_distribution<double> U01(0.0, 1.0);
    // 12 point sources (industries / brick kilns)
    struct Pt { double x, y, q; };
    vector<Pt> pts;
    for (int k = 0; k < 12; k++) pts.push_back({ (0.1 + 0.8 * U01(rng)) * c.region, (0.1 + 0.8 * U01(rng)) * c.region, 0.008 + 0.020 * U01(rng) });
    const double sig_pt = 1500.0, sig_rd = 1200.0, sig_pop = 18000.0;
    const double band_w = 5000.0;
    for (int i = 0; i < N; i++) for (int j = 0; j < N; j++) {
        double x = (j + 0.5) * dx, y = (i + 0.5) * dx;     // metres from SW corner
        double s = 0.0;
        // roads: E-W ring road, N-S highway, one diagonal
        double d1 = fabs(y - 0.5 * c.region), d2 = fabs(x - 0.5 * c.region), d3 = fabs(x - y) / sqrt(2.0);
        s += 0.0010 * exp(-0.5 * d1 * d1 / (sig_rd * sig_rd));
        s += 0.0010 * exp(-0.5 * d2 * d2 / (sig_rd * sig_rd));
        s += 0.0008 * exp(-0.5 * d3 * d3 / (sig_rd * sig_rd));
        for (auto& p : pts) { double r2 = (x - p.x) * (x - p.x) + (y - p.y) * (y - p.y); s += p.q * exp(-0.5 * r2 / (sig_pt * sig_pt)); }
        size_t id = (size_t)i * N + j;
        in.S_static[id] = s;
        in.band_mask[id] = (x >= c.region - band_w) ? 1.0 : 0.0;
        double rx = x - 0.5 * c.region, ry = y - 0.5 * c.region;
        in.pop[id] = 10000.0 * exp(-0.5 * (rx * rx + ry * ry) / (sig_pop * sig_pop)) * (dx / 1000.0) * (dx / 1000.0) + 5.0 * (dx / 1000.0) * (dx / 1000.0);
        int dj = min(2, (int)(3.0 * x / c.region)), di = min(2, (int)(3.0 * y / c.region));
        in.district[id] = di * 3 + dj;
    }
    in.U.assign((size_t)c.members * c.hours, 0.0); in.V.assign((size_t)c.members * c.hours, 0.0);
    const double PI = 3.14159265358979323846;
    for (int m = 0; m < c.members; m++) {
        mt19937 rm(c.seed + 1000u + (unsigned)m);
        normal_distribution<double> g(0.0, 1.0);
        double bu = (m == 0) ? 0.0 : 0.35 * g(rm), bv = (m == 0) ? 0.0 : 0.35 * g(rm);   // member 0 = control run
        for (int h = 0; h < c.hours; h++) {
            double u = -1.5 + 1.2 * sin(2 * PI * (h - 6) / 24.0) + bu + ((m == 0) ? 0.0 : 0.15 * g(rm));
            double v = 0.6 * cos(2 * PI * h / 24.0) + bv + ((m == 0) ? 0.0 : 0.15 * g(rm));
            in.U[(size_t)m * c.hours + h] = max(-c.umax, min(c.umax, u));
            in.V[(size_t)m * c.hours + h] = max(-c.vmax, min(c.vmax, v));
        }
    }
    in.band_amp.resize(c.hours);
    for (int h = 0; h < c.hours; h++) in.band_amp[h] = 0.012 * (0.55 + 0.45 * sin(2 * PI * (h - 6) / 24.0));
    return in;
}

// ------------------------------------------------------------------ time step
struct Stepping { double dt_max; int steps_per_hour; double dt; long total_steps; };
static Stepping compute_dt(const Config& c) {
    Stepping s;
    s.dt_max = 0.9 / ((c.umax + c.vmax) / c.dx + 4.0 * c.K / (c.dx * c.dx));
    s.steps_per_hour = (int)ceil(3600.0 / s.dt_max);   // rounded so an integer number of steps fills each hour
    s.dt = 3600.0 / s.steps_per_hour;                  // dt <= dt_max
    s.total_steps = (long)s.steps_per_hour * c.hours;
    return s;
}

// One 5-point-stencil time step.  C is only read, Cn is only written.
struct Coef { double kd, ap, am, bp, bm, decay, dt; };
static inline void stencil_row(const double* __restrict Cc, const double* __restrict Cs, const double* __restrict Cu,
                               const double* __restrict S, double* __restrict out, int N, const Coef& k) {
    auto cell = [&](int j, double w, double e) {
        double C = Cc[j], so = Cs[j], no = Cu[j];
        out[j] = C + k.kd * (e + w + no + so - 4.0 * C)
                   - k.ap * (C - w) - k.am * (e - C)        // upwind advection in x
                   - k.bp * (C - so) - k.bm * (no - C)      // upwind advection in y
                   - k.decay * C + k.dt * S[j];
    };
    cell(0, Cc[0], Cc[1]);                                   // west edge: ghost = edge cell
    for (int j = 1; j < N - 1; j++) cell(j, Cc[j - 1], Cc[j + 1]);
    cell(N - 1, Cc[N - 2], Cc[N - 1]);                       // east edge
}
__attribute__((noinline)) static void step_field(const double* C, double* Cn, const double* S, int N, const Coef& k) {
    for (int i = 0; i < N; i++) {
        const double* Cs = C + (size_t)(i > 0 ? i - 1 : 0) * N;           // south row (clamped)
        const double* Cu = C + (size_t)(i < N - 1 ? i + 1 : N - 1) * N;   // north row (clamped)
        stencil_row(C + (size_t)i * N, Cs, Cu, S + (size_t)i * N, Cn + (size_t)i * N, N, k);
    }
}
__attribute__((noinline)) static void build_source(const Inputs& in, double amp, vector<double>& S) {
    for (size_t k = 0; k < S.size(); k++) S[k] = in.S_static[k] + amp * in.band_mask[k];
}

// ------------------------------------------------------------------ hourly reduction
struct Hot { double v; int idx; };
struct HourStats {
    double dmean[NDIST], dmax[NDIST], dpop[NDIST];   // district mean / max / population-weighted exposure
    double dom_pop = 0, dom_mean = 0, dom_max = 0;
    long   n_thr1 = 0, n_thr2 = 0;
    vector<Hot> top;                                  // top-20 hotspots
};
__attribute__((noinline)) static void reduce_hour(const Config& c, const Inputs& in, const vector<double>& C, HourStats& st) {
    double sum[NDIST] = {0}, mx[NDIST], ps[NDIST] = {0}, pw[NDIST] = {0}; long cnt[NDIST] = {0};
    for (int d = 0; d < NDIST; d++) mx[d] = -1e300;
    long n1 = 0, n2 = 0; double tot = 0, totp = 0, totw = 0, gmx = -1e300;
    auto worse = [](const Hot& a, const Hot& b) { return a.v > b.v || (a.v == b.v && a.idx < b.idx); };   // min-heap comparator
    priority_queue<Hot, vector<Hot>, decltype(worse)> heap(worse);
    size_t n = C.size();
    for (size_t k = 0; k < n; k++) {
        double v = C[k]; int d = in.district[k]; double p = in.pop[k];
        sum[d] += v; cnt[d]++; if (v > mx[d]) mx[d] = v;
        ps[d] += v * p; pw[d] += p; tot += v; totp += v * p; totw += p; if (v > gmx) gmx = v;
        if (v > c.thr1) { n1++; }
        if (v > c.thr2) { n2++; }
        if (heap.size() < 20) heap.push({v, (int)k});
        else if (worse({v, (int)k}, heap.top())) { heap.pop(); heap.push({v, (int)k}); }
    }
    for (int d = 0; d < NDIST; d++) { st.dmean[d] = sum[d] / cnt[d]; st.dmax[d] = mx[d]; st.dpop[d] = ps[d] / pw[d]; }
    st.dom_mean = tot / n; st.dom_max = gmx; st.dom_pop = totp / totw; st.n_thr1 = n1; st.n_thr2 = n2;
    st.top.clear(); while (!heap.empty()) { st.top.push_back(heap.top()); heap.pop(); }
    reverse(st.top.begin(), st.top.end());            // descending order
}

// ------------------------------------------------------------------ self test
static int selftest(const Config& base) {
    int fails = 0; FILE* f = stdout;
    auto report = [&](const char* name, bool ok, const char* detail) { fprintf(f, "[%s] %s : %s\n", ok ? "PASS" : "FAIL", name, detail); if (!ok) fails++; };
    char buf[512];
    // T1 work table (cell updates per member) + dt rule
    struct Row { const char* t; long steps; double upd; };
    Row table[4] = {{"S", 1200, 1.7e7}, {"M", 5232, 1.2e9}, {"L", 15360, 2.2e10}, {"XL", 38400, 2.2e11}};
    for (auto& r : table) {
        Config c = base; c.tier = r.t; apply_tier(c); Stepping s = compute_dt(c);
        double upd = (double)c.N * c.N * s.total_steps;
        bool ok = s.total_steps == r.steps && fabs(upd - r.upd) / r.upd < 0.05;
        snprintf(buf, sizeof buf, "tier %s: dt_max=%.3f s, %d steps/h, %ld steps/48h, %.3e updates (table: %ld, %.1e)", r.t, s.dt_max, s.steps_per_hour, s.total_steps, upd, r.steps, r.upd);
        report("work table / stability dt", ok, buf);
    }
    // common tiny setup
    Config c = base; c.tier = "S"; apply_tier(c); c.N = 32; c.dx = 1000; const int N = c.N;
    Stepping s = compute_dt(c);
    Coef k0 = {s.dt * c.K / (c.dx * c.dx), 0, 0, 0, 0, 0, s.dt};
    vector<double> A((size_t)N * N), B((size_t)N * N), Z((size_t)N * N, 0.0);
    // T2 uniform field, no wind/decay/source stays unchanged
    fill(A.begin(), A.end(), 77.0); for (int n = 0; n < 500; n++) { step_field(A.data(), B.data(), Z.data(), N, k0); A.swap(B); }
    double dev = 0; for (double v : A) dev = max(dev, fabs(v - 77.0));
    snprintf(buf, sizeof buf, "max |C-77| after 500 steps = %.3e", dev); report("uniform field invariant", dev < 1e-12, buf);
    // T3 pure decay vs analytic exp(-lambda t)
    Coef kd = k0; kd.decay = s.dt * c.lambda; fill(A.begin(), A.end(), 100.0);
    int nst = s.steps_per_hour * 6; for (int n = 0; n < nst; n++) { step_field(A.data(), B.data(), Z.data(), N, kd); A.swap(B); }
    double ana = 100.0 * exp(-c.lambda * s.dt * nst), rel = fabs(A[N * N / 2] - ana) / ana;
    snprintf(buf, sizeof buf, "numerical %.6f vs analytic %.6f (rel. err %.2e)", A[N * N / 2], ana, rel); report("decay vs analytic", rel < 1e-3, buf);
    // T4 mass conservation of diffusion with zero-gradient boundaries
    fill(A.begin(), A.end(), 0.0); A[(size_t)(N / 2) * N + N / 2] = 1000.0; double m0 = 1000.0;
    for (int n = 0; n < 2000; n++) { step_field(A.data(), B.data(), Z.data(), N, k0); A.swap(B); }
    double m1 = 0; for (double v : A) m1 += v;
    snprintf(buf, sizeof buf, "mass before %.6f, after %.6f (rel. change %.2e)", m0, m1, fabs(m1 - m0) / m0); report("diffusion conserves mass", fabs(m1 - m0) / m0 < 1e-10, buf);
    // T5 positivity / stability: strong wind at the stability limit must stay non-negative and bounded
    Coef ks = k0; ks.ap = s.dt * 3.0 / c.dx; ks.bp = s.dt * 3.0 / c.dx; fill(A.begin(), A.end(), 0.0); A[(size_t)(N / 2) * N + N / 2] = 1000.0;
    for (int n = 0; n < 40; n++) { step_field(A.data(), B.data(), Z.data(), N, ks); A.swap(B); }
    double mn = 1e300, mxv = -1e300; for (double v : A) { mn = min(mn, v); mxv = max(mxv, v); }
    snprintf(buf, sizeof buf, "min %.3e, max %.3f after 40 steps at |u|=|v|=3 m/s (blob still inside domain)", mn, mxv); report("stability (no blow-up, no negatives)", mn > -1e-9 && mxv > 1.0 && mxv <= 1000.0 + 1e-9, buf);
    // T6 in-place vs double-buffered update (why double buffering is mandatory)
    vector<double> P((size_t)N * N, 0.0), Q; P[(size_t)(N / 2) * N + N / 2] = 1000.0; Q = P; vector<double> R((size_t)N * N);
    step_field(P.data(), R.data(), Z.data(), N, k0);                       // correct: read P, write R
    // incorrect: update Q in place, row by row, cell by cell
    double kd_ = k0.kd;
    for (int i = 0; i < N; i++) for (int j = 0; j < N; j++) {
        auto at = [&](int a, int b) { a = max(0, min(N - 1, a)); b = max(0, min(N - 1, b)); return Q[(size_t)a * N + b]; };
        Q[(size_t)i * N + j] = at(i, j) + kd_ * (at(i, j + 1) + at(i, j - 1) + at(i + 1, j) + at(i - 1, j) - 4 * at(i, j));
    }
    double md = 0; for (size_t k = 0; k < R.size(); k++) md = max(md, fabs(R[k] - Q[k]));
    snprintf(buf, sizeof buf, "max |in-place - double-buffer| after ONE step = %.3e (>0 proves in-place is order-dependent)", md);
    report("in-place update is unsafe", md > 1e-6, buf);
    fprintf(f, "\nSELFTEST %s (%d failure%s)\n", fails ? "FAILED" : "PASSED", fails, fails == 1 ? "" : "s");
    return fails ? 1 : 0;
}

// ------------------------------------------------------------------ main
int main(int argc, char** argv) {
    Config c; apply_tier(c); parse_args(c, argc, argv);
    if (c.selftest) return selftest(c);
    auto T0 = Clock::now();
    Inputs in = generate_inputs(c);                                   // <-- replace with instructor loader
    const int N = c.N; const size_t NN = (size_t)N * N;
    Stepping st = compute_dt(c);
    double t_init = secs(T0, Clock::now()), t_sten = 0, t_src = 0, t_red = 0, t_out = 0;
    printf("SmogCast serial | tier %s  grid %dx%d  dx=%.0f m  members=%d  hours=%d\n", c.tier.c_str(), N, N, c.dx, c.members, c.hours);
    printf("dt_max=%.4f s  steps/hour=%d  dt=%.4f s  total steps/member=%ld  cell updates/member=%.3e\n",
           st.dt_max, st.steps_per_hour, st.dt, st.total_steps, (double)NN * st.total_steps);
    string mk = "mkdir -p " + c.outdir; if (system(mk.c_str())) return 1;
    auto t1 = Clock::now();
    FILE* fd = fopen((c.outdir + "/district_stats.csv").c_str(), "w");
    FILE* fs = fopen((c.outdir + "/domain_summary.csv").c_str(), "w");
    FILE* fh = fopen((c.outdir + "/hotspots_top20.csv").c_str(), "w");
    fprintf(fd, "member,hour,district,mean,max,popweighted_exposure\n");
    fprintf(fs, "member,hour,domain_mean,domain_max,domain_popweighted,cells_gt_thr1,cells_gt_thr2\n");
    fprintf(fh, "member,hour,rank,row,col,value\n");
    t_out += secs(t1, Clock::now());

    vector<double> C(NN), Cn(NN), S(NN);
    vector<double> prob1, prob2; int bsz = max(1, (int)lround(1000.0 / c.dx)); int M1 = N / bsz;
    prob1.assign((size_t)M1 * M1, 0.0); prob2.assign((size_t)M1 * M1, 0.0);
    vector<double> checksum(c.members, 0.0);
    HourStats hs;
    for (int m = 0; m < c.members; m++) {
        fill(C.begin(), C.end(), c.c0);
        for (int h = 0; h < c.hours; h++) {
            auto a = Clock::now();
            build_source(in, in.band_amp[h], S);
            double u = in.U[(size_t)m * c.hours + h], v = in.V[(size_t)m * c.hours + h];
            Coef k; k.dt = st.dt; k.kd = st.dt * c.K / (c.dx * c.dx);
            k.ap = st.dt * max(u, 0.0) / c.dx; k.am = st.dt * min(u, 0.0) / c.dx;
            k.bp = st.dt * max(v, 0.0) / c.dx; k.bm = st.dt * min(v, 0.0) / c.dx; k.decay = st.dt * c.lambda;
            auto b = Clock::now();
            for (int n = 0; n < st.steps_per_hour; n++) { step_field(C.data(), Cn.data(), S.data(), N, k); C.swap(Cn); }   // swap = next becomes current
            auto d = Clock::now();
            reduce_hour(c, in, C, hs);
            auto e = Clock::now();
            for (int q = 0; q < NDIST; q++) fprintf(fd, "%d,%d,%d,%.6f,%.6f,%.6f\n", m, h + 1, q, hs.dmean[q], hs.dmax[q], hs.dpop[q]);
            fprintf(fs, "%d,%d,%.6f,%.6f,%.6f,%ld,%ld\n", m, h + 1, hs.dom_mean, hs.dom_max, hs.dom_pop, hs.n_thr1, hs.n_thr2);
            for (size_t r = 0; r < hs.top.size(); r++) fprintf(fh, "%d,%d,%zu,%d,%d,%.6f\n", m, h + 1, r + 1, hs.top[r].idx / N, hs.top[r].idx % N, hs.top[r].v);
            auto f2 = Clock::now();
            t_src += secs(a, b); t_sten += secs(b, d); t_red += secs(d, e); t_out += secs(e, f2);
        }
        double cs = 0; for (double x : C) cs += x; checksum[m] = cs;
        // 1 km exceedance probability (block mean of final-hour field)
        for (int I = 0; I < M1; I++) for (int J = 0; J < M1; J++) {
            double s = 0; for (int a = 0; a < bsz; a++) for (int b = 0; b < bsz; b++) s += C[(size_t)(I * bsz + a) * N + J * bsz + b];
            s /= (double)bsz * bsz; if (s > c.thr1) prob1[(size_t)I * M1 + J] += 1.0; if (s > c.thr2) prob2[(size_t)I * M1 + J] += 1.0;
        }
        if (m == 0) {  // control-member final field for plotting / regression tests
            auto g = Clock::now(); FILE* ff = fopen((c.outdir + "/final_field_member0.csv").c_str(), "w");
            fprintf(ff, "row,col,value\n");
            for (int I = 0; I < N; I++) for (int J = 0; J < N; J++) if (c.tier == "S" || (I % max(1, bsz) == 0 && J % max(1, bsz) == 0))
                fprintf(ff, "%d,%d,%.8e\n", I, J, C[(size_t)I * N + J]);
            fclose(ff); t_out += secs(g, Clock::now());
        }
    }
    auto g = Clock::now();
    fclose(fd); fclose(fs); fclose(fh);
    if (c.write_prob) {
        FILE* fp = fopen((c.outdir + "/exceedance_prob_1km_h48.csv").c_str(), "w");
        fprintf(fp, "row,col,P_gt_thr1,P_gt_thr2\n");
        for (int I = 0; I < M1; I++) for (int J = 0; J < M1; J++) fprintf(fp, "%d,%d,%.4f,%.4f\n", I, J, prob1[(size_t)I * M1 + J] / c.members, prob2[(size_t)I * M1 + J] / c.members);
        fclose(fp);
    }
    FILE* fc = fopen((c.outdir + "/checksum.txt").c_str(), "w");
    for (int m = 0; m < c.members; m++) fprintf(fc, "member %d  sum(C_final) = %.12e\n", m, checksum[m]);
    fclose(fc);
    t_out += secs(g, Clock::now());
    double t_total = secs(T0, Clock::now());
    FILE* ft = fopen((c.outdir + "/timing.txt").c_str(), "w");
    for (FILE* o : {stdout, ft}) {
        fprintf(o, "--- timing (seconds, wall clock, std::chrono::steady_clock) ---\n");
        fprintf(o, "input/init      : %10.4f\n", t_init);
        fprintf(o, "source refresh  : %10.4f\n", t_src);
        fprintf(o, "stencil steps   : %10.4f\n", t_sten);
        fprintf(o, "hourly reduce   : %10.4f\n", t_red);
        fprintf(o, "output (I/O)    : %10.4f\n", t_out);
        fprintf(o, "TOTAL           : %10.4f\n", t_total);
        fprintf(o, "stencil share   : %9.2f %%\n", 100.0 * t_sten / t_total);
        fprintf(o, "throughput      : %10.3f Mcell-updates/s (stencil only)\n", (double)NN * st.total_steps * c.members / t_sten / 1e6);
    }
    fclose(ft);
    printf("checksum member 0: %.12e\nfinal domain max (member 0 control run, hour %d): see %s/domain_summary.csv\n", checksum[0], c.hours, c.outdir.c_str());
    return 0;
}
