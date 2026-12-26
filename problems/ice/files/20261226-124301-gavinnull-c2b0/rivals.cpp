// Basin hopping for water clusters with or without an ice core (rigid TIP4P-family models).
// Written independently of the topic's search.cpp; energy and ice core follow the definitions of water.py.
//
//   g++ -O3 -march=native -ffast-math -std=c++17 -pthread -o rivals rivals.cpp
//   ./rivals --start FILE --n N --seconds S --seed K --threads T --out PREFIX [--kT 2.5] [--model tip4p] [--core no|yes|any]
//   ./rivals --eval FILE [--model M]       energy, largest gradient component and ice core of a structure
//
// Each thread runs an independent chain from FILE (molecules are added on the surface or the least bound ones are
// removed if FILE has another size). Moves: relocation of a weakly bound molecule to the surface, reversal of a
// directed hydrogen-bond cycle, rotation of one or two molecules, and a shake of all molecules or of those near one.
// With --core no (default) a structure with a CHILL+ core of at least 10 molecules is rejected (--core yes: one with a
// smaller core), as is a structure that is not connected (O-O < 4 A) or has O-O < 2.3 A.
// Output: PREFIX-tK.xyz (best of chain K, relaxed to a largest gradient component below 1e-5) and a log on stdout.
// With --seconds 0 the program only relaxes FILE.
#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <mutex>
#include <random>
#include <sstream>
#include <string>
#include <thread>
#include <vector>
using std::vector;

struct V { double x = 0, y = 0, z = 0; };
static inline V operator+(V a, V b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
static inline V operator-(V a, V b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
static inline V operator*(V a, double s) { return {a.x * s, a.y * s, a.z * s}; }
static inline double dot(V a, V b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
static inline V cross(V a, V b) { return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x}; }
static inline double norm(V a) { return std::sqrt(dot(a, a)); }
static inline V unit(V a) { double n = norm(a); return n > 1e-12 ? a * (1 / n) : V{1, 0, 0}; }

const double PI = 3.14159265358979323846, ROH = 0.9572, HALF = 104.52 / 2 * PI / 180, KE = 1389.3526;
const double HC = ROH * std::cos(HALF), HS = ROH * std::sin(HALF);
double QH = 0.52, DM = 0.15, A12 = 2510400.0, C6 = 2552.24;
const int CORE = 10;
const double NEAR = 3.5;

struct Mol { V o, z, x; };  // O, unit bisector towards H, unit vector from H2 to H1
static inline V hyd(const Mol& m, int k) { return m.o + m.z * HC + m.x * (k ? -HS : HS); }
static inline V msite(const Mol& m) { return m.o + m.z * DM; }
typedef vector<Mol> Cl;

static V rotate(V v, V w) {
    double a = norm(w);
    if (a < 1e-15) return v;
    V n = w * (1 / a);
    double c = std::cos(a), s = std::sin(a);
    return v * c + cross(n, v) * s + n * (dot(n, v) * (1 - c));
}
static Mol aimed(V o, V a, V b) {  // hydrogens towards directions a and b (exact model shape)
    V z = unit(a + b), x = a - b;
    x = x - z * dot(x, z);
    if (norm(x) < 1e-8) { V t = std::fabs(z.x) < 0.9 ? V{1, 0, 0} : V{0, 1, 0}; x = cross(z, t); }
    return {o, z, unit(x)};
}
static Mol fromatoms(V o, V h1, V h2) { return aimed(o, unit(h1 - o), unit(h2 - o)); }

// ---------- energy and derivatives (translation of O, rotation about O) ----------
struct Work { vector<double> s[4][3], f[4][3]; vector<double> emol; };

double egrad(const Cl& c, vector<double>* g, Work& w, bool permol = false) {
    const int n = int(c.size());
    for (int a = 0; a < 4; a++) for (int k = 0; k < 3; k++) { w.s[a][k].resize(n); w.f[a][k].assign(n, 0.0); }
    if (permol) w.emol.assign(n, 0.0);
    for (int i = 0; i < n; i++) {
        V p[4] = {c[i].o, hyd(c[i], 0), hyd(c[i], 1), msite(c[i])};
        for (int a = 0; a < 4; a++) { w.s[a][0][i] = p[a].x; w.s[a][1][i] = p[a].y; w.s[a][2][i] = p[a].z; }
    }
    double tot = 0;
    const double q[4] = {0, QH, QH, -2 * QH};
    for (int i = 1; i < n; i++) {
        double ei = 0;
        // O-O Lennard-Jones
        {
            const double xi = w.s[0][0][i], yi = w.s[0][1][i], zi = w.s[0][2][i];
            const double *X = w.s[0][0].data(), *Y = w.s[0][1].data(), *Z = w.s[0][2].data();
            double *FX = w.f[0][0].data(), *FY = w.f[0][1].data(), *FZ = w.f[0][2].data();
            double e = 0, fx = 0, fy = 0, fz = 0;
            for (int j = 0; j < i; j++) {
                double dx = xi - X[j], dy = yi - Y[j], dz = zi - Z[j];
                double r2i = 1 / (dx * dx + dy * dy + dz * dz), r6 = r2i * r2i * r2i;
                double ej = r6 * (A12 * r6 - C6);
                double gg = r6 * (12 * A12 * r6 - 6 * C6) * r2i;
                e += ej; fx += gg * dx; fy += gg * dy; fz += gg * dz;
                FX[j] -= gg * dx; FY[j] -= gg * dy; FZ[j] -= gg * dz;
                if (permol) w.emol[j] += 0.5 * ej;
            }
            w.f[0][0][i] += fx; w.f[0][1][i] += fy; w.f[0][2][i] += fz; ei += e;
        }
        for (int a = 1; a < 4; a++) for (int b = 1; b < 4; b++) {
            const double qq = KE * q[a] * q[b];
            const double xi = w.s[a][0][i], yi = w.s[a][1][i], zi = w.s[a][2][i];
            const double *X = w.s[b][0].data(), *Y = w.s[b][1].data(), *Z = w.s[b][2].data();
            double *FX = w.f[b][0].data(), *FY = w.f[b][1].data(), *FZ = w.f[b][2].data();
            double e = 0, fx = 0, fy = 0, fz = 0;
            for (int j = 0; j < i; j++) {
                double dx = xi - X[j], dy = yi - Y[j], dz = zi - Z[j];
                double r2i = 1 / (dx * dx + dy * dy + dz * dz), ri = std::sqrt(r2i);
                double ej = qq * ri, gg = ej * r2i;
                e += ej; fx += gg * dx; fy += gg * dy; fz += gg * dz;
                FX[j] -= gg * dx; FY[j] -= gg * dy; FZ[j] -= gg * dz;
                if (permol) w.emol[j] += 0.5 * ej;
            }
            w.f[a][0][i] += fx; w.f[a][1][i] += fy; w.f[a][2][i] += fz; ei += e;
        }
        tot += ei;
        if (permol) w.emol[i] += 0.5 * ei;
    }
    if (g) {
        g->assign(6 * n, 0.0);
        for (int i = 0; i < n; i++) {
            V o{w.s[0][0][i], w.s[0][1][i], w.s[0][2][i]}, F{}, T{};
            for (int a = 0; a < 4; a++) {
                V fa{w.f[a][0][i], w.f[a][1][i], w.f[a][2][i]};
                V r{w.s[a][0][i], w.s[a][1][i], w.s[a][2][i]};
                F = F + fa;
                T = T + cross(r - o, fa);
            }
            double* gi = g->data() + 6 * i;
            gi[0] = -F.x; gi[1] = -F.y; gi[2] = -F.z; gi[3] = -T.x; gi[4] = -T.y; gi[5] = -T.z;
        }
    }
    return tot;
}

static Cl moved(const Cl& c, const vector<double>& st) {
    Cl out(c);
    for (size_t i = 0; i < c.size(); i++) {
        const double* s = st.data() + 6 * i;
        out[i].o = c[i].o + V{s[0], s[1], s[2]};
        V w{s[3], s[4], s[5]};
        out[i].z = unit(rotate(c[i].z, w));
        V x = rotate(c[i].x, w);
        x = x - out[i].z * dot(x, out[i].z);
        out[i].x = unit(x);
    }
    return out;
}

// L-BFGS with re-based rotations; returns energy, sets maxg
double relax(Cl& c, Work& w, double tol, int limit, double* maxg = nullptr) {
    vector<double> g, g2;
    double e = egrad(c, &g, w);
    const int M = 20;
    vector<vector<double>> S, Y;
    vector<double> R;
    double mg = 0;
    for (int it = 0; it < limit; it++) {
        mg = 0;
        for (double v : g) mg = std::max(mg, std::fabs(v));
        if (mg < tol) break;
        vector<double> d(g.size());
        for (size_t k = 0; k < g.size(); k++) d[k] = -g[k];
        vector<double> al(S.size());
        for (int h = int(S.size()) - 1; h >= 0; h--) {
            double a = 0;
            for (size_t k = 0; k < d.size(); k++) a += S[h][k] * d[k];
            a *= R[h]; al[h] = a;
            for (size_t k = 0; k < d.size(); k++) d[k] -= a * Y[h][k];
        }
        if (!S.empty()) {
            double yy = 0;
            for (double v : Y.back()) yy += v * v;
            double sc = 1 / (R.back() * yy);
            for (double& v : d) v *= sc;
        }
        for (size_t h = 0; h < S.size(); h++) {
            double b = 0;
            for (size_t k = 0; k < d.size(); k++) b += Y[h][k] * d[k];
            b *= R[h];
            for (size_t k = 0; k < d.size(); k++) d[k] += (al[h] - b) * S[h][k];
        }
        double slope = 0;
        for (size_t k = 0; k < d.size(); k++) slope += d[k] * g[k];
        if (slope >= 0) {
            S.clear(); Y.clear(); R.clear(); slope = 0;
            for (size_t k = 0; k < d.size(); k++) { d[k] = -g[k]; slope -= g[k] * g[k]; }
        }
        double dm = 0;
        for (double v : d) dm = std::max(dm, std::fabs(v));
        double size = std::min(1.0, 0.2 / dm);
        vector<double> st(d.size());
        Cl nc;
        double e2 = 0;
        bool ok = false;
        while (size > 1e-12) {
            for (size_t k = 0; k < d.size(); k++) st[k] = size * d[k];
            nc = moved(c, st);
            e2 = egrad(nc, &g2, w);
            if (e2 <= e + 1e-4 * size * slope + 1e-10) { ok = true; break; }
            size *= 0.5;
        }
        if (!ok) break;
        vector<double> y(g.size());
        double sy = 0;
        for (size_t k = 0; k < g.size(); k++) { y[k] = g2[k] - g[k]; sy += st[k] * y[k]; }
        if (sy > 1e-12) {
            if (int(S.size()) == M) { S.erase(S.begin()); Y.erase(Y.begin()); R.erase(R.begin()); }
            S.push_back(st); Y.push_back(y); R.push_back(1 / sy);
        }
        c.swap(nc); e = e2; g.swap(g2);
    }
    if (maxg) {
        mg = 0;
        for (double v : g) mg = std::max(mg, std::fabs(v));
        *maxg = mg;
    }
    return e;
}

// ---------- structure analysis (same definitions as water.py) ----------
static vector<vector<int>> neighbours(const Cl& c) {
    const int n = int(c.size());
    vector<vector<int>> out(n);
    for (int i = 0; i < n; i++) {
        vector<std::pair<double, int>> v;
        for (int j = 0; j < n; j++) if (j != i) {
            double d = norm(c[i].o - c[j].o);
            if (d < NEAR) v.push_back({d, j});
        }
        std::sort(v.begin(), v.end());
        for (size_t k = 0; k < v.size() && k < 4; k++) out[i].push_back(v[k].second);
    }
    return out;
}
static double corr(const vector<V>& u, const vector<V>& v) {
    auto tot = [](const vector<V>& a, const vector<V>& b) {
        double s = 0;
        for (auto& p : a) for (auto& q : b) { double x = dot(p, q); s += (5 * x * x * x - 3 * x) / 2; }
        return s;
    };
    double n = tot(u, u) * tot(v, v);
    return n > 1e-12 ? tot(u, v) / std::sqrt(n) : 0.0;
}
int icecore(const Cl& c) {
    const int n = int(c.size());
    auto nb = neighbours(c);
    vector<vector<V>> ways(n);
    for (int i = 0; i < n; i++) for (int j : nb[i]) ways[i].push_back(unit(c[j].o - c[i].o));
    vector<char> kind(n, 0);
    for (int i = 0; i < n; i++) {
        if (nb[i].size() < 4) continue;
        int st = 0, ec = 0;
        for (int j : nb[i]) { double x = corr(ways[i], ways[j]); st += x <= -0.8; ec += (x >= -0.35 && x <= 0.25); }
        if (st == 4 || (st == 3 && ec == 1)) kind[i] = 1;
    }
    vector<char> seen(n, 0);
    int best = 0;
    for (int i = 0; i < n; i++) {
        if (!kind[i] || seen[i]) continue;
        vector<int> todo{i};
        seen[i] = 1;
        int sz = 0;
        while (!todo.empty()) {
            int a = todo.back(); todo.pop_back(); sz++;
            for (int b = 0; b < n; b++) {
                if (!kind[b] || seen[b]) continue;
                bool linked = std::find(nb[a].begin(), nb[a].end(), b) != nb[a].end() || std::find(nb[b].begin(), nb[b].end(), a) != nb[b].end();
                if (linked) { seen[b] = 1; todo.push_back(b); }
            }
        }
        best = std::max(best, sz);
    }
    return best;
}
bool valid(const Cl& c) {
    const int n = int(c.size());
    for (int i = 0; i < n; i++) for (int j = 0; j < i; j++) if (norm(c[i].o - c[j].o) < 2.3) return false;
    vector<char> in(n, 0);
    vector<int> todo{0};
    in[0] = 1;
    int cnt = 1;
    while (!todo.empty()) {
        int a = todo.back(); todo.pop_back();
        for (int b = 0; b < n; b++) if (!in[b] && norm(c[a].o - c[b].o) < 4) { in[b] = 1; cnt++; todo.push_back(b); }
    }
    return cnt == n;
}
// donor bonds: hb[i][k] = acceptor of hydrogen k of molecule i, or -1
static vector<std::array<int, 2>> hbonds(const Cl& c) {
    const int n = int(c.size());
    vector<std::array<int, 2>> hb(n, {-1, -1});
    const double cut = -std::cos(30 * PI / 180);
    for (int i = 0; i < n; i++) for (int k = 0; k < 2; k++) {
        V h = hyd(c[i], k);
        double bd = 1e9;
        for (int j = 0; j < n; j++) {
            if (j == i) continue;
            double d = norm(c[i].o - c[j].o);
            if (d < NEAR && dot(unit(c[i].o - h), unit(c[j].o - h)) < cut && d < bd) { bd = d; hb[i][k] = j; }
        }
    }
    return hb;
}

// ---------- input / output ----------
Cl readxyz(const std::string& path) {
    std::ifstream f(path);
    if (!f) { fprintf(stderr, "cannot read %s\n", path.c_str()); exit(2); }
    int na; std::string line;
    f >> na; std::getline(f, line); std::getline(f, line);
    Cl c;
    for (int i = 0; i < na / 3; i++) {
        std::string s; V p[3];
        for (int k = 0; k < 3; k++) f >> s >> p[k].x >> p[k].y >> p[k].z;
        c.push_back(fromatoms(p[0], p[1], p[2]));
    }
    return c;
}
std::string model = "tip4p";
void writexyz(const std::string& path, const Cl& c, const std::string& comment) {
    FILE* f = fopen(path.c_str(), "w");
    fprintf(f, "%d\n%s\n", int(3 * c.size()), comment.c_str());
    for (auto& m : c) {
        V p[3] = {m.o, hyd(m, 0), hyd(m, 1)};
        const char* nm[3] = {"O", "H", "H"};
        for (int k = 0; k < 3; k++) fprintf(f, "%s %.10f %.10f %.10f\n", nm[k], p[k].x, p[k].y, p[k].z);
    }
    fclose(f);
}

// ---------- moves ----------
struct Chain {
    std::mt19937_64 rng;
    Work w;
    explicit Chain(unsigned long long s) : rng(s) {}
    double uni() { return std::uniform_real_distribution<double>(0, 1)(rng); }
    double gau() { return std::normal_distribution<double>(0, 1)(rng); }
    int below(int n) { return int(rng() % (unsigned long long)n); }
    V dir() { return unit({gau(), gau(), gau()}); }
    Mol randmol(V o) { V z = dir(), t = dir(); V x = unit(t - z * dot(t, z)); return {o, z, x}; }

    V com(const Cl& c) { V s{}; for (auto& m : c) s = s + m.o; return s * (1.0 / c.size()); }
    bool place(Cl& c, int skip, Mol& out) {  // a free site next to a surface molecule
        const int n = int(c.size());
        V ctr = com(c);
        auto hb = hbonds(c);
        vector<int> deg(n, 0);
        for (int i = 0; i < n; i++) for (int k = 0; k < 2; k++) if (hb[i][k] >= 0) { deg[i]++; deg[hb[i][k]]++; }
        for (int t = 0; t < 200; t++) {
            int k = below(n);
            if (k == skip || (deg[k] >= 4 && t < 150)) continue;
            V d = dir(), r = unit(c[k].o - ctr);
            if (dot(d, r) < 0) d = d * -1.0;
            V p = c[k].o + d * 2.8;
            double mn = 1e9;
            for (int j = 0; j < n; j++) if (j != skip) mn = std::min(mn, norm(c[j].o - p));
            if (mn > 2.55) { out = randmol(p); return true; }
        }
        return false;
    }
    bool surface(Cl& c) {
        egrad(c, nullptr, w, true);
        vector<int> idx(c.size());
        for (size_t i = 0; i < idx.size(); i++) idx[i] = int(i);
        std::sort(idx.begin(), idx.end(), [&](int a, int b) { return w.emol[a] > w.emol[b]; });
        int m = idx[below(std::max(1, int(c.size()) / 5))];
        Mol nm;
        if (!place(c, m, nm)) return false;
        c[m] = nm;
        return true;
    }
    bool loop(Cl& c) {
        auto hb = hbonds(c);
        const int n = int(c.size());
        for (int t = 0; t < 30; t++) {
            vector<int> path{below(n)};
            vector<int> hk;
            int cyc = -1;
            for (int s = 0; s < 40; s++) {
                int cur = path.back();
                vector<int> ks;
                for (int k = 0; k < 2; k++) if (hb[cur][k] >= 0) ks.push_back(k);
                if (ks.empty()) break;
                int k = ks[below(int(ks.size()))], nx = hb[cur][k];
                hk.push_back(k);
                auto it = std::find(path.begin(), path.end(), nx);
                if (it != path.end()) { cyc = int(it - path.begin()); break; }
                path.push_back(nx);
            }
            if (cyc < 0) continue;
            int L = int(path.size()) - cyc;
            if (L < 3) continue;
            Cl nc(c);
            bool ok = true;
            for (int a = 0; a < L; a++) {
                int i = path[cyc + a], prev = path[cyc + (a + L - 1) % L];
                int k = hk[cyc + a];
                V other = unit(hyd(c[i], 1 - k) - c[i].o), toprev = unit(c[prev].o - c[i].o);
                if (dot(other, toprev) > 0.8) { ok = false; break; }
                nc[i] = aimed(c[i].o, toprev, other);
            }
            if (!ok) continue;
            c.swap(nc);
            return true;
        }
        return false;
    }
    bool turn(Cl& c) {
        int k = 1 + (uni() < 0.4);
        for (int t = 0; t < k; t++) {
            int i = below(int(c.size()));
            V w = dir() * (PI / 3 + uni() * 2 * PI / 3);
            c[i].z = unit(rotate(c[i].z, w));
            V x = rotate(c[i].x, w);
            c[i].x = unit(x - c[i].z * dot(x, c[i].z));
        }
        return true;
    }
    bool shake(Cl& c) {  // half of the time all molecules a little, otherwise those within 5 A of one molecule strongly
        bool local = uni() < 0.5;
        V ctr = c[below(int(c.size()))].o;
        for (auto& m : c) {
            if (local && norm(m.o - ctr) > 5) continue;
            m.o = m.o + V{gau(), gau(), gau()} * (local ? 0.5 : 0.25);
            V w = dir() * ((local ? 1.2 : 0.3) * uni());
            m.z = unit(rotate(m.z, w));
            V x = rotate(m.x, w);
            m.x = unit(x - m.z * dot(x, m.z));
        }
        return true;
    }
};

struct Opt { std::string start, out; int n = 0, threads = 2; double seconds = 60, kT = 2.5; unsigned long long seed = 1; int core = 1;  // 0 any, 1 no ice core, 2 ice core required
    bool coreok(int c) const { return core == 0 || (core == 1 ? c < CORE : c >= CORE); }
};
std::mutex io;

void run(const Opt& o, int t) {
    Chain ch(o.seed * 1000003ULL + 7919ULL * t);
    auto t0 = std::chrono::steady_clock::now();
    auto el = [&] { return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(); };
    Cl c = readxyz(o.start);
    double e = relax(c, ch.w, 1e-3, 5000);
    while (int(c.size()) > o.n) {  // remove the least bound molecule
        egrad(c, nullptr, ch.w, true);
        int m = int(std::max_element(ch.w.emol.begin(), ch.w.emol.end()) - ch.w.emol.begin());
        c.erase(c.begin() + m);
        e = relax(c, ch.w, 1e-3, 5000);
    }
    while (int(c.size()) < o.n) {  // add on the surface, best of 8 trials
        Cl best; double eb = 1e18;
        for (int k = 0; k < 8; k++) {
            Cl d(c); Mol nm;
            if (!ch.place(d, -1, nm)) continue;
            d.push_back(nm);
            double ed = relax(d, ch.w, 1e-2, 2000);
            if (ed < eb && valid(d)) { eb = ed; best = d; }
        }
        if (best.empty()) { fprintf(stderr, "could not add a molecule\n"); return; }
        c = best;
        e = relax(c, ch.w, 1e-3, 5000);
    }
    int core = icecore(c);
    {
        std::lock_guard<std::mutex> l(io);
        printf("t%d start E=%.4f core=%d valid=%d\n", t, e, core, int(valid(c)));
        fflush(stdout);
    }
    Cl best = c, cur = c;
    double eb = !o.coreok(core) || !valid(c) ? 1e18 : e, ec = e;
    long steps = 0, acc = 0, since = 0;
    long tried[4] = {0, 0, 0, 0}, took[4] = {0, 0, 0, 0}, rej_ice = 0;
    while (el() < o.seconds) {
        Cl c2(cur);
        double r = ch.uni();
        int mv = r < 0.4 ? 0 : r < 0.7 ? 1 : r < 0.85 ? 2 : 3;
        bool ok = mv == 0 ? ch.surface(c2) : mv == 1 ? ch.loop(c2) : mv == 2 ? ch.turn(c2) : ch.shake(c2);
        if (!ok) continue;
        steps++; since++; tried[mv]++;
        double e2 = relax(c2, ch.w, 2e-3, 3000);
        bool good = valid(c2);
        if (good && !o.coreok(icecore(c2))) { good = false; rej_ice++; }
        if (good && (e2 < ec || ch.uni() < std::exp(-(e2 - ec) / o.kT))) {
            cur.swap(c2); ec = e2; acc++; took[mv]++;
            if (ec < eb - 1e-3) {
                eb = ec; best = cur; since = 0;
                std::lock_guard<std::mutex> l(io);
                printf("t%d step %ld t=%.0fs best E=%.4f move=%d\n", t, steps, el(), eb, mv);
                fflush(stdout);
            }
        }
        if (since > 400) { cur = best; ec = eb; since = 0; }
    }
    double mg;
    double ef = relax(best, ch.w, 1e-5, 20000, &mg);
    char path[512], com[256];
    snprintf(path, sizeof path, "%s-t%d.xyz", o.out.c_str(), t);
    snprintf(com, sizeof com, "model=%s n=%d E=%.6f kJ/mol core=%d (rivals.cpp)", model.c_str(), int(best.size()), ef, icecore(best));
    writexyz(path, best, com);
    std::lock_guard<std::mutex> l(io);
    printf("t%d done steps=%ld accepted=%ld rejected_ice=%ld moves tried/accepted surface %ld/%ld loop %ld/%ld turn %ld/%ld shake %ld/%ld final E=%.6f maxg=%.2e core=%d\n",
           t, steps, acc, rej_ice, tried[0], took[0], tried[1], took[1], tried[2], took[2], tried[3], took[3], ef, mg, icecore(best));
    fflush(stdout);
}

int main(int argc, char** argv) {
    Opt o;
    std::string eval;
    for (int i = 1; i + 1 < argc; i += 2) {
        std::string k = argv[i], v = argv[i + 1];
        if (k == "--start") o.start = v;
        else if (k == "--out") o.out = v;
        else if (k == "--n") o.n = std::stoi(v);
        else if (k == "--threads") o.threads = std::stoi(v);
        else if (k == "--seconds") o.seconds = std::stod(v);
        else if (k == "--kT") o.kT = std::stod(v);
        else if (k == "--seed") o.seed = std::stoull(v);
        else if (k == "--core") o.core = v == "any" ? 0 : v == "yes" ? 2 : 1;
        else if (k == "--eval") eval = v;
        else if (k == "--model") {
            model = v;
            auto sig = [](double q, double d, double kel, double s) { double e = 4 * kel * 0.00831446262; QH = q; DM = d; A12 = e * std::pow(s, 12); C6 = e * std::pow(s, 6); };
            if (v == "tip4p-2005") sig(0.5564, 0.1546, 93.2, 3.1589);
            else if (v == "tip4p-ice") sig(0.5897, 0.1577, 106.1, 3.1668);
            else if (v != "tip4p") { fprintf(stderr, "unknown model\n"); return 2; }
        } else { fprintf(stderr, "unknown option %s\n", k.c_str()); return 2; }
    }
    if (!eval.empty()) {  // energy, gradient and ice core of a file, for checking against water.py
        Cl c = readxyz(eval);
        Work w; vector<double> g;
        double e = egrad(c, &g, w);
        double mg = 0; for (double v : g) mg = std::max(mg, std::fabs(v));
        printf("%s n=%d E=%.6f maxg=%.3e core=%d valid=%d\n", eval.c_str(), int(c.size()), e, mg, icecore(c), int(valid(c)));
        return 0;
    }
    if (o.start.empty() || o.out.empty() || o.n <= 0) { fprintf(stderr, "need --start --out --n\n"); return 2; }
    printf("rivals: model=%s n=%d seconds=%.0f kT=%.2f seed=%llu threads=%d core=%s start=%s\n", model.c_str(), o.n, o.seconds, o.kT, o.seed, o.threads, o.core == 0 ? "any" : o.core == 1 ? "no" : "yes", o.start.c_str());
    vector<std::thread> th;
    for (int t = 0; t < o.threads; t++) th.emplace_back(run, std::cref(o), t);
    for (auto& x : th) x.join();
    return 0;
}
