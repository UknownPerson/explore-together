// Independent check of lj-nine-directions, second geometric solver.
// Pole-and-azimuth formulation: v0 is the north pole, every other vertex i has
// z_i = v_i . v0 in an interval and an azimuth phi_i.  For fixed z-intervals
// each pair constraint confines |phi_j - phi_i| (mod 360 deg) to an interval,
// obtained from enclosures of cos(dphi); the azimuths are then decided exactly
// as a simple temporal network (difference constraints, negative-cycle test),
// branching over the disjunctive segments.  If every segment choice is
// inconsistent the z-box is excluded; otherwise the widest z-interval is
// bisected.  Interval arithmetic: outward rounding after every IEEE operation.
// Angles in the network are integers in units of 1/1000 degree.
//
// Usage: stn A B C npoints maxboxes < graphs.txt
//   env STN_WITNESS=file: positive control that follows the given configuration
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>
#include <algorithm>
#include <iostream>
#include <sstream>
using namespace std;

static inline double dn(double x) { return nextafter(x, -INFINITY); }
static inline double up(double x) { return nextafter(x, INFINITY); }
struct I { double lo, hi; };
static inline I mk(double a) { return {a, a}; }
static inline I add(I a, I b) { return {dn(a.lo + b.lo), up(a.hi + b.hi)}; }
static inline I sub(I a, I b) { return {dn(a.lo - b.hi), up(a.hi - b.lo)}; }
static inline I mul(I a, I b) {
    double p[4] = {a.lo * b.lo, a.lo * b.hi, a.hi * b.lo, a.hi * b.hi};
    return {dn(*min_element(p, p + 4)), up(*max_element(p, p + 4))};
}
static inline I sqr(I a) {
    double l = fabs(a.lo), h = fabs(a.hi);
    double mx = max(l, h), mn = (a.lo <= 0 && a.hi >= 0) ? 0 : min(l, h);
    return {max(0.0, dn(mn * mn)), up(mx * mx)};
}
static inline I divp(I a, I b) {  // requires b.lo > 0
    double p[4] = {a.lo / b.lo, a.lo / b.hi, a.hi / b.lo, a.hi / b.hi};
    return {dn(*min_element(p, p + 4)), up(*max_element(p, p + 4))};
}
static inline I isqrt(I a) { return {a.lo <= 0 ? 0 : max(0.0, dn(sqrt(a.lo))), up(sqrt(max(0.0, a.hi)))}; }

const int HALF = 180000, TURN = 360000;   // 1/1000 degree
static vector<I> cosT;                     // enclosures of cos(k millidegrees)

static void build_table() {
    I pi = {3.141592653589793, up(3.141592653589793)};   // double(pi) < pi < next double
    I d = divp(pi, mk(HALF));
    I d2 = sqr(d);
    // Taylor with alternating remainders (|d| < 1e-4)
    I c = sub(mk(1), mul(d2, mk(0.5)));
    c = add(c, mul(mul(d2, d2), I{dn(1.0 / 24), up(1.0 / 24)}));
    c = add(c, I{-1e-30, 1e-30});            // |remainder| <= d^6/720 < 1e-31
    I s = sub(d, mul(mul(d2, d), I{dn(1.0 / 6), up(1.0 / 6)}));
    s = add(s, I{-1e-25, 1e-25});            // |remainder| <= d^5/120 < 2e-26
    // exact angle addition from a coarse table to keep widths small
    const int STEP = 1000;
    vector<I> cs(STEP + 1), ss(STEP + 1);
    cs[0] = mk(1); ss[0] = mk(0);
    for (int k = 1; k <= STEP; k++) {
        cs[k] = sub(mul(cs[k - 1], c), mul(ss[k - 1], s));
        ss[k] = add(mul(ss[k - 1], c), mul(cs[k - 1], s));
    }
    I C1 = cs[STEP], S1 = ss[STEP];                       // one degree
    vector<I> cd(181), sd(181);
    cd[0] = mk(1); sd[0] = mk(0);
    for (int k = 1; k <= 180; k++) {
        cd[k] = sub(mul(cd[k - 1], C1), mul(sd[k - 1], S1));
        sd[k] = add(mul(sd[k - 1], C1), mul(cd[k - 1], S1));
    }
    cosT.resize(HALF + 1);
    for (int k = 0; k <= HALF; k++) {
        int a = k / STEP, b = k % STEP;
        I v = (b == 0) ? cd[a] : sub(mul(cd[a], cs[b]), mul(sd[a], ss[b]));
        v.lo = max(v.lo, -1.0); v.hi = min(v.hi, 1.0);
        cosT[k] = v;
    }
    cosT[0] = mk(1);
    if (!(cosT[HALF].lo <= -1 + 1e-9 && cosT[HALF].hi - cosT[HALF].lo < 1e-9 && cosT[90000].hi < 1e-9 && cosT[90000].lo > -1e-9)) {
        fprintf(stderr, "cos table check failed\n"); exit(2);
    }
    double wmax = 0;
    for (auto& v : cosT) wmax = max(wmax, v.hi - v.lo);
    fprintf(stderr, "cos table: max width %.3g\n", wmax);
}
// k with k units <= arccos(c) (cos(k) >= c certainly)
static int lowerAngle(double c) {
    if (c >= 1) return 0;
    int lo = 0, hi = HALF;            // invariant: cosT[lo].lo >= c holds for lo
    if (cosT[HALF].lo >= c) return HALF;
    while (hi - lo > 1) { int m = (lo + hi) / 2; if (cosT[m].lo >= c) lo = m; else hi = m; }
    return lo;
}
// k with k units >= arccos(c) (cos(k) <= c certainly)
static int upperAngle(double c) {
    if (c <= -1) return HALF;
    if (cosT[0].hi <= c) return 0;
    int lo = 0, hi = HALF;            // invariant: cosT[hi].hi <= c
    if (!(cosT[HALF].hi <= c)) return HALF;
    while (hi - lo > 1) { int m = (lo + hi) / 2; if (cosT[m].hi <= c) hi = m; else lo = m; }
    return hi;
}

static I Aw, Bw, Cw;
static int n;
static int adj[16][16];
static long long boxes, maxboxes, stnNodes;
static bool WIT = false;
static double Wz[16], Wphi[16];

struct Seg { long long a, b; };
static vector<Seg> allowed[16][16];   // for i<j: allowed values of phi_j - phi_i

// allowed |dphi| interval [l,h] for the pair; false if the pair is infeasible
static bool pairRange(I zi, I zj, int near, int& l, int& h) {
    I si = isqrt(sub(mk(1), sqr(zi))), sj = isqrt(sub(mk(1), sqr(zj)));
    I zz = mul(zi, zj), ss = mul(si, sj);
    double dmax = up(zz.hi + ss.hi), dmin = dn(zz.lo - ss.hi);
    if (near) { if (dmax < Aw.lo || dmin > Bw.hi) return false; }
    else if (dmin > Cw.hi) return false;
    l = 0; h = HALF;
    if (ss.lo <= 1e-12) return true;           // a vertex may sit at a pole: no azimuth bound
    if (near) {
        I L = divp(sub(mk(Aw.lo), zz), ss);    // cos dphi >= L.lo
        I U = divp(sub(mk(Bw.hi), zz), ss);    // cos dphi <= U.hi
        l = lowerAngle(U.hi);
        h = upperAngle(L.lo);
    } else {
        I U = divp(sub(mk(Cw.hi), zz), ss);
        l = lowerAngle(U.hi);
    }
    return l <= h;
}

static vector<pair<int, int>> pairOrder;
const long long INF = (long long)4e15;

static bool addC(long long D[16][16], int u, int v, long long w) {   // phi_v - phi_u <= w
    if (D[u][v] <= w) return true;
    if (D[v][u] + w < 0) return false;
    for (int x = 0; x < n; x++) {
        if (D[x][u] >= INF) continue;
        long long xu = D[x][u] + w;
        for (int y = 0; y < n; y++) {
            if (D[v][y] >= INF) continue;
            long long c = xu + D[v][y];
            if (c < D[x][y]) D[x][y] = c;
        }
    }
    for (int x = 0; x < n; x++) if (D[x][x] < 0) return false;
    return true;
}

static vector<int> witSeg;   // witness: index of its segment per pair (or -1)
static bool witPath;

static bool dfs(int k, long long D[16][16], bool onWit) {
    stnNodes++;
    if (k == (int)pairOrder.size()) { if (onWit) witPath = true; return true; }
    auto [i, j] = pairOrder[k];
    long long lo = -D[j][i], hi = D[i][j];     // current range of phi_j - phi_i
    const vector<Seg>& S = allowed[i][j];
    for (int t = 0; t < (int)S.size(); t++) {
        if (S[t].b < lo || S[t].a > hi) continue;
        long long E[16][16];
        memcpy(E, D, sizeof E);
        if (!addC(E, i, j, S[t].b) || !addC(E, j, i, -S[t].a)) continue;
        bool ow = onWit && witSeg[k] == t;
        if (dfs(k + 1, E, ow)) {
            if (!WIT || witPath) return true;
        }
    }
    return false;
}

// returns true if the box is excluded
static bool solveBox(vector<I> Z) {
    boxes++;
    if (boxes > maxboxes) return false;
    // pair ranges and segments
    for (int i = 1; i < n; i++) for (int j = i + 1; j < n; j++) {
        int l, h;
        if (!pairRange(Z[i], Z[j], adj[i][j], l, h)) {
            if (WIT) { printf("WITNESS LOST: pair %d %d infeasible at box %lld\n", i, j, boxes); exit(3); }
            return true;
        }
        vector<Seg> s = {{l, h}, {-h, -l}, {TURN - h, TURN - l}, {-TURN + l, -TURN + h}};
        sort(s.begin(), s.end(), [](const Seg& a, const Seg& b) { return a.a < b.a; });
        vector<Seg> m;
        for (auto& x : s) { if (!m.empty() && x.a <= m.back().b) m.back().b = max(m.back().b, x.b); else m.push_back(x); }
        allowed[i][j] = m;
    }
    // network: node 1 is the azimuth origin (phi_1 = 0), 0 <= phi_i <= TURN,
    // phi_2 <= HALF (reflection)
    long long D[16][16];
    for (int x = 0; x < n; x++) for (int y = 0; y < n; y++) D[x][y] = (x == y) ? 0 : INF;
    bool ok = true;
    for (int i = 2; i < n && ok; i++) ok = addC(D, 1, i, i == 2 ? HALF : TURN) && addC(D, i, 1, 0);
    if (WIT) {
        witSeg.assign(pairOrder.size(), -1);
        for (size_t k = 0; k < pairOrder.size(); k++) {
            auto [i, j] = pairOrder[k];
            double d = Wphi[j] - Wphi[i];
            for (int t = 0; t < (int)allowed[i][j].size(); t++)
                if (d >= allowed[i][j][t].a - 1e-6 && d <= allowed[i][j][t].b + 1e-6) witSeg[k] = t;
            if (witSeg[k] < 0) { printf("WITNESS LOST: pair %d %d dphi %.3f outside allowed set at box %lld\n", i, j, d, boxes); exit(3); }
        }
        for (int i = 1; i < n; i++) if (Wz[i] < Z[i].lo || Wz[i] > Z[i].hi) { printf("WITNESS LOST: z\n"); exit(3); }
    }
    witPath = false;
    bool feasible = ok && dfs(0, D, WIT);
    if (WIT && !witPath) { printf("WITNESS LOST: its segment choice was rejected at box %lld\n", boxes); exit(3); }
    if (!feasible) return true;
    // bisect the z-interval of largest angular width
    int bi = -1; double bw = -1;
    for (int i = 1; i < n; i++) {
        double w = acos(max(-1.0, Z[i].lo)) - acos(min(1.0, Z[i].hi));
        if (w > bw) { bw = w; bi = i; }
    }
    if (bw < 1e-7) return false;
    double mid = 0.5 * (Z[bi].lo + Z[bi].hi);
    vector<I> Z1 = Z, Z2 = Z;
    Z1[bi].hi = mid; Z2[bi].lo = mid;
    if (WIT) return solveBox(Wz[bi] <= mid ? Z1 : Z2);
    if (!solveBox(Z1)) return false;
    return solveBox(Z2);
}

int main(int argc, char** argv) {
    if (argc < 6) { fprintf(stderr, "usage: stn A B C npoints maxboxes\n"); return 1; }
    auto encl = [](const char* s) { double x = strtod(s, nullptr); return I{dn(x), up(x)}; };
    Aw = encl(argv[1]); Bw = encl(argv[2]); Cw = encl(argv[3]);
    if (!(Aw.hi < Bw.lo && Cw.hi < 0 && Aw.lo > 0)) { fprintf(stderr, "window\n"); return 1; }
    int npts = atoi(argv[4]);
    maxboxes = atoll(argv[5]);
    build_table();
    double Win[16][3];
    if (getenv("STN_WITNESS")) {
        WIT = true;
        FILE* f = fopen(getenv("STN_WITNESS"), "r");
        for (int i = 0; i < npts; i++) if (fscanf(f, "%lf %lf %lf", &Win[i][0], &Win[i][1], &Win[i][2]) != 3) return 1;
        fclose(f);
    }
    string line;
    int gi = 0, excluded = 0, open_ = 0;
    while (getline(cin, line)) {
        if (line.empty() || line == "\r") continue;
        memset(adj, 0, sizeof adj);
        stringstream ss(line);
        string tok;
        int E = 0;
        while (ss >> tok) {
            int a, b;
            if (sscanf(tok.c_str(), "%d-%d", &a, &b) != 2 || a >= npts || b >= npts) { fprintf(stderr, "bad token\n"); return 1; }
            adj[a][b] = adj[b][a] = 1; E++;
        }
        n = npts;
        vector<int> deg(n, 0);
        for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) deg[i] += adj[i][j];
        // v0: maximum degree; v1: a neighbour of v0 (azimuth origin); then
        // greedily by number of near edges to the vertices already ordered
        int r0 = max_element(deg.begin(), deg.end()) - deg.begin();
        vector<int> order = {r0};
        vector<char> used(n, 0); used[r0] = 1;
        while ((int)order.size() < n) {
            int bj = -1, bs = -1;
            for (int j = 0; j < n; j++) if (!used[j]) {
                int s = 0;
                for (int k : order) s += adj[j][k] * (k == r0 ? 3 : 1);
                s = s * 100 + deg[j];
                if (s > bs) { bs = s; bj = j; }
            }
            order.push_back(bj); used[bj] = 1;
        }
        if (!adj[order[0]][order[1]]) { fprintf(stderr, "v1 must be a neighbour of v0\n"); return 1; }
        int tmp[16][16];
        for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) tmp[i][j] = adj[order[i]][order[j]];
        memcpy(adj, tmp, sizeof adj);
        // pair order: near pairs first, by the later vertex
        pairOrder.clear();
        for (int pass = 0; pass < 2; pass++)
            for (int j = 2; j < n; j++) for (int i = 1; i < j; i++)
                if (adj[i][j] == (pass == 0)) pairOrder.push_back({i, j});
        if (WIT) {
            double W[16][3];
            for (int i = 0; i < n; i++) {
                double s = sqrt(Win[order[i]][0] * Win[order[i]][0] + Win[order[i]][1] * Win[order[i]][1] + Win[order[i]][2] * Win[order[i]][2]);
                for (int t = 0; t < 3; t++) W[i][t] = Win[order[i]][t] / s;
            }
            double e3[3] = {W[0][0], W[0][1], W[0][2]}, e1[3] = {W[1][0], W[1][1], W[1][2]};
            double d = e1[0] * e3[0] + e1[1] * e3[1] + e1[2] * e3[2];
            for (int t = 0; t < 3; t++) e1[t] -= d * e3[t];
            double s1 = sqrt(e1[0] * e1[0] + e1[1] * e1[1] + e1[2] * e1[2]);
            for (int t = 0; t < 3; t++) e1[t] /= s1;
            double e2[3] = {e3[1] * e1[2] - e3[2] * e1[1], e3[2] * e1[0] - e3[0] * e1[2], e3[0] * e1[1] - e3[1] * e1[0]};
            double sgn = 1;
            for (int i = 0; i < n; i++) {
                double x = 0, y = 0, z = 0;
                for (int t = 0; t < 3; t++) { x += W[i][t] * e1[t]; y += W[i][t] * e2[t]; z += W[i][t] * e3[t]; }
                if (i == 2 && y < 0) sgn = -1;
                Wz[i] = z; Wphi[i] = atan2(y, x);
            }
            for (int i = 1; i < n; i++) {
                double p = sgn * Wphi[i] * 180000.0 / 3.14159265358979323846;
                if (p < 0) p += TURN;
                Wphi[i] = p;
            }
            Wphi[1] = 0;
        }
        // initial z-intervals: [A,B] for neighbours of v0, [-1,C] otherwise
        vector<I> Z(n);
        for (int i = 1; i < n; i++) Z[i] = adj[0][i] ? I{Aw.lo, Bw.hi} : I{-1, Cw.hi};
        boxes = 0; stnNodes = 0;
        bool ex = solveBox(Z);
        if (ex) excluded++; else open_++;
        printf("graph %d edges %d %s boxes=%lld stn_nodes=%lld\n", gi, E,
               ex ? "EXCLUDED" : (WIT ? "WITNESS-RETAINED" : "OPEN"), boxes, stnNodes);
        fflush(stdout);
        gi++;
    }
    printf("summary graphs=%d excluded=%d open=%d\n", gi, excluded, open_);
    return 0;
}
