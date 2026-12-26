// Independent check of lj-nine-directions, geometric part: exclude every
// candidate near-graph on 10 vertices by branch-and-bound over spherical caps.
// C++17, single file.  Every floating operation that enters a pruning decision
// is enclosed by outward rounding: one nextafter step after each correctly
// rounded IEEE operation (+, -, *, /, sqrt).  acos is used only by heuristics.
//
// Usage: caps A B C npoints maxnodes [unsound] < graphs.txt
//   graphs.txt: one graph per line, edges "i-j" (near pairs); every other pair
//   is a far pair.  Near: dot in [A,B]; far: dot in [-1,C].
//   EXCLUDED means every branch ended with an empty domain (a proof);
//   SURVIVES means a branch reached cells of radius < 1e-7 or the node limit.
//   Optional env CAPS_WITNESS=file (npoints lines "x y z", same labels as the
//   graph): positive control that follows the branch containing the given
//   configuration and stops with an error if any of its cells is pruned.
#include <cmath>
#include <cstdint>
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
static inline I dotI(const double* a, const double* b) {
    I s = mul(mk(a[0]), mk(b[0]));
    s = add(s, mul(mk(a[1]), mk(b[1])));
    return add(s, mul(mk(a[2]), mk(b[2])));
}

// A cell is the set of unit vectors in the closed convex cone spanned by 1-3
// integer generators.  Since cRlo > 0 the cap {x : angle(x,c) <= R}, with
// cos R = cRlo <= cos angle(c, g_k) for every generator, is spherically convex
// and contains the cell.
struct Cell {
    int ng;
    double g[3][3];
    double c[3];
    I cn;          // |c|
    double cRlo;   // cos R (R is the cap radius used in all tests)
    double sRhi;   // upper bound of sin R
    double rad;    // approximate R, heuristics only
};

static Cell make(int ng, const double gs[][3]) {
    Cell z;
    z.ng = ng;
    for (int k = 0; k < ng; k++) for (int t = 0; t < 3; t++) {
        z.g[k][t] = gs[k][t];
        if (fabs(gs[k][t]) > 4e15) { fprintf(stderr, "integer overflow\n"); exit(2); }
    }
    for (int t = 0; t < 3; t++) z.c[t] = 0;
    for (int k = 0; k < ng; k++) {
        double nn = sqrt(gs[k][0] * gs[k][0] + gs[k][1] * gs[k][1] + gs[k][2] * gs[k][2]);
        for (int t = 0; t < 3; t++) z.c[t] += gs[k][t] / nn;   // any double vector is a valid centre
    }
    z.cn = isqrt(dotI(z.c, z.c));
    double cr = 1;
    for (int k = 0; k < ng; k++) {
        I gn = isqrt(dotI(z.g[k], z.g[k]));
        I q = divp(dotI(z.c, z.g[k]), mul(z.cn, gn));
        cr = min(cr, q.lo);
    }
    z.cRlo = cr;
    if (z.cRlo <= 0) { fprintf(stderr, "cell too large\n"); exit(2); }
    z.sRhi = isqrt(sub(mk(1), sqr(mk(z.cRlo)))).hi;
    z.rad = acos(min(1.0, z.cRlo));
    return z;
}

// exact subdivision: sums of integer generators are exact while below 2^53
static void children(const Cell& P, vector<Cell>& out) {
    if (P.ng == 1) { out.push_back(P); return; }
    if (P.ng == 2) {
        double m[3];
        for (int t = 0; t < 3; t++) m[t] = P.g[0][t] + P.g[1][t];
        double a[2][3], b[2][3];
        memcpy(a[0], P.g[0], sizeof m); memcpy(a[1], m, sizeof m);
        memcpy(b[0], m, sizeof m); memcpy(b[1], P.g[1], sizeof m);
        out.push_back(make(2, a)); out.push_back(make(2, b));
        return;
    }
    double ab[3], bc[3], ca[3];
    for (int t = 0; t < 3; t++) {
        ab[t] = P.g[0][t] + P.g[1][t];
        bc[t] = P.g[1][t] + P.g[2][t];
        ca[t] = P.g[2][t] + P.g[0][t];
    }
    double q[4][3][3];
    auto set = [&](int i, const double* x, const double* y, const double* z) {
        memcpy(q[i][0], x, 24); memcpy(q[i][1], y, 24); memcpy(q[i][2], z, 24);
    };
    set(0, P.g[0], ab, ca); set(1, ab, P.g[1], bc); set(2, ca, bc, P.g[2]); set(3, ab, bc, ca);
    for (int i = 0; i < 4; i++) out.push_back(make(3, q[i]));
}

static I Aw, Bw, Cw;           // enclosures of the window ends
static bool UNSOUND = false;   // negative control: ignore cap radii

// Necessary condition for x in P, y in Q with the required relation.  With
// theta = angle(cP,cQ) and R = RP+RQ <= 1 rad, angle(x,y) lies in
// [max(0,theta-R), min(pi,theta+R)]; near needs cos(theta-R) >= A and
// cos(theta+R) <= B, far needs cos(theta+R) <= C (valid since A < cos 1 and
// C > -cos 1; checked in main).
static bool compat(const Cell& P, const Cell& Q, int near) {
    I g = divp(dotI(P.c, Q.c), mul(P.cn, Q.cn));
    g.lo = max(g.lo, -1.0); g.hi = min(g.hi, 1.0);
    I cR = sub(mul(I{P.cRlo, 1}, I{Q.cRlo, 1}), mul(I{0, P.sRhi}, I{0, Q.sRhi}));
    I sR = add(mul(I{0, P.sRhi}, I{Q.cRlo, 1}), mul(I{P.cRlo, 1}, I{0, Q.sRhi}));
    cR.hi = 1; sR.lo = 0;
    if (UNSOUND) { cR = mk(1); sR = mk(0); }
    if (cR.lo < 0.55) return true;            // R might exceed 1 rad: no test
    I s = isqrt(sub(mk(1), sqr(g)));          // sin theta
    I hiDot = add(mul(g, cR), mul(s, sR));    // contains cos(theta - R)
    I loDot = sub(mul(g, cR), mul(s, sR));    // contains cos(theta + R)
    if (near) return hiDot.hi >= Aw.lo && loDot.lo <= Bw.hi;
    return loDot.lo <= Cw.hi;
}

static int n;
static int adj[16][16];
static long long nodes, maxnodes;
static double minrad_seen;
static size_t BUDGET = 2000;
static bool WIT = false;
static double W[16][3];

typedef vector<vector<Cell>> Dom;

// Witness bookkeeping only (not used in any pruning decision).  Cross products
// of the integer generators are exact in 128-bit integers; only the final dot
// product with the floating witness is rounded.
typedef __int128 i128;
static void crossI(const i128* a, const i128* b, i128* o) {
    o[0] = a[1] * b[2] - a[2] * b[1]; o[1] = a[2] * b[0] - a[0] * b[2]; o[2] = a[0] * b[1] - a[1] * b[0];
}
static long double dotW(const double* w, const i128* x, long double& norm) {
    long double s = 0, q = 0;
    for (int t = 0; t < 3; t++) { long double v = (long double)x[t]; s += w[t] * v; q += v * v; }
    norm = sqrtl(q);
    return s;
}
static bool contains(const Cell& P, const double* w) {
    const long double tol = 1e-12L;
    i128 G[3][3];
    for (int k = 0; k < P.ng; k++) for (int t = 0; t < 3; t++) G[k][t] = (i128)(long long)P.g[k][t];
    long double nm;
    if (P.ng == 1) {
        long double gn = sqrtl((long double)(G[0][0] * G[0][0] + G[0][1] * G[0][1] + G[0][2] * G[0][2]));
        long double d = 0;
        for (int t = 0; t < 3; t++) { long double e = w[t] - (long double)G[0][t] / gn; d += e * e; }
        return d < 1e-20L;
    }
    if (P.ng == 2) {
        i128 nrm[3], a[3], b[3];
        crossI(G[0], G[1], nrm);
        if (fabsl(dotW(w, nrm, nm)) > tol * nm) return false;      // in the plane
        crossI(G[1], nrm, a);    // w.(G1 x n) = (w x G1).n  ~ coefficient of G0
        crossI(nrm, G[0], b);    // w.(n x G0) = (G0 x w).n  ~ coefficient of G1
        long double na, nb;
        return dotW(w, a, na) >= -tol * na && dotW(w, b, nb) >= -tol * nb;
    }
    i128 x0[3], x1[3], x2[3];
    crossI(G[1], G[2], x0); crossI(G[2], G[0], x1); crossI(G[0], G[1], x2);
    long double o = 0;
    for (int t = 0; t < 3; t++) o += (long double)G[0][t] * (long double)x0[t];
    long double sg = o > 0 ? 1 : -1, n0, n1, n2;
    long double d0 = sg * dotW(w, x0, n0), d1 = sg * dotW(w, x1, n1), d2 = sg * dotW(w, x2, n2);
    return d0 >= -tol * n0 && d1 >= -tol * n1 && d2 >= -tol * n2;
}
static bool hasWitness(const vector<Cell>& D, int i) {
    for (const Cell& P : D) if (contains(P, W[i])) return true;
    return false;
}

// arc consistency (AC-3): remove from D[i] every cell without a compatible
// cell in D[j]; revisit arcs into a vertex whose domain shrank.
static bool propagate(Dom& D, int changedVertex) {
    vector<pair<int, int>> q;
    vector<vector<char>> inq(n, vector<char>(n, 0));
    for (int i = 0; i < n; i++) for (int j = 0; j < n; j++)
        if (i != j && (changedVertex < 0 || j == changedVertex || i == changedVertex)) { q.push_back({i, j}); inq[i][j] = 1; }
    size_t h = 0;
    while (h < q.size()) {
        auto [i, j] = q[h++];
        inq[i][j] = 0;
        vector<Cell> keep;
        keep.reserve(D[i].size());
        for (const Cell& P : D[i]) {
            bool ok = false;
            for (const Cell& Q : D[j]) if (compat(P, Q, adj[i][j])) { ok = true; break; }
            if (ok) keep.push_back(P);
            else if (WIT && getenv("CAPS_DEBUG") && contains(P, W[i])) {
                fprintf(stderr, "prune witness cell of %d by %d (near=%d) ng=%d rad=%.3g\n", i, j, adj[i][j], P.ng, P.rad);
                bool any = false;
                for (const Cell& Q : D[j]) if (contains(Q, W[j])) {
                    any = true;
                    double gg = (P.c[0]*Q.c[0]+P.c[1]*Q.c[1]+P.c[2]*Q.c[2])/(P.cn.lo*Q.cn.lo);
                    double ww = W[i][0]*W[j][0]+W[i][1]*W[j][1]+W[i][2]*W[j][2];
                    fprintf(stderr, "  Q rad=%.3g centre-dot=%.6f witness-dot=%.6f\n", Q.rad, gg, ww);
                }
                if (!any) fprintf(stderr, "  no cell of %d contains its witness\n", j);
            }
        }
        if (keep.size() != D[i].size()) {
            D[i].swap(keep);
            if (D[i].empty()) return false;
            for (int k = 0; k < n; k++) if (k != i && !inq[k][i]) { q.push_back({k, i}); inq[k][i] = 1; }
        }
        if (h > 1000000) { q.erase(q.begin(), q.begin() + h); h = 0; }
    }
    return true;
}

// returns true if every branch ends with an empty domain
static bool solve(Dom D, int depth, int changed) {
    nodes++;
    if (nodes > maxnodes) return false;
    bool alive = propagate(D, changed);
    if (WIT) {
        for (int i = 0; i < n; i++) if (!alive || !hasWitness(D[i], i)) {
            printf("WITNESS LOST at node %lld vertex %d\n", nodes, i);
            exit(3);
        }
    }
    if (!alive) return true;
    vector<double> mr(n, 0);
    double br = -1;
    for (int i = 0; i < n; i++) { for (const Cell& P : D[i]) mr[i] = max(mr[i], P.rad); br = max(br, mr[i]); }
    minrad_seen = min(minrad_seen, br);
    if (br < 1e-7) return false;              // a (near-)feasible configuration survives
    // choice: largest radius / number of cells; refine that vertex, or, when
    // the total number of cells exceeds the budget, split its domain
    size_t tot = 0;
    for (int i = 0; i < n; i++) tot += D[i].size();
    int bi = -1;
    double bs = -1;
    bool over = tot > BUDGET;
    for (int i = 0; i < n; i++) {
        if (mr[i] < 1e-7) continue;
        if (over && D[i].size() < 2) continue;
        double s = mr[i] / D[i].size();
        if (s > bs) { bs = s; bi = i; }
    }
    if (bi < 0) { for (int i = 0; i < n; i++) if (mr[i] == br) { bi = i; break; } over = false; }
    vector<Cell>& Di = D[bi];
    if (over && Di.size() > 1) {
        // split the domain along the coordinate of largest spread
        int ax = 0; double best = -1;
        for (int t = 0; t < 3; t++) {
            double lo = 1e300, hi = -1e300;
            for (const Cell& P : Di) { double v = P.c[t] / P.cn.lo; lo = min(lo, v); hi = max(hi, v); }
            if (hi - lo > best) { best = hi - lo; ax = t; }
        }
        vector<Cell> s = Di;
        sort(s.begin(), s.end(), [&](const Cell& a, const Cell& b) { return a.c[ax] / a.cn.lo < b.c[ax] / b.cn.lo; });
        size_t h = s.size() / 2;
        Dom D1 = D, D2 = D;
        D1[bi].assign(s.begin(), s.begin() + h);
        D2[bi].assign(s.begin() + h, s.end());
        if (WIT) return solve(hasWitness(D1[bi], bi) ? D1 : D2, depth + 1, bi);
        if (!solve(D1, depth + 1, bi)) return false;
        return solve(D2, depth + 1, bi);
    }
    vector<Cell> ref;
    for (const Cell& P : Di) {
        if (P.rad > mr[bi] * 0.5) children(P, ref); else ref.push_back(P);
    }
    if (WIT && getenv("CAPS_DEBUG") && !hasWitness(ref, bi)) {
        fprintf(stderr, "lost in refinement of %d\n", bi);
        for (const Cell& P : Di) if (contains(P, W[bi])) {
            fprintf(stderr, " parent ng=%d gens", P.ng);
            for (int k = 0; k < P.ng; k++) fprintf(stderr, " (%.17g %.17g %.17g)", P.g[k][0], P.g[k][1], P.g[k][2]);
            fprintf(stderr, "\n w=(%.17g %.17g %.17g)\n", W[bi][0], W[bi][1], W[bi][2]);
        }
    }
    D[bi].swap(ref);
    return solve(D, depth + 1, bi);
}

static void rotate_witness() {
    // rotation taking W0 to the pole, W1 to {y=0, x>=0}, then reflection y->-y if W2.y<0
    auto nz = [](double* v) { double s = sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]); for (int t = 0; t < 3; t++) v[t] /= s; };
    for (int i = 0; i < n; i++) nz(W[i]);
    double e3[3] = {W[0][0], W[0][1], W[0][2]};
    double e1[3] = {W[1][0], W[1][1], W[1][2]};
    double d = e1[0] * e3[0] + e1[1] * e3[1] + e1[2] * e3[2];
    for (int t = 0; t < 3; t++) e1[t] -= d * e3[t];
    nz(e1);
    double e2[3] = {e3[1] * e1[2] - e3[2] * e1[1], e3[2] * e1[0] - e3[0] * e1[2], e3[0] * e1[1] - e3[1] * e1[0]};
    for (int i = 0; i < n; i++) {
        double x = 0, y = 0, z = 0;
        for (int t = 0; t < 3; t++) { x += W[i][t] * e1[t]; y += W[i][t] * e2[t]; z += W[i][t] * e3[t]; }
        W[i][0] = x; W[i][1] = y; W[i][2] = z;
    }
    W[0][0] = W[0][1] = 0; W[0][2] = 1; W[1][1] = 0;
    if (W[2][1] < 0) for (int i = 0; i < n; i++) W[i][1] = -W[i][1];
}

int main(int argc, char** argv) {
    if (argc < 6) { fprintf(stderr, "usage: caps A B C npoints maxnodes [unsound]\n"); return 1; }
    auto encl = [](const char* s) { double x = strtod(s, nullptr); return I{dn(x), up(x)}; };
    Aw = encl(argv[1]); Bw = encl(argv[2]); Cw = encl(argv[3]);
    if (!(Aw.hi < 0.54 && Cw.lo > -0.54 && Aw.hi < Bw.lo && Cw.hi < 0)) { fprintf(stderr, "window outside the supported range\n"); return 1; }
    int npts = atoi(argv[4]);
    maxnodes = atoll(argv[5]);
    if (argc > 6 && !strcmp(argv[6], "unsound")) UNSOUND = true;
    if (getenv("CAPS_BUDGET")) BUDGET = atol(getenv("CAPS_BUDGET"));
    double Win[16][3];
    if (getenv("CAPS_WITNESS")) {
        WIT = true;
        FILE* f = fopen(getenv("CAPS_WITNESS"), "r");
        for (int i = 0; i < npts; i++) if (fscanf(f, "%lf %lf %lf", &Win[i][0], &Win[i][1], &Win[i][2]) != 3) { fprintf(stderr, "witness\n"); return 1; }
        fclose(f);
    }
    // initial cells: octahedron faces subdivided twice (the 4 faces with y>=0 for v2)
    const double V[6][3] = {{1, 0, 0}, {-1, 0, 0}, {0, 1, 0}, {0, -1, 0}, {0, 0, 1}, {0, 0, -1}};
    vector<Cell> sphere, upper;
    for (int a = 0; a < 2; a++) for (int b = 2; b < 4; b++) for (int c = 4; c < 6; c++) {
        double gs[3][3];
        memcpy(gs[0], V[a], 24); memcpy(gs[1], V[b], 24); memcpy(gs[2], V[c], 24);
        Cell f = make(3, gs);
        vector<Cell> l1, l2;
        children(f, l1);
        for (auto& x : l1) children(x, l2);
        for (auto& x : l2) { sphere.push_back(x); if (b == 2) upper.push_back(x); }
    }
    vector<Cell> meridian;   // half great circle y = 0, x >= 0, from pole to pole
    {
        double a[2][3] = {{0, 0, 1}, {1, 0, 0}}, b[2][3] = {{1, 0, 0}, {0, 0, -1}};
        vector<Cell> m0 = {make(2, a), make(2, b)}, m1, m2;
        for (auto& x : m0) children(x, m1);
        for (auto& x : m1) children(x, m2);
        meridian = m2;
    }
    double pole[1][3] = {{0, 0, 1}};
    Cell P0 = make(1, pole);
    string line;
    int gi = 0, excluded = 0, survived = 0;
    long long total = 0;
    while (getline(cin, line)) {
        if (line.empty() || line == "\r") continue;
        memset(adj, 0, sizeof adj);
        n = 0;
        stringstream ss(line);
        string tok;
        vector<pair<int, int>> E;
        while (ss >> tok) {
            int a, b;
            if (sscanf(tok.c_str(), "%d-%d", &a, &b) != 2) { fprintf(stderr, "bad token\n"); return 1; }
            E.push_back({a, b});
            n = max(n, max(a, b) + 1);
        }
        if (n > npts) { fprintf(stderr, "vertex label too large\n"); return 1; }
        n = npts;                            // isolated vertices are allowed
        for (auto& e : E) adj[e.first][e.second] = adj[e.second][e.first] = 1;
        // order: v0 = a vertex of maximum degree, then greedily the vertex with
        // most near edges to those already ordered (ties: larger degree)
        vector<int> deg(n, 0);
        for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) deg[i] += adj[i][j];
        int r0 = max_element(deg.begin(), deg.end()) - deg.begin();
        vector<int> order = {r0};
        vector<char> used(n, 0);
        used[r0] = 1;
        while ((int)order.size() < n) {
            int bj = -1, bsc = -1;
            for (int j = 0; j < n; j++) if (!used[j]) {
                int s = 0;
                for (int k : order) s += adj[j][k];
                s = s * 100 + deg[j];
                if (s > bsc) { bsc = s; bj = j; }
            }
            order.push_back(bj);
            used[bj] = 1;
        }
        int tmp[16][16];
        for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) tmp[i][j] = adj[order[i]][order[j]];
        memcpy(adj, tmp, sizeof adj);
        if (WIT) { for (int i = 0; i < n; i++) memcpy(W[i], Win[order[i]], 24); rotate_witness(); }
        // symmetry: rotations put v0 at the pole and v1 in the half-plane
        // {y=0, x>=0}; the reflection y -> -y then gives v2 with y >= 0
        Dom D(n);
        D[0] = {P0};
        for (int i = 1; i < n; i++) D[i] = sphere;
        D[1] = meridian;
        D[2] = upper;
        nodes = 0; minrad_seen = 10;
        bool ex = solve(D, 0, -1);
        total += nodes;
        if (ex) excluded++; else survived++;
        printf("graph %d edges %zu %s nodes=%lld minrad=%.3g\n", gi, E.size(),
               ex ? "EXCLUDED" : (WIT ? "WITNESS-RETAINED" : "SURVIVES"), nodes, minrad_seen);
        fflush(stdout);
        gi++;
    }
    printf("summary graphs=%d excluded=%d survived=%d total_nodes=%lld\n", gi, excluded, survived, total);
    return 0;
}
