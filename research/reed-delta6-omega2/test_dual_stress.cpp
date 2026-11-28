#include <iostream>
#include <vector>
#include <algorithm>
#include <random>
#include <numeric>
#include <cstdint>
#include <tuple>
using namespace std;

// DUAL ADVERSARIAL STRESS TEST:
//   TEST A: Evolutionary search for a TF Δ<=6 graph (n=15..45) whose local minimum of (f,-|I|,o)
//           (under 1-v + 2-v adjacent moves) has o > 0, OR minimizing the gap f(best_with_C5) - f(global)!
//   TEST B: Evolutionary search for a TF Δ<=6 graph (n=22..44) with SMALL α(G)/n that breaks I-MATCHING(6)
//           (every MIS I has a vertex of deg >= 2 in G[S(I)] — or even a component of size >= 4 in G[S(I)]!)!

struct Graph {
    int n;
    vector<uint64_t> adj;
    vector<int> deg;
    Graph(int n=0) : n(n), adj(n, 0), deg(n, 0) {}
    void add_edge(int u, int v) {
        if (u == v || ((adj[u] >> v) & 1ULL)) return;
        adj[u] |= (1ULL << v); adj[v] |= (1ULL << u);
        deg[u]++; deg[v]++;
    }
    void del_edge(int u, int v) {
        if (!((adj[u] >> v) & 1ULL)) return;
        adj[u] &= ~(1ULL << v); adj[v] &= ~(1ULL << u);
        deg[u]--; deg[v]--;
    }
    bool can_add(int u, int v, int maxD = 6) const {
        if (u == v || ((adj[u] >> v) & 1ULL)) return false;
        if (deg[u] >= maxD || deg[v] >= maxD) return false;
        return (adj[u] & adj[v]) == 0ULL;
    }
    // Evaluate (f, -|I|, o) fast using bitmasks (n <= 64)
    tuple<int,int,int> eval3(const vector<int8_t>& p) const {
        uint64_t m0=0, m1=0, m2=0;
        int v0=0, v1=0, v2=0;
        for (int u=0;u<n;u++) {
            if (p[u]==0) { m0 |= (1ULL<<u); v0++; }
            else if (p[u]==1) { m1 |= (1ULL<<u); v1++; }
            else { m2 |= (1ULL<<u); v2++; }
        }
        int e0=0, e1=0, e2=0;
        for (int u=0;u<n;u++) {
            if (p[u]==0) e0 += __builtin_popcountll(adj[u] & m0);
            else if (p[u]==1) e1 += __builtin_popcountll(adj[u] & m1);
            else e2 += __builtin_popcountll(adj[u] & m2);
        }
        e0 /= 2; e1 /= 2; e2 /= 2;
        int f = e0 + (e1 - 2*v1) + (e2 - 2*v2);
        int oddc = 0;
        uint64_t vis = 0;
        for (int u=0;u<n;u++) {
            if (p[u]==0 || ((vis>>u)&1ULL)) continue;
            uint64_t mp = (p[u]==1 ? m1 : m2);
            uint64_t comp = (1ULL<<u), front = (1ULL<<u);
            while (front) {
                int x = __builtin_ctzll(front); front &= front - 1;
                uint64_t nb = (adj[x] & mp) & ~comp;
                comp |= nb; front |= nb;
            }
            vis |= comp;
            int sz = __builtin_popcountll(comp);
            if (sz >= 3 && (sz & 1)) {
                bool all2 = true;
                uint64_t t = comp;
                while (t) {
                    int x = __builtin_ctzll(t); t &= t - 1;
                    if (__builtin_popcountll(adj[x] & mp) != 2) { all2 = false; break; }
                }
                if (all2) oddc++;
            }
        }
        return {f, -v0, oddc};
    }

    // Check if an independent set mask I is maximal, and compute bad2 = #{v in S(I) : deg_{S(I)}(v) >= 2}
    // and max_comp_size in G[S(I)]!
    pair<int,int> score_IS(uint64_t I) const {
        uint64_t S = 0;
        for (int u=0;u<n;u++) {
            if ((I>>u)&1ULL) continue;
            if (deg[u] == 6 && __builtin_popcountll(adj[u] & I) == 1) S |= (1ULL << u);
        }
        int bad2 = 0;
        uint64_t t = S;
        while (t) {
            int u = __builtin_ctzll(t); t &= t - 1;
            if (__builtin_popcountll(adj[u] & S) >= 2) bad2++;
        }
        int maxc = 0;
        uint64_t vis = 0;
        t = S;
        while (t) {
            int u = __builtin_ctzll(t); t &= t - 1;
            if ((vis>>u)&1ULL) continue;
            uint64_t comp = (1ULL<<u), front = (1ULL<<u);
            while (front) {
                int x = __builtin_ctzll(front); front &= front - 1;
                uint64_t nb = (adj[x] & S) & ~comp;
                comp |= nb; front |= nb;
            }
            vis |= comp;
            maxc = max(maxc, __builtin_popcountll(comp));
        }
        return {bad2, maxc};
    }
};

// Fast greedy-random MIS finder + local 1-swap / 2-swap descent to minimize (bad2, maxc)!
// Returns min (bad2, maxc) found over R restarts, plus max |I| found!
tuple<int,int,int> test_IMATCH(const Graph& G, int R, mt19937& rng) {
    int best_bad2 = 999, best_maxc = 999, max_alpha = 0;
    vector<int> ord(G.n);
    iota(ord.begin(), ord.end(), 0);
    for (int r = 0; r < R; r++) {
        shuffle(ord.begin(), ord.end(), rng);
        uint64_t I = 0, forbid = 0;
        for (int u : ord) {
            if (!((forbid >> u) & 1ULL)) {
                I |= (1ULL << u);
                forbid |= (1ULL << u) | G.adj[u];
            }
        }
        max_alpha = max(max_alpha, __builtin_popcountll(I));
        auto cur = G.score_IS(I);
        // Local search: try adding a vertex v not in I, removing N(v)∩I, and greedily extending to maximal!
        for (int iter = 0; iter < 40 && cur.first > 0; iter++) {
            bool imp = false;
            for (int v = 0; v < G.n && !imp; v++) {
                if ((I >> v) & 1ULL) continue;
                uint64_t I2 = (I & ~G.adj[v]) | (1ULL << v);
                // Re-extend to maximal IS
                uint64_t f2 = 0;
                uint64_t t = I2;
                while (t) { int x = __builtin_ctzll(t); t &= t-1; f2 |= (1ULL<<x) | G.adj[x]; }
                uint64_t rem = ((1ULL << G.n) - 1) & ~f2;
                while (rem) {
                    int x = __builtin_ctzll(rem);
                    I2 |= (1ULL << x);
                    rem &= ~((1ULL << x) | G.adj[x]);
                }
                max_alpha = max(max_alpha, __builtin_popcountll(I2));
                auto sc2 = G.score_IS(I2);
                if (sc2 < cur) { cur = sc2; I = I2; imp = true; }
            }
            if (!imp) break;
        }
        if (cur < make_pair(best_bad2, best_maxc)) {
            best_bad2 = cur.first; best_maxc = cur.second;
        }
        if (best_bad2 == 0) break;
    }
    return {best_bad2, best_maxc, max_alpha};
}

Graph random_tf6(int n, mt19937& rng) {
    Graph G(n);
    vector<pair<int,int>> es;
    for (int i=0;i<n;i++) for (int j=i+1;j<n;j++) es.push_back({i,j});
    shuffle(es.begin(), es.end(), rng);
    for (auto [u, v] : es) if (G.can_add(u, v, 6)) G.add_edge(u, v);
    return G;
}

int main() {
    mt19937 rng(314159);

    // TEST B FIRST: Evolve TF Δ<=6 graphs of sizes n = 26, 28, 30, 32, 36, 40 to MINIMIZE α(G)
    // and check if ANY of them break I-MATCHING(6)!!
    cout << "=== TEST B: Evolutionary small-alpha search for I-MATCHING(6) counterexample ===\n";
    for (int n : {24, 26, 28, 30, 34, 38}) {
        // Start with 10 random TF6 graphs, evolve each for 400 edge-swap mutations minimizing alpha!
        int min_alpha = 999, worst_bad2 = 0, worst_maxc = 0;
        Graph bestG(n);
        for (int start = 0; start < 6; start++) {
            Graph G = random_tf6(n, rng);
            // Measure approx alpha (max over 40 random greedy MIS + 1-swaps)
            auto eval_alpha = [&](const Graph& H) {
                int a = 0;
                vector<int> ord(H.n); iota(ord.begin(), ord.end(), 0);
                for (int r=0;r<30;r++) {
                    shuffle(ord.begin(), ord.end(), rng);
                    uint64_t I=0, fb=0;
                    for (int u : ord) if (!((fb>>u)&1ULL)) { I|=(1ULL<<u); fb|=(1ULL<<u)|H.adj[u]; }
                    a = max(a, __builtin_popcountll(I));
                }
                return a;
            };
            int cur_a = eval_alpha(G);
            int cur_e = 0; for (int d : G.deg) cur_e += d; cur_e /= 2;
            for (int step = 0; step < 300; step++) {
                Graph G2 = G;
                // Delete 2 random edges, greedily add random valid edges!
                for (int k=0;k<2;k++) {
                    int u = rng() % n;
                    if (G2.deg[u] > 0) {
                        uint64_t m = G2.adj[u];
                        int pick = rng() % G2.deg[u];
                        int v = -1;
                        while (m) { int x = __builtin_ctzll(m); m &= m-1; if (pick-- == 0) { v = x; break; } }
                        if (v != -1) G2.del_edge(u, v);
                    }
                }
                for (int tries = 0; tries < 80; tries++) {
                    int u = rng() % n, v = rng() % n;
                    if (G2.can_add(u, v, 6)) G2.add_edge(u, v);
                }
                int e2 = 0; for (int d : G2.deg) e2 += d; e2 /= 2;
                if (e2 < cur_e - 2) continue;
                int a2 = eval_alpha(G2);
                if (a2 < cur_a || (a2 == cur_a && e2 >= cur_e)) {
                    G = G2; cur_a = a2; cur_e = e2;
                }
            }
            auto [b2, mc, ma] = test_IMATCH(G, 60, rng);
            if (ma < min_alpha) { min_alpha = ma; bestG = G; }
            worst_bad2 = max(worst_bad2, b2);
            worst_maxc = max(worst_maxc, mc);
        }
        int edges = 0; for (int d : bestG.deg) edges += d; edges /= 2;
        cout << "  n=" << n << ": min_alpha=" << min_alpha << " (alpha/n=" << (double)min_alpha/n
             << ", bestG edges=" << edges << "/" << 3*n << "), worst_bad2=" << worst_bad2
             << ", worst_maxc=" << worst_maxc << "\n";
    }

    // TEST A: Check 2,000 random & evolved TF Δ<=6 graphs for ANY local minimum of (f,-|I|,o)
    // under 1-vertex + 2-vertex adjacent moves with o > 0!
    // Specifically test on dense TF Δ<=6 graphs (n=18..42)!
    cout << "\n=== TEST A: 1,000 dense TF Δ<=6 graphs (n=18..42), local min of (f,-|I|,o) ===\n";
    int bad_o = 0;
    for (int t = 0; t < 1000; t++) {
        int n = 18 + (t % 25);
        Graph G = random_tf6(n, rng);
        vector<int8_t> p(n);
        for (int i=0;i<n;i++) p[i] = rng() % 3;
        auto cur = G.eval3(p);
        bool imp = true;
        while (imp) {
            imp = false;
            for (int u=0;u<n && !imp;u++) {
                int8_t op = p[u];
                for (int8_t np=0;np<3;np++) if (np!=op) {
                    p[u]=np; auto ns=G.eval3(p);
                    if (ns < cur) { cur=ns; imp=true; break; }
                }
                if (!imp) p[u]=op;
            }
            if (imp) continue;
            for (int u=0;u<n && !imp;u++) {
                uint64_t m = G.adj[u] >> (u+1);
                int base = u + 1;
                while (m && !imp) {
                    int v = base + __builtin_ctzll(m);
                    m &= m - 1;
                    int8_t pu=p[u], pv=p[v];
                    for (int8_t nu=0;nu<3&&!imp;nu++) for (int8_t nv=0;nv<3&&!imp;nv++) {
                        if (nu==pu && nv==pv) continue;
                        p[u]=nu; p[v]=nv; auto ns=G.eval3(p);
                        if (ns < cur) { cur=ns; imp=true; break; }
                    }
                    if (!imp) { p[u]=pu; p[v]=pv; }
                }
            }
        }
        if (get<2>(cur) > 0) {
            bad_o++;
            cout << "  FOUND o=" << get<2>(cur) << " at n=" << n << " t=" << t << "!\n";
        }
    }
    cout << "  Total graphs with local min o>0: " << bad_o << " / 1000\n";
    return 0;
}
