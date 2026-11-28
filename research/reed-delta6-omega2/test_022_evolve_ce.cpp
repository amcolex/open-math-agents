#include <iostream>
#include <vector>
#include <algorithm>
#include <random>
#include <cstdint>
#include <tuple>
using namespace std;

// Adversarial evolutionary search for a finite triangle-free Δ<=6 graph G
// that has a genuine LOCAL (and GLOBAL) minimum P of (f, -|I|, o) with o(P) >= 1!
//
// Energy to MINIMIZE for a pair (G, P) where P has o(P) >= 1:
//   E = 100 * (# of 1-vertex beats of P)
//     + 20  * (# of 2-vertex adjacent beats of P)
//     + 5   * max(0, f(P) - f_rand_best(G))
//     + 10  * (# of Rabern steps that drop (f, -|I|, o) within 10 steps)
// If E == 0: WE FOUND A CANDIDATE COUNTEREXAMPLE TO THEOREM (0, 2, 2)!!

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
        int f = (e0 + e1 + e2)/2 - 2*(v1 + v2);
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
    // Count 1v beats and 2v adjacent beats of P under (f, -|I|, o)
    pair<int,int> count_beats(const vector<int8_t>& p) const {
        auto base = eval3(p);
        auto q = p;
        int b1 = 0, b2 = 0;
        for (int u=0;u<n;u++) {
            int8_t op = q[u];
            for (int8_t np=0;np<3;np++) if (np!=op) {
                q[u]=np; if (eval3(q) < base) b1++;
            }
            q[u]=op;
        }
        for (int u=0;u<n;u++) {
            uint64_t m = adj[u] >> (u+1);
            int bs = u+1;
            while (m) {
                int v = bs + __builtin_ctzll(m); m &= m-1;
                int8_t pu=q[u], pv=q[v];
                for (int8_t nu=0;nu<3;nu++) for (int8_t nv=0;nv<3;nv++) {
                    if (nu==pu && nv==pv) continue;
                    q[u]=nu; q[v]=nv;
                    if (eval3(q) < base) b2++;
                }
                q[u]=pu; q[v]=pv;
            }
        }
        return {b1, b2};
    }
    int fast_min_f(mt19937& rng, int starts = 4) const {
        int best_f = 1e9;
        for (int s=0;s<starts;s++) {
            vector<int8_t> p(n);
            for (int i=0;i<n;i++) p[i] = rng() % 3;
            int cur = get<0>(eval3(p));
            bool imp = true;
            while (imp) {
                imp = false;
                for (int u=0;u<n && !imp;u++) {
                    int8_t op = p[u];
                    for (int8_t np=0;np<3;np++) if (np!=op) {
                        p[u]=np; int nf = get<0>(eval3(p));
                        if (nf < cur) { cur=nf; imp=true; break; }
                    }
                    if (!imp) p[u]=op;
                }
            }
            best_f = min(best_f, cur);
        }
        return best_f;
    }
};

int main() {
    mt19937 rng(7777);
    // Test multiple sizes: n = 35, 45, 55!
    // Structure of P: 1 C5 in V1 (0..4), k1 P4s in V1, k2 P4s in V2, mI vertices in I!
    // Respect |I| >= 5 + 2*(k1+k2) OR allow flexible I size!
    struct Cfg { int k1, k2, nI; };
    vector<Cfg> cfgs = {
        {2, 2, 14},  // n = 5 + 16 + 14 = 35
        {3, 3, 18},  // n = 5 + 24 + 18 = 47
        {4, 4, 21},  // n = 5 + 32 + 21 = 58
    };
    for (auto cfg : cfgs) {
        int nV1 = 5 + 4*cfg.k1;
        int nV2 = 4*cfg.k2;
        int n = nV1 + nV2 + cfg.nI;
        Graph G(n);
        vector<int8_t> P(n);
        for (int i=0;i<nV1;i++) P[i] = 1;
        for (int i=nV1;i<nV1+nV2;i++) P[i] = 2;
        for (int i=nV1+nV2;i<n;i++) P[i] = 0;

        // Fixed intra-part edges (C5 + P4s)
        vector<vector<uint8_t>> fixed(n, vector<uint8_t>(n, 0));
        auto fix_e = [&](int u, int v) { G.add_edge(u, v); fixed[u][v] = fixed[v][u] = 1; };
        for (int i=0;i<5;i++) fix_e(i, (i+1)%5);
        for (int j=0;j<cfg.k1;j++) { int b=5+4*j; fix_e(b,b+1); fix_e(b+1,b+2); fix_e(b+2,b+3); }
        for (int j=0;j<cfg.k2;j++) { int b=nV1+4*j; fix_e(b,b+1); fix_e(b+1,b+2); fix_e(b+2,b+3); }

        // Add random valid cross-part edges initially
        vector<pair<int,int>> cand;
        for (int u=0;u<n;u++) for (int v=u+1;v<n;v++) if (P[u]!=P[v]) cand.push_back({u, v});
        shuffle(cand.begin(), cand.end(), rng);
        for (auto [u, v] : cand) if (G.can_add(u, v, 6)) G.add_edge(u, v);

        auto score_G = [&](const Graph& H) -> tuple<int,int,int> {
            auto [b1, b2] = H.count_beats(P);
            int fp = get<0>(H.eval3(P));
            int fmin = H.fast_min_f(rng, 2);
            int gap = max(0, fp - fmin);
            return {b1, b2, gap};
        };
        auto cur = score_G(G);
        auto best = cur;
        Graph bestG = G;
        auto energy = [](tuple<int,int,int> s) { return 50*get<0>(s) + 10*get<1>(s) + 2*get<2>(s); };
        int curE = energy(cur), bestE = curE;

        for (int step = 0; step < 3000; step++) {
            Graph G2 = G;
            // Mutate: delete 1-2 random non-fixed cross edges, add 1-4 valid cross edges
            int del_k = 1 + (rng() % 2);
            for (int d=0;d<del_k;d++) {
                int u = rng() % n;
                uint64_t m = G2.adj[u];
                vector<int> nbs;
                while (m) { int v=__builtin_ctzll(m); m&=m-1; if (!fixed[u][v]) nbs.push_back(v); }
                if (!nbs.empty()) G2.del_edge(u, nbs[rng() % nbs.size()]);
            }
            for (int tries = 0; tries < 25; tries++) {
                int u = rng() % n, v = rng() % n;
                if (P[u] != P[v] && G2.can_add(u, v, 6)) G2.add_edge(u, v);
            }
            auto ns = score_G(G2);
            int nE = energy(ns);
            double temp = max(1.0, 20.0 * (1.0 - (double)step / 3000.0));
            if (nE <= curE || (uniform_real_distribution<>(0,1)(rng) < exp((curE - nE) / temp))) {
                G = G2; cur = ns; curE = nE;
                if (curE < bestE) { bestE = curE; best = cur; bestG = G; }
                if (get<0>(best) == 0 && get<1>(best) == 0) break;
            }
        }
        auto [b1, b2] = bestG.count_beats(P);
        int fp = get<0>(bestG.eval3(P));
        int fmin = bestG.fast_min_f(rng, 20);
        cout << "Cfg n=" << n << " (k1=" << cfg.k1 << ",k2=" << cfg.k2 << ",I=" << cfg.nI
             << "): best 1v_beats=" << b1 << " 2v_beats=" << b2
             << " f(P)=" << fp << " f_min(G)=" << fmin << " (gap=" << (fp - fmin) << ")\n";
    }
    return 0;
}
