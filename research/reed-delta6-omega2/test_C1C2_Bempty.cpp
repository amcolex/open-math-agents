#include <iostream>
#include <fstream>
#include <vector>
#include <string>
#include <algorithm>
#include <random>
#include <cstdint>
using namespace std;

// Test Conjecture B-EMPTY:
//   Does every finite triangle-free graph G with Δ(G) <= 6 admit TWO disjoint independent sets (C1, C2)
//   such that B(C1, C2) = {v not in C1 U C2 : d_G(v) == 6 and d_{C1}(v) <= 1 and d_{C2}(v) <= 1} is EMPTY?!
//
// REMEMBER: WE JUST PROVED B(C1, C2) == empty ==> G IS 5-COLORABLE (via Erdős-Rubin-Taylor degree-choosability,
// because every v in R = G - (C1 U C2) has |L(v)| >= 3 and |L(v)| >= d_R(v), and NO triangle-free Gallai tree has δ >= 3!!)!
//
// ALSO TEST: What objective function minimizes |B(C1, C2)|?
//   Wait: look at a 3-partition (C1, C2, R) minimizing:
//     g(C1, C2, R) = e(C1) + e(C2) + something?!
//   Let's FIRST check if B(C1, C2) = empty ALWAYS EXISTS on:
//     1) All 191 Ramsey(3,7,22) graphs
//     2) 500 random dense TF Δ<=6 graphs (n=15..60)
//     3) 500 circulants C_n(a,b,c) (n=13..50)
//     4) Bipartite-F0 killer: C_5 + 20 H_1 (Wait: C_5 + 20 H_1 is 4-colorable -> just check!)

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
    bool can_add(int u, int v, int maxD = 6) const {
        if (u == v || ((adj[u] >> v) & 1ULL)) return false;
        if (deg[u] >= maxD || deg[v] >= maxD) return false;
        return (adj[u] & adj[v]) == 0ULL;
    }
    // Score a 3-partition p[u] in {0=C1, 1=C2, 2=R}:
    //   penalize edges inside C1/C2 heavily, then count |B(C1, C2)|, then count deficit!
    pair<int,int> eval_B(const vector<int8_t>& p) const {
        uint64_t m0 = 0, m1 = 0;
        for (int u = 0; u < n; u++) {
            if (p[u] == 0) m0 |= (1ULL << u);
            else if (p[u] == 1) m1 |= (1ULL << u);
        }
        int bad_e = 0, bad_v = 0;
        for (int u = 0; u < n; u++) {
            if (p[u] == 0) bad_e += __builtin_popcountll(adj[u] & m0);
            else if (p[u] == 1) bad_e += __builtin_popcountll(adj[u] & m1);
            else if (deg[u] == 6) {
                int d0 = __builtin_popcountll(adj[u] & m0);
                int d1 = __builtin_popcountll(adj[u] & m1);
                if (d0 <= 1 && d1 <= 1) bad_v++;
            }
        }
        return {bad_e / 2, bad_v};
    }
};

Graph parse_g6(const string& s) {
    int idx = 0, n = s[idx++] - 63;
    Graph G(n);
    int bit = 0, val = 0;
    for (int j = 1; j < n; j++)
        for (int i = 0; i < j; i++) {
            if (bit == 0) { val = s[idx++] - 63; bit = 6; }
            bit--;
            if ((val >> bit) & 1) G.add_edge(i, j);
        }
    return G;
}

// Find (C1, C2) minimizing |B(C1, C2)| using greedy + SA/tabu!
int find_min_B(const Graph& G, int restarts, mt19937& rng) {
    int best_B = 999;
    vector<int> ord(G.n);
    for (int i=0;i<G.n;i++) ord[i] = i;
    for (int r = 0; r < restarts; r++) {
        // Build two disjoint maximal IS C1, C2 greedily, then do local moves!
        vector<int8_t> p(G.n, 2);
        shuffle(ord.begin(), ord.end(), rng);
        uint64_t f0 = 0, f1 = 0;
        for (int u : ord) {
            if (!((f0 >> u) & 1ULL)) { p[u] = 0; f0 |= (1ULL << u) | G.adj[u]; }
        }
        shuffle(ord.begin(), ord.end(), rng);
        for (int u : ord) {
            if (p[u] == 2 && !((f1 >> u) & 1ULL)) { p[u] = 1; f1 |= (1ULL << u) | G.adj[u]; }
        }
        auto cur = G.eval_B(p);
        if (cur.first == 0) best_B = min(best_B, cur.second);
        if (best_B == 0) return 0;

        // Local search with Kempe/kick moves:
        // Pick a vertex v in B(C1, C2), put v into C1 (kicking its 0 or 1 neighbor in C1 out to R,
        // and re-maximizing C1, C2!), or put v into C2!
        for (int step = 0; step < 200 && best_B > 0; step++) {
            vector<int> Bv;
            uint64_t m0 = 0, m1 = 0;
            for (int u=0;u<G.n;u++) { if (p[u]==0) m0|=(1ULL<<u); else if (p[u]==1) m1|=(1ULL<<u); }
            for (int u=0;u<G.n;u++) if (p[u]==2 && G.deg[u]==6) {
                if (__builtin_popcountll(G.adj[u]&m0)<=1 && __builtin_popcountll(G.adj[u]&m1)<=1)
                    Bv.push_back(u);
            }
            if (Bv.empty()) { best_B = 0; return 0; }
            int v = Bv[rng() % Bv.size()];
            int8_t side = rng() % 2;
            auto p2 = p;
            // Put v into `side`, kick its neighbor(s) in `side` to R (or try flipping them to 1-side!)
            uint64_t ms = (side == 0 ? m0 : m1);
            uint64_t mo = (side == 0 ? m1 : m0);
            uint64_t conflict = G.adj[v] & ms;
            p2[v] = side;
            while (conflict) {
                int w = __builtin_ctzll(conflict); conflict &= conflict - 1;
                if ((G.adj[w] & mo) == 0ULL) p2[w] = 1 - side;
                else p2[w] = 2;
            }
            // Greedily add any free R-vertices to C1 or C2
            uint64_t nm0 = 0, nm1 = 0;
            for (int u=0;u<G.n;u++) { if (p2[u]==0) nm0|=(1ULL<<u); else if (p2[u]==1) nm1|=(1ULL<<u); }
            for (int u=0;u<G.n;u++) if (p2[u]==2) {
                if ((G.adj[u] & nm0) == 0ULL) { p2[u]=0; nm0|=(1ULL<<u); }
                else if ((G.adj[u] & nm1) == 0ULL) { p2[u]=1; nm1|=(1ULL<<u); }
            }
            auto sc2 = G.eval_B(p2);
            if (sc2.first == 0 && (sc2.second <= cur.second || (rng() % 5 == 0))) {
                p = p2; cur = sc2;
                best_B = min(best_B, cur.second);
            }
        }
    }
    return best_B;
}

int main() {
    mt19937 rng(42);

    // 1. All 191 Ramsey(3,7,22) graphs!
    ifstream fin("/Users/alex/.gemini/antigravity-cli/brain/db552013-9841-43a7-b4ee-0d8cde55b87e/scratch/ramsey/r37_22.g6");
    string line;
    int r_cnt = 0, r_fail = 0, r_maxB = 0;
    while (getline(fin, line)) {
        if (line.empty()) continue;
        Graph G = parse_g6(line);
        r_cnt++;
        int b = find_min_B(G, 30, rng);
        if (b > 0) r_fail++;
        r_maxB = max(r_maxB, b);
    }
    cout << "1) All " << r_cnt << " Ramsey(3,7,22) graphs: fail(B>0)=" << r_fail << ", max_min_B=" << r_maxB << "\n";

    // 2. 500 random dense TF Δ<=6 graphs (n=15..60)!
    int rand_fail = 0, rand_maxB = 0;
    for (int t = 0; t < 500; t++) {
        int n = 15 + (t % 46);
        Graph G(n);
        vector<pair<int,int>> es;
        for (int i=0;i<n;i++) for (int j=i+1;j<n;j++) es.push_back({i,j});
        shuffle(es.begin(), es.end(), rng);
        for (auto [u, v] : es) if (G.can_add(u, v, 6)) G.add_edge(u, v);
        int b = find_min_B(G, 30, rng);
        if (b > 0) rand_fail++;
        rand_maxB = max(rand_maxB, b);
    }
    cout << "2) 500 random dense TF Δ<=6 (n=15..60): fail(B>0)=" << rand_fail << ", max_min_B=" << rand_maxB << "\n";

    // 3. Circulants C_n(a,b,c) with Δ=6, TF, n=13..50!
    int circ_cnt = 0, circ_fail = 0, circ_maxB = 0;
    for (int n = 13; n <= 45; n++) {
        for (int a = 1; a <= n/2; a++)
        for (int b = a+1; b <= n/2; b++)
        for (int c = b+1; c <= n/2; c++) {
            if (circ_cnt >= 600) break;
            // Check TF quickly
            if (2*a==b || 2*a==c || 2*b==c || a+b==c || a+b+c==n || 2*a+b==n || 2*a+c==n || 2*b+a==n || 2*b+c==n || 2*c+a==n || 2*c+b==n || 3*a==n || 3*b==n || 3*c==n) continue;
            Graph G(n);
            for (int i=0;i<n;i++) {
                G.add_edge(i, (i+a)%n); G.add_edge(i, (i+b)%n); G.add_edge(i, (i+c)%n);
            }
            // Verify exact TF and Δ<=6
            bool tf = true;
            for (int u=0;u<n && tf;u++) {
                uint64_t m = G.adj[u];
                while (m) { int v=__builtin_ctzll(m); m&=m-1; if (G.adj[u] & G.adj[v]) { tf=false; break; } }
            }
            if (!tf) continue;
            circ_cnt++;
            int bmin = find_min_B(G, 30, rng);
            if (bmin > 0) {
                circ_fail++;
                cout << "   CIRC FAIL: C_" << n << "(" << a << "," << b << "," << c << ") min_B=" << bmin << "\n";
            }
            circ_maxB = max(circ_maxB, bmin);
        }
    }
    cout << "3) " << circ_cnt << " TF circulants (n=13..45): fail(B>0)=" << circ_fail << ", max_min_B=" << circ_maxB << "\n";
    return 0;
}
