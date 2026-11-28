#include <iostream>
#include <vector>
#include <algorithm>
#include <random>
#include <numeric>
#include <cstdint>
#include <tuple>
#include <set>
using namespace std;

// Test the MODIFIED 5-step loop (j1 = 2):
//   A1 = (0..4) in V1, x1 = 0
//   Q2 = (5..8) in V2, x2 = 6, y1 = 21 -> V2 (endpoints 5,8)
//   Q3 = (9..12) in V1, x3 = 10, y2 = 22 -> V1 (endpoints 9,12)
//   Q4 = (13..16) in V1, x4 = 14, y3 = 23 -> V1 (endpoints 13,16)
//   Q5 = (17..20) in V2, x5 = 18, y4 = 24 -> V2 (endpoints 17,20)
//   Loop edges: x1-y1, x2-y2, x3-y3, x4-y4, x5-x1, x3-y1, x5-y3!
//
// Check BOTH:
//   1) Does the 5-step loop preserve (f, -|I|, c, o) at EVERY step 1..5?!
//   2) If we complete ALL vertices to degree 6 (respecting the partition so EVERY vertex has exact
//      valid degrees!), does the resulting 6-regular TF graph STILL have a strictly better (f, -|I|, c, o)
//      with o = 0, OR does it BREAK Theorem (0, 2, 2)?!

struct Graph {
    int n;
    vector<vector<int>> adj;
    vector<vector<uint8_t>> mat;
    Graph(int n=0) : n(n), adj(n), mat(n, vector<uint8_t>(n, 0)) {}
    void add_edge(int u, int v) {
        if (u == v || mat[u][v]) return;
        mat[u][v] = mat[v][u] = 1;
        adj[u].push_back(v);
        adj[v].push_back(u);
    }
    bool can_add(int u, int v, int maxD = 6) const {
        if (u == v || mat[u][v]) return false;
        if ((int)adj[u].size() >= maxD || (int)adj[v].size() >= maxD) return false;
        for (int w : adj[u]) if (mat[v][w]) return false;
        return true;
    }
    bool is_tf() const {
        for (int u = 0; u < n; u++)
            for (int v : adj[u]) if (v > u)
                for (int w : adj[v]) if (w > v && mat[u][w]) return false;
        return true;
    }
    int max_deg() const {
        int d = 0; for (auto& a : adj) d = max(d, (int)a.size()); return d;
    }
    tuple<int,int,int,int> eval(const vector<int8_t>& part) const {
        int e0 = 0, e1 = 0, e2 = 0, v0 = 0, v1 = 0, v2 = 0;
        for (int u = 0; u < n; u++) {
            if (part[u] == 0) v0++;
            else if (part[u] == 1) v1++;
            else v2++;
            for (int w : adj[u]) if (w > u && part[u] == part[w]) {
                if (part[u] == 0) e0++;
                else if (part[u] == 1) e1++;
                else e2++;
            }
        }
        int f = e0 + (e1 - 2*v1) + (e2 - 2*v2);
        int comps = 0, oddc = 0;
        vector<uint8_t> vis(n, 0);
        for (int u = 0; u < n; u++) {
            if (part[u] == 0 || vis[u]) continue;
            int p = part[u];
            comps++;
            int csz = 0, deg2_all = 1;
            vector<int> st = {u}; vis[u] = 1;
            while (!st.empty()) {
                int x = st.back(); st.pop_back(); csz++;
                int d = 0;
                for (int y : adj[x]) if (part[y] == p) {
                    d++;
                    if (!vis[y]) { vis[y] = 1; st.push_back(y); }
                }
                if (d != 2) deg2_all = 0;
            }
            if (deg2_all && (csz % 2 == 1)) oddc++;
        }
        return {f, -v0, comps, oddc};
    }
    tuple<int,int,int,int> descend(vector<int8_t>& part) const {
        auto cur = eval(part);
        bool imp = true;
        while (imp) {
            imp = false;
            for (int u = 0; u < n; u++) {
                int8_t oldp = part[u];
                for (int8_t np = 0; np < 3; np++) if (np != oldp) {
                    part[u] = np;
                    auto ns = eval(part);
                    if (ns < cur) { cur = ns; imp = true; break; }
                }
                if (!imp) part[u] = oldp;
                else break;
            }
            if (imp) continue;
            for (int x = 0; x < n && !imp; x++) if (part[x] > 0) {
                for (int y : adj[x]) if (part[y] == 0) {
                    int8_t px = part[x];
                    part[x] = 0;
                    for (int8_t ny : {1, 2}) {
                        part[y] = ny;
                        auto ns = eval(part);
                        if (ns < cur) { cur = ns; imp = true; break; }
                    }
                    if (!imp) { part[x] = px; part[y] = 0; }
                    else break;
                }
            }
        }
        return cur;
    }
};

int main() {
    mt19937 rng(42);
    Graph G(25);
    vector<int8_t> part(25);
    // A1 in V1
    for (int i=0;i<5;i++) { G.add_edge(i, (i+1)%5); part[i]=1; }
    // Q2 in V2!
    for (int i=5;i<9;i++) part[i]=2;
    G.add_edge(5,6); G.add_edge(6,7); G.add_edge(7,8);
    // Q3 in V1!
    for (int i=9;i<13;i++) part[i]=1;
    G.add_edge(9,10); G.add_edge(10,11); G.add_edge(11,12);
    // Q4 in V1!
    for (int i=13;i<17;i++) part[i]=1;
    G.add_edge(13,14); G.add_edge(14,15); G.add_edge(15,16);
    // Q5 in V2!
    for (int i=17;i<21;i++) part[i]=2;
    G.add_edge(17,18); G.add_edge(18,19); G.add_edge(19,20);
    // I = 21..24
    for (int i=21;i<25;i++) part[i]=0;
    // y_k to endpoints of Q_{k+1}
    G.add_edge(21,5); G.add_edge(21,8);
    G.add_edge(22,9); G.add_edge(22,12);
    G.add_edge(23,13); G.add_edge(23,16);
    G.add_edge(24,17); G.add_edge(24,20);
    // Loop edges:
    G.add_edge(0, 21);   // x1 - y1
    G.add_edge(6, 22);   // x2 - y2
    G.add_edge(10, 23);  // x3 - y3
    G.add_edge(14, 24);  // x4 - y4
    G.add_edge(18, 0);   // x5 - x1
    G.add_edge(10, 21);  // x3 - y1
    G.add_edge(18, 23);  // x5 - y3

    cout << "Modified 5-step loop core: tf=" << G.is_tf() << " D=" << G.max_deg() << "\n";
    auto p = part;
    auto s0 = G.eval(p);
    cout << "  Start P1: f=" << get<0>(s0) << " -|I|=" << get<1>(s0) << " c=" << get<2>(s0) << " o=" << get<3>(s0) << "\n";
    vector<pair<int, pair<int,int8_t>>> steps = {
        {0, {21, 2}}, {6, {22, 1}}, {10, {23, 1}}, {14, {24, 2}}, {18, {0, 1}}
    };
    for (int k = 0; k < 5; k++) {
        int x = steps[k].first, y = steps[k].second.first;
        int8_t ny = steps[k].second.second;
        p[x] = 0; p[y] = ny;
        auto sk = G.eval(p);
        cout << "  After step " << k+1 << " (" << x << "->I, " << y << "->V" << (int)ny << "): f="
             << get<0>(sk) << " -|I|=" << get<1>(sk) << " c=" << get<2>(sk) << " o=" << get<3>(sk) << "\n";
    }
    // NOW CHECK: if we take a 6-regular / high-degree TF completion of this core (adding cross-edges ONLY
    // that preserve ALL 5 steps at exact delta_f = 0!), can we make P1 a local min with o=1?
    // Wait: let's add 50 random cross-edges preserving exact degrees needed for the 5 steps!
    // Even simpler: check if ANY single-vertex move or Type-B swap on P1 beats s0 when we add filler vertices!
    // First print what degrees every vertex has in the 25-vertex core:
    // Actually let's build a 6-regular-ish graph with 100 vertices containing this EXACT 5-step loop!
    // Put 25 core vertices + 75 filler vertices (25 in I, 25 in V1, 25 in V2), keep V1/V2 filler as disjoint paths,
    // and greedily add cross-edges so that:
    //   - x1(0), x2(6), x3(10), x4(14), x5(18) get exact degs needed for the 5 steps!
    //     Specifically: x1 needs +2 in V2; x2 needs +3 in V1; x3 needs +2 in V2; x4 needs +3 in V2; x5 needs +2 in V1;
    //     y1 needs +2 in V1; y2 needs +3 in V2; y3 needs +2 in V2; y4 needs +3 in V1!
    //   - ALL OTHER vertices of A1 (1,2,3,4) ALSO get deg 2 in V2 + deg 2 in I? (Wait: if they get deg 2 in V2, they can move!)
    //   - To block 1,2,3,4 of A1, give EACH of 1,2,3,4 its OWN Type-B y_i + P_4 in V2 (just 1 step)!
    // Let's test if EVEN P1 (with 1..4 blocked) survives descend!
    int n = 25 + 4*5 + 40; // 25 core + 20 (for blocking 1..4 of A1) + 40 fillers = 85
    Graph G2(n);
    vector<int8_t> p2(n, 0);
    for (int i=0;i<25;i++) {
        p2[i] = part[i];
        for (int w : G.adj[i]) if (i < w) G2.add_edge(i, w);
    }
    // Block 1,2,3,4 of A1 with 4 Type-B gadgets (y in I, P4 in V2):
    for (int idx = 0; idx < 4; idx++) {
        int u = 1 + idx;
        int y = 25 + 5*idx;
        int q = y + 1;
        p2[y] = 0;
        for (int k=0;k<4;k++) p2[q+k] = 2;
        G2.add_edge(u, y);
        G2.add_edge(q, q+1); G2.add_edge(q+1, q+2); G2.add_edge(q+2, q+3);
        G2.add_edge(y, q); G2.add_edge(y, q+3);
    }
    // Fillers 45..84: 10 in I (45..54), 15 in V1 (55..69), 15 in V2 (70..84)
    for (int i=45;i<55;i++) p2[i] = 0;
    for (int i=55;i<70;i++) p2[i] = 1;
    for (int i=70;i<85;i++) p2[i] = 2;
    // Make V1 fillers into 3 P5s and V2 fillers into 3 P5s (so deg 2 in own part!)
    for (int b : {55, 60, 65, 70, 75, 80})
        for (int k=0;k<4;k++) G2.add_edge(b+k, b+k+1);
    // Add required filler edges to core loop vertices (into filler pools ONLY, avoiding touching the 5-step components!)
    auto add_to_pool = [&](int u, int lo, int hi, int cnt) {
        vector<int> pool;
        for (int v=lo;v<hi;v++) pool.push_back(v);
        shuffle(pool.begin(), pool.end(), rng);
        int got = 0;
        for (int v : pool) {
            if (got >= cnt) break;
            if (G2.can_add(u, v, 6)) { G2.add_edge(u, v); got++; }
        }
        return got;
    };
    add_to_pool(0, 70, 85, 2);   // x1: +2 in V2 -> (1,2,3)
    add_to_pool(6, 55, 70, 3);   // x2: +3 in V1 -> (1,3,2)
    add_to_pool(10, 70, 85, 2);  // x3: +2 in V2 -> (2,2,2)
    add_to_pool(14, 70, 85, 3);  // x4: +3 in V2 -> (1,2,3)
    add_to_pool(18, 55, 70, 2);  // x5: +2 in V1 -> (1,3,2)
    add_to_pool(21, 55, 70, 2);  // y1: +2 in V1 -> (0,4,2)
    add_to_pool(22, 70, 85, 3);  // y2: +3 in V2 -> (0,2,4)
    add_to_pool(23, 70, 85, 2);  // y3: +2 in V2 -> (0,3,3)
    add_to_pool(24, 55, 70, 3);  // y4: +3 in V1 -> (0,4,2)
    for (int u=1;u<=4;u++) add_to_pool(u, 70, 85, 3);
    // Fill remaining edges among non-special vertices (strictly cross-part, not touching {0..4, 6, 10, 14, 18, 21..24}!)
    set<int> locked = {0,1,2,3,4,6,10,14,18,21,22,23,24};
    vector<pair<int,int>> cand;
    for (int u=0;u<n;u++) for (int v=u+1;v<n;v++) {
        if (p2[u] == p2[v]) continue;
        if (locked.count(u) || locked.count(v)) continue;
        cand.push_back({u, v});
    }
    shuffle(cand.begin(), cand.end(), rng);
    for (auto [u, v] : cand) if (G2.can_add(u, v, 6)) G2.add_edge(u, v);

    auto sc_start = G2.eval(p2);
    auto p2_test = p2;
    auto sc_end = G2.descend(p2_test);
    // Also check if all 5 steps on G2 STILL preserve (f, -|I|, c, o)!
    cout << "G2 (n=" << n << ", tf=" << G2.is_tf() << ", D=" << G2.max_deg() << "):\n";
    cout << "  Start:   (" << get<0>(sc_start) << "," << get<1>(sc_start) << "," << get<2>(sc_start) << "," << get<3>(sc_start) << ")\n";
    auto p2_walk = p2;
    bool all_eq = true;
    for (int k = 0; k < 5; k++) {
        int x = steps[k].first, y = steps[k].second.first;
        int8_t ny = steps[k].second.second;
        p2_walk[x] = 0; p2_walk[y] = ny;
        auto sk = G2.eval(p2_walk);
        if (sk != sc_start) all_eq = false;
        cout << "  Step " << k+1 << ":  (" << get<0>(sk) << "," << get<1>(sk) << "," << get<2>(sk) << "," << get<3>(sk) << ")\n";
    }
    cout << "  All 5 steps exact equal? " << all_eq << "\n";
    cout << "  Descend: (" << get<0>(sc_end) << "," << get<1>(sc_end) << "," << get<2>(sc_end) << "," << get<3>(sc_end) << ")\n";
    return 0;
}
