#include <iostream>
#include <vector>
#include <algorithm>
#include <random>
#include <numeric>
#include <cstdint>
#include <tuple>
#include <set>
using namespace std;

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
    // eval_no_c: (f, -|I|, o)
    // eval_with_c: (f, -|I|, c, o)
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
    tuple<int,int,int> eval3(const vector<int8_t>& part) const {
        auto [f, ni, c, o] = eval(part);
        return {f, ni, o};
    }
    // Fast descent under (f, -|I|, o) using 1-vertex, adjacent 2-vertex, and 3-vertex moves around odd cycles
    tuple<int,int,int> descend3(vector<int8_t>& part) const {
        auto cur = eval3(part);
        bool imp = true;
        while (imp) {
            imp = false;
            // 1-vertex moves
            for (int u = 0; u < n; u++) {
                int8_t oldp = part[u];
                for (int8_t np = 0; np < 3; np++) if (np != oldp) {
                    part[u] = np;
                    auto ns = eval3(part);
                    if (ns < cur) { cur = ns; imp = true; break; }
                }
                if (!imp) part[u] = oldp;
                else break;
            }
            if (imp) continue;
            // 2-vertex adjacent moves (covers Type-B swaps AND x1 <-> x5 swaps!)
            for (int u = 0; u < n && !imp; u++) {
                for (int v : adj[u]) if (v > u && !imp) {
                    int8_t pu = part[u], pv = part[v];
                    for (int8_t nu = 0; nu < 3 && !imp; nu++)
                        for (int8_t nv = 0; nv < 3 && !imp; nv++) {
                            if (nu == pu && nv == pv) continue;
                            part[u] = nu; part[v] = nv;
                            auto ns = eval3(part);
                            if (ns < cur) { cur = ns; imp = true; break; }
                        }
                    if (!imp) { part[u] = pu; part[v] = pv; }
                }
            }
        }
        return cur;
    }
};

// Build a random 6-regular TF graph on n vertices via edge-switching / greedy + restart
Graph make_rand_tf(int n, int maxD, mt19937& rng) {
    Graph G(n);
    vector<pair<int,int>> edges;
    for (int i = 0; i < n; i++)
        for (int j = i+1; j < n; j++) edges.push_back({i, j});
    shuffle(edges.begin(), edges.end(), rng);
    for (auto [u, v] : edges) if (G.can_add(u, v, maxD)) G.add_edge(u, v);
    return G;
}

// Build a circulant C_n(S)
Graph make_circulant(int n, const vector<int>& S) {
    Graph G(n);
    for (int i = 0; i < n; i++)
        for (int s : S) G.add_edge(i, (i + s) % n);
    return G;
}

// Check if ANY vertex of an odd cycle has a Rabern walk that reaches a strict improvement of (f, -|I|, o)
// Or even simpler: start from a planted o=1 partition, or random partitions, descend under (f,-|I|,o) AND (f,-|I|,c,o)
int main() {
    mt19937 rng(12345);

    // EXPERIMENT 1: Try to LOCK the 25-vertex Modified 5-step Loop using an asymmetric 3-partite graph H(A,B,C)!
    // Wait: to keep P1 as a candidate min of (f, -|I|, c, o), EVERY vertex of the 25-vertex core + A1 blockers
    // needs its external edges attached to H=(A,B,C) where |A| < |B| = |C|.
    // Wait: let's check BOTH:
    //   (a) What is f(P1) vs global min f(P) on G = Core + H?
    //   (b) Even BETTER: in G_core_locked, instead of just 1 copy of Core, what if we ONLY check whether
    //       ANY partition of Core (with H FROZEN to (A,B,C)!) beats P1 on (f, -|I|, c, o) OR (f, -|I|, o)?!
    cout << "=== EXPERIMENT 1: Exact test of 25-vertex Modified 5-step Loop with FROZEN external (A,B,C) ===\n";
    // Build Core(25) + 4 Type-B blockers for vertices 1,2,3,4 of A1 (20v) = 45v,
    // plus locked H = (A: 30v, B: 40v, C: 40v) = 110v, total n = 155!
    // Wait: let's see what happens when we freeze H and descend on the 45 vertices!
    {
        int n = 45 + 110;
        Graph G(n);
        vector<int8_t> part(n, 0);
        // Core 0..24
        for (int i=0;i<5;i++) { G.add_edge(i, (i+1)%5); part[i]=1; }
        for (int i=5;i<9;i++) part[i]=2;
        G.add_edge(5,6); G.add_edge(6,7); G.add_edge(7,8);
        for (int i=9;i<13;i++) part[i]=1;
        G.add_edge(9,10); G.add_edge(10,11); G.add_edge(11,12);
        for (int i=13;i<17;i++) part[i]=1;
        G.add_edge(13,14); G.add_edge(14,15); G.add_edge(15,16);
        for (int i=17;i<21;i++) part[i]=2;
        G.add_edge(17,18); G.add_edge(18,19); G.add_edge(19,20);
        for (int i=21;i<25;i++) part[i]=0;
        G.add_edge(21,5); G.add_edge(21,8);
        G.add_edge(22,9); G.add_edge(22,12);
        G.add_edge(23,13); G.add_edge(23,16);
        G.add_edge(24,17); G.add_edge(24,20);
        G.add_edge(0,21); G.add_edge(6,22); G.add_edge(10,23); G.add_edge(14,24);
        G.add_edge(18,0); G.add_edge(10,21); G.add_edge(18,23);
        // 4 Type-B blockers for 1,2,3,4 of A1
        for (int idx=0;idx<4;idx++) {
            int u = 1+idx, y = 25+5*idx, q = y+1;
            part[y] = 0;
            for (int k=0;k<4;k++) part[q+k] = 2;
            G.add_edge(u, y);
            G.add_edge(q,q+1); G.add_edge(q+1,q+2); G.add_edge(q+2,q+3);
            G.add_edge(y,q); G.add_edge(y,q+3);
        }
        // H: A = 45..74 (I), B = 75..114 (V1), C = 115..154 (V2)
        for (int i=45;i<75;i++) part[i] = 0;
        for (int i=75;i<115;i++) part[i] = 1;
        for (int i=115;i<155;i++) part[i] = 2;

        auto add_to_pool = [&](int u, int lo, int hi, int cnt) {
            vector<int> pool;
            for (int v=lo;v<hi;v++) pool.push_back(v);
            shuffle(pool.begin(), pool.end(), rng);
            int got = 0;
            for (int v : pool) {
                if (got >= cnt) break;
                if (G.can_add(u, v, 6)) { G.add_edge(u, v); got++; }
            }
            return got;
        };
        // Exact required degrees for loop vertices:
        add_to_pool(0, 115, 155, 2);   // x1: (1,2,3)
        add_to_pool(6, 75, 115, 3);    // x2: (1,3,2)
        add_to_pool(10, 115, 155, 2);  // x3: (2,2,2)
        add_to_pool(14, 115, 155, 3);  // x4: (1,2,3)
        add_to_pool(18, 75, 115, 2);   // x5: (1,3,2)
        add_to_pool(21, 75, 115, 2);   // y1: (0,4,2)
        add_to_pool(22, 115, 155, 3);  // y2: (0,2,4)
        add_to_pool(23, 115, 155, 2);  // y3: (0,3,3)
        add_to_pool(24, 75, 115, 3);   // y4: (0,4,2)
        for (int u=1;u<=4;u++) add_to_pool(u, 115, 155, 3); // deg (1,2,3)
        // For endpoints of Q2..Q5 and blocker Qs (deg 1 in own part, 1 in I): give +2 in I, +2 in other V!
        // For other interior vertices of Q2..Q5 (7, 11, 15, 19) and blocker Qs: give +1 in I, +3 in other V!
        for (int u=5;u<45;u++) {
            if (u==6||u==10||u==14||u==18||u==21||u==22||u==23||u==24) continue;
            if (part[u] == 0) { // blocker y: currently deg 3 (1 in V1, 2 in V2). Add 3 in V1 -> (0,4,2)
                add_to_pool(u, 75, 115, 3);
            } else {
                int d_own = 0, d_i = 0;
                for (int w : G.adj[u]) { if (part[w]==part[u]) d_own++; if (part[w]==0) d_i++; }
                int other_lo = (part[u]==1 ? 115 : 75);
                if (d_own == 1) {
                    add_to_pool(u, 45, 75, 2 - d_i);
                    add_to_pool(u, other_lo, other_lo+40, 3);
                } else if (d_own == 2) {
                    add_to_pool(u, 45, 75, 1 - d_i);
                    add_to_pool(u, other_lo, other_lo+40, 3);
                }
            }
        }
        // Fill H internal cross-edges to lock H
        vector<pair<int,int>> cand;
        for (int u=45;u<n;u++) for (int v=u+1;v<n;v++)
            if (part[u] != part[v]) cand.push_back({u, v});
        shuffle(cand.begin(), cand.end(), rng);
        for (auto [u, v] : cand) if (G.can_add(u, v, 6)) G.add_edge(u, v);

        auto s0 = G.eval(part);
        auto p3 = part;
        auto s3 = G.descend3(p3);
        cout << "  tf=" << G.is_tf() << " D=" << G.max_deg() << "\n";
        cout << "  P1:          f=" << get<0>(s0) << " -|I|=" << get<1>(s0) << " c=" << get<2>(s0) << " o=" << get<3>(s0) << "\n";
        cout << "  descend3(P1):f=" << get<0>(s3) << " -|I|=" << get<1>(s3) << " o=" << get<2>(s3) << "\n";
        // Print which vertices moved in the FIRST improving move from P1 under descend3!
        auto p_chk = part;
        auto cur3 = G.eval3(p_chk);
        bool found = false;
        for (int u=0;u<n && !found;u++) {
            int8_t op = p_chk[u];
            for (int8_t np=0;np<3;np++) if (np!=op) {
                p_chk[u] = np;
                auto ns = G.eval3(p_chk);
                if (ns < cur3) {
                    cout << "  FIRST 1-v beat: u=" << u << " (" << (int)op << "->" << (int)np << ") -> ("
                         << get<0>(ns) << "," << get<1>(ns) << "," << get<2>(ns) << ")\n";
                    found = true; break;
                }
            }
            p_chk[u] = op;
        }
        if (!found) {
            for (int u=0;u<n && !found;u++) for (int v : G.adj[u]) if (v>u && !found) {
                int8_t pu=p_chk[u], pv=p_chk[v];
                for (int8_t nu=0;nu<3&&!found;nu++) for (int8_t nv=0;nv<3&&!found;nv++) {
                    if (nu==pu && nv==pv) continue;
                    p_chk[u]=nu; p_chk[v]=nv;
                    auto ns = G.eval3(p_chk);
                    if (ns < cur3) {
                        cout << "  FIRST 2-v beat: (" << u << ":" << (int)pu << "->" << (int)nu
                             << ", " << v << ":" << (int)pv << "->" << (int)nv << ") -> ("
                             << get<0>(ns) << "," << get<1>(ns) << "," << get<2>(ns) << ")\n";
                        found = true;
                    }
                }
                p_chk[u]=pu; p_chk[v]=pv;
            }
        }
        // Also check: what if we ONLY allow moves on vertices 0..44 (FREEZING H) and check (f, -|I|, c, o)?
        auto p4 = part;
        auto cur4 = G.eval(p4);
        int steps4 = 0;
        while (true) {
            bool imp = false;
            for (int u=0;u<45 && !imp;u++) {
                int8_t op=p4[u];
                for (int8_t np=0;np<3;np++) if (np!=op) {
                    p4[u]=np;
                    auto ns=G.eval(p4);
                    if (ns < cur4) { cur4=ns; imp=true; steps4++; break; }
                }
                if (!imp) p4[u]=op;
            }
            if (imp) continue;
            for (int u=0;u<45 && !imp;u++) for (int v : G.adj[u]) if (v>u && v<45 && !imp) {
                int8_t pu=p4[u], pv=p4[v];
                for (int8_t nu=0;nu<3&&!imp;nu++) for (int8_t nv=0;nv<3&&!imp;nv++) {
                    if (nu==pu && nv==pv) continue;
                    p4[u]=nu; p4[v]=nv;
                    auto ns=G.eval(p4);
                    if (ns < cur4) { cur4=ns; imp=true; steps4++; break; }
                }
                if (!imp) { p4[u]=pu; p4[v]=pv; }
            }
            if (!imp) break;
        }
        cout << "  H-frozen descend (f,-|I|,c,o): steps=" << steps4 << " -> ("
             << get<0>(cur4) << "," << get<1>(cur4) << "," << get<2>(cur4) << "," << get<3>(cur4) << ")\n";
        // ALSO check if we allow swapping a core vertex with its H-neighbor!
        auto p4all = part;
        auto cur4all = G.eval(p4all);
        int steps4all = 0;
        while (true) {
            bool imp = false;
            for (int u=0;u<n && !imp;u++) {
                int8_t op=p4all[u];
                for (int8_t np=0;np<3;np++) if (np!=op) {
                    p4all[u]=np;
                    auto ns=G.eval(p4all);
                    if (ns < cur4all) { cur4all=ns; imp=true; steps4all++; break; }
                }
                if (!imp) p4all[u]=op;
            }
            if (imp) continue;
            for (int u=0;u<n && !imp;u++) for (int v : G.adj[u]) if (v>u && !imp) {
                int8_t pu=p4all[u], pv=p4all[v];
                for (int8_t nu=0;nu<3&&!imp;nu++) for (int8_t nv=0;nv<3&&!imp;nv++) {
                    if (nu==pu && nv==pv) continue;
                    p4all[u]=nu; p4all[v]=nv;
                    auto ns=G.eval(p4all);
                    if (ns < cur4all) { cur4all=ns; imp=true; steps4all++; break; }
                }
                if (!imp) { p4all[u]=pu; p4all[v]=pv; }
            }
            if (!imp) break;
        }
        cout << "  FULL descend (f,-|I|,c,o): steps=" << steps4all << " -> ("
             << get<0>(cur4all) << "," << get<1>(cur4all) << "," << get<2>(cur4all) << "," << get<3>(cur4all) << ")\n";
    }

    // EXPERIMENT 2: Massive search on random TF Δ≤6 graphs (n=15..60) for ANY local minimum of (f,-|I|,o)
    // under 1-vertex + 2-vertex adjacent moves that has o > 0!
    cout << "\n=== EXPERIMENT 2: Search for ANY local min of (f,-|I|,o) with o>0 on 500 random TF Δ≤6 graphs ===\n";
    int bad3 = 0, bad4 = 0, total_runs = 0;
    for (int trial = 0; trial < 500; trial++) {
        int n = 15 + (trial % 40);
        Graph G = make_rand_tf(n, 6, rng);
        vector<int8_t> p(n);
        for (int i=0;i<n;i++) p[i] = rng() % 3;
        auto sc3 = G.descend3(p);
        total_runs++;
        if (get<2>(sc3) > 0) {
            bad3++;
            cout << "  FOUND local min (f,-|I|,o) with o=" << get<2>(sc3) << " on trial " << trial << " n=" << n << "!\n";
        }
    }
    cout << "  Total runs: " << total_runs << ", local mins of (f,-|I|,o) with o>0: " << bad3 << "\n";
    return 0;
}
