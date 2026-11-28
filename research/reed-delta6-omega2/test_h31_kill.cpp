#include <iostream>
#include <vector>
#include <algorithm>
#include <random>
#include <cstdint>
using namespace std;

// Test if H(C1=m, C2=m, R=2m) + C_5 (with 20 edges from C_5 to R) DISPROVES (min h_{3.1} => |B|=0)!
// Even better: add k copies of C_5!
struct Graph {
    int n;
    vector<vector<int>> adj;
    vector<vector<uint8_t>> mat;
    Graph(int n=0) : n(n), adj(n), mat(n, vector<uint8_t>(n, 0)) {}
    void add_edge(int u, int v) {
        if (u == v || mat[u][v]) return;
        mat[u][v] = mat[v][u] = 1;
        adj[u].push_back(v); adj[v].push_back(u);
    }
    bool can_add(int u, int v, int maxD = 6) const {
        if (u == v || mat[u][v]) return false;
        if ((int)adj[u].size() >= maxD || (int)adj[v].size() >= maxD) return false;
        for (int w : adj[u]) if (mat[v][w]) return false;
        return true;
    }
    bool is_tf() const {
        for (int u=0;u<n;u++) for (int v : adj[u]) if (v>u)
            for (int w : adj[v]) if (w>v && mat[u][w]) return false;
        return true;
    }
    pair<int,int> eval31(const vector<int8_t>& p) const {
        int e=0, v2=0, B=0;
        for (int u=0;u<n;u++) {
            if (p[u]==2) v2++;
            int d0=0, d1=0;
            for (int w : adj[u]) {
                if (p[w]==0) d0++; else if (p[w]==1) d1++;
                if (w>u && p[w]==p[u]) e++;
            }
            if (p[u]==2 && (int)adj[u].size()==6 && d0<=1 && d1<=1) B++;
        }
        return {10*e - 31*v2, B};
    }
};

int main() {
    mt19937 rng(42);
    int m = 25;
    // H: C1 = 0..m-1, C2 = m..2m-1, R = 2m..4m-1 (50 verts), C5 = 4m..4m+4
    int n = 4*m + 5;
    Graph G(n);
    vector<int8_t> P0(n);
    for (int i=0;i<m;i++) P0[i] = 0;
    for (int i=m;i<2*m;i++) P0[i] = 1;
    for (int i=2*m;i<4*m;i++) P0[i] = 2;
    // C5: 4m (in R), 4m+1 (C1), 4m+2 (C2), 4m+3 (C1), 4m+4 (C2)
    int c5 = 4*m;
    for (int i=0;i<5;i++) G.add_edge(c5+i, c5+(i+1)%5);
    P0[c5]=2; P0[c5+1]=0; P0[c5+2]=1; P0[c5+3]=0; P0[c5+4]=1;
    // Connect each vertex of C5 to 4 distinct vertices in R (20 vertices 2m..2m+19)!
    for (int i=0;i<5;i++)
        for (int j=0;j<4;j++) G.add_edge(c5+i, 2*m + 4*i + j);
    // In H: C1 <-> C2: 2-regular (a cycle C_{2m}!)
    for (int i=0;i<m;i++) { G.add_edge(i, m+i); G.add_edge(i, m+(i+1)%m); }
    // In H: R internal edges: 2-regular on 2m+20..4m-1 (30v) and 1-regular on 2m..2m+19?
    // Wait: vertices 2m..2m+19 ALREADY have 1 edge to C5, so give them 2 more edges in R -> total d_R = 3!
    // Give vertices 2m+20..4m-1 2 edges in R -> total d_R = 2!
    // Just make R a 50-cycle (every vertex in R has 2 edges in R, so 2m..2m+19 have d_R = 3, rest have d_R = 2)!
    for (int i=0;i<2*m;i++) G.add_edge(2*m+i, 2*m+(i+1)%(2*m));
    // Now add C1 <-> R (4 per C1, 2 per R) and C2 <-> R (4 per C2, 2 per R)!
    for (int pass = 0; pass < 2; pass++) {
        vector<int> side, rpool;
        for (int i=0;i<m;i++) side.push_back(pass==0 ? i : m+i);
        for (int i=2*m;i<4*m;i++) rpool.push_back(i);
        for (int u : side) {
            for (int t=0;t<4;t++) {
                int best_r = -1, best_d = 99;
                shuffle(rpool.begin(), rpool.end(), rng);
                for (int r : rpool) {
                    int dr_s = 0; for (int w : G.adj[r]) if (P0[w]==pass) dr_s++;
                    if (dr_s < 2 && G.can_add(u, r, 6) && (int)G.adj[r].size() < best_d) {
                        best_d = G.adj[r].size(); best_r = r;
                    }
                }
                if (best_r != -1) G.add_edge(u, best_r);
            }
        }
    }
    int under6 = 0;
    for (int u=0;u<n;u++) if ((int)G.adj[u].size() < 6) under6++;
    auto sc0 = G.eval31(P0);
    cout << "H(25,25,50)+C5: n=" << n << " tf=" << G.is_tf() << " under6=" << under6 << "\n";
    cout << "  Planted P0: h31=" << sc0.first << " |B|=" << sc0.second << "\n";
    // Run 30 random starts + 1v/2v descent!
    pair<int,int> best = {1e9, 0};
    for (int s=0;s<30;s++) {
        vector<int8_t> p(n);
        for (int i=0;i<n;i++) p[i] = (s==0 ? P0[i] : rng()%3);
        auto cur = G.eval31(p);
        bool imp = true;
        while (imp) {
            imp = false;
            for (int u=0;u<n && !imp;u++) {
                int8_t op = p[u];
                for (int8_t np=0;np<3;np++) if (np!=op) {
                    p[u]=np; auto ns=G.eval31(p);
                    if (ns < cur) { cur=ns; imp=true; break; }
                }
                if (!imp) p[u]=op;
            }
            if (imp) continue;
            for (int u=0;u<n && !imp;u++) for (int v : G.adj[u]) if (v>u && !imp) {
                int8_t pu=p[u], pv=p[v];
                for (int8_t nu=0;nu<3&&!imp;nu++) for (int8_t nv=0;nv<3&&!imp;nv++) {
                    if (nu==pu && nv==pv) continue;
                    p[u]=nu; p[v]=nv; auto ns=G.eval31(p);
                    if (ns < cur) { cur=ns; imp=true; break; }
                }
                if (!imp) { p[u]=pu; p[v]=pv; }
            }
        }
        if (s==0) cout << "  From P0 descend: h31=" << cur.first << " |B|=" << cur.second << "\n";
        if (cur < best) best = cur;
    }
    cout << "  Best of 30 starts: h31=" << best.first << " |B|=" << best.second << "\n";
    return 0;
}
