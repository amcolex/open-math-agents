#include <iostream>
#include <fstream>
#include <vector>
#include <string>
#include <algorithm>
#include <random>
#include <cstdint>
#include <tuple>
using namespace std;

// Test h_{3.1}(C1, C2, R) = 10*(e(C1) + e(C2) + e(R)) - 31*|R| (i.e. r_R = 3.1)!
// Remember our PROVED theorems for global min of h_{3.1}:
//   1. C1, C2 are independent sets, Δ(R) <= 4.
//   2. Every y in C1 U C2 has d_R(y) >= 4 -> Δ(G[C1 U C2]) <= 2!
//   3. Every v in B = {v in R : d_R(v) == 4} has N_{C1}(v) = {a}, N_{C2}(v) = {b},
//      where a and b are the TWO ENDPOINTS of an even-order path component K(v) of G[C1 U C2] (|K(v)| >= 4)!
//   4. The paths K(v) for distinct v in B are pairwise VERTEX-DISJOINT!
//   5. For every v in B, rotating ANY interior vertex u of K(v) into R and v into C1 (flipping K_a) has Δh = 0!
//   6. If B == empty, G IS IMMEDIATELY 5-COLORABLE (via Erdős-Rubin-Taylor, ZERO Gallai trees have δ >= 3)!
//
// Test on:
//   - All 191 Ramsey(3,7,22) graphs (with 1v, 2v, AND component-flip + v->C1 moves!)
//   - 300 random dense TF Δ<=6 graphs (n=15..60)
//   - Large random TF Δ<=6 graphs (n=60, 80, 100)
//   - ALSO test locking gadget: 3-partite 6-regular H = (X, Y, Z)!!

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
    // (h31, |B|) where h31 = 10*(e0+e1+e2) - 31*v2
    pair<int,int> eval31(const vector<int8_t>& p) const {
        int e = 0, v2 = 0, B = 0;
        for (int u=0;u<n;u++) {
            if (p[u] == 2) v2++;
            int d0=0, d1=0;
            for (int w : adj[u]) {
                if (p[w]==0) d0++; else if (p[w]==1) d1++;
                if (w > u && p[w] == p[u]) e++;
            }
            if (p[u]==2 && (int)adj[u].size()==6 && d0<=1 && d1<=1) B++;
        }
        return {10*e - 31*v2, B};
    }
    // Descent with: 1v moves, 2v adjacent moves, AND component-flip-in-(C1 U C2) + v->C1 moves!
    pair<int,int> descend31(vector<int8_t>& p) const {
        auto cur = eval31(p);
        bool imp = true;
        while (imp) {
            imp = false;
            // 1v
            for (int u=0;u<n && !imp;u++) {
                int8_t op = p[u];
                for (int8_t np=0;np<3;np++) if (np!=op) {
                    p[u]=np; auto ns=eval31(p);
                    if (ns < cur) { cur=ns; imp=true; break; }
                }
                if (!imp) p[u]=op;
            }
            if (imp) continue;
            // Component flip in C1 U C2 + move v in B to C1/C2!
            // Find components of G[C1 U C2]
            vector<int> comp(n, -1);
            int cid = 0;
            for (int u=0;u<n;u++) if (p[u]<2 && comp[u]==-1) {
                vector<int> st = {u}; comp[u] = cid;
                while (!st.empty()) {
                    int x = st.back(); st.pop_back();
                    for (int y : adj[x]) if (p[y]<2 && comp[y]==-1) { comp[y]=cid; st.push_back(y); }
                }
                cid++;
            }
            for (int v=0;v<n && !imp;v++) if (p[v]==2) {
                int a=-1, b=-1, c0=0, c1=0;
                for (int w : adj[v]) {
                    if (p[w]==0) { c0++; a=w; }
                    else if (p[w]==1) { c1++; b=w; }
                }
                if (c0==1 && c1==1 && comp[a] != comp[b]) {
                    int ca = comp[a];
                    for (int u=0;u<n;u++) if (comp[u]==ca) p[u] = 1 - p[u];
                    p[v] = 0;
                    auto ns = eval31(p);
                    if (ns < cur) { cur=ns; imp=true; break; }
                    // undo
                    p[v] = 2;
                    for (int u=0;u<n;u++) if (comp[u]==ca) p[u] = 1 - p[u];
                }
            }
            if (imp) continue;
            // 2v adjacent moves
            for (int u=0;u<n && !imp;u++) for (int v : adj[u]) if (v>u && !imp) {
                int8_t pu=p[u], pv=p[v];
                for (int8_t nu=0;nu<3&&!imp;nu++) for (int8_t nv=0;nv<3&&!imp;nv++) {
                    if (nu==pu && nv==pv) continue;
                    p[u]=nu; p[v]=nv; auto ns=eval31(p);
                    if (ns < cur) { cur=ns; imp=true; break; }
                }
                if (!imp) { p[u]=pu; p[v]=pv; }
            }
        }
        return cur;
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

Graph random_tf6(int n, mt19937& rng) {
    Graph G(n);
    vector<pair<int,int>> es;
    for (int i=0;i<n;i++) for (int j=i+1;j<n;j++) es.push_back({i,j});
    shuffle(es.begin(), es.end(), rng);
    for (auto [u, v] : es) if (G.can_add(u, v, 6)) G.add_edge(u, v);
    return G;
}

int main() {
    mt19937 rng(1337);

    // 1. All 191 r37_22
    ifstream fin("/Users/alex/.gemini/antigravity-cli/brain/db552013-9841-43a7-b4ee-0d8cde55b87e/scratch/ramsey/r37_22.g6");
    string line;
    int r_cnt=0, r_loc=0, r_best=0, r_maxB=0;
    while (getline(fin, line)) {
        if (line.empty()) continue;
        Graph G = parse_g6(line);
        r_cnt++;
        pair<int,int> best = {1e9, 0};
        for (int s=0;s<10;s++) {
            vector<int8_t> p(G.n);
            for (int i=0;i<G.n;i++) p[i] = rng() % 3;
            auto sc = G.descend31(p);
            if (sc.second > 0) { r_loc++; r_maxB = max(r_maxB, sc.second); }
            if (sc < best) best = sc;
        }
        if (best.second > 0) r_best++;
    }
    cout << "1) h31 on ALL " << r_cnt << " r37_22 (1910 runs): local |B|>0 = " << r_loc
         << " (max |B|=" << r_maxB << "), best-of-10 |B|>0 = " << r_best << "/191\n";

    // 2. 200 random dense TF Δ<=6 (n=15..55)
    int rand_loc=0, rand_best=0, rand_maxB=0;
    for (int t=0;t<200;t++) {
        int n = 15 + (t % 41);
        Graph G = random_tf6(n, rng);
        pair<int,int> best = {1e9, 0};
        for (int s=0;s<5;s++) {
            vector<int8_t> p(n);
            for (int i=0;i<n;i++) p[i] = rng() % 3;
            auto sc = G.descend31(p);
            if (sc.second > 0) { rand_loc++; rand_maxB = max(rand_maxB, sc.second); }
            if (sc < best) best = sc;
        }
        if (best.second > 0) rand_best++;
    }
    cout << "2) h31 on 200 random dense TF Δ<=6 (1000 runs): local |B|>0 = " << rand_loc
         << " (max |B|=" << rand_maxB << "), best-of-5 |B|>0 = " << rand_best << "/200\n";

    // 3. Large n = 60, 80, 100
    for (int n : {60, 80, 100}) {
        int bpos = 0;
        for (int t=0;t<10;t++) {
            Graph G = random_tf6(n, rng);
            pair<int,int> best = {1e9, 0};
            for (int s=0;s<3;s++) {
                vector<int8_t> p(n);
                for (int i=0;i<n;i++) p[i] = rng() % 3;
                auto sc = G.descend31(p);
                if (sc < best) best = sc;
            }
            if (best.second > 0) bpos++;
        }
        cout << "3) h31 on n=" << n << " (10 graphs, best-of-3): |B|>0 = " << bpos << "/10\n";
    }

    // 4. Test a 6-regular 3-partite graph H(25,25,25) + C5 attached!
    // Check if h31 can be locked by a 3-partite graph or if it breaks!
    {
        int m = 25, n = 3*m + 5;
        Graph G(n);
        for (int i=0;i<5;i++) G.add_edge(3*m+i, 3*m+(i+1)%5);
        // Attach each vertex of C5 to 2 in A, 2 in B? Or 1 in A, 1 in B, 2 in C?
        // In (0, 0, 3.1), wait: on 3-partite (A, B, C), h31(A, B, C) = -3.1*m!
        // Put C5 in R, with each vertex of C5 having 2 edges in R (C5) + 2 in C? Wait: let's just make a random 6-reg 3-partite + C5!
        for (int i=0;i<5;i++) {
            G.add_edge(3*m+i, i);       // in A
            G.add_edge(3*m+i, m+i);     // in B
            G.add_edge(3*m+i, 2*m+2*i); // in C
            G.add_edge(3*m+i, 2*m+2*i+1);
        }
        vector<pair<int,int>> es;
        for (int u=0;u<3*m;u++) for (int v=u+1;v<3*m;v++)
            if (u/m != v/m) es.push_back({u, v});
        shuffle(es.begin(), es.end(), rng);
        for (auto [u, v] : es) if (G.can_add(u, v, 6)) G.add_edge(u, v);
        pair<int,int> best = {1e9, 0};
        for (int s=0;s<10;s++) {
            vector<int8_t> p(n);
            for (int i=0;i<n;i++) p[i] = rng() % 3;
            auto sc = G.descend31(p);
            if (sc < best) best = sc;
        }
        cout << "4) 3-partite(75)+C5: best h31=" << best.first << " |B|=" << best.second << "\n";
    }
    return 0;
}
