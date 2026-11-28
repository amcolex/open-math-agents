#include <iostream>
#include <vector>
#include <algorithm>
#include <random>
#include <cstdint>
#include <tuple>
using namespace std;

// Test a CLOSED C5 + P4 core K glued to a MAXIMALLY FROZEN external H = (A, B, C)
// THAT RESPECTS THE UNIQUE-PARENT INJECTION LEMMA (|I(K)| >= |T_B(K)|)!!
// Specifically:
//   - V1(K): 1 C5 (5v) + k1 P4s (4*k1 v) -> |T_B in V1| = 5 + 2*k1
//   - V2(K): k2 P4s (4*k2 v)             -> |T_B in V2| = 2*k2
//   - I(K):  mI = 5 + 2*k1 + 2*k2 vertices (EXACTLY ONE UNIQUE y(u) in I(K) FOR EVERY u in T_B!!)
//   - First k1 y's close the k1 P4s in V1 (d_V1 = 2 or 3);
//   - Next k2 y's close the k2 P4s in V2 (d_V2 = 2 or 3);
//   - Remaining (5 + k1 + k2) y's are Type-B(same) pairs OR extra y's with ext=(0,3,3) minus internal edges!
//   - ZERO edges from K to I(H) (ext[u][0] = 0 for ALL u in K)!
//   - MAXIMAL locking external edges to V1(H), V2(H)!
//
// QUESTION: Does SA/descent on K STILL beat f(P1) even when |I(K)| == |T_B(K)|?!

struct Core {
    int n;
    vector<vector<int>> adj;
    vector<vector<uint8_t>> mat;
    vector<array<int,3>> ext;
    vector<int8_t> P1;
    Core(int n=0) : n(n), adj(n), mat(n, vector<uint8_t>(n, 0)), ext(n, {0,0,0}), P1(n, 0) {}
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
    int deg_in(int u, int8_t p) const {
        int d = 0; for (int w : adj[u]) if (P1[w] == p) d++; return d;
    }
    pair<int,int> eval(const vector<int8_t>& p) const {
        int f = 0, I = 0;
        for (int u = 0; u < n; u++) {
            int c = p[u];
            if (c == 0) I++;
            else f -= 2;
            f += ext[u][c];
            for (int v : adj[u]) if (v > u && p[v] == c) f++;
        }
        return {f, -I};
    }
};

int main() {
    mt19937 rng(202699);
    // Build closed K respecting:
    //   - Unique-Parent Injection (bijection T_B <-> I!)
    //   - Universal Unique-Closer (each P4 closed by 2 adjacent Type-B(same) OR 1 Type-B(cross)!)
    //   - Matching Lemma (optional matching between V1^(2) and V2^(2))
    // Use k1 = 6, k2 = 6 -> T_B has 5 + 12 + 12 = 29 vertices -> nI = 29!
    // Total n = (5 + 24) + 24 + 29 = 82!
    for (int mode = 0; mode < 2; mode++) {
        int k1 = 6, k2 = 6;
        int nV1 = 5 + 4*k1; // 29
        int nV2 = 4*k2;     // 24
        int nI  = 5 + 2*k1 + 2*k2; // 29
        int n = nV1 + nV2 + nI;    // 82
        Core C(n);
        for (int i=0;i<nV1;i++) C.P1[i] = 1;
        for (int i=nV1;i<nV1+nV2;i++) C.P1[i] = 2;
        for (int i=nV1+nV2;i<n;i++) C.P1[i] = 0;

        for (int i=0;i<5;i++) C.add_edge(i, (i+1)%5);
        vector<int> tb;
        for (int i=0;i<5;i++) tb.push_back(i);
        vector<pair<int,int>> p4_v1, p4_v2;
        for (int j=0;j<k1;j++) {
            int b = 5 + 4*j;
            C.add_edge(b,b+1); C.add_edge(b+1,b+2); C.add_edge(b+2,b+3);
            p4_v1.push_back({b, b+3});
            tb.push_back(b+1); tb.push_back(b+2);
        }
        for (int j=0;j<k2;j++) {
            int b = nV1 + 4*j;
            C.add_edge(b,b+1); C.add_edge(b+1,b+2); C.add_edge(b+2,b+3);
            p4_v2.push_back({b, b+3});
            tb.push_back(b+1); tb.push_back(b+2);
        }
        int baseI = nV1 + nV2;
        // Bijection: tb[i] <-> baseI + i!
        for (int i=0;i<nI;i++) C.add_edge(tb[i], baseI + i);

        // Assign Type-B(same) pairs for adjacent pairs in tb!
        // In V1: (0,1)->p4_v1[0], (2,3)->p4_v1[1], (6,7)->p4_v1[2], (10,11)->p4_v1[3], (14,15)->p4_v1[4], (18,19)->p4_v1[5]
        // Wait: (22,23) and (26,27) and (4) are left over (5 vertices -> need 5 external paths, or close V2)!
        // Let's wire the 6 P4s in V1 as Type-B(same) pairs:
        vector<pair<int,int>> pairs_v1 = {{0,1},{2,3},{5,6},{7,8},{9,10},{11,12}}; // indices in tb!
        for (int j=0;j<k1;j++) {
            int y1 = baseI + pairs_v1[j].first;
            int y2 = baseI + pairs_v1[j].second;
            int target = (j + 1) % k1; // avoid self-closing!
            if (C.can_add(y1, p4_v1[target].first) && C.can_add(y1, p4_v1[target].second)) {
                C.add_edge(y1, p4_v1[target].first); C.add_edge(y1, p4_v1[target].second);
            }
            if (C.can_add(y2, p4_v1[target].first) && C.can_add(y2, p4_v1[target].second)) {
                C.add_edge(y2, p4_v1[target].first); C.add_edge(y2, p4_v1[target].second);
            }
        }
        // Wire the 6 P4s in V2 as Type-B(same) pairs (tb indices 17..28 = 6 adjacent pairs!):
        for (int j=0;j<k2;j++) {
            int y1 = baseI + 17 + 2*j;
            int y2 = baseI + 17 + 2*j + 1;
            int target = (j + 1) % k2;
            C.add_edge(y1, p4_v2[target].first); C.add_edge(y1, p4_v2[target].second);
            C.add_edge(y2, p4_v2[target].first); C.add_edge(y2, p4_v2[target].second);
        }
        // Set FROZEN external degrees so EVERY vertex has exact total deg 6, maximally locked!
        // Note: every vertex in tb ALREADY has d_own=2, d_I=1 -> ext = (0, 0, 3) or (0, 3, 0)!
        // Every endpoint has d_own=1, d_I=2 -> ext = (0, 0, 3) or (0, 3, 0)!
        // Every y in I has d_{same}=3 (2 endpoints + 1 tb) -> ext = (0, 0, 3) or (0, 3, 0)!
        // The 5 leftover y's (indices 4, 13, 14, 15, 16) have d_V1=1 -> ext = (0, 2, 3)!
        for (int u=0;u<n;u++) {
            if (C.P1[u] == 1) {
                int rem = 6 - (int)C.adj[u].size();
                C.ext[u] = {0, 0, rem};
                // If endpoint has d_I < 2, add missing I-edge externally? No, check both modes:
                if (mode == 1 && C.deg_in(u, 0) < 2 && C.deg_in(u, 1) == 1) {
                    int need_i = 2 - C.deg_in(u, 0);
                    C.ext[u] = {need_i, 0, rem - need_i};
                }
            } else if (C.P1[u] == 2) {
                int rem = 6 - (int)C.adj[u].size();
                C.ext[u] = {0, rem, 0};
                if (mode == 1 && C.deg_in(u, 0) < 2 && C.deg_in(u, 2) == 1) {
                    int need_i = 2 - C.deg_in(u, 0);
                    C.ext[u] = {need_i, rem - need_i, 0};
                }
            } else {
                int d1 = C.deg_in(u, 1), d2 = C.deg_in(u, 2);
                int e1 = max(0, 3 - d1), e2 = max(0, 3 - d2);
                C.ext[u] = {0, e1, e2};
            }
        }

        auto base = C.eval(C.P1);
        auto best = base;
        vector<int8_t> bestp = C.P1;
        for (int t = 0; t < 1500; t++) {
            vector<int8_t> p(n);
            for (int i=0;i<n;i++) p[i] = (t < 500 ? C.P1[i] : rng() % 3);
            if (t < 500) for (int k=0;k<8;k++) p[rng()%n] = rng()%3;
            auto cur = C.eval(p);
            bool imp = true;
            while (imp) {
                imp = false;
                for (int u=0;u<n && !imp;u++) {
                    int8_t op = p[u];
                    for (int8_t np=0;np<3;np++) if (np!=op) {
                        p[u]=np; auto ns=C.eval(p);
                        if (ns < cur) { cur=ns; imp=true; break; }
                    }
                    if (!imp) p[u]=op;
                }
                if (imp) continue;
                for (int u=0;u<n && !imp;u++) for (int v : C.adj[u]) if (v>u && !imp) {
                    int8_t pu=p[u], pv=p[v];
                    for (int8_t nu=0;nu<3&&!imp;nu++) for (int8_t nv=0;nv<3&&!imp;nv++) {
                        if (nu==pu && nv==pv) continue;
                        p[u]=nu; p[v]=nv; auto ns=C.eval(p);
                        if (ns < cur) { cur=ns; imp=true; break; }
                    }
                    if (!imp) { p[u]=pu; p[v]=pv; }
                }
            }
            if (cur < best) { best = cur; bestp = p; }
        }
        cout << "Mode " << mode << " (n=" << n << "): base=(" << base.first << "," << base.second
             << ")  best=(" << best.first << "," << best.second << ")\n";
        if (best < base) {
            int mv = 0; for (int i=0;i<n;i++) if (bestp[i]!=C.P1[i]) mv++;
            cout << "  BEAT BY " << (base.first - best.first) << " in f, " << (base.second - best.second)
                 << " in -|I| (moved " << mv << " verts)\n";
        }
    }
    return 0;
}
