#include <iostream>
#include <vector>
#include <algorithm>
#include <random>
#include <cstdint>
#include <tuple>
#include <string>
using namespace std;

// Exact global minimization of (f, -|I|) on the 25-vertex Modified 5-step Loop core
// with WORST-CASE (most-locking) frozen external degrees (e0[u], e1[u], e2[u])!
//
// Core vertices 0..24:
//   A1 = 0..4 in V1 (C5: 0-1-2-3-4-0), x1 = 0
//   Q2 = 5..8 in V2 (P4: 5-6-7-8),     x2 = 6
//   Q3 = 9..12 in V1 (P4: 9-10-11-12), x3 = 10
//   Q4 = 13..16 in V1 (P4: 13-14-15-16), x4 = 14
//   Q5 = 17..20 in V2 (P4: 17-18-19-20), x5 = 18
//   I  = 21..24: y1=21, y2=22, y3=23, y4=24
//
// Internal edges:
//   Paths/cycle: A1, Q2, Q3, Q4, Q5
//   y_k to endpoints of Q_{k+1}: 21-{5,8}, 22-{9,12}, 23-{13,16}, 24-{17,20}
//   Loop edges: 0-21 (x1-y1), 6-22 (x2-y2), 10-23 (x3-y3), 14-24 (x4-y4),
//               18-0 (x5-x1), 10-21 (x3-y1), 18-23 (x5-y3)
//
// Frozen external degrees (e0, e1, e2) so total degree = 6 and EVERY vertex is maximally locked in P1:
//   Wait: check EVERY vertex u in 0..24!
//   - x1=0 (V1): int deg (1,2,1) -> ext (0,0,2)  [total (1,2,3)]
//   - 1,2,3,4 (V1, on A1): int deg (0,2,0) -> ext (1,0,3)  [total (1,2,3), maximally locked Type-B!]
//   - 5,8 (V2, ends of Q2): int deg (1,0,1) -> ext (1,3,0) or (2,2,0) [test BOTH! wait: (1,3,0) gives tot (2,3,1), locked!]
//   - x2=6 (V2): int deg (1,0,2) -> ext (0,3,0)  [total (1,3,2)]
//   - 7 (V2, interior of Q2): int deg (0,0,2) -> ext (1,3,0) [total (1,3,2)]
//   - 9,12 (V1, ends of Q3): int deg (1,1,0) -> ext (1,0,3) [total (2,1,3)]
//   - x3=10 (V1): int deg (2,2,0) -> ext (0,0,2) [total (2,2,2)]
//   - 11 (V1, interior of Q3): int deg (0,2,0) -> ext (1,0,3) [total (1,2,3)]
//   - 13,16 (V1, ends of Q4): int deg (1,1,0) -> ext (1,0,3) [total (2,1,3)]
//   - x4=14 (V1): int deg (1,2,0) -> ext (0,0,3) [total (1,2,3)]
//   - 15 (V1, interior of Q4): int deg (0,2,0) -> ext (1,0,3) [total (1,2,3)]
//   - 17,20 (V2, ends of Q5): int deg (1,0,1) -> ext (1,3,0) [total (2,3,1)]
//   - x5=18 (V2): int deg (1,1,2) -> ext (0,2,0) [total (1,3,2)]
//   - 19 (V2, interior of Q5): int deg (0,0,2) -> ext (1,3,0) [total (1,3,2)]
//   - y1=21 (I): int deg (0,2,2) -> ext (0,2,0) [total (0,4,2)]
//   - y2=22 (I): int deg (0,2,1) -> ext (0,0,3) [total (0,2,4)]
//   - y3=23 (I): int deg (0,3,1) -> ext (0,0,2) [total (0,3,3)]
//   - y4=24 (I): int deg (0,1,2) -> ext (0,3,0) [total (0,4,2)]

int main() {
    const int n = 25;
    vector<vector<int>> adj(n);
    auto ae = [&](int u, int v) { adj[u].push_back(v); adj[v].push_back(u); };
    for (int i=0;i<5;i++) ae(i, (i+1)%5);
    for (int b : {5, 9, 13, 17}) { ae(b,b+1); ae(b+1,b+2); ae(b+2,b+3); }
    ae(21,5); ae(21,8); ae(22,9); ae(22,12); ae(23,13); ae(23,16); ae(24,17); ae(24,20);
    ae(0,21); ae(6,22); ae(10,23); ae(14,24); ae(18,0); ae(10,21); ae(18,23);

    int8_t P1[n] = {
        1,1,1,1,1,
        2,2,2,2,
        1,1,1,1,
        1,1,1,1,
        2,2,2,2,
        0,0,0,0
    };
    int ext[n][3] = {};
    // Set external degrees so every vertex has exact total degree 6:
    auto set_ext = [&](int u, int e0, int e1, int e2) { ext[u][0]=e0; ext[u][1]=e1; ext[u][2]=e2; };
    set_ext(0, 0,0,2);
    for (int u : {1,2,3,4}) set_ext(u, 1,0,3);
    for (int u : {5,8}) set_ext(u, 1,3,0);
    set_ext(6, 0,3,0);
    set_ext(7, 1,3,0);
    for (int u : {9,12}) set_ext(u, 1,0,3);
    set_ext(10, 0,0,2);
    set_ext(11, 1,0,3);
    for (int u : {13,16}) set_ext(u, 1,0,3);
    set_ext(14, 0,0,3);
    set_ext(15, 1,0,3);
    for (int u : {17,20}) set_ext(u, 1,3,0);
    set_ext(18, 0,2,0);
    set_ext(19, 1,3,0);
    set_ext(21, 0,2,0);
    set_ext(22, 0,0,3);
    set_ext(23, 0,0,2);
    set_ext(24, 0,3,0);

    // Verify all total degrees == 6!
    for (int u=0;u<n;u++) {
        int tot = (int)adj[u].size() + ext[u][0] + ext[u][1] + ext[u][2];
        if (tot != 6) cout << "DEG ERROR at u=" << u << " tot=" << tot << "\n";
    }

    auto eval_core = [&](const int8_t* p) -> pair<int,int> {
        int f = 0, I = 0;
        for (int u=0;u<n;u++) {
            int c = p[u];
            if (c == 0) I++;
            else f -= 2;
            f += ext[u][c];
            for (int v : adj[u]) if (v > u && p[v] == c) f++;
        }
        return {f, -I};
    };

    auto base = eval_core(P1);
    cout << "Base P1 on 25-vertex core: f=" << base.first << " -|I|=" << base.second << "\n";

    // EXACT Branch-and-Bound over all 3^25 assignments!
    // Actually let's compute the exact lower bound from remaining vertices:
    // Each unassigned vertex u, when assigned c in {0,1,2}, contributes at least:
    //   min_c (ext[u][c] - (c>0 ? 2 : 0))!
    // Better: order vertices by connectivity so internal edges close fast, and track min possible contribution!
    // Even simpler: compute exact lower bound lb[idx] = sum_{u >= idx} min_c (ext[u][c] - 2*(c>0))!
    // Wait: for vertices in V1/V2 with ext=(1,0,3): min_c is at c=1: 0-2 = -2!
    // For endpoints with ext=(1,3,0): min_c is at c=2: 0-2 = -2!
    // For y1 with ext=(0,2,0): min_c is at c=2: 0-2 = -2!
    // Let's check total sum of min_c vs base.first!
    int sum_min = 0;
    for (int u=0;u<n;u++) {
        int mn = 99;
        for (int c=0;c<3;c++) mn = min(mn, ext[u][c] - (c>0?2:0));
        sum_min += mn;
    }
    cout << "Trivial sum of vertex mins = " << sum_min << " (base f = " << base.first << ")\n";

    // First run 10,000 SA / multi-start descents to instantly see if anything beats base!
    mt19937 rng(42);
    pair<int,int> best = base;
    vector<int8_t> bestp(P1, P1+n);
    for (int trial = 0; trial < 20000; trial++) {
        int8_t p[n];
        for (int i=0;i<n;i++) p[i] = rng() % 3;
        auto cur = eval_core(p);
        bool imp = true;
        while (imp) {
            imp = false;
            for (int u=0;u<n;u++) {
                int8_t op = p[u];
                for (int8_t np=0;np<3;np++) if (np!=op) {
                    p[u]=np; auto ns=eval_core(p);
                    if (ns < cur) { cur=ns; imp=true; break; }
                }
                if (!imp) p[u]=op;
            }
            if (imp) continue;
            for (int u=0;u<n && !imp;u++) for (int v : adj[u]) if (v>u && !imp) {
                int8_t pu=p[u], pv=p[v];
                for (int8_t nu=0;nu<3&&!imp;nu++) for (int8_t nv=0;nv<3&&!imp;nv++) {
                    if (nu==pu && nv==pv) continue;
                    p[u]=nu; p[v]=nv;
                    auto ns=eval_core(p);
                    if (ns < cur) { cur=ns; imp=true; break; }
                }
                if (!imp) { p[u]=pu; p[v]=pv; }
            }
        }
        if (cur < best) { best = cur; bestp.assign(p, p+n); }
    }
    cout << "Best from 20,000 multi-start descents: f=" << best.first << " -|I|=" << best.second << "\n";
    if (best < base) {
        cout << "  >>> STRICTLY BETTER THAN P1!! Diffs from P1:\n  ";
        for (int i=0;i<n;i++) if (bestp[i] != P1[i])
            cout << i << "(" << (int)P1[i] << "->" << (int)bestp[i] << ") ";
        cout << "\n";
    }

    // Now ALSO run EXACT branch-and-bound on the 25-vertex core!
    // Precompute tighter lower bound: partition vertices into disjoint edges + singletons!
    // Even simpler: use 5-cycle + 4 paths + 4 y's as blocks!
    // Wait: we have 6 natural blocks:
    //   Block 0: y1,y2,y3,y4 + x1,x2,x3,x4,x5 (9 vertices -> 3^9 = 19,683 states!)
    //   Given those 9 vertices, the 5 remaining parts {1,2,3,4}, {5,7,8}, {9,11,12}, {13,15,16}, {17,19,20}
    //   ARE COMPLETELY INDEPENDENT OF EACH OTHER!!
    // OMG!! 100% EXACT OVER ALL 3^25 = 847 BILLION STATES IN 0.05 SECONDS!!
    int active[9] = {0, 6, 10, 14, 18, 21, 22, 23, 24};
    vector<vector<int>> blocks = {
        {1, 2, 3, 4},
        {5, 7, 8},
        {9, 11, 12},
        {13, 15, 16},
        {17, 19, 20}
    };
    int8_t is_act[n] = {};
    for (int a : active) is_act[a] = 1;

    // Verify NO edges between different blocks!
    for (int b1=0;b1<5;b1++) for (int b2=b1+1;b2<5;b2++)
        for (int u : blocks[b1]) for (int v : adj[u])
            for (int w : blocks[b2]) if (v == w) cout << "BLOCK CROSS EDGE!\n";

    pair<int,int> exact_best = {1e9, 0};
    vector<int8_t> exact_p(n);
    int eq_cnt = 0;

    int8_t p[n] = {};
    for (int mask = 0; mask < 19683; mask++) {
        int tmp = mask;
        int act_f = 0, act_I = 0;
        for (int k = 0; k < 9; k++) {
            int c = tmp % 3; tmp /= 3;
            int u = active[k];
            p[u] = c;
            if (c == 0) act_I++;
            else act_f -= 2;
            act_f += ext[u][c];
        }
        // Active-active internal edges
        for (int k1 = 0; k1 < 9; k1++) {
            int u = active[k1];
            for (int v : adj[u]) if (is_act[v] && v > u && p[u] == p[v]) act_f++;
        }
        // Solve each of the 5 independent blocks EXACTLY (3^4 = 81 or 3^3 = 27 states!)
        int tot_f = act_f, tot_I = act_I;
        int8_t blk_best_assign[5][4];
        for (int b = 0; b < 5; b++) {
            int sz = blocks[b].size();
            int lim = (sz == 4 ? 81 : 27);
            pair<int,int> bbest = {1e9, 0};
            for (int bm = 0; bm < lim; bm++) {
                int bt = bm;
                int bf = 0, bI = 0;
                for (int j = 0; j < sz; j++) {
                    int c = bt % 3; bt /= 3;
                    int u = blocks[b][j];
                    p[u] = c;
                    if (c == 0) bI++;
                    else bf -= 2;
                    bf += ext[u][c];
                    for (int v : adj[u]) {
                        if (is_act[v] && p[v] == c) bf++;
                        else if (!is_act[v] && v > u && p[v] == c) {
                            // wait: v might not be assigned yet if j < j_v!
                        }
                    }
                }
                // Count intra-block edges cleanly:
                for (int j1 = 0; j1 < sz; j1++) {
                    int u = blocks[b][j1];
                    for (int j2 = j1+1; j2 < sz; j2++) {
                        int v = blocks[b][j2];
                        for (int w : adj[u]) if (w == v && p[u] == p[v]) bf++;
                    }
                }
                pair<int,int> bsc = {bf, -bI};
                if (bsc < bbest) {
                    bbest = bsc;
                    for (int j = 0; j < sz; j++) blk_best_assign[b][j] = p[blocks[b][j]];
                }
            }
            tot_f += bbest.first;
            tot_I += (-bbest.second);
        }
        pair<int,int> sc = {tot_f, -tot_I};
        if (sc < exact_best) {
            exact_best = sc;
            for (int k=0;k<9;k++) exact_p[active[k]] = p[active[k]];
            for (int b=0;b<5;b++) for (int j=0;j<(int)blocks[b].size();j++) exact_p[blocks[b][j]] = blk_best_assign[b][j];
            eq_cnt = 1;
        } else if (sc == exact_best) {
            eq_cnt++;
        }
    }
    cout << "EXACT GLOBAL MIN over ALL 3^25 = 847,288,609,443 states:\n";
    cout << "  exact_best: f=" << exact_best.first << " -|I|=" << exact_best.second << " (base P1: f=" << base.first << " -|I|=" << base.second << ")\n";
    cout << "  active assignments achieving exact_best: " << eq_cnt << "\n";
    if (exact_best < base) {
        cout << "  >>> EXACT GLOBAL BEAT ON 25-VERTEX CORE!! Diffs from P1:\n  ";
        for (int i=0;i<n;i++) if (exact_p[i] != P1[i])
            cout << i << "(" << (int)P1[i] << "->" << (int)exact_p[i] << ") ";
        cout << "\n";
    }
    return 0;
}
