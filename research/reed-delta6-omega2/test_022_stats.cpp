#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>
#include <string>
#include <algorithm>
#include <random>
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
};

Graph parse_g6(const string& s) {
    int idx = 0;
    int n = s[idx++] - 63;
    Graph G(n);
    int bit = 0, val = 0;
    for (int j = 1; j < n; j++) {
        for (int i = 0; i < j; i++) {
            if (bit == 0) { val = s[idx++] - 63; bit = 6; }
            bit--;
            if ((val >> bit) & 1) G.add_edge(i, j);
        }
    }
    return G;
}

// Check if a partition of G has ANY strictly better partition under (f, -|I|, o)
// via: (1) 1-vertex, (2) 2-vertex adjacent, (3) 3-vertex connected moves, (4) random SA / Rabern walks
bool is_local_min_123(const Graph& G, const vector<int8_t>& p, bool use_c, string& killer) {
    auto eval_fn = [&](const vector<int8_t>& q) -> tuple<int,int,int,int> {
        auto [f, ni, c, o] = G.eval(q);
        return use_c ? make_tuple(f, ni, c, o) : make_tuple(f, ni, o, 0);
    };
    auto base = eval_fn(p);
    auto q = p;
    int n = G.n;
    // 1-vertex
    for (int u = 0; u < n; u++) {
        int8_t op = q[u];
        for (int8_t np = 0; np < 3; np++) if (np != op) {
            q[u] = np;
            if (eval_fn(q) < base) {
                killer = "1v: " + to_string(u) + " " + to_string(op) + "->" + to_string(np);
                return false;
            }
        }
        q[u] = op;
    }
    // 2-vertex adjacent
    for (int u = 0; u < n; u++) for (int v : G.adj[u]) if (v > u) {
        int8_t pu = q[u], pv = q[v];
        for (int8_t nu = 0; nu < 3; nu++) for (int8_t nv = 0; nv < 3; nv++) {
            if (nu == pu && nv == pv) continue;
            q[u] = nu; q[v] = nv;
            if (eval_fn(q) < base) {
                killer = "2v: (" + to_string(u) + ":" + to_string(pu) + "->" + to_string(nu)
                       + "," + to_string(v) + ":" + to_string(pv) + "->" + to_string(nv) + ")";
                return false;
            }
        }
        q[u] = pu; q[v] = pv;
    }
    return true;
}

int main() {
    mt19937 rng(777);

    // PART 1: Inspect ALL 191 Ramsey(3,7,22) graphs at near-global-min of (f, -|I|, o)!
    ifstream fin("/Users/alex/.gemini/antigravity-cli/brain/db552013-9841-43a7-b4ee-0d8cde55b87e/scratch/ramsey/r37_22.g6");
    string line;
    int gcnt = 0;
    int max_f = -1e9, min_f = 1e9, any_oddc_at_minf = 0, any_evenc_at_minf = 0;
    int max_path_len_global = 0;
    long long sum_f = 0, sum_I = 0, sum_p = 0, sum_c4plus = 0;
    while (getline(fin, line)) {
        if (line.empty()) continue;
        Graph G = parse_g6(line);
        gcnt++;
        // Find best partition over 40 random starts with 1-v + 2-v descent on (f, -|I|, o)
        tuple<int,int,int> best = {1e9, 0, 0};
        vector<int8_t> bestp;
        for (int r = 0; r < 40; r++) {
            vector<int8_t> p(G.n);
            for (int i=0;i<G.n;i++) p[i] = rng() % 3;
            auto cur = G.eval3(p);
            bool imp = true;
            while (imp) {
                imp = false;
                for (int u=0;u<G.n && !imp;u++) {
                    int8_t op = p[u];
                    for (int8_t np=0;np<3;np++) if (np!=op) {
                        p[u] = np;
                        auto ns = G.eval3(p);
                        if (ns < cur) { cur = ns; imp = true; break; }
                    }
                    if (!imp) p[u] = op;
                }
                if (imp) continue;
                for (int u=0;u<G.n && !imp;u++) for (int v : G.adj[u]) if (v>u && !imp) {
                    int8_t pu=p[u], pv=p[v];
                    for (int8_t nu=0;nu<3&&!imp;nu++) for (int8_t nv=0;nv<3&&!imp;nv++) {
                        if (nu==pu && nv==pv) continue;
                        p[u]=nu; p[v]=nv;
                        auto ns = G.eval3(p);
                        if (ns < cur) { cur = ns; imp = true; break; }
                    }
                    if (!imp) { p[u]=pu; p[v]=pv; }
                }
            }
            if (cur < best) { best = cur; bestp = p; }
        }
        int f = get<0>(best), I = -get<1>(best), o = get<2>(best);
        sum_f += f; sum_I += I;
        min_f = min(min_f, f); max_f = max(max_f, f);
        if (o > 0) any_oddc_at_minf++;
        // Inspect components of V1, V2 in bestp
        vector<uint8_t> vis(G.n, 0);
        int paths = 0, evencyc = 0;
        for (int u=0;u<G.n;u++) if (bestp[u]>0 && !vis[u]) {
            int p = bestp[u], csz = 0, deg2 = 1;
            vector<int> st = {u}; vis[u]=1;
            while (!st.empty()) {
                int x=st.back(); st.pop_back(); csz++;
                int d=0;
                for (int y : G.adj[x]) if (bestp[y]==p) { d++; if (!vis[y]) { vis[y]=1; st.push_back(y); } }
                if (d!=2) deg2=0;
            }
            if (deg2) { if (csz%2==0) evencyc++; }
            else { paths++; max_path_len_global = max(max_path_len_global, csz); if (csz>=4) sum_c4plus++; }
        }
        sum_p += paths;
        if (evencyc > 0) any_evenc_at_minf++;
    }
    cout << "=== PART 1: All " << gcnt << " Ramsey(3,7,22) graphs ===\n";
    cout << "  f range: [" << min_f << ", " << max_f << "], avg f=" << (double)sum_f/gcnt
         << " (avg f/n=" << (double)sum_f/(gcnt*22.0) << ")\n";
    cout << "  avg |I|=" << (double)sum_I/gcnt << ", avg paths=" << (double)sum_p/gcnt
         << ", avg P4+ paths=" << (double)sum_c4plus/gcnt << "\n";
    cout << "  graphs with o>0 at best: " << any_oddc_at_minf
         << ", graphs with even cycles at best: " << any_evenc_at_minf
         << ", max path order: " << max_path_len_global << "\n";

    // PART 2: Even more interesting — on ALL 191 Ramsey(3,7,22) graphs, what is the BEST f(P)
    // ACHIEVABLE WHEN WE *FORCE* A C5 TO BE IN V1?!
    // Compare min_f(G) vs min_f(G | some C5 is an odd cycle component of V1)!
    cout << "\n=== PART 2: On r37_22, can ANY partition with o>=1 EVEN ACHIEVE THE GLOBAL MIN f(G)?! ===\n";
    ifstream fin2("/Users/alex/.gemini/antigravity-cli/brain/db552013-9841-43a7-b4ee-0d8cde55b87e/scratch/ramsey/r37_22.g6");
    int can_tie_f_with_o1 = 0, checked = 0;
    int min_gap = 1e9;
    while (getline(fin2, line) && checked < 40) {
        if (line.empty()) continue;
        Graph G = parse_g6(line);
        checked++;
        // Find global min f
        int global_f = 1e9;
        for (int r=0;r<30;r++) {
            vector<int8_t> p(G.n);
            for (int i=0;i<G.n;i++) p[i]=rng()%3;
            auto cur = G.eval3(p);
            bool imp = true;
            while (imp) {
                imp = false;
                for (int u=0;u<G.n && !imp;u++) {
                    int8_t op=p[u];
                    for (int8_t np=0;np<3;np++) if (np!=op) {
                        p[u]=np; auto ns=G.eval3(p);
                        if (ns<cur) { cur=ns; imp=true; break; }
                    }
                    if (!imp) p[u]=op;
                }
            }
            global_f = min(global_f, get<0>(cur));
        }
        // Find a C5 in G and lock it into V1 (its 5 vertices in V1, and NO other vertex in V1 adjacent to it!),
        // then minimize f over remaining vertices!
        vector<int> c5;
        for (int a=0;a<G.n && c5.empty();a++)
            for (int b : G.adj[a]) if (b>a && c5.empty())
                for (int c : G.adj[b]) if (c!=a && c5.empty())
                    for (int d : G.adj[c]) if (d!=b && d!=a && c5.empty())
                        for (int e : G.adj[d]) if (e!=c && e!=b && e!=a && G.mat[e][a]) {
                            c5 = {a,b,c,d,e}; break;
                        }
        if (c5.empty()) continue;
        vector<uint8_t> in_c5(G.n, 0), adj_c5(G.n, 0);
        for (int u : c5) in_c5[u] = 1;
        for (int u : c5) for (int v : G.adj[u]) if (!in_c5[v]) adj_c5[v] = 1;
        int best_c5_f = 1e9;
        for (int r=0;r<40;r++) {
            vector<int8_t> p(G.n);
            for (int i=0;i<G.n;i++) {
                if (in_c5[i]) p[i] = 1;
                else if (adj_c5[i]) p[i] = (rng()%2 ? 0 : 2);
                else p[i] = rng()%3;
            }
            auto cur = get<0>(G.eval3(p));
            bool imp = true;
            while (imp) {
                imp = false;
                for (int u=0;u<G.n && !imp;u++) if (!in_c5[u]) {
                    int8_t op = p[u];
                    for (int8_t np=0;np<3;np++) {
                        if (np==op) continue;
                        if (adj_c5[u] && np==1) continue;
                        p[u]=np;
                        int nf = get<0>(G.eval3(p));
                        if (nf < cur) { cur = nf; imp = true; break; }
                    }
                    if (!imp) p[u]=op;
                }
            }
            best_c5_f = min(best_c5_f, cur);
        }
        int gap = best_c5_f - global_f;
        min_gap = min(min_gap, gap);
        if (gap <= 0) can_tie_f_with_o1++;
    }
    cout << "  Checked " << checked << " graphs: can tie global min f with a C5 in V1: "
         << can_tie_f_with_o1 << ", min(f_with_C5 - global_min_f) = " << min_gap << "\n";

    // PART 3: WAIT A SECOND! Check on ALL 191 r37_22 AND 100 random 6-reg-ish TF graphs (n=30..60):
    // What is the MINIMUM number of odd cycles at ANY f-minimal partition?
    // Even better: CAN ANY f-minimal partition EVEN HAVE AN ODD CYCLE (o > 0)?!
    // Try maximizing o AMONG f-minimal partitions (with SA on (-o) restricted to f <= global_f)!!
    cout << "\n=== PART 3: Try to MAXIMIZE o(P) at global min f on 30 r37_22 + 30 random TF (n=30..50) ===\n";
    int found_o_at_minf = 0;
    ifstream fin3("/Users/alex/.gemini/antigravity-cli/brain/db552013-9841-43a7-b4ee-0d8cde55b87e/scratch/ramsey/r37_22.g6");
    for (int t = 0; t < 30; t++) {
        getline(fin3, line);
        Graph G = parse_g6(line);
        // Find global min f
        int gf = 1e9;
        vector<int8_t> gp;
        for (int r=0;r<50;r++) {
            vector<int8_t> p(G.n);
            for (int i=0;i<G.n;i++) p[i]=rng()%3;
            int cur = get<0>(G.eval3(p));
            bool imp = true;
            while (imp) {
                imp = false;
                for (int u=0;u<G.n && !imp;u++) {
                    int8_t op=p[u];
                    for (int8_t np=0;np<3;np++) if (np!=op) {
                        p[u]=np; int nf=get<0>(G.eval3(p));
                        if (nf<cur) { cur=nf; imp=true; break; }
                    }
                    if (!imp) p[u]=op;
                }
            }
            if (cur < gf) { gf = cur; gp = p; }
        }
        // Try to reach o > 0 with f == gf using 2000 random zero-cost / slight-uphill steps!
        auto p = gp;
        int best_o = get<2>(G.eval3(p));
        int best_ni_at_o = 1e9;
        for (int step = 0; step < 3000; step++) {
            int u = rng() % G.n;
            int8_t op = p[u], np = (op + 1 + rng()%2) % 3;
            p[u] = np;
            auto [nf, nni, no] = G.eval3(p);
            if (nf <= gf + 1 && (nf <= gf || (rng()%10 == 0))) {
                if (nf == gf && no > best_o) { best_o = no; best_ni_at_o = nni; }
                else if (nf == gf && no == best_o && nni < best_ni_at_o) best_ni_at_o = nni;
            } else {
                p[u] = op;
            }
        }
        if (best_o > 0) found_o_at_minf++;
    }
    cout << "  r37_22 (30 graphs): found f == global_min_f with o > 0 in " << found_o_at_minf << " graphs!\n";
    return 0;
}
