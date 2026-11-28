#include <iostream>
#include <fstream>
#include <string>
#include <vector>
#include <algorithm>
#include <cstdint>
#include <tuple>
#include <functional>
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
    int max_deg() const {
        int d = 0; for (auto& a : adj) d = max(d, (int)a.size()); return d;
    }
    int min_deg() const {
        int d = 1e9; for (auto& a : adj) d = min(d, (int)a.size()); return d;
    }
    bool is_tf() const {
        for (int u = 0; u < n; u++)
            for (int v : adj[u]) if (v > u)
                for (int w : adj[v]) if (w > v && mat[u][w]) return false;
        return true;
    }
    tuple<int,int,int,int,int> exhaustive_mis(int D) const {
        vector<uint64_t> non_nb(n, 0);
        uint64_t all = (1ULL << n) - 1;
        for (int u = 0; u < n; u++) {
            uint64_t m = all ^ (1ULL << u);
            for (int v : adj[u]) m ^= (1ULL << v);
            non_nb[u] = m;
        }
        int cnt = 0, min_eS = 1e9, min_bad2 = 1e9, min_bad3 = 1e9, min_maxcomp = 1e9;
        function<void(uint64_t, uint64_t, uint64_t)> bk = [&](uint64_t R, uint64_t P, uint64_t X) {
            if (P == 0 && X == 0) {
                cnt++;
                uint64_t inS = 0;
                for (int u = 0; u < n; u++) if (!((R >> u) & 1)) {
                    int dI = 0;
                    for (int v : adj[u]) if ((R >> v) & 1) dI++;
                    if ((int)adj[u].size() - dI >= D - 1) inS |= (1ULL << u);
                }
                int eS = 0, bad2 = 0, bad3 = 0;
                for (int u = 0; u < n; u++) if ((inS >> u) & 1) {
                    int ds = 0;
                    for (int v : adj[u]) if ((inS >> v) & 1) { ds++; if (v > u) eS++; }
                    if (ds >= 2) bad2 += (ds - 1);
                    if (ds >= 3) bad3 += (ds - 2);
                }
                // Compute max component size in S
                int maxc = 0;
                uint64_t vis = 0;
                for (int u = 0; u < n; u++) if (((inS >> u) & 1) && !((vis >> u) & 1)) {
                    int csz = 0;
                    vector<int> st = {u}; vis |= (1ULL << u);
                    while (!st.empty()) {
                        int x = st.back(); st.pop_back(); csz++;
                        for (int y : adj[x]) if (((inS >> y) & 1) && !((vis >> y) & 1)) {
                            vis |= (1ULL << y); st.push_back(y);
                        }
                    }
                    maxc = max(maxc, csz);
                }
                min_eS = min(min_eS, eS);
                min_bad2 = min(min_bad2, bad2);
                min_bad3 = min(min_bad3, bad3);
                min_maxcomp = min(min_maxcomp, maxc);
                return;
            }
            uint64_t PX = P | X;
            int pivot = __builtin_ctzll(PX);
            uint64_t iter = P & ~non_nb[pivot];
            while (iter) {
                int v = __builtin_ctzll(iter);
                iter ^= (1ULL << v);
                bk(R | (1ULL << v), P & non_nb[v], X & non_nb[v]);
                P ^= (1ULL << v);
                X |= (1ULL << v);
            }
        };
        bk(0, all, 0);
        return {cnt, min_eS, min_bad2, min_bad3, min_maxcomp};
    }
};

Graph parse_g6(const string& s) {
    int n = (unsigned char)s[0] - 63;
    Graph G(n);
    int idx = 1, bit = 0;
    int cur = 0;
    for (int j = 1; j < n; j++) {
        for (int i = 0; i < j; i++) {
            if (bit == 0) {
                cur = (unsigned char)s[idx++] - 63;
                bit = 6;
            }
            bit--;
            if ((cur >> bit) & 1) G.add_edge(i, j);
        }
    }
    return G;
}

void test_file(const string& path, int D) {
    ifstream f(path);
    string line;
    int tot = 0, fail_eS = 0, fail_b2 = 0, fail_b3 = 0, fail_mc3 = 0;
    int max_b2 = 0, max_b3 = 0, max_mc = 0;
    while (getline(f, line)) {
        while (!line.empty() && (line.back() == '\r' || line.back() == '\n' || line.back() == ' ')) line.pop_back();
        if (line.empty()) continue;
        Graph G = parse_g6(line);
        tot++;
        auto [cnt, meS, mb2, mb3, mmc] = G.exhaustive_mis(D);
        if (meS > 0) fail_eS++;
        if (mb2 > 0) {
            fail_b2++;
            if (fail_b2 <= 10)
                cout << "  FAIL_MATCH #" << tot << " (n=" << G.n << ", d=" << G.min_deg() << ".." << G.max_deg()
                     << ", tf=" << G.is_tf() << ", #MIS=" << cnt << "): min_eS=" << meS
                     << " min_bad2=" << mb2 << " min_bad3=" << mb3 << " min_maxcomp=" << mmc << "\n";
        }
        if (mb3 > 0) fail_b3++;
        if (mmc > 3) fail_mc3++;
        max_b2 = max(max_b2, mb2);
        max_b3 = max(max_b3, mb3);
        max_mc = max(max_mc, mmc);
    }
    cout << path << " (D=" << D << ", tot=" << tot << "): fail_eS=" << fail_eS
         << " fail_MATCH(b2>0)=" << fail_b2 << " fail_b3=" << fail_b3
         << " fail_maxcomp>3=" << fail_mc3
         << " | worst(b2=" << max_b2 << ", b3=" << max_b3 << ", maxcomp=" << max_mc << ")\n";
}

int main() {
    test_file("/Users/alex/.gemini/antigravity-cli/brain/db552013-9841-43a7-b4ee-0d8cde55b87e/scratch/ramsey/r36_17.g6", 5);
    test_file("/Users/alex/.gemini/antigravity-cli/brain/db552013-9841-43a7-b4ee-0d8cde55b87e/scratch/ramsey/r37_22.g6", 6);
    return 0;
}
