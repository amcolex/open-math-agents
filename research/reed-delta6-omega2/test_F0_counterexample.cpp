#include <iostream>
#include <vector>
#include <algorithm>
#include <random>
#include <numeric>
#include <queue>
#include <cstdint>
#include <tuple>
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
    void del_edge(int u, int v) {
        if (!mat[u][v]) return;
        mat[u][v] = mat[v][u] = 0;
        adj[u].erase(remove(adj[u].begin(), adj[u].end(), v), adj[u].end());
        adj[v].erase(remove(adj[v].begin(), adj[v].end(), u), adj[v].end());
    }
    int max_deg() const {
        int d = 0; for (auto& a : adj) d = max(d, (int)a.size()); return d;
    }
    bool is_tf() const {
        for (int u = 0; u < n; u++)
            for (int v : adj[u]) if (v > u)
                for (int w : adj[v]) if (w > v && mat[u][w]) return false;
        return true;
    }
    bool is_bipartite(const vector<uint8_t>& in2) const {
        vector<int8_t> col(n, -1);
        for (int i = 0; i < n; i++) {
            if (!in2[i] || col[i] != -1) continue;
            queue<int> q; q.push(i); col[i] = 0;
            while (!q.empty()) {
                int u = q.front(); q.pop();
                for (int v : adj[u]) if (in2[v]) {
                    if (col[v] == -1) { col[v] = col[u] ^ 1; q.push(v); }
                    else if (col[v] == col[u]) return false;
                }
            }
        }
        return true;
    }
    int edges_V1(const vector<uint8_t>& in2) const {
        int e1 = 0;
        for (int u = 0; u < n; u++) if (!in2[u])
            for (int w : adj[u]) if (w > u && !in2[w]) e1++;
        return e1;
    }
    // Minimize e(V1) subject to forced_in2 (if >= 0)
    int min_e1(mt19937& rng, int force_in2 = -1, int restarts = 100) const {
        int best = 1e9;
        for (int r = 0; r < restarts; r++) {
            vector<uint8_t> in2(n, 0);
            if (force_in2 >= 0) in2[force_in2] = 1;
            vector<int> ord(n); iota(ord.begin(), ord.end(), 0);
            shuffle(ord.begin(), ord.end(), rng);
            for (int u : ord) if (u != force_in2) {
                in2[u] = 1;
                if (!is_bipartite(in2)) in2[u] = 0;
            }
            int cur = edges_V1(in2);
            bool imp = true;
            while (imp) {
                imp = false;
                for (int u = 0; u < n; u++) if (!in2[u]) {
                    in2[u] = 1;
                    if (is_bipartite(in2)) {
                        int ne = edges_V1(in2);
                        if (ne < cur) { cur = ne; imp = true; continue; }
                    }
                    in2[u] = 0;
                }
                if (imp) continue;
                for (int x = 0; x < n && !imp; x++) if (in2[x] && x != force_in2) {
                    in2[x] = 0;
                    for (int u = 0; u < n && !imp; u++) if (!in2[u] && u != x) {
                        in2[u] = 1;
                        if (is_bipartite(in2)) {
                            int ne = edges_V1(in2);
                            if (ne < cur) { cur = ne; imp = true; break; }
                        }
                        in2[u] = 0;
                    }
                    if (!imp) in2[x] = 1;
                }
                if (imp) continue;
                for (int x = 0; x < n && !imp; x++) if (in2[x] && x != force_in2) {
                    vector<int> nb1;
                    for (int u : adj[x]) if (!in2[u]) nb1.push_back(u);
                    in2[x] = 0;
                    for (size_t i = 0; i < nb1.size() && !imp; i++)
                        for (size_t j = i+1; j < nb1.size() && !imp; j++) {
                            in2[nb1[i]] = in2[nb1[j]] = 1;
                            if (is_bipartite(in2)) {
                                int ne = edges_V1(in2);
                                if (ne < cur) { cur = ne; imp = true; break; }
                            }
                            in2[nb1[i]] = in2[nb1[j]] = 0;
                        }
                    if (!imp) in2[x] = 1;
                }
            }
            best = min(best, cur);
        }
        return best;
    }
};

// Build H1 = H0 (3-partite TF 6-reg on 3*m vertices) + vertex z joined to {a1,a2 in C0, b1,b2 in C1, c1 in C2}!
Graph build_H1(int m) {
    // Vertices: C0 = 0..m-1, C1 = m..2m-1, C2 = 2m..3m-1, z = 3m
    Graph G(3*m + 1);
    for (int x = 0; x < m; x++) {
        for (int s : {1, 2, 3}) {
            G.add_edge(x, m + (x + s) % m);          // C0 -> C1
            G.add_edge(m + x, 2*m + (x + s) % m);    // C1 -> C2
            G.add_edge(2*m + x, (x + s) % m);        // C2 -> C0
        }
    }
    // Pick a1, a2 in C0, b1, b2 in C1, c1 in C2 pairwise non-adjacent!
    // Check edges: (0,x)-(1,y) iff y-x in {1,2,3}; (1,y)-(2,w) iff w-y in {1,2,3}; (2,w)-(0,x) iff x-w in {1,2,3}
    // Take m = 15:
    // a1 = (0, 0), a2 = (0, 1) -> forbid in C1: {1,2,3,4}; forbid in C2: {12,13,14,0}
    // b1 = (1, 5), b2 = (1, 6) -> forbid in C2: {6,7,8,9}
    // c1 = (2, 10) -> check C2->C0: (10+{1,2,3}) = {11,12,13} disjoint from {0,1}!
    // Wait: delete 1 edge from each of {a1, a2, b1, b2, c1} so their degree drops from 6 to 5 before adding z!
    // Delete (a1, (1, 1)), (a2, (1, 2)), (b1, (2, 6)), (b2, (2, 7)), (c1, (0, 11))!
    int a1 = 0, a2 = 1, b1 = m + 5, b2 = m + 6, c1 = 2*m + 10;
    G.del_edge(a1, m + 1);
    G.del_edge(a2, m + 2);
    G.del_edge(b1, 2*m + 6);
    G.del_edge(b2, 2*m + 7);
    G.del_edge(c1, 11);
    int z = 3*m;
    for (int u : {a1, a2, b1, b2, c1}) G.add_edge(z, u);
    return G;
}

int main() {
    mt19937 rng(42);
    for (int m : {13, 15, 19}) {
        Graph H = build_H1(m);
        int z = 3 * m;
        int e_free = H.min_e1(rng, -1, 150);
        int e_lock = H.min_e1(rng, z, 150);
        cout << "H1 (m=" << m << ", n=" << H.n << ", D=" << H.max_deg() << ", tf=" << H.is_tf()
             << ", d(z)=" << H.adj[z].size() << "): min_e1=" << e_free
             << " min_e1(z in V2)=" << e_lock << " lock=" << (e_lock - e_free) << "\n";
    }
    return 0;
}
