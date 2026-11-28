#include <iostream>
#include <vector>
#include <algorithm>
#include <random>
#include <cstdint>
using namespace std;

// Print the EXACT SMALLEST move that beats P1 on the Type-B(same) paired core!
// Wait: EVEN SIMPLER!! Test a SINGLE Type-B(same) pair (x1, x2) closing ONE P4 Q = (e1 - w1 - w2 - e2)
// via y1, y2 in I!!
// That's ONLY 8 VERTICES: {x1, x2, y1, y2, e1, w1, w2, e2}!!
// Let's check ALL 3^8 = 6,561 states of those 8 vertices with MAXIMALLY LOCKED external degrees!
int main() {
    // Vertices:
    //   0=x1 (V1, adj to x2=1 and y1=2; other 1 V1-nb ext, 3 V2-nbs ext) -> ext=(0, 1, 3)
    //   1=x2 (V1, adj to x1=0 and y2=3; other 1 V1-nb ext, 3 V2-nbs ext) -> ext=(0, 1, 3)
    //   2=y1 (I, adj to x1=0, e1=4, e2=7; 3 V2-nbs ext)                  -> ext=(0, 0, 3)
    //   3=y2 (I, adj to x2=1, e1=4, e2=7; 3 V2-nbs ext)                  -> ext=(0, 0, 3)
    //   4=e1 (V1, adj to w1=5, y1=2, y2=3; 3 V2-nbs ext)                 -> ext=(0, 0, 3)
    //   5=w1 (V1, adj to e1=4, w2=6; 1 I-nb ext, 3 V2-nbs ext)           -> ext=(1, 0, 3)
    //   6=w2 (V1, adj to w1=5, e2=7; 1 I-nb ext, 3 V2-nbs ext)           -> ext=(1, 0, 3)
    //   7=e2 (V1, adj to w2=6, y1=2, y2=3; 3 V2-nbs ext)                 -> ext=(0, 0, 3)
    int n = 8;
    vector<pair<int,int>> edges = {
        {0,1}, {0,2}, {1,3},
        {2,4}, {2,7}, {3,4}, {3,7},
        {4,5}, {5,6}, {6,7}
    };
    int ext[8][3] = {
        {0,1,3}, {0,1,3}, {0,0,3}, {0,0,3},
        {0,0,3}, {1,0,3}, {1,0,3}, {0,0,3}
    };
    int P1[8] = {1,1, 0,0, 1,1,1,1};
    string nm[8] = {"x1","x2","y1","y2","e1","w1","w2","e2"};

    auto eval = [&](const int* p) -> pair<int,int> {
        int f = 0, I = 0;
        for (int u=0;u<n;u++) {
            if (p[u]==0) I++; else f -= 2;
            f += ext[u][p[u]];
        }
        for (auto [u, v] : edges) if (p[u]==p[v]) f++;
        return {f, -I};
    };
    auto base = eval(P1);
    cout << "8-vertex Type-B(same) pair base P1: f=" << base.first << " -|I|=" << base.second << "\n";
    int p[8];
    int beats = 0;
    for (int mask = 0; mask < 6561; mask++) {
        int t = mask;
        for (int i=0;i<8;i++) { p[i] = t % 3; t /= 3; }
        auto sc = eval(p);
        if (sc < base) {
            beats++;
            if (beats <= 15) {
                cout << "  BEAT: f=" << sc.first << " -|I|=" << sc.second << "  diffs: ";
                for (int i=0;i<8;i++) if (p[i]!=P1[i]) cout << nm[i] << ":" << P1[i] << "->" << p[i] << " ";
                cout << "\n";
            }
        }
    }
    cout << "Total strict beats on 8-vertex Type-B(same) pair: " << beats << "\n";
    return 0;
}
