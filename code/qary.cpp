// Smallest forts of the q-ary butterfly: levels 0..n, strings in {0..q-1}^n,
// (h,x) joined to (h+1,y) when y agrees with x outside digit h.  A fort is a
// nonempty set whose vertices each have at most q-1 neighbours outside it.
// Usage: qary q n bound.  Reports the number of forts of the smallest size <= bound.
#include <cstdio>
#include <cstdlib>
#include <set>
#include <vector>
#include <algorithm>
using std::vector;

int q, n, W, N, K;
vector<vector<int>> adj;
vector<char> st;            // 0 undecided, 1 in, 2 out
vector<int> in;
std::set<vector<int>> found;
long long nodes = 0;

int need(int v) { return (int)adj[v].size() - (q - 1); }

void dfs() {
    ++nodes;
    if ((int)in.size() > K) return;
    int best = -1, bestd = 0;
    int extra = 0;
    vector<char> used(N, 0);
    for (int v : in) {
        int have = 0, und = 0;
        for (int u : adj[v]) { if (st[u] == 1) ++have; else if (!st[u]) ++und; }
        int d = need(v) - have;
        if (d <= 0) continue;
        if (und < d) return;
        if (d > bestd) { bestd = d; best = v; }
        // packing bound over violated vertices with disjoint undecided neighbours
        bool free = true;
        for (int u : adj[v]) if (!st[u] && used[u]) { free = false; break; }
        if (free) { extra += d; for (int u : adj[v]) if (!st[u]) used[u] = 1; }
    }
    if ((int)in.size() + extra > K) return;
    if (best < 0) {
        vector<int> F = in;
        std::sort(F.begin(), F.end());
        if ((int)F.size() < K) { K = (int)F.size(); found.clear(); }
        found.insert(F);
        return;
    }
    // choose the d-subsets of undecided neighbours, ordered to avoid repeats
    vector<int> c;
    for (int u : adj[best]) if (!st[u]) c.push_back(u);
    std::vector<int> excluded;
    int m = (int)c.size();
    // branch on the first undecided neighbour: take it or forbid it
    int u = c[0];
    st[u] = 1; in.push_back(u); dfs(); in.pop_back();
    if (m - 1 >= bestd) { st[u] = 2; dfs(); }
    st[u] = 0;
}

int main(int argc, char **argv) {
    q = atoi(argv[1]); n = atoi(argv[2]); K = atoi(argv[3]);
    int bound = K;
    W = 1; for (int i = 0; i < n; ++i) W *= q;
    N = (n + 1) * W;
    adj.assign(N, {});
    for (int h = 0, p = 1; h < n; ++h, p *= q)
        for (int x = 0; x < W; ++x) {
            int base = x - ((x / p) % q) * p;
            for (int a = 0; a < q; ++a) {
                int y = base + a * p;
                adj[h * W + x].push_back((h + 1) * W + y);
                adj[(h + 1) * W + y].push_back(h * W + x);
            }
        }
    st.assign(N, 0);
    // root at the lowest level of the fort, translated to the zero string
    for (int h = 0; h <= n; ++h) {
        for (int v = 0; v < N; ++v) st[v] = (v / W < h) ? 2 : 0;
        st[h * W] = 1; in = {h * W}; dfs();
    }
    // count all translates
    std::set<vector<int>> all;
    for (const auto &F : found)
        for (int c = 0; c < W; ++c) {
            vector<int> G;
            for (int v : F) {
                int x = v % W, y = 0;
                for (int i = 0, p = 1; i < n; ++i, p *= q) y += (((x / p) % q + (c / p) % q) % q) * p;
                G.push_back((v / W) * W + y);
            }
            std::sort(G.begin(), G.end());
            all.insert(G);
        }
    long long two = 0;   // predicted: two complete q-ary trees on an edge
    int smallest = 1 << 30, edges = 0;
    for (int t = 0; t < n; ++t) {
        int a = 0, b = 0, p = 1;
        for (int i = 0; i <= t; ++i, p *= q) a += p;
        p = 1; for (int i = t + 1; i <= n; ++i, p *= q) b += p;
        if (a + b < smallest) { smallest = a + b; two = (long long)W * q; }
        else if (a + b == smallest) two += (long long)W * q;
    }
    if (all.empty()) printf("q=%d n=%d: no fort of size <= %d (two-tree size %d) nodes=%lld\n", q, n, bound, smallest, nodes);
    else printf("q=%d n=%d: min size %d, %zu forts; two-tree size %d, %lld two-tree sets; nodes=%lld\n",
                q, n, K, all.size(), smallest, two, nodes);
    return 0;
}
