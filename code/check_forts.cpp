// Exhaustive search for the small forts of the butterfly graph B_n.
// Vertices (h,x), 0<=h<=n, x in {0,1}^n; (h,x) ~ (h+1,x), (h+1, x^(1<<h)).
// Fort: nonempty F, every vertex of F has at most one neighbour outside F.
// Usage: check_forts n [extra]
//   lists every inclusion-minimal fort of size <= f_n+extra containing (h,0),
//   where h is the lowest level the fort meets (every fort is a translate
//   x -> x^c of such a one), and checks the minimum ones against the family T(t,x,w).
#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <set>
#include <vector>
using std::vector;

int n, W, N, K;
vector<vector<int>> adj;
vector<int> st;            // 0 free, 1 in F, -1 excluded
vector<int> in_list;
std::set<vector<int>> found;
long long nodes = 0;

static bool put_in(int v) { st[v] = 1; in_list.push_back(v); return (int)in_list.size() <= K; }

void search() {
    ++nodes;
    // pick the violated vertex with the fewest branches, and bound the additions
    int best = -1, bestopt = 1 << 30, packed = 0;
    static vector<int> mark; static int stamp = 0;
    if (mark.empty()) mark.assign(N, 0);
    ++stamp;
    for (int u : in_list) {
        int e = 0, d = 0;
        for (int w : adj[u]) { if (st[w] == -1) ++e; else if (st[w] == 0) ++d; }
        if (e >= 2) return;
        int need = d - (1 - e);
        if (need <= 0) continue;
        int opt = e ? 1 : d + 1;
        if (opt < bestopt) { bestopt = opt; best = u; }
        bool disjoint = true;
        for (int w : adj[u]) if (st[w] == 0 && mark[w] == stamp) disjoint = false;
        if (disjoint) { for (int w : adj[u]) if (st[w] == 0) mark[w] = stamp; packed += need; }
    }
    if ((int)in_list.size() + packed > K) return;
    if (best < 0) {
        vector<int> F = in_list; std::sort(F.begin(), F.end()); found.insert(F); return;
    }
    vector<int> und; int e = 0;
    for (int w : adj[best]) { if (st[w] == 0) und.push_back(w); else if (st[w] == -1) ++e; }
    int m = und.size();
    for (int skip = (e ? -1 : m - 1); skip >= -1; --skip) {   // -1: take all
        size_t mk = in_list.size(); bool ok = true;
        if (skip >= 0) st[und[skip]] = -1;
        for (int i = 0; i < m; ++i) if (i != skip) if (!put_in(und[i])) ok = false;
        if (ok) search();
        while (in_list.size() > mk) { st[in_list.back()] = 0; in_list.pop_back(); }
        if (skip >= 0) st[und[skip]] = 0;
    }
}

bool is_fort(const vector<int>& F) {
    vector<char> m(N, 0); for (int v : F) m[v] = 1;
    for (int v : F) { int o = 0; for (int w : adj[v]) if (!m[w]) ++o; if (o > 1) return false; }
    return !F.empty();
}

vector<int> family(int t, int x, int flip) {
    vector<int> F;
    for (int h = 0; h <= t; ++h) {                       // down-cone: agree with x outside bits h..t-1
        int freem = ((1 << t) - 1) & ~((1 << h) - 1);
        for (int y = 0; y < W; ++y) if (((y ^ x) & ~freem) == 0) F.push_back(h * W + y);
    }
    int x2 = flip ? x ^ (1 << t) : x;
    for (int h = t + 1; h <= n; ++h) {                   // up-cone: agree with x' outside bits t+1..h-1
        int freem = ((1 << h) - 1) & ~((1 << (t + 1)) - 1);
        for (int y = 0; y < W; ++y) if (((y ^ x2) & ~freem) == 0) F.push_back(h * W + y);
    }
    std::sort(F.begin(), F.end());
    return F;
}

// Unicyclic forts: the block {x, x^e_t} at levels t,t+1, one child below each
// lower vertex and one child above each upper vertex, with their full cones.
std::set<vector<int>> unicyclic() {
    std::set<vector<int>> out;
    for (int t = 1; t + 2 <= n; ++t) {
        if (!(t + 1 == (n + 1) / 2 || t + 1 == (n + 2) / 2)) continue;
        for (int x = 0; x < W; ++x) if (!(x >> t & 1)) for (int c = 0; c < 16; ++c) {
            vector<int> F;
            for (int i = 0; i < 2; ++i) {
                int v = x ^ (i << t);
                F.push_back(t * W + v); F.push_back((t + 1) * W + v);
                int u = v ^ (((c >> i) & 1) << (t - 1));        // child below
                for (int h = 0; h <= t - 1; ++h) {
                    int fr = ((1 << (t - 1)) - 1) & ~((1 << h) - 1);
                    for (int y = 0; y < W; ++y) if (((y ^ u) & ~fr) == 0) F.push_back(h * W + y);
                }
                int z = v ^ (((c >> (2 + i)) & 1) << (t + 1));  // child above
                for (int h = t + 2; h <= n; ++h) {
                    int fr = ((1 << h) - 1) & ~((1 << (t + 2)) - 1);
                    for (int y = 0; y < W; ++y) if (((y ^ z) & ~fr) == 0) F.push_back(h * W + y);
                }
            }
            std::sort(F.begin(), F.end());
            out.insert(F);
        }
    }
    return out;
}

int main(int argc, char** argv) {
    n = atoi(argv[1]); int extra = argc > 2 ? atoi(argv[2]) : 0;
    W = 1 << n; N = (n + 1) * W;
    adj.assign(N, {});
    for (int h = 0; h < n; ++h) for (int x = 0; x < W; ++x)
        for (int y : {x, x ^ (1 << h)}) { int a = h * W + x, b = (h + 1) * W + y; adj[a].push_back(b); adj[b].push_back(a); }
    int fn = (1 << ((n + 1) / 2)) + (1 << ((n + 2) / 2)) - 2;
    K = fn + extra;
    for (int h = 0; h <= n; ++h) {                       // h = lowest level met
        st.assign(N, 0); in_list.clear();
        for (int v = 0; v < h * W; ++v) st[v] = -1;
        put_in(h * W);
        search();
    }
    // count all translates
    std::set<vector<int>> all;
    for (auto& F : found) for (int c = 0; c < W; ++c) {
        vector<int> G; for (int v : F) G.push_back((v / W) * W + ((v % W) ^ c));
        std::sort(G.begin(), G.end()); all.insert(G);
    }
    // keep inclusion-minimal ones
    std::map<int, long long> bysize; std::set<vector<int>> mins;
    for (auto& F : all) {
        if (!is_fort(F)) { printf("BUG: not a fort\n"); return 1; }
        bool minimal = true;
        for (auto& G : all) if (G.size() < F.size() && std::includes(F.begin(), F.end(), G.begin(), G.end())) { minimal = false; break; }
        if (minimal) bysize[F.size()]++;
        if ((int)F.size() <= fn) mins.insert(F);
    }
    // the predicted family
    std::set<vector<int>> fam;
    for (int t = 0; t < n; ++t) {
        if (!(t + 1 == (n + 1) / 2 || t + 1 == (n + 2) / 2)) continue;
        for (int x = 0; x < W; ++x) for (int f = 0; f < 2; ++f) {
            vector<int> F = family(t, x, f);
            if (!is_fort(F) || (int)F.size() != fn) { printf("BUG: family\n"); return 1; }
            fam.insert(F);
        }
    }
    printf("n=%d f_n=%d bound=%d nodes=%lld\n", n, fn, K, nodes);
    for (auto& p : bysize) printf("  minimal forts of size %d: %lld\n", p.first, p.second);
    printf("  forts of size <= f_n: %zu, predicted family: %zu, equal: %s\n",
           mins.size(), fam.size(), mins == fam ? "yes" : "NO");
    if (extra >= 2 && n >= 3) {
        std::set<vector<int>> uni = unicyclic(), second, pred = uni;
        for (auto& F : uni) if (!is_fort(F) || (int)F.size() != fn + 2) { printf("BUG: unicyclic\n"); return 1; }
        if (n == 3) for (int t : {0, 2}) for (int x = 0; x < W; ++x) for (int f = 0; f < 2; ++f) pred.insert(family(t, x, f));
        for (auto& F : all) if ((int)F.size() == fn + 2) second.insert(F);
        printf("  forts of size f_n+2 found: %zu, unicyclic: %zu, predicted: %zu, equal: %s\n",
               second.size(), uni.size(), pred.size(), second == pred ? "yes" : "NO");
    }
    // forts obtained by adding one or two vertices to a minimum fort
    if (n <= 6) {
        long long one = 0, two = 0; std::set<vector<int>> seen;
        for (auto& F : fam) {
            vector<char> m(N, 0); for (int v : F) m[v] = 1;
            for (int a = 0; a < N; ++a) if (!m[a]) {
                vector<int> G = F; G.push_back(a); if (is_fort(G)) ++one;
                for (int b = a + 1; b < N; ++b) if (!m[b]) { G.push_back(b); if (is_fort(G)) ++two; G.pop_back(); }
            }
        }
        printf("  forts T+1 vertex: %lld, T+2 vertices: %lld\n", one, two);
    }
    fflush(stdout);
    return 0;
}
