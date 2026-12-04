== Four short contest patterns

Use the common setup in @common-setup for these four routines.

*Binary search: first true.* On inclusive `[lo,hi]`, `pred(x)` may change from false to true, never back. `first_true` returns `nullopt` if no value qualifies. Computing the width in `i128` also works across zero and at the `ll` limits. For $N$ values, $O(log(N+1))$ predicate calls.
```cpp
template<class P>
optional<ll> first_true(ll lo, ll hi, P pred) {
    if (lo > hi || !pred(hi)) return nullopt;
    while (lo < hi) {
        ll mid = ll(i128(lo) + (i128(hi)-lo)/2);
        if (pred(mid)) hi = mid;
        else lo = mid + 1;
    }
    return lo;
}
```
*Example:* `first_true(-3, 5, [](ll x){return x>=2;})` returns `2`; with `x>5` it returns `nullopt`.

*Coordinate compression.* Sort and deduplicate. `rank(x)` counts distinct values below `x`: it is an insertion position even when `x` is absent. Ranks preserve order, not distances; use `v[j]-v[i]` for an original gap. Build $O(n log n)$, query $O(log n)$.
```cpp
struct Compress {
    vector<ll> v;
    Compress(vector<ll> a) : v(move(a)) {
        sort(all(v));
        v.erase(unique(all(v)), v.end());
    }
    int rank(ll x) const {
        return lower_bound(all(v), x) - v.begin();
    }
};
```
*Check:* `Compress c({9,2,9,-1})` gives `c.v={-1,2,9}`; `c.rank(9)=2`, `c.rank(3)=2`, `c.rank(10)=3`.

#colbreak(weak: true)
*0-1 BFS.* With weights in `{0,1}`, put a zero-cost relaxation at the front of the deque and a unit-cost one at the back. `g[u]` lists `(v,w)`; `bfs01(g,s)` returns distances or `INT_MAX` if unreachable. $O(V+E)$ time and space.
```cpp
vector<int> bfs01(const vector<vector<pair<int,int>>>& g,
                  int s) {
    vector<int> d(g.size(), INT_MAX);
    deque<pair<int,int>> q;
    d[s] = 0;
    q.push_front({s, 0});
    while (!q.empty()) {
        auto [u, du] = q.front(); q.pop_front();
        if (du != d[u]) continue;
        for (auto [v, w] : g[u]) {
            if (du + w >= d[v]) continue;
            d[v] = du + w;
            if (w == 0) q.push_front({v, d[v]});
            else q.push_back({v, d[v]});
        }
    }
    return d;
}
```
*Check:* On four vertices, add `0->1 (1)`, `0->2 (0)`, `2->1 (0)`. From `0` the distances are `{0,0,0,INT_MAX}`: vertex `1` improves after it was first queued.

*Kahn topological sort.* Repeatedly remove a vertex with no incoming edges. `topo(g)` takes directed adjacency lists and returns an ordering of all vertices, including isolated ones. If the queue empties too soon, a cycle remains: return `nullopt`. $O(V+E)$ time.
```cpp
optional<vector<int>> topo(const vector<vector<int>>& g) {
    int n = g.size();
    vector<int> deg(n), order;
    for (auto& edges : g)
        for (int v : edges) ++deg[v];
    queue<int> q;
    for (int u = 0; u < n; ++u)
        if (deg[u] == 0) q.push(u);
    while (!q.empty()) {
        int u = q.front(); q.pop();
        order.push_back(u);
        for (int v : g[u])
            if (--deg[v] == 0) q.push(v);
    }
    if ((int)order.size() != n) return nullopt;
    return order;
}
```
*Example:* edges `0->1`, `1->2` give `{0,1,2}`; adding `2->0` gives `nullopt`.
