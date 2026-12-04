#import "print-layout.typ": reference-page

#reference-page[
= Graph algorithms <graphs>

Vertices are numbered `0` through `n-1`; $V$ and $E$ count vertices and edges. For shortest paths, use `ll` distances: finite answers must be smaller than `INF`, and intermediate sums must fit.

== Bellman-Ford
`bellman(n,s,edges)` accepts negative weights. It returns distances (`INF` if unreachable) and a flag: a relaxation on pass $V$ means a negative cycle is reachable from `s`. Distances downstream of such a cycle are unbounded below; the vector does *not* mark them. To flag them, search forward from every vertex relaxed on the last pass. Add both directions for an undirected edge. $O(V E)$ time.
```cpp
struct BFEdge { int u, v; long long w; };
pair<vector<long long>, bool> bellman(
    int n, int s, const vector<BFEdge>& e) {
  const long long INF = 1LL << 62;
  vector<long long> d(n, INF);
  d[s] = 0;
  bool changed = false;
  for (int i = 0; i < n; ++i) {
    changed = false;
    for (auto [u, v, w] : e)
      if (d[u] != INF && d[v] > d[u]+w) {
        d[v] = d[u]+w;
        changed = true;
      }
    if (!changed) break;
  }
  return {d, changed};
}
```

*Quick check: is the negative cycle reachable?* The cycle `2->3->2` must not trip the flag for a search starting at `0`.
```cpp
vector<BFEdge> e{{0,1,2},{2,3,-1},{3,2,0}};
auto [d,cycle] = bellman(4,0,e);
assert(!cycle && d[2]==(1LL<<62));
assert(bellman(4,2,e).second);
```

#colbreak(weak: true)
== Dijkstra
`g[u]` lists `(neighbor,weight)` pairs. All weights must be nonnegative. `dijkstra(g,s)` returns distances from `s`, or `INF` for unreachable vertices. The heap may contain stale entries: $O(V + E log(1+E))$ time, or $O((V+E) log V)$ for a simple graph.
```cpp
vector<long long> dijkstra(
    const vector<vector<pair<int,int>>>& g, int s) {
  const long long INF = 1LL << 62;
  vector<long long> d(g.size(), INF);
  using P = pair<long long,int>;
  priority_queue<P, vector<P>, greater<P>> q;
  d[s] = 0; q.push({0,s});
  while (!q.empty()) {
    auto [du,u] = q.top(); q.pop();
    if (du != d[u]) continue;
    for (auto [v,w] : g[u])
      if (d[v] > du+w) {
        d[v] = du+w; q.push({d[v],v});
      }
  }
  return d;
}
```

== Floyd-Warshall <all-pairs>
Initialize `d[i][i]=0`, all other entries to `INF = 1LL<<62`, then take the minimum with each directed edge weight. `floyd(d)` skips paths through `INF` before adding, and overwrites the matrix in $O(V^3)$ time and $O(V^2)$ space. If `d[k][k]<0`, every pair $i,j$ with $i -> k -> j$ has no finite shortest distance.
```cpp
void floyd(vector<vector<long long>>& d) {
  const long long INF = 1LL << 62;
  int n = d.size();
  for (int k = 0; k < n; ++k)
    for (int i = 0; i < n; ++i)
      for (int j = 0; j < n; ++j)
        if (d[i][k] != INF && d[k][j] != INF)
          d[i][j] = min(d[i][j],
                        d[i][k]+d[k][j]);
}
```

*Quick check: unreachable stays unreachable.* Adding a negative edge to `INF` must not create a path from `0` to `2`.
```cpp
const ll inf = 1LL<<62;
vector<vector<ll>> a{{0,inf,inf},{inf,0,-2},{inf,inf,0}};
floyd(a); assert(a[0][2]==inf);
```

]
#reference-page[
== Bridges & articulations
Create `Cuts c(n)` and call `c.add(u,v)` once per undirected edge. After `c.run()`, `c.art[v]` flags vertices whose removal increases the number of components. `c.bridges` lists bridge IDs; edges are numbered from zero as they are inserted. Skipping the parent *edge* handles parallel edges. $O(V+E)$ time; recursive DFS.
```cpp
struct Cuts {
  int n, timer = 0, m = 0;
  vector<vector<pair<int,int>>> g;
  vector<int> tin, low, art, bridges;
  Cuts(int n): n(n), g(n), tin(n,-1),
               low(n), art(n) {}
  void add(int u, int v) {
    g[u].push_back({v,m});
    g[v].push_back({u,m++});
  }
  void dfs(int u, int pe) {
    tin[u] = low[u] = timer++;
    int children = 0;
    for (auto [v,id] : g[u]) {
      if (id == pe) continue;
      if (tin[v] != -1) low[u] = min(low[u],tin[v]);
      else {
        ++children; dfs(v,id);
        low[u] = min(low[u],low[v]);
        if (low[v] > tin[u]) bridges.push_back(id);
        if (pe != -1 && low[v] >= tin[u])
          art[u] = 1;
      }
    }
    if (pe == -1 && children > 1) art[u] = 1;
  }
  void run() {
    for (int u = 0; u < n; ++u)
      if (tin[u] == -1) dfs(u,-1);
  }
};
```

#colbreak(weak: true)
== Eulerian path
Give `euler(n,edges)` one pair per undirected edge, including parallel edges and loops. It returns $E+1$ vertices in trail order, or empty on failure. Non-isolated vertices must be connected: start at an odd vertex if there are two, or any non-isolated vertex if all degrees are even. With no edges, the result is `{0}` if `n>0`, otherwise empty.

Hierholzer's algorithm walks unused edges, then appends vertices as it backtracks. Reversing this list joins the walks into one trail. $O(V+E)$ time and space.
```cpp
vector<int> euler(int n,
                  const vector<pair<int,int>>& e) {
  if (!n) return {};
  vector<vector<pair<int,int>>> g(n);
  for (int i = 0; i < (int)e.size(); ++i) {
    auto [u,v] = e[i];
    g[u].push_back({v,i});
    g[v].push_back({u,i});
  }
  int start = 0, odd = 0;
  for (int u = 0; u < n; ++u) {
    if (!g[u].empty()) start = u;
    odd += g[u].size()%2;
  }
  if (odd != 0 && odd != 2) return {};
  if (odd == 2)
    for (int u = 0; u < n; ++u)
      if (g[u].size()%2) { start = u; break; }
  vector<int> pos(n), used(e.size());
  vector<int> st{start}, out;
  while (!st.empty()) {
    int u = st.back();
    while (pos[u] < (int)g[u].size() &&
           used[g[u][pos[u]].second]) ++pos[u];
    if (pos[u] == (int)g[u].size()) {
      out.push_back(u); st.pop_back();
    } else {
      auto [v,id] = g[u][pos[u]++];
      used[id] = 1; st.push_back(v);
    }
  }
  if (out.size() != e.size()+1) return {};
  reverse(out.begin(),out.end());
  return out;
}
```
For edges `{(0,1),(0,1),(1,2)}`, one valid trail is `1,0,1,2`: the repeated endpoint pair represents two distinct edges.

]
#reference-page[
== Dinic's max flow / bipartite matching
`Dinic f(n); int id = f.add(u,v,cap);` adds a directed edge of nonnegative capacity. `f.flow(s,t)` returns the *additional* flow sent between distinct terminals; read `f.e[id].f` for flow on that edge. BFS builds levels; DFS pushes along increasing levels until no such path remains. $O(V^2 E)$ time.

For bipartite matching, direct edges source → left → right → sink, all with capacity 1. The flow value is the matching size; left-right edges carrying 1 are the pairs. $O(E sqrt(V))$ for this network.
```cpp
struct Dinic {
  struct Edge { int to; long long cap, f; };
  int n;
  vector<Edge> e;
  vector<vector<int>> g;
  vector<int> level, ptr;
  Dinic(int n): n(n), g(n), level(n), ptr(n) {}
  int add(int u, int v, long long cap) {
    int id = e.size();
    e.push_back({v,cap,0});
    e.push_back({u,0,0});
    g[u].push_back(id); g[v].push_back(id^1);
    return id;
  }
  bool bfs(int s, int t) {
    fill(level.begin(),level.end(),-1);
    queue<int> q; q.push(s); level[s] = 0;
    while (!q.empty()) {
      int u = q.front(); q.pop();
      for (int id : g[u]) {
        auto a = e[id];
        if (a.f < a.cap && level[a.to] == -1) {
          level[a.to] = level[u]+1; q.push(a.to);
        }
      }
    }
    return level[t] != -1;
  }
```

#colbreak(weak: true)
*Dinic, continued:* DFS sends flow on the level graph; `flow` rebuilds the levels when those paths are exhausted.
```cpp
  long long dfs(int u, int t, long long f) {
    if (u == t || !f) return f;
    for (int &i = ptr[u];
         i < (int)g[u].size(); ++i) {
      int id = g[u][i], v = e[id].to;
      if (level[v] != level[u]+1) continue;
      long long rem = e[id].cap-e[id].f;
      long long x = dfs(v,t,min(f,rem));
      if (x) {
        e[id].f += x; e[id^1].f -= x; return x;
      }
    }
    return 0;
  }
  long long flow(int s, int t) {
    long long ans = 0, x;
    while (bfs(s,t)) {
      fill(ptr.begin(),ptr.end(),0);
      while ((x = dfs(s,t,LLONG_MAX))) ans += x;
    }
    return ans;
  }
};
```

== Flow with demands
To find a circulation with edge bounds $0 <= L <= R$, start all balances at zero. For each $u -> v$, reserve its lower bound: add a Dinic edge of capacity $R-L$, subtract $L$ from `bal[u]`, and add $L$ to `bal[v]`. A positive balance must send that much extra flow *out*.

Add a super-source $S$ and super-sink $T$. For `bal[v]>0`, add $S -> v$ of capacity `bal[v]`; for `bal[v]<0`, add $v -> T$ of capacity `-bal[v]`. The bounds are feasible iff `flow(S,T)` equals the sum of positive balances. Recover each original edge flow as `L + f.e[id].f`.

For a nonnegative $s -> t$ flow, first add a return edge $t -> s$ with capacity equal to the sum of original upper bounds (use a type that fits). Its flow is the original flow value. To minimize that value, binary-search the smallest feasible capacity on the return edge, rebuilding a fresh network for each test.

*Sign check:* A single edge $s -> t$ with bounds `[2,5]` gives `bal[s]=-2`, `bal[t]=2`. The extra network must send 2 along $S -> t -> s -> T$, using the return edge. The original edge can then carry exactly its lower bound, 2.

]
#reference-page[
== Kosaraju's SCCs
Two vertices share a strongly connected component iff each can reach the other. `scc(g)` takes a directed adjacency list and returns an ID per vertex: for an edge $u -> v$ between components, `id[u] < id[v]`. Group vertices by ID to obtain component lists. The second DFS follows reversed edges in decreasing finish order. $O(V+E)$ time and space; both searches are recursive.
```cpp
vector<int> scc(const vector<vector<int>>& g) {
  int n = g.size(), k = 0;
  vector<vector<int>> rg(n);
  for (int u = 0; u < n; ++u)
    for (int v : g[u]) rg[v].push_back(u);
  vector<int> seen(n), order, comp(n,-1);
  function<void(int)> visit = [&](int u) {
    seen[u] = 1;
    for (int v : g[u]) if (!seen[v]) visit(v);
    order.push_back(u);
  };
  function<void(int)> assign = [&](int u) {
    comp[u] = k;
    for (int v : rg[u])
      if (comp[v] == -1) assign(v);
  };
  for (int u = 0; u < n; ++u)
    if (!seen[u]) visit(u);
  reverse(order.begin(),order.end());
  for (int u : order)
    if (comp[u] == -1) { assign(u); ++k; }
  return comp;
}
```

#colbreak(weak: true)
== Lowest common ancestor
Build `LCA tree(g,r)` on a nonempty connected undirected tree rooted at `r`. `tree.lca(u,v)` gives their deepest common ancestor. `up[i][v]` is the ancestor $2^i$ steps above `v` (the root stays put). $O(V log V)$ build time and space; $O(log V)$ per query.
```cpp
struct LCA {
  int lg;
  vector<int> depth;
  vector<vector<int>> up;
  LCA(const vector<vector<int>>& g, int r) {
    int n = g.size(); lg = 1;
    while ((1LL<<lg) <= n) ++lg;
    depth.assign(n,-1);
    up.assign(lg,vector<int>(n));
    queue<int> q; q.push(r); depth[r] = 0;
    up[0][r] = r;
    while (!q.empty()) {
      int u = q.front(); q.pop();
      for (int v : g[u]) if (depth[v] == -1) {
        depth[v] = depth[u]+1; up[0][v] = u;
        q.push(v);
      }
    }
    for (int i = 1; i < lg; ++i)
      for (int u = 0; u < n; ++u)
        up[i][u] = up[i-1][up[i-1][u]];
  }
  int lca(int u, int v) {
    if (depth[u] < depth[v]) swap(u,v);
    int d = depth[u]-depth[v];
    for (int i = 0; i < lg; ++i)
      if ((d>>i)&1) u = up[i][u];
    if (u == v) return u;
    for (int i = lg-1; i >= 0; --i)
      if (up[i][u] != up[i][v]) {
        u = up[i][u]; v = up[i][v];
      }
    return up[0][u];
  }
};
```
]
