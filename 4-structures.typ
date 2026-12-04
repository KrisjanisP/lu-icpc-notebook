#import "print-layout.typ": packet-guide, reference-page

#reference-page[
#packet-guide()
= Data structures <structures>

Choose by operation: a Fenwick tree handles point adds and sums; a lazy segment tree adds to an entire range. For static data, the sparse table answers minima and the merge sort tree counts values below a threshold.

== Policy-based data structures (PBDS)

GNU extension. `gp_hash_table` supports `table[key]`, `find` and `erase` in expected $O(1)$ time.
```cpp
#include <ext/pb_ds/assoc_container.hpp>
#include <ext/pb_ds/tree_policy.hpp>
using namespace __gnu_pbds;
gp_hash_table<int, int> table;
```

For patterned integer keys, mix each key with a seed chosen once per run to reduce collisions:
```cpp
struct Chash {
    size_t operator()(int x) const {
        static const uint64_t salt =
            chrono::steady_clock::now()
                .time_since_epoch().count();
        uint64_t z = uint64_t(x) + salt + 0x9e3779b97f4a7c15ULL;
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        return z ^ (z >> 31);
    }
};
gp_hash_table<int, int, Chash> salted;
```

Ordered set: `find_by_order(k)` gives an iterator to the
0-based kth element (or `end()`); `order_of_key(x)` counts
keys less than x. Operations are $O(log n)$; keys are unique.
```cpp
tree<int, null_type, less<int>, rb_tree_tag,
     tree_order_statistics_node_update> t;
```

#colbreak(weak: true)

== Fenwick tree

`FenwickTree f(n)` starts with zeros; `f.add(i,x)` adds `x` at `i`. This API is *inclusive*: `sum(r)` sums `[0,r]`; `sum(l,r)` sums `[l,r]`. For the half-open range `[l,r)` call `sum(l,r-1)`. The empty prefix `sum(-1)` is zero. $O(log n)$ per call, $O(n)$ space.
```cpp
struct FenwickTree {
    int n; vector<long long> bit;
    FenwickTree(int n) : n(n), bit(n) {}
    long long sum(int r) const {
        long long s = 0;
        for (; r>=0; r=(r&(r+1))-1) s += bit[r];
        return s;
    }
    long long sum(int l,int r) const {
        return sum(r)-sum(l-1);
    }
    void add(int i,long long x) {
        for (; i<n; i=i|(i+1)) bit[i] += x;
    }
};
```

== Sparse table

For a fixed nonempty `vector<int>`, build `SparseTable t(a)`. `t.query(l,r)` returns the minimum on nonempty `[l,r)`. Its two power-of-two blocks may overlap: taking a minimum twice is harmless, summing twice is not. $O(n log n)$ build and space, $O(1)$ per query.
```cpp
struct SparseTable {
    vector<vector<int>> st;
    SparseTable(const vector<int>& a) {
        int n = a.size(), k = 32-__builtin_clz(n);
        st.assign(k, vector<int>(n)); st[0] = a;
        for (int j=1; j<k; ++j)
            for (int i=0; i+(1<<j)<=n; ++i)
                st[j][i] = min(st[j-1][i],
                    st[j-1][i+(1<<(j-1))]);
    }
    int query(int l,int r) {
        int k = 31-__builtin_clz(r-l);
        return min(st[k][l], st[k][r-(1<<k)]);
    }
};
```

]
#reference-page[

== Treap

`Treap t;` starts an empty sequence. `t.insert(i,x)` inserts before index `i` (use the current size to append); `erase(i)` and `at(i)` require an existing index. Subtree sizes let `split(t,k,...)` put the first $k$ items on the left. Random priorities give expected $O(log n)$ per operation.
```cpp
struct Treap {
    struct Node {
        int val, cnt = 1;
        uint32_t pri;
        Node *l = nullptr, *r = nullptr;
        Node(int v, uint32_t p) : val(v), pri(p) {}
    };
    Node* root = nullptr;
    mt19937 rng{random_device{}()};
    Treap() = default;
    Treap(const Treap&) = delete;
    Treap& operator=(const Treap&) = delete;
    int size(Node* t) { return t ? t->cnt : 0; }
    void pull(Node* t) {
        t->cnt = 1 + size(t->l) + size(t->r);
    }
    void split(Node* t, int k, Node*& a, Node*& b) {
        if (!t) { a = b = nullptr; return; }
        if (size(t->l) >= k) {
            split(t->l, k, a, t->l); b = t;
        } else {
            split(t->r, k-size(t->l)-1, t->r, b);
            a = t;
        }
        pull(t);
    }
    Node* merge(Node* a, Node* b) {
        if (!a || !b) return a ? a : b;
        if (a->pri > b->pri) {
            a->r = merge(a->r, b);
            pull(a); return a;
        }
        b->l = merge(a, b->l); pull(b); return b;
    }
    void insert(int i, int x) {
        Node* mid = new Node(x, rng());
        Node *a, *b; split(root, i, a, b);
        root = merge(merge(a, mid), b);
    }
    void erase(int i) {
        Node *a, *b, *c;
        split(root, i, a, b); split(b, 1, b, c);
        delete b; root = merge(a, c);
    }
```
#colbreak(weak: true)
```cpp
    // Treap, continued
    int at(int i) {
        Node* t = root;
        while (true) {
            int k = size(t->l);
            if (i == k) return t->val;
            if (i < k) t = t->l;
            else { i -= k+1; t = t->r; }
        }
    }
    void clear(Node* t) {
        if (!t) return;
        clear(t->l); clear(t->r); delete t;
    }
    ~Treap() { clear(root); }
};
```

== Merge sort tree

`MergeSortTree t(a)` builds from a fixed `vector<ll>`. `t.count(l,r,k)` counts values *strictly less* than `k` in `[l,r)` by binary search. $O(n log n)$ build and space; $O(log^2 n)$ per query.
```cpp
struct MergeSortTree {
    int size = 1; vector<vector<long long>> t;
    MergeSortTree(const vector<long long>& a) {
        while (size < (int)a.size()) size *= 2;
        t.resize(2*size);
        for (int i=0; i<(int)a.size(); ++i)
            t[size+i].push_back(a[i]);
        for (int i=size-1; i>0; --i)
            merge(t[2*i].begin(), t[2*i].end(),
                  t[2*i+1].begin(), t[2*i+1].end(),
                  back_inserter(t[i]));
    }
    int count(int l,int r,long long k) {
        int ans = 0;
        for (l+=size,r+=size; l<r; l/=2,r/=2) {
            if (l&1) {
                ans += lower_bound(t[l].begin(),
                    t[l].end(), k)-t[l].begin();
                ++l;
            }
            if (r&1) {
                --r;
                ans += lower_bound(t[r].begin(),
                    t[r].end(), k)-t[r].begin();
            }
        }
        return ans;
    }
};
```

]
#reference-page[

== Lazy segment tree

`SumSegmentTree t(a)` builds from a nonempty `vector<ll>`. `t.add(l,r,x)` adds `x` over `[l,r)`; `t.sum(l,r)` returns the sum. Each node stores its sum and the addition owed to its children. Build $O(n)$; each operation $O(log n)$.
```cpp
struct SumSegmentTree {
    int n; vector<long long> s, lazy;
    SumSegmentTree(const vector<long long>& a)
        : n(a.size()), s(4*n), lazy(4*n) {
        build(1, 0, n, a);
    }
    void build(int v, int l, int r,
               const vector<long long>& a) {
        if (r-l == 1) { s[v] = a[l]; return; }
        int m = (l+r)/2;
        build(v*2,l,m,a); build(v*2+1,m,r,a);
        s[v] = s[v*2] + s[v*2+1];
    }
    void apply(int v, int len, long long x) {
        s[v] += x*len; lazy[v] += x;
    }
    void push(int v, int l, int r) {
        int m = (l+r)/2;
        apply(v*2,m-l,lazy[v]);
        apply(v*2+1,r-m,lazy[v]); lazy[v] = 0;
    }
    void add(int v,int l,int r,int a,int b,
             long long x) {
        if (b<=l || r<=a) return;
        if (a<=l && r<=b) {
            apply(v,r-l,x); return;
        }
        push(v,l,r); int m = (l+r)/2;
        add(v*2,l,m,a,b,x); add(v*2+1,m,r,a,b,x);
        s[v] = s[v*2] + s[v*2+1];
    }
    long long sum(int v,int l,int r,int a,int b) {
        if (b<=l || r<=a) return 0;
        if (a<=l && r<=b) return s[v];
        push(v,l,r); int m = (l+r)/2;
        return sum(v*2,l,m,a,b) +
               sum(v*2+1,m,r,a,b);
    }
    void add(int l,int r,long long x) {
        add(1,0,n,l,r,x);
    }
    long long sum(int l,int r) {
        return sum(1,0,n,l,r);
    }
};
```

#colbreak(weak: true)
== Persistent segment tree

`PersistentSegmentTree t(a)` stores a nonempty `vector<ll>` as version 0. `int v=t.set(0,i,x);` assigns `x` at `i` in a new version. `t.sum(v,l,r)` queries `[l,r)`; version 0 is unchanged. Updates copy one root-to-leaf path. Build $O(n)$; each call costs $O(log n)$, with $O(log n)$ new nodes per update.
```cpp
struct PersistentSegmentTree {
    struct Node { int l, r; long long sum; };
    int n; vector<Node> t; vector<int> roots;
    PersistentSegmentTree(
        const vector<long long>& a) : n(a.size()) {
        roots.push_back(build(0,n,a));
    }
    int node(int l,int r,long long s) {
        t.push_back({l,r,s});
        return (int)t.size()-1;
    }
    int build(int l,int r,
              const vector<long long>& a) {
        if (r-l==1) return node(-1,-1,a[l]);
        int m=(l+r)/2;
        int x=build(l,m,a), y=build(m,r,a);
        return node(x,y,t[x].sum+t[y].sum);
    }
    int update(int v,int l,int r,int i,
               long long x) {
        if (r-l==1) return node(-1,-1,x);
        int m=(l+r)/2, a=t[v].l, b=t[v].r;
        if (i<m) a=update(a,l,m,i,x);
        else b=update(b,m,r,i,x);
        return node(a,b,t[a].sum+t[b].sum);
    }
    long long query(int v,int l,int r,int a,int b) {
        if (b<=l || r<=a) return 0;
        if (a<=l && r<=b) return t[v].sum;
        int m=(l+r)/2;
        return query(t[v].l,l,m,a,b) +
               query(t[v].r,m,r,a,b);
    }
    int set(int ver,int i,long long x) {
        int root=update(roots[ver],0,n,i,x);
        roots.push_back(root);
        return roots.size()-1;
    }
    long long sum(int ver,int l,int r) {
        return query(roots[ver],0,n,l,r);
    }
};
```

]
#reference-page[

== Trie

After `Trie t; t.add("car");`, `t.contains("car")` is true and `t.contains("ca")` false. Nodes mark which prefixes are words. Use `a` to `z`; the empty word is allowed. $O(|s|)$ per call, 26 child slots per node.
```cpp
struct Trie {
    struct Node {
        int next[26]; bool out = false;
        Node() { fill(next, next+26, -1); }
    };
    vector<Node> t{1};
    void add(const string& s) {
        int v = 0;
        for (char c : s) {
            int x = c-'a';
            if (t[v].next[x] == -1) {
                t[v].next[x] = t.size();
                t.emplace_back();
            }
            v = t[v].next[x];
        }
        t[v].out = true;
    }
    bool contains(const string& s) {
        int v = 0;
        for (char c : s) {
            v = t[v].next[c-'a'];
            if (v == -1) return false;
        }
        return t[v].out;
    }
};
```

== Disjoint Set Union

`DSU d(n)` creates singleton sets. `d.unite(a,b)` merges sets; `d.f(a)==d.f(b)` tests connectivity; `d.size(a)` gives set size. Path compression and union by size take amortized $O(alpha(n))$ per call.
```cpp
struct DSU {
    vector<int> p; // roots store minus the set size
    DSU(int n) : p(n,-1) {}
    int f(int a) { return p[a]<0 ? a : p[a]=f(p[a]); }
    int size(int a) { return -p[f(a)]; }
    void unite(int a,int b) {
        a=f(a); b=f(b); if (a==b) return;
        if (p[a]>p[b]) swap(a,b);
        p[a]+=p[b]; p[b]=a;
    }
};
```

#colbreak(weak: true)
== Aho-Corasick <aho>

Call `ac.add(p)` for each nonempty lowercase pattern, then `ac.build()` once. Scan lowercase text starting at `v=0`: after `v=ac.step(v,c)`, `ac.count(v)` counts patterns ending *at this byte*, including duplicates. Sum these counts for all occurrences. Failure links include matches that are suffixes of longer matches. With $n$ trie nodes, building costs $O(26n)$; scanning is linear in text length.
```cpp
struct AhoCorasick {
    struct Node {
        int next[26], link = 0, out = 0;
        Node() { fill(next, next+26, -1); }
    };
    vector<Node> t{1};
    void add(const string& s) {
        int v = 0;
        for (char c : s) {
            int x = c-'a';
            if (t[v].next[x] == -1) {
                t[v].next[x] = t.size();
                t.emplace_back();
            }
            v = t[v].next[x];
        }
        ++t[v].out;
    }
    void build() {
        queue<int> q;
        for (int c=0; c<26; ++c) {
            int u = t[0].next[c];
            if (u == -1) t[0].next[c] = 0;
            else q.push(u);
        }
        while (!q.empty()) {
            int v = q.front(); q.pop();
            t[v].out += t[t[v].link].out;
            for (int c=0; c<26; ++c) {
                int u = t[v].next[c];
                int w = t[t[v].link].next[c];
                if (u == -1) t[v].next[c] = w;
                else { t[u].link = w; q.push(u); }
            }
        }
    }
    int step(int v,char c) {
        return t[v].next[c-'a'];
    }
    int count(int v) { return t[v].out; }
};
```
]
