#import "print-layout.typ": reference-page, part-two-index

#reference-page[
= Dynamic programming <dp>

Both hulls below maximize a line at a given coordinate. Choose the deque if slopes and queries arrive in order; otherwise use the online container.

== Convex hull trick: monotone
For a recurrence $d_i = max_(j<i)(m_j x_i + b_j)$, insert one line per finished state and query at the next $x_i$. Use `MonotoneHull` when inserted slopes *and* query coordinates are nondecreasing. You may interleave `add(m,b)` and `query(x)`; query only after the first insert.

The deque stores lines that can still win. Once the second line beats the first at $x$, it also wins for all larger $x$. Each line enters and leaves at most once: amortized $O(1)$ per operation. The cross-products below must fit `i128` (e.g. $|m|,|b| <= 10^18$).
```cpp
struct MonotoneHull {
    struct Line {
        ll m, b;
        i128 at(ll x) const { return i128(m)*x+b; }
    };
    deque<Line> q;
    bool redundant(Line a, Line b, Line c) {
        return (i128(a.b)-b.b)*(i128(c.m)-b.m)
            >= (i128(b.b)-c.b)*(i128(b.m)-a.m);
    }
    void add(ll m, ll b) {
        Line line{m,b};
        if (!q.empty() && q.back().m == m) {
            if (q.back().b >= b) return;
            q.pop_back();
        }
        while (q.size() >= 2 &&
               redundant(q[q.size()-2], q.back(), line))
            q.pop_back();
        q.push_back(line);
    }
    i128 query(ll x) {
        assert(!q.empty());
        while (q.size() >= 2 && q[0].at(x) <= q[1].at(x))
            q.pop_front();
        return q.front().at(x);
    }
};
```
*Example:* For $d_i = C + min_(j<i)(d_j + (x_i-x_j)^2)$ with sorted $x$ and $d_0=0$, insert slope $2x_j$ and intercept $-d_j-x_j^2$. Then $d_i=C+x_i^2 - "query"(x_i)$. Query before inserting state $i$; the stored coefficients must fit `ll`.

#colbreak(weak: true)
== Online convex hull trick
`LineContainer h; h.add(m,b); h.query(x)` gives the maximum $m x+b$ at integer $x$. Slopes and queries may arrive in *any* order. The multiset orders lines by slope and records the last integer $x$ at which each line wins, so a query is a binary search. Insert amortized $O(log n)$; query $O(log n)$. For minima, negate both coefficients and the answer if the negations fit.

Adapted from #link("https://github.com/kth-competitive-programming/kactl/blob/main/content/data-structures/LineContainer.h")[KACTL's LineContainer].
```cpp
struct Line {
    ll k, m;
    mutable i128 p;
    bool operator<(const Line& o) const {
        return k < o.k;
    }
    bool operator<(ll x) const { return p < x; }
};
struct LineContainer : multiset<Line, less<>> {
    static constexpr i128 inf = i128(1) << 120;
    static i128 floor_div(i128 a, i128 b) {
        return a/b - ((a<0) != (b<0) && a%b != 0);
    }
    bool isect(iterator x, iterator y) {
        if (y == end()) { x->p = inf; return false; }
        if (x->k == y->k)
            x->p = x->m > y->m ? inf : -inf;
        else
            x->p = floor_div(i128(y->m)-x->m,
                             i128(x->k)-y->k);
        return x->p >= y->p;
    }
    void add(ll k, ll m) {
        auto z = insert({k,m,0}), y = z++, x = y;
        while (isect(y,z)) z = erase(z);
        if (x != begin() && isect(--x,y))
            isect(x, erase(y));
        while ((y=x) != begin() && (--x)->p >= y->p)
            isect(x, erase(y));
    }
    i128 query(ll x) const {
        assert(!empty());
        auto l = lower_bound(x);
        return i128(l->k)*x+l->m;
    }
};
```

]
#reference-page[
== Longest increasing subsequence (LIS) <lis-checks>
`lis(a)` returns the *length* of a strictly increasing subsequence; its elements need not be consecutive. `tail[j]` is the smallest last value seen for a subsequence of length `j+1`. The final `tail` need not itself be a subsequence. Use `upper_bound` for a nondecreasing LIS. $O(n log n)$ time, $O(n)$ space.
```cpp
int lis(const vector<int>& a) {
    vector<int> tail;
    for (int x : a) {
        auto it = lower_bound(all(tail), x);
        if (it == tail.end()) tail.push_back(x);
        else *it = x;
    }
    return tail.size();
}
```
For `{3,1,2,2}` the strict length is 2 (`1,2`); with `upper_bound` the length is 3 (`1,2,2`).

*Quick checks: equality and direction.* An equal value replaces an existing tail; it does not extend a strict subsequence. A decreasing sequence still has single-element solutions.
```cpp
assert(lis({})==0);
assert(lis({2,2,2})==1 && lis({3,2,1})==1);
assert(lis({3,1,2,2})==2);
```

*For the two hulls on the preceding page:* insert $y=x$, $y=x+2$ and $y=3x$. The parallel line with smaller intercept must never win. Both hulls should return `0,2,6` at `x=-2,0,2`; only `LineContainer` also permits querying them in reverse.
```cpp
MonotoneHull m; LineContainer h;
for (auto [k,b] : vector<pii>{{1,0},{1,2},{3,0}}) {
    m.add(k,b); h.add(k,b);
}
assert(m.query(-2)==0);
assert(m.query(0)==2 && m.query(2)==6);
assert(h.query(2)==6 && h.query(0)==2 && h.query(-2)==0);
```

#colbreak(weak: true)
== SOS DP (sum over subsets) <sos-checks>
Pass one weight per mask of $b$ bits, an array of length $2^b$. The result at mask $S$ is $sum_(T subset.eq S) a[T]$, including the empty mask and $S$ itself. For `S=0b101`, sum indices `0,1,4,5`. One pass per bit adds the contribution from masks missing that bit: $O(b 2^b)$ time.
```cpp
vector<ll> subset_sums(vector<ll> f) {
    int n = f.size();
    for (int bit = 1; bit < n; bit *= 2)
        for (int s = 0; s < n; ++s)
            if (s & bit) f[s] += f[s^bit];
    return f;
}
```

*Quick check: mask zero is a subset of every mask.* Start with a distinct power of two at each of the four masks. Every returned sum shows exactly which masks contributed.
```cpp
assert((subset_sums({1,2,4,8}) == vector<ll>{1,3,5,15}));
assert((subset_sums({7}) == vector<ll>{7})); // zero bits
```

For mask `0b10`, only `0b00` and `0b10` contribute: $1+4=5$. For `0b11`, all four contribute: $1+2+4+8=15$. If `0b10` gives `7`, an ordinary prefix sum has counted mask `0b01` as well.

#part-two-index()
]
