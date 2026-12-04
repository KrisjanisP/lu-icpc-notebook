#import "print-layout.typ": reference-page

#reference-page[
= C++ programming language

The listings assume GNU C++17. Copy the following setup once, then the entry you need. A range written `[l,r)` includes `l` and excludes `r`.

== Common setup and abbreviations <common-setup>
```cpp
#include <bits/stdc++.h>
using namespace std;
using ll = long long;
using ld = long double;
using i128 = __int128_t;

#define all(x) (x).begin(), (x).end()
#define fi first
#define se second
#define pb push_back
using vi = vector<ll>;
using vvi = vector<vi>;
using pii = pair<ll,ll>;
using vpii = vector<pii>;
```

== Fast I/O
Call these before the first read or write in `main`. Use `'\n'` for bulk output and `flush` when an interactive judge must see a query immediately. Keep to C++ streams once sync is off.
```cpp
ios::sync_with_stdio(false);
cin.tie(nullptr);
```

== GCC optimization pragmas
Put pragmas before the functions they affect. `O3` preserves ordinary floating-point semantics; `Ofast` permits fast-math transformations. Use a target pragma only if the judge CPU supports those instructions.
```cpp
#pragma GCC optimize("O3,unroll-loops")
// Optional on a compatible CPU:
// #pragma GCC target("avx2,bmi,bmi2,popcnt")
```

#colbreak(weak: true)
== Printing structs
Define `operator<<` alongside a type to print it with `cout` or `cerr`. Return the stream so calls can be chained. For a pair of integers:
```cpp
ostream& operator<<(ostream& os, pair<int,int> p) {
    return os << '(' << p.first << ", "
              << p.second << ')';
}
```

== Lambda for sorting
For fractions `(p,q)` with positive denominators, compare cross-products to avoid rounding. For `int` inputs, promote before multiplying. Equal fractions compare false in both directions, as `sort` requires.
```cpp
vector<pair<int,int>> frac = {{1,2},{3,4},{1,3}};
sort(all(frac), [](auto a, auto b) {
    return 1LL*a.first*b.second
         < 1LL*b.first*a.second;
});
```

== Random permutations
`shuffle` with a seeded engine permutes a range in $O(n)$. This produces `0` through `n-1` in random order; use a fixed seed to reproduce a failing test. For a random integer in `[a,b]`, use `uniform_int_distribution<int>(a,b)(rng)`.
```cpp
mt19937 rng(chrono::steady_clock::now()
                .time_since_epoch().count());
vector<int> perm(n);
iota(all(perm), 0);
shuffle(all(perm), rng);
```
]
