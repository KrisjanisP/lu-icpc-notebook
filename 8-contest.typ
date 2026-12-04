#import "print-layout.typ": reference-page

#reference-page[
= Contest techniques and checks

== Quick checks for copied code <quick-checks>
Paste the block you need inside `main`, after copying the named listings from the notebook. Run with assertions enabled. Each block starts from scratch.

*Range endpoints: Fenwick vs. lazy segment tree.* Use the same three values in both. The call `sum(1,1)` asks for one element in one tree and an empty range in the other.
```cpp
vector<ll> a{4,7,9};
FenwickTree f(3);
for (int i=0; i<3; ++i) f.add(i,a[i]);
SumSegmentTree s(a);
assert(f.sum(1,1)==7 && s.sum(1,1)==0);
assert(f.sum(0,2)==20 && s.sum(0,3)==20);
s.add(0,3,2); s.add(1,2,-5); // now {6,4,11}
assert(s.sum(0,3)==21 && s.sum(1,2)==4);
```

*Persistence: branch from the same root twice.* If either update changes version zero, the last check fails.
```cpp
PersistentSegmentTree p({4,7,9});
int v = p.set(0,1,-2);  // {4,-2,9}
int w = p.set(0,2, 1);  // {4, 7,1}
assert(p.sum(v,0,3)==11 && p.sum(w,0,3)==12);
assert(p.sum(0,0,3)==20);
```

*Static ranges: ties matter.* The merge sort tree counts values *strictly* below the threshold.
```cpp
SparseTable rmq({4,4,-2,7});
MergeSortTree m({4,4,-2,7});
assert(rmq.query(1,3)==-2 && rmq.query(0,1)==4);
assert(m.count(0,4,4)==1 && m.count(0,4,5)==3);
```

*Multiple string patterns: suffixes and duplicates.* On the first `a` two copies of `"a"` end; on the next `a`, `"aa"` ends as well.
```cpp
AhoCorasick ac;
ac.add("a"); ac.add("aa"); ac.add("a"); ac.build();
int v = ac.step(0,'a');
assert(ac.count(v)==2);
assert(ac.count(ac.step(v,'a'))==3);
assert(ac.count(ac.step(v,'b'))==0);
```

#colbreak(weak: true)
*Parallel edges and isolated cycles.* In the first graph, removing either copy of `0-1` leaves the other. In the second, even degrees alone do not guarantee an Euler tour.
```cpp
Cuts c(3);
c.add(0,1); c.add(0,1); c.add(1,2); c.run();
assert((c.art == vector<int>{0,1,0}));
assert((c.bridges == vector<int>{2}));
assert(euler(4,{{0,0},{2,2}}).empty());
assert((euler(3,{}) == vector<int>{0}));
```

*String matches: overlap and empty patterns.* Restarting from scratch after each hit can miss position `1`. An empty pattern matches *after* the final byte, too.
```cpp
vector<int> hits{0,1,2};
assert(kmp("aaaa","aa")==hits);
assert(rabin("aaaa","aa")==hits);
assert(kmp("ab","")==hits && rabin("ab","")==hits);
assert(rabin("ab","abc").empty());
assert(manacher("abba")==4);
```

*Geometry: touching, disjoint, collinear.* Closed segments can meet at a single point. A hull can drop a repeated point while keeping distinct boundary points.
```cpp
assert(intersects({0,0},{2,0},{1,0},{1,0}));
assert(!intersects({0,0},{1,0},{2,0},{3,0}));
vector<P> a{{0,0},{1,0},{2,0},{1,0}};
assert((hull(a) == vector<P>{{0,0},{2,0}}));
assert((hull(a,true) == vector<P>{{0,0},{1,0},{2,0}}));
```

*Strong components: which direction do the IDs run?* Use two directed cycles with just one edge from the first to the second. Test the order relationship, so the check also works for a different valid numbering.
```cpp
auto id = scc({{1},{0,2},{3},{2}});
assert(id[0]==id[1] && id[2]==id[3]);
assert(id[1]<id[2]);
```

More checks sit beside the listings: modular arithmetic and FFT in Part I (@binomial); shortest paths (@all-pairs) and DP (@lis-checks, @sos-checks) in Part II.
]

#reference-page[#include "contest-techniques.typ"]

#reference-page[#include "contest-stress.typ"]

#reference-page[
== Troubleshooting and technique clues <troubleshoot>

*Wrong answer: what is the smallest input that separates two interpretations?*

- If one endpoint is missing, test one element. For index `1` in `{4,7,9}`, the Fenwick sum is `sum(1,1)=7`; the segment-tree sum is `sum(1,2)=7`.
- If only later test cases fail, run `A, B, A` in one input. The first and last answers must agree when cases are independent. Check the graph, counters and per-case answer for leftover state.
- If samples pass, try equal keys, negative values if allowed, and a valid “no answer” case. For weights, `50000 * 50000` already exceeds signed 32-bit range; use `1LL*a*b` *before* multiplying.
- If several answers are valid, check the contract. For a topological order, every vertex must occur once and every edge must go forward. For an Euler trail, consume edge *instances*, including duplicates.

*Crash or inconsistent output.* Try the smallest legal input, then a long chain for a recursive DFS. In a local debug build, the first diagnostic is usually more useful than the last:
```sh
g++ -std=gnu++17 -O1 -g -D_GLIBCXX_ASSERTIONS \
    -fsanitize=address,undefined sol.cpp -o check
./check < failing.in
```

*Time or memory limit.* Count work on a worst-shaped case: a star can make “all pairs of neighbors” quadratic. Check for a vector passed by value inside a loop or DFS. Count bytes before tuning: `10000 × 10000` entries of `ll` alone need about 763 MiB. Time the release build on a large case you can regenerate.

*Before resubmitting.* Rerun the smallest case that failed and one ordinary case. If the task expects a witness, validate it independently: for bipartite matching, check every chosen pair is an edge, no vertex is used twice, and the reported size counts pairs. Submit the release program, with the local test driver removed.

#colbreak(weak: true)
*Stuck before coding? Match the clue to a testable idea.*

*Minimize the largest load.* Fix a capacity $C$ and ask if it works. For nonnegative jobs split into at most $k$ contiguous batches, greedily fill each batch before opening the next. More capacity cannot hurt, so binary-search the first feasible $C$. For `{4,2,3}` and $k=2$, capacity 4 fails; 5 works: `{4}` and `{2,3}`.

*Only edge deletions and connectivity queries.* Process events backward from the final graph. Undoing a deletion is an insertion that DSU can handle. On the path `0-1-2`, removing `1-2` disconnects `0` from `2`; in reverse, the query is answered *before* you restore that edge.

*About 40 items, exact subset sum.* Split into two halves. Enumerate the sums of each half, including zero, and look for `target-left` in the sorted right half. Each list has about $2^20$ entries instead of $2^40$; negative values are fine.

*Many queries with a weight threshold.* If answers can be returned later, sort queries and edges by weight. To test connectivity using edges of weight *at most* $w$, union all edges tied at $w$ *before* answering. Two edges of weight 5 on `0-1-2` connect `0` to `2` at threshold 5, but not at 4.

*A moving window seems natural.* Ask whether discarding its left end can ever remove a later answer. With nonnegative values, a sum over the limit cannot improve by extending right. With `{3,-2}` and limit 1, dropping `3` immediately loses the valid length-two window. Try prefix sums instead.
]
