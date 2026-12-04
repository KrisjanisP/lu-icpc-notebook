== Stress-test a range structure <stress-test>

If a sample passes but you suspect the lazy tree, run it against a plain vector. Give both the *same* updates and compare every half-open sum, even the empty ones. Small arrays make exhaustive queries cheap. Copy the common setup and `SumSegmentTree`, then both blocks on this page into `stress.cpp`.

*Check one sequence.* The vector never uses tree logic: update each element directly and extend a running sum one element at a time.
```cpp
struct Update { int l, r, delta; };

bool check_case(unsigned seed, int tc, vector<ll> a,
                const vector<Update>& ops) {
    const auto initial = a;
    int n = a.size();
    SumSegmentTree tree(a);
    for (int k = 0; k < (int)ops.size(); ++k) {
        auto [l,r,d] = ops[k];
        tree.add(l,r,d);
        for (int i=l; i<r; ++i) a[i] += d;
        for (int i=0; i<=n; ++i) {
            ll want = 0;
            for (int j=i; j<=n; ++j) {
                if (j>i) want += a[j-1];
                ll got = tree.sum(i,j);
                if (got==want) continue;
                cerr << "seed " << seed << " case " << tc
                     << "\ninitial:";
                for (ll x : initial) cerr << ' ' << x;
                cerr << '\n';
                for (int t=0; t<=k; ++t) {
                    auto [left,right,x] = ops[t];
                    cerr << "add " << left << ' ' << right
                         << ' ' << x << '\n';
                }
                cerr << "sum " << i << ' ' << j << ": got "
                     << got << ", want " << want << '\n';
                return false;
            }
        }
    }
    return true;
}
```

#colbreak(weak: true)
*Generate small, repeatable inputs.* Cycle through full, empty, singleton and random ranges. Use both signs for updates. A specific seed always generates the same sequence here.
```cpp
int main(int argc, char** argv) {
    unsigned seed = argc>1 ? stoul(argv[1]) : 17;
    mt19937 rng(seed);
    auto pick = [&](int n) { return int(rng()%n); };

    for (int tc=0; tc<200; ++tc) {
        int n = 1+pick(8);
        vector<ll> a(n);
        for (ll& x : a) x = pick(11)-5;
        vector<Update> ops;
        for (int k=0; k<24; ++k) {
            int l=pick(n+1), r=pick(n+1);
            if (l>r) swap(l,r);
            switch (k%4) {
                case 0: l=0; r=n; break;
                case 1: r=l; break;
                case 2: l=pick(n); r=l+1; break;
            }
            ops.push_back({l,r,pick(9)-4});
        }
        if (!check_case(seed,tc,a,ops)) return 1;
    }
    cout << "OK\n";
}
```

*Run and replay.* With the notebook tree, this prints `OK`. If a copy fails, the output includes the starting array, every update up to the mismatch, and the first bad query.
```sh
g++ -std=gnu++17 -O2 stress.cpp -o stress
./stress 17
```

*Shrink the counterexample.* Keep the failing query. Remove an update and replay; keep it removed if the mismatch remains. Try smaller values next. For example, on `{0,0,0}`, `add(0,3,2)` followed by `sum(1,2)` must give `2`. A correct total of `6` alongside a wrong singleton points to lazy propagation.

*What a failure looks like.* If `push` updates only the left child, seed `17` finds this mismatch on the very first update:
```
seed 17 case 0
initial: 4 5 -4 4 5 3 3 -4
add 0 8 -3
sum 0 3: got -1, want -4
```
The first three values originally sum to `5`; subtracting `3` from each leaves `-4`. You can check the expected answer without trusting either implementation.
