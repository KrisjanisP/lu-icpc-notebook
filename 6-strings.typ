#import "print-layout.typ": reference-page

#reference-page[
= String processing <strings>

`s` is the text (length $n$), `p` the pattern (length $m$). Indices count bytes from zero.

For one exact pattern use KMP; for many lowercase patterns use Aho-Corasick (@aho). For repeated substrings in one text use the suffix array and LCP.

== Knuth-Morris-Pratt (KMP)
`prefix(p)[i]` is the length of the longest proper prefix of `p[0..i]` that is also a suffix. On a mismatch, jump to the next shorter such prefix instead of rereading text.
```cpp
vector<int> prefix(const string& p) {
    vector<int> pi(p.size());
    for (int i = 1; i < (int)p.size(); ++i) {
        int j = pi[i-1];
        while (j && p[i] != p[j]) j = pi[j-1];
        if (p[i] == p[j]) ++j;
        pi[i] = j;
    }
    return pi;
}
```
`kmp(s,p)` returns every start, including overlaps: `kmp("ababa","aba")` gives `{0,2}`. The empty pattern matches all $n+1$ boundaries. $O(n+m)$ time and $O(m)$ extra space besides the output.
```cpp
vector<int> kmp(const string& s, const string& p) {
    int n = s.size(), m = p.size();
    vector<int> hit;
    if (!m) {
        for (int i = 0; i <= n; ++i) hit.push_back(i);
        return hit;
    }
    auto pi = prefix(p);
    for (int i = 0, j = 0; i < n; ++i) {
        while (j && s[i] != p[j]) j = pi[j-1];
        if (s[i] == p[j]) ++j;
        if (j == m) {
            hit.push_back(i-m+1);
            j = pi[j-1];
        }
    }
    return hit;
}
```

#colbreak(weak: true)
== Rabin-Karp pattern matching
`rabin(s,p)` returns the same starts as KMP. For text bytes $a_i$, base $B$ and modulus $M$, slide the window by appending one byte and removing the oldest:
$ H_i &= (sum_(j=0)^(m-1) a_(i+j) B^(m-1-j)) mod M, \
  H_(i+1) &= (B H_i + a_(i+m) - a_i B^m) mod M. $
`compare` verifies each hash hit, so collisions cannot add false matches. Rolling costs $O(n+m)$; verifying $k$ hits adds $O(k m)$. KMP guarantees linear time.
```cpp
vector<int> rabin(const string& s, const string& p) {
    int n = s.size(), m = p.size();
    if (m > n) return {};
    const ll B = 257, M = 1'000'000'007;
    auto byte = [](char c) { return (unsigned char)c; };
    ll power = 1, pat = 0, win = 0;
    for (int j = 0; j < m; ++j) {
        power = power*B % M;
        pat = (pat*B + byte(p[j])) % M;
        win = (win*B + byte(s[j])) % M;
    }
    vector<int> hit;
    for (int i = 0; ; ++i) {
        if (win == pat && s.compare(i,m,p) == 0)
            hit.push_back(i);
        if (i == n-m) break;
        ll drop = byte(s[i])*power % M;
        win = (win*B + byte(s[i+m]) + M - drop) % M;
    }
    return hit;
}
```

== Z-function
`z[i]` is the prefix length matched at `i`; `z[0]=0`. For `aaaaa`: `{0,4,3,2,1}`. In `p + sep + s`, `z[m+1+i]==m` marks a match at `i` (`p` nonempty, `sep` absent from both). Linear time.
```cpp
vector<int> zfunction(const string& s) {
    int n = s.size();
    vector<int> z(n);
    for (int i = 1, l = 0, r = 0; i < n; ++i) {
        if (i < r) z[i] = min(r-i, z[i-l]);
        while (i+z[i] < n && s[z[i]] == s[i+z[i]])
            ++z[i];
        if (i+z[i] > r) { l = i; r = i+z[i]; }
    }
    return z;
}
```

]
#reference-page[
== Suffix array
`suffix_array(s)` lists the starting indices of all nonempty suffixes in lexicographic order. For `banana`: `{5,3,1,0,4,2}`. The code appends a rank smaller than any byte, so no caller-supplied sentinel is needed.

At width $w$, shift the sorted starts back by $w$: their second halves are now sorted. A stable counting sort by first-half rank orders the pairs. Doubling $w$ gives $O(n log n)$ time, $O(n)$ space.
```cpp
vector<int> suffix_array(const string& s) {
    int n = s.size()+1, classes = 257;
    vector<int> order(n), rank(n), tmp(n), next(n);
    for (int i = 0; i < n-1; ++i)
        rank[i] = 1 + (unsigned char)s[i];
    iota(order.begin(), order.end(), 0);
    auto sort_rank = [&] {
        vector<int> endpos(classes);
        for (int i : order) ++endpos[rank[i]];
        partial_sum(all(endpos), endpos.begin());
        for (int k = n-1; k >= 0; --k) {
            int i = order[k];
            tmp[--endpos[rank[i]]] = i;
        }
        order.swap(tmp);
    };
    sort_rank();
    for (int w = 1; w < n; w *= 2) {
        for (int& i : order) {
            i -= w;
            if (i < 0) i += n;
        }
        sort_rank();
        auto key = [&](int i) {
            return pair{rank[i], rank[(i+w)%n]};
        };
        classes = 1;
        next[order[0]] = 0;
        for (int k = 1; k < n; ++k) {
            if (key(order[k-1]) != key(order[k]))
                ++classes;
            next[order[k]] = classes-1;
        }
        rank.swap(next);
        if (classes == n) break;
    }
    return {order.begin()+1, order.end()};
}
```

#colbreak(weak: true)
== Longest common prefix (LCP) with SA
Pass `sa = suffix_array(s)`. Entry `lcp(s,sa)[r]` compares the suffix at `sa[r]` with its *next* neighbor `sa[r+1]`. For `banana` the result is `{1,3,0,0,2}`. Its maximum is the longest repeated substring length (zero for fewer than two suffixes). Kasai's scan reuses all but the first byte of the previous match: $O(n)$ time and space.
```cpp
vector<int> lcp(const string& s,
                const vector<int>& sa) {
    int n = s.size();
    if (n < 2) return {};
    vector<int> rank(n), ans(n-1);
    for (int r = 0; r < n; ++r) rank[sa[r]] = r;
    for (int i = 0, k = 0; i < n; ++i) {
        int r = rank[i];
        if (r == n-1) { k = 0; continue; }
        int j = sa[r+1];
        while (i+k < n && j+k < n &&
               s[i+k] == s[j+k]) ++k;
        ans[r] = k;
        if (k) --k;
    }
    return ans;
}
```

== Manacher's longest palindromic substring
`manacher(s)` returns the maximum palindrome *length* (zero for empty input). The transformed array puts byte `s[j]` at `a[2*j+2]`, with separators on both sides. At transformed center `i`, radius `r[i]` is the palindrome length in the original text; its start is `(i-r[i])/2` using integer division. $O(n)$ time and space.
```cpp
int manacher(const string& s) {
    vector<int> a{-3,-1}; // sentinels outside 0..255
    for (unsigned char c : s) {
        a.push_back(c); a.push_back(-1);
    }
    a.push_back(-2);
    vector<int> r(a.size());
    int center = 0, right = 0, best = 0;
    for (int i = 1; i+1 < (int)a.size(); ++i) {
        if (i < right)
            r[i] = min(right-i, r[2*center-i]);
        while (a[i-r[i]-1] == a[i+r[i]+1]) ++r[i];
        if (i+r[i] > right) {
            center = i; right = i+r[i];
        }
        best = max(best, r[i]);
    }
    return best;
}
```
]
