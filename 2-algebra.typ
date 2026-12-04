#import "print-layout.typ": reference-page

#reference-page[
= Algebra

== Binary exponentiation

`m_pow(a,e,m)` returns $a^e mod m$ in `[0,m)` for $e >= 0$, $m>0$, even for negative bases. Square once per bit using `i128`: $O(log(e+1))$ time.

```cpp
ll m_pow(ll base, ll exp, ll mod) {
    base %= mod;
    if (base < 0) base += mod;
    ll result = 1 % mod;
    for (; exp > 0; exp >>= 1) {
        if (exp & 1) result = i128(result) * base % mod;
        base = i128(base) * base % mod;
    }
    return result;
}
```

== Extended Euclidean
#label("gcd_ext")

For $a,b>=0$, `gcd_ext(a,b,x,y)` returns $g=gcd(a,b)$ and writes `x,y` with $a x + b y = g$. Time $O(log(max(a,b)+1))$; intermediate values must fit `ll`.

```cpp
ll gcd_ext(ll a, ll b, ll& x, ll& y) {
    if (b == 0) { x = 1; y = 0; return a; }
    ll x1, y1;
    ll g = gcd_ext(b, a % b, x1, y1);
    x = y1;
    y = x1 - (a / b) * y1;
    return g;
}
```

== Linear sieve

`Sieve(n)` builds primes `pr` and least prime factors `lp` in $O(n)$ time and space ($n>=0$). To factor $2<=x<=n$, record `lp[x]` and divide by it until `x==1`.
```cpp
struct Sieve {
    vector<int> lp, pr;
    Sieve(int n) : lp(n + 1) {
        for (int i = 2; i <= n; ++i) {
            if (!lp[i]) {
                lp[i] = i;
                pr.push_back(i);
            }
            for (int p : pr) {
                if (p > lp[i] || p > n / i) break;
                lp[i * p] = p;
            }
        }
    }
};
```

#colbreak(weak: true)
== Modular inversion & division

For $m>1$, `mod_inv(b,m)` returns $b^(-1) mod m$ if $gcd(b,m)=1$, otherwise `-1`. `m_divide(a,b,m)` requires that inverse: $7/3 equiv 7 dot 7 equiv 9 (mod 10)$. Both normalize signed inputs, return successful results in `[0,m)`, and take $O(log m)$ time using `gcd_ext` from #ref(label("gcd_ext")).
```cpp
ll mod_inv(ll b, ll m) {
    b %= m;
    if (b < 0) b += m;
    ll x, y;
    if (gcd_ext(b, m, x, y) != 1) return -1;
    x %= m;
    if (x < 0) x += m;
    return x;
}
ll m_divide(ll a, ll b, ll m) {
    ll inv = mod_inv(b, m);
    assert(inv != -1);
    a %= m;
    if (a < 0) a += m;
    return (__int128)a * inv % m;
}
```

== Linear Diophantine equation

For $a x + b y = c$, returns whether a solution exists;
if so writes one solution and $g = gcd(|a|,|b|)$.
When $g > 0$, all solutions are
$(x_0 + k b/g, y_0 - k a/g)$, $k in ZZ$.
If $a = b = 0$, every pair works iff $c = 0$.
Time $O(log(max(|a|,|b|)+1))$; absolute values,
coefficients and products must fit `ll`.

```cpp
bool find_x0_y0(ll a, ll b, ll c,
                ll& x0, ll& y0, ll& g) {
    if (a == 0 && b == 0) {
        x0 = y0 = g = 0;
        return c == 0;
    }
    g = gcd_ext(abs(a), abs(b), x0, y0);
    if (c % g != 0) return false;
    x0 *= c / g;
    y0 *= c / g;
    if (a < 0) x0 = -x0;
    if (b < 0) y0 = -y0;
    return true;
}
```

]
#reference-page[
== Matrix multiplication

Multiply an $r times s$ matrix by an $s times t$ matrix to get an $r times t$ product. Use nonempty rectangular matrices; their entries and intermediate sums must fit `ll`. For `Matrix a={{1,1},{1,0}};`, `(a*a)[0][0]` is `2`. $O(r s t)$ time and $O(r t)$ output space.

```cpp
struct Matrix : vector<vector<ll>> {
    using vector::vector;
    Matrix operator*(const Matrix& b) const {
        const auto& a = *this;
        int r = size(), s = a[0].size();
        int t = b[0].size();
        assert((int)b.size() == s);
        Matrix c(r, vector<ll>(t));
        for (int i = 0; i < r; ++i)
            for (int k = 0; k < s; ++k)
                for (int j = 0; j < t; ++j)
                    c[i][j] += a[i][k] * b[k][j];
        return c;
    }
};
```

== Euler's totient function

`phi(n)` counts integers in `[1,n]` coprime to `n`,
for `n >= 1`, in $O(sqrt(n))$ time. `phi_1_to_n(n)`
returns a table for `n >= 0` in $O(n log log n)$ time
and $O(n)$ space; entry 0 is 0.

```cpp
int phi(int n) {
    int res = n;
    for (int p = 2; p <= n / p; ++p) {
        if (n % p == 0) {
            while (n % p == 0) n /= p;
            res -= res / p;
        }
    }
    if (n > 1) res -= res / n;
    return res;
}
vector<int> phi_1_to_n(int n) {
    vector<int> phi(n + 1);
    iota(phi.begin(), phi.end(), 0);
    for (int p = 2; p <= n; ++p)
        if (phi[p] == p)
            for (ll j = p; j <= n; j += p)
                phi[j] -= phi[j] / p;
    return phi;
}
```

#colbreak(weak: true)
== Gauss-Jordan elimination

Input: nonempty $n times (m+1)$ augmented matrix
$[A | b]$. Returns 0 (inconsistent), 1 (unique), or
2 (many solutions); writes one solution with free
variables set to zero. Time $O(n m min(n,m))$, space
$O(n m)$. Floating point: choose `EPS` for the scale;
near-singular systems may be unreliable.

```cpp
int gauss(vector<vector<double>> a,
          vector<double>& ans) {
    const double EPS = 1e-9;
    int n = a.size(), m = a[0].size() - 1;
    vector<int> where(m, -1);
    for (int col = 0, row = 0;
         col < m && row < n; ++col) {
        int sel = row;
        for (int i = row + 1; i < n; ++i)
            if (abs(a[i][col]) > abs(a[sel][col]))
                sel = i;
        if (abs(a[sel][col]) < EPS) continue;
        swap(a[sel], a[row]);
        where[col] = row;
        for (int i = 0; i < n; ++i) {
            if (i == row) continue;
            double c = a[i][col] / a[row][col];
            for (int j = col; j <= m; ++j)
                a[i][j] -= c * a[row][j];
        }
        ++row;
    }
    ans.assign(m, 0);
    for (int i = 0; i < m; ++i)
        if (where[i] != -1)
            ans[i] = a[where[i]][m] / a[where[i]][i];
    for (int i = 0; i < n; ++i) {
        double sum = 0;
        for (int j = 0; j < m; ++j)
            sum += ans[j] * a[i][j];
        if (abs(sum - a[i][m]) > EPS) return 0;
    }
    for (int i = 0; i < m; ++i)
        if (where[i] == -1) return 2;
    return 1;
}
```

*Gauss-Jordan return codes.* Two proportional rows leave a free variable; changing only the right-hand side can make the system inconsistent.
```cpp
vector<double> x;
assert(gauss({{1,1,2},{2,2,4}},x)==2);
assert(gauss({{1,1,2},{2,2,5}},x)==0);
assert(gauss({{1,1,3},{1,-1,1}},x)==1);
assert(abs(x[0]-2)<1e-8 && abs(x[1]-1)<1e-8);
```
]
#reference-page[
== Fast Fourier transform (FFT)

`fft(a,false)` transforms a nonempty power-of-two array in place; `fft(a,true)` takes the inverse and divides by its length $N$. For polynomial multiplication, pad both inputs to the first power of two at least $|a|+|b|-1$. Time $O(N log N)$, space $O(N)$ including the work arrays.

```cpp
using cd = complex<ld>;
void fft(vector<cd>& a, bool inverse) {
    int n = a.size();
    for (int i = 1, j = 0; i < n; ++i) {
        int bit = n >> 1;
        while (j & bit) { j ^= bit; bit >>= 1; }
        j ^= bit;
        if (i < j) swap(a[i], a[j]);
    }
    const ld PI = acosl(-1.0L);
    for (int len = 2; len <= n; len *= 2) {
        ld angle = 2 * PI / len;
        if (inverse) angle = -angle;
        cd root(cosl(angle), sinl(angle));
        for (int i = 0; i < n; i += len) {
            cd w(1, 0);
            for (int j = 0; j < len / 2; ++j) {
                cd u = a[i + j];
                cd v = a[i + j + len / 2] * w;
                a[i + j] = u + v;
                a[i + j + len / 2] = u - v;
                w *= root;
            }
        }
    }
    if (inverse)
        for (cd& x : a) x /= n;
}
```

*Quick checks: sign, modulus and polynomial order.* Put these in `main` after copying the listings. A composite modulus can rule out an inverse. FFT coefficients start with the constant term; this product checks negative coefficients and the output length.
```cpp
assert(m_pow(-2,3,7)==6 && m_pow(9,0,1)==0);
assert(mod_inv(6,9)==-1 && mod_inv(-3,10)==3);
assert(m_divide(7,3,10)==9);
Binom c(5,7);
assert(c.choose(5,2)==3 && c.choose(2,3)==0);
assert((multiply({-1,2},{3,-1}) == vector<ll>{-3,7,-2}));
```

#colbreak(weak: true)
*Polynomial product.* List coefficients in increasing degree: $(2+3x)(1-x)$ gives `multiply({2,3},{1,-1}) == {2,1,-3}`. Empty input gives `{}`. Large coefficients or lengths can cause rounding error; results must fit `ll`.
```cpp
vector<ll> multiply(const vector<ll>& a,
                    const vector<ll>& b) {
    if (a.empty() || b.empty()) return {};
    int need = a.size() + b.size() - 1;
    int n = 1;
    while (n < need) n *= 2;
    vector<cd> fa(n), fb(n);
    for (int i = 0; i < (int)a.size(); ++i)
        fa[i] = a[i];
    for (int i = 0; i < (int)b.size(); ++i)
        fb[i] = b[i];
    fft(fa, false); fft(fb, false);
    for (int i = 0; i < n; ++i) fa[i] *= fb[i];
    fft(fa, true);
    vector<ll> result(need);
    for (int i = 0; i < need; ++i)
        result[i] = llroundl(fa[i].real());
    return result;
}
```

== Fast binomial coefficient <binomial>

`Binom(n, p)` precomputes factorials and inverse
factorials in $O(n + log p)$ time and $O(n)$ space.
Requires prime `p > n >= 0`. `choose(a,b)` returns
$binom(a,b) mod p$ in $O(1)$ for `0 <= a <= n`;
returns 0 if `b` is outside `[0,a]`. Uses `m_pow`.

```cpp
struct Binom {
    ll mod;
    vector<ll> fact, inv_fact;
    Binom(int n, ll p) : mod(p), fact(n + 1),
                         inv_fact(n + 1) {
        assert(p > n && p > 1);
        fact[0] = 1;
        for (int i = 1; i <= n; ++i)
            fact[i] = (__int128)fact[i - 1] * i % p;
        inv_fact[n] = m_pow(fact[n], p - 2, p);
        for (int i = n; i > 0; --i)
            inv_fact[i - 1] =
                (__int128)inv_fact[i] * i % p;
    }
    ll choose(int n, int r) const {
        assert(n >= 0 && n < (int)fact.size());
        if (r < 0 || r > n) return 0;
        ll x = (__int128)fact[n] * inv_fact[r] % mod;
        return (__int128)x * inv_fact[n - r] % mod;
    }
};
```
]
