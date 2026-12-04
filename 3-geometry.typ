#import "print-layout.typ": reference-page

#reference-page[
= Geometry <geometry>

With $x$ right and $y$ up, a positive turn is counterclockwise (CCW). Triangle sides $a,b,c$ are opposite angles $alpha,beta,gamma$.

== Dot product

#grid(
  columns: (22%, 1fr), gutter: 0.8em, align: horizon,
  image("assets/dot.png", width: 100%, alt: "Two vectors making angle theta."),
  [$a dot b = a_x b_x + a_y b_y$ \
   $a dot b = |a| |b| cos(theta)$],
)
The signed scalar projection of $a$ onto nonzero $b$ is $(a dot b) / |b|$. For the angle between two nonzero vectors, take `acos` of their normalized dot product, clamped to `[-1,1]` to allow for rounding.

== Cross product

$ a times b = |a| |b| sin(theta) = a_x b_y - a_y b_x $

The cross product is positive when $b$ is CCW from $a$ (angle in $(0, pi)$).

== Line-point distance

For line $a x+b y+c=0$ with nonzero normal $(a,b)$ and point $P=(x_0,y_0)$, set $d=a x_0+b y_0+c$ and $q=a^2+b^2$. The distance is $|d| / sqrt(q)$. The closest point on the *infinite line* is $P - (d/q)(a,b)$.

== Segment to line linear equation

For distinct endpoints, the infinite line through $P,Q$ is:
$ (P_y-Q_y)x + (Q_x-P_x)y + (P_x Q_y-P_y Q_x) = 0. $

== Shoelace formula

List the vertices of a simple polygon in boundary order; wrap $p_n$ back to $p_0$. In $O(n)$ time compute
$ D = sum_(i=0)^(n-1) (x_i y_(i+1) - x_(i+1) y_i). $
Then $D$ is twice the signed area and the ordinary area is $|D|/2$. Accumulate in a wide integer for integer coordinates.

#colbreak(weak: true)
== Line-line intersection

Use the form $a_i x+b_i y+c_i=0$ for both lines. With nonzero normals, $D=a_1 b_2-a_2 b_1$ vanishes iff the lines are parallel or coincident. Otherwise their intersection is
$ x = (b_1 c_2-b_2 c_1)/D, quad y = (a_2 c_1-a_1 c_2)/D. $

== Heron's formula

From three valid sides, set $s=(a+b+c)/2$. The triangle's area is $A=sqrt(s (s-a) (s-b) (s-c))$. For a nearly flat triangle, first sort $a >= b >= c$ and preserve the parentheses:
$ u &= (a+(b+c))(c-(a-b)), \
  v &= (c+(a-b))(a+(b-c)), quad A = sqrt(u v)/4. $
Equality $a=b+c$ gives area zero; $a>b+c$ is invalid.

#block(breakable: false,[
== Circumradius

The circle through a triangle's vertices has radius $R=(a b c)/(4A)$ for area $A>0$. Given the opposite angle, use $R=a/(2 sin(alpha))$.
])

#block(breakable: false,[
== Law of Sines

Given a side and its opposite angle, recover another side using

$ frac(a,sin(alpha)) = frac(b,sin(beta)) = frac(c,sin(gamma)) = 2R $

Here $R$ is the circumradius. When solving for an angle, both $beta$ and $pi-beta$ have the same sine; test the triangle's remaining angles.
])

#block(breakable: false,[
== Law of Cosines

Find the side opposite a known included angle $gamma$:

$ c^2 = a^2 + b^2 - 2 a b cos(gamma) $

With three sides known, solve for $cos(gamma)$ and clamp to `[-1,1]` before calling `acos`.
])

#block(breakable: false,[
== Median Length Formulas

The median to side $a$ joins its midpoint to the opposite vertex. Its length is $m_a = frac(1, 2) sqrt(2b^2 + 2c^2 - a^2)$. Cycle the side labels for the other two.
])

]
#reference-page[
== 2D points and primitives

Shared setup for the listings below. Integer geometry uses
exact comparisons; choose bounds so all `ll` products,
sums and differences fit. Floating equality is exact, not
epsilon-based; do not use an epsilon in a sort comparator.
```cpp
template<class T> struct Point {
    T x, y;
    Point operator+(Point b) const { return {x+b.x,y+b.y}; }
    Point operator-(Point b) const { return {x-b.x,y-b.y}; }
    Point operator*(T k) const { return {x*k,y*k}; }
    bool operator==(Point b) const { return x==b.x && y==b.y; }
    bool operator<(Point b) const {
        return tie(x,y)<tie(b.x,b.y);
    }
    T norm2() const { return x*x+y*y; }
    Point perp() const { return {-y,x}; }
};
template<class T> T cross(Point<T> a, Point<T> b){
    return a.x*b.y-a.y*b.x;
}
using P = Point<ll>;
using F = Point<ld>;
```

== Three point orientation

Returns $+1$ for CCW, $-1$ for CW, and 0 for
collinear points (including repeated points). $O(1)$.
```cpp
int orient(P a, P b, P c) {
    ll z = cross(b-a,c-a);
    return (z>0)-(z<0);
}
```

== Sort points CCW around origin

Sorts in place from the positive $x$-axis CCW. Points at
the origin come first; ties on a ray are nearest first.
Duplicates are allowed. $O(n log n)$.
```cpp
void sort_ccw(vector<P>& a, P o) {
    auto half = [](P p) {
        return p.y<0 || (p.y==0 && p.x<0);
    };
    sort(a.begin(), a.end(), [&](P a, P b) {
        a = a-o; b = b-o;
        if (a.norm2()==0 || b.norm2()==0)
            return a.norm2()<b.norm2();
        if (half(a)!=half(b))
            return half(a)<half(b);
        ll z = cross(a,b);
        if (z) return z>0;
        return a.norm2()<b.norm2();
    });
}
```

#colbreak(weak: true)
== Circle-circle intersection

Centers and nonnegative radii are floating point. Returns
0, 1 or 2 points; `-1` means coincident circles with
infinitely many intersections. Equal zero-radius circles
return their common point. Tolerance `eps` is absolute;
scale it to the input. $O(1)$.
```cpp
int circle_inter(F a, ld r, F b, ld s,
                 vector<F>& out) {
    const ld eps = 1e-12L;
    out.clear();
    F v = b-a;
    ld d = sqrtl(v.norm2());
    if (d<=eps) {
        if (fabsl(r-s)>eps) return 0;
        if (r<=eps) { out.push_back(a); return 1; }
        return -1;
    }
    if (d>r+s+eps || d<fabsl(r-s)-eps)
        return 0;
    ld x = (d*d+r*r-s*s)/(2*d);
    ld h2 = r*r-x*x;
    F mid = a+v*(x/d);
    if (h2<=eps*eps) {
        out.push_back(mid); return 1;
    }
    F off = v.perp()*(sqrtl(h2)/d);
    out = {mid+off,mid-off};
    return 2;
}
```

== Check if two segments intersect

Closed segments, including endpoints, overlaps and point
segments. Integer input; uses `orient` above. $O(1)$.
```cpp
bool on_seg(P a, P b, P p) {
    return orient(a,b,p)==0 &&
        min(a.x,b.x)<=p.x && p.x<=max(a.x,b.x) &&
        min(a.y,b.y)<=p.y && p.y<=max(a.y,b.y);
}
bool intersects(P a, P b, P c, P d) {
    int x=orient(a,b,c), y=orient(a,b,d);
    int z=orient(c,d,a), w=orient(c,d,b);
    if (x*y<0 && z*w<0) return true;
    return on_seg(a,b,c) || on_seg(a,b,d) ||
           on_seg(c,d,a) || on_seg(c,d,b);
}
```

]
#reference-page[
== Closest pair of points

`Closest solver; auto [d,ids] = solver.run(points);` takes a `vector<F>` of finite coordinates and returns the distance and original indices of one closest pair.
Requires at least two points; ties may return any pair.
Duplicate points yield distance 0. $O(n log n)$ time,
$O(n)$ space. Coordinates and squared distances must fit.
```cpp
struct Item { F p; int id; };
struct Closest {
    vector<Item> a, tmp;
    ld best = numeric_limits<ld>::infinity();
    pair<int,int> ids = {-1,-1};
    static bool by_x(Item u, Item v) { return u.p < v.p; }
    static bool by_y(Item u, Item v) { return u.p.y < v.p.y; }
    void check(Item u, Item v) {
        ld d=(u.p-v.p).norm2();
        if (d<best) { best=d; ids={u.id,v.id}; }
    }
    void rec(int l, int r) {
        if (r-l<=3) {
            for (int i=l;i<r;i++)
                for (int j=i+1;j<r;j++)
                    check(a[i],a[j]);
            sort(a.begin()+l,a.begin()+r,by_y);
            return;
        }
        int m=(l+r)/2;
        ld midx=a[m].p.x;
        rec(l,m); rec(m,r);
        merge(a.begin()+l,a.begin()+m,
              a.begin()+m,a.begin()+r,
              tmp.begin(),by_y);
        copy(tmp.begin(),tmp.begin()+r-l,a.begin()+l);
        int n=0;
        for (int i=l;i<r;i++) {
            ld dx=a[i].p.x-midx;
            if (dx*dx>=best) continue;
            for (int j=n-1;j>=0;j--) {
                ld dy=a[i].p.y-tmp[j].p.y;
                if (dy*dy>=best) break;
                check(a[i],tmp[j]);
            }
            tmp[n++]=a[i];
        }
    }
```
#colbreak(weak: true)
```cpp
    // Closest, continued
    pair<ld,pair<int,int>> run(const vector<F>& p) {
        assert(p.size()>=2);
        a.clear(); tmp.resize(p.size());
        best=numeric_limits<ld>::infinity();
        for (int i=0;i<(int)p.size();i++)
            a.push_back({p[i],i});
        sort(a.begin(),a.end(),by_x);
        rec(0,a.size());
        return {sqrtl(best),ids};
    }
};
```

== Graham's scan

Returns distinct integer hull vertices CCW from lowest $(y,x)$, without repeating the start. `collinear=true` keeps boundary points; all-collinear input stays ordered. Empty and singleton inputs work. $O(n log n)$.
```cpp
vector<P> hull(vector<P> a, bool collinear=false) {
    sort(a.begin(),a.end());
    a.erase(unique(a.begin(),a.end()),a.end());
    if (a.size()<2) return a;
    auto it = min_element(a.begin(),a.end(),
        [](P u,P v) {
            return tie(u.y,u.x)<tie(v.y,v.x);
        });
    swap(a[0],*it);
    P p=a[0];
    sort(a.begin()+1,a.end(),[&](P u,P v) {
        int z=orient(p,u,v);
        if (z) return z>0;
        return (u-p).norm2()<(v-p).norm2();
    });
    if (collinear) {
        int i=(int)a.size()-1;
        while (i>1 && orient(p,a[i-1],a.back())==0)
            --i;
        if (i==1) return a; // all on the same ray
        reverse(a.begin()+i,a.end());
    }
    vector<P> h;
    for (P q : a) {
        while (h.size()>1) {
            int z=orient(h[h.size()-2],h.back(),q);
            if (z>0 || (collinear && z==0)) break;
            h.pop_back();
        }
        h.push_back(q);
    }
    return h;
}
```
]
