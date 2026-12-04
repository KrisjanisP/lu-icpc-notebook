// A group may use both columns, but no reader should have to turn the page
// halfway through it. Let Typst lay it out normally so overflow is detected.
#let reference-page(body) = {
  pagebreak(weak: true)
  context {
    let first = here().page()
    body
    context {
      assert.eq(here().page(), first, message:
        "The entries on page " + str(first) + " no longer fit. Move a whole entry to another page.")
    }
  }
}

#let page-link(target, name) = context link(target, [#name #locate(target).page()])

#let packet-guide() = [
  *Part II* #h(0.35em) #page-link(<structures>, [Structures]) ·
  #page-link(<strings>, [Strings]) · #page-link(<graphs>, [Graphs]) ·
  #page-link(<dp>, [DP]) · #page-link(<part-two-index>, [Index])

  *GNU C++17 setup for this part*
  ```cpp
  #include <bits/stdc++.h>
  using namespace std;
  using ll = long long;
  using i128 = __int128_t;
  using pii = pair<ll,ll>;
  #define all(x) (x).begin(), (x).end()
  ```
  In Part I: #page-link(<quick-checks>, [quick checks, p.]) ·
  #page-link(<stress-test>, [range stress test, p.]).
]

#let part-two-index() = context {
  let topics = query(selector(heading.where(level: 2)).after(<structures>))
  let rows = ()
  for p in range(locate(<structures>).page(), here().page() + 1) {
    let on-page = topics.filter(it => it.location().page() == p)
    if on-page.len() > 0 {
      rows.push(link(on-page.first().location(), strong(str(p))))
      rows.push(on-page.map(it => link(it.location(), it.body)).join([ · ]))
    }
  }
  block(above: 13pt)[
    #text(size: 12.5pt, weight: "bold")[Part II index by page] <part-two-index>
    #v(5pt)
    #set text(size: 9.5pt)
    #grid(columns: (auto, 1fr), column-gutter: 8pt, row-gutter: 3pt, ..rows)
  ]
}
