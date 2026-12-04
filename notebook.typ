#import "print-layout.typ": reference-page
#let print-part = sys.inputs.at("print-part", default: none)
#set document(
  title: "LU ICPC kladīte ;)" + if print-part == none { "" } else { " · Part " + print-part },
  author: ("Krišjānis Petručeņa", "Matīss Kristiņš", "Valters Kalniņš", "Kristaps Štāls"),
)
#set page(
  paper: "a4", flipped: true, binding: left,
  margin: (inside: 1.5cm, outside: 0.8cm, top: 1.4cm, bottom: 0.9cm),
  header-ascent: 0.35cm,
  header: context [
    *University of Latvia* · ICPC notebook #h(1fr)
    #if here().page() < locate(<structures>).page() [*Part I* · Foundations and contest checks] else [*Part II* · Data structures and algorithms]
    #h(0.7em) #counter(page).display("1/1", both: true)
    #v(-3pt)
    #line(length: 100%, stroke: 0.4pt)
  ],
)
#set columns(gutter: 22pt)
#set text(font: "New Computer Modern", size: 10.5pt)
#set par(justify: false, leading: 0.48em)
#set heading(numbering: "1.1")
#show heading.where(level: 1): set text(size: 16pt)
#show heading.where(level: 2): set text(size: 12.5pt)
#show heading.where(level: 2): set block(above: 9pt, below: 8pt)

// Keep listings legible on a monochrome printout.
#show raw.where(lang: "cpp").or(raw.where(lang: "sh")): it => raw(it.text, block: it.block)
#show raw: set text(size: 9.5pt)
#show raw.where(block: true): set par(leading: 3.1pt)
#show raw.where(block: true): set block(above: 9pt, below: 6pt)

#reference-page[
#text(size: 22pt, weight: "bold")[LU ICPC kladīte ;)]
#h(1fr) #text(size: 12pt)[Algorithm index · GNU C++17]
#v(9pt)
#let entries = selector(heading.where(outlined: true))
#let index(target) = {
  set text(size: 9.5pt)
  show outline.entry.where(level: 1): set text(weight: "bold")
  outline(title: none, indent: 0.85em, target: target)
}
#grid(
  columns: (1fr, 1fr, 1fr), column-gutter: 17pt, row-gutter: 7pt,
  grid.cell(colspan: 2, text(12.5pt, weight: "bold")[Part I · Foundations and contest checks]),
  text(12.5pt, weight: "bold")[Part II · Structures and algorithms],
  [
    #index(entries.before(<geometry>, inclusive: false))
    #v(1.2em)
    *Reading a listing* \
    Start with the GNU C++17 setup in @common-setup. Positions are zero-based unless the entry says otherwise. The range `[l,r)` includes `l` and excludes `r`.
    #v(1em)
    *Printing and stapling* \
    Print double-sided on landscape A4, flipping on the short edge. Separate the stack before page #context locate(<structures>).page() and staple each part on the left.
  ],
  [
    #index(entries.after(<geometry>, inclusive: true).before(<structures>, inclusive: false))
    #v(1.2em)
    *Testing a copied listing?* \
    Start with @quick-checks. Keep Part I open beside the implementation in Part II. The stress test in @stress-test prints the first failing range update and query.
  ],
  index(entries.after(<structures>, inclusive: true)),
)
]

#set page(columns: 2)
#include "1-cpplang.typ"
#include "2-algebra.typ"
#include "3-geometry.typ"
#include "8-contest.typ"

// An odd start keeps the packets on separate sheets in a single duplex job.
#pagebreak(to: "odd", weak: true)
#include "4-structures.typ"
#include "6-strings.typ"
#include "5-graph.typ"
#include "7-dynamic.typ"
#context assert(here().page() <= 25, message: "The two parts exceed the 25-side limit.")
