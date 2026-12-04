# lu-icpc-notebook

[Complete contest notebook](notebook.pdf) · [Print Part I](notebook-part-1.pdf) · [Print Part II](notebook-part-2.pdf)

Print on landscape A4, double-sided, flipping on the **short edge**. The combined notebook is 24 sides; separate the sheets after page 12 and staple each stack on the left. The two print files give the same six sheets per part, with the original page numbers and extra space at the binding.

For on-screen reading, the complete PDF retains accessibility tags, bookmarks, and links between the parts. The separate PDFs are page-range exports for printing.

- **Part I, pp. 1-12:** index, C++, algebra, geometry, and contest techniques. The quick checks, stress test, and troubleshooting sheet can stay open alongside a listing in Part II.
- **Part II, pp. 13-24:** data structures, strings, graphs, and dynamic programming. Its opening page repeats the C++ setup it needs; its back cover has a local index.

Run `sh build-print.sh` to rebuild all three PDFs, or `typst compile notebook.typ` for the combined notebook. The split is taken from the start of Data Structures. Each `reference-page` groups complete entries and stops the build if they spill onto another page. The 25-side limit includes both parts and the index.

The listings assume GNU C++17; the usage notes take inspiration from [KACTL](https://github.com/kth-competitive-programming/kactl/blob/main/kactl.pdf). To run a quick check, copy the matching algorithm and put its assertions inside `main` with assertions enabled.

![screenshot](assets/ss_20240307.png)


## C++ syntax

- [X] Input/Output sync
- [X] Optimization pragmas
- [X] Printing structs
- [X] Lambda func for sorting

## Algebra

- [X] Binary Exponention
- [X] Extended Euclidean
- [X] Linear Diophantine
- [X] Linear Sieve
- [ ] Miller Rabin (deterministic)
- [ ] Pollard Rho
- [X] Euler's Totient
- [X] Modular Inverse
- [ ] Chinese Remainder Theorem
- [ ] Garner's Algorithm
- [ ] Factorial modulo p
- [ ] Discrete Logarithm
- [ ] Primitive Root
- [ ] Discrete Root
- [ ] Montgomery Multiplication
- [ ] Balanced Ternary
- [ ] Gray Code
- [ ] Bit manipulation
- [ ] Enumerating bitmask subsets
- [ ] Arbitrary Precision
- [X] Fast Fourier Transform
- [ ] Continued Fractions
- [X] System of Linear Equations

## Data Structures

- [X] Sparse Table
- [X] Disjoint Set Union
- [X] Fenwick Tree
- [ ] Sqrt decomposition
- [X] Segment Tree
- [X] Treap
- [X] Merge Sort Tree
- [ ] Sqrt tree
- [ ] Randomized Heap
- [X] Trie
- [X] Aho-Corasick

## Dynamic Programming

- [ ] Divide & Conquer DP
- [ ] Knuth's Optimization
- [X] Longest Increasing Subsequence
- [X] Convex Hull Trick
- [X] SOS DP (Sum over Subsets)

## String Processing

- [X] Z-function
- [X] Suffix array
- [X] KMP prefix function
- [X] Rabin-Karp

## Graph algorithms

- [X] Eulerian Path
- [X] Floyd-Warshall

## Geometry

- [X] Dot product
- [X] Cross product
- [X] Line-Point distance
- [X] Shoelace formula
- [X] From segment to line
- [X] Three point orientation
- [X] Line-Line intersection
- [X] Segment intersection
- [ ] 3 points circle
- [ ] Reflection & Rotation
- [X] Convex Hull
- [ ] Point in Polygon test
- [ ] Pick's Theorem
- [X] Closest pair of points
