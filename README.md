# Hamiltonian-paired quartic circulants and optimal square switches

Verification code, version 1.1.  
Marek Gałązka and Hanna Wdowicka

The three Python files reproduce Section 6, including Table 1 and the test
of the interval recursion. They use Python 3.10 or later and only the standard
library. No input files or random seed are needed.

Download the source or clone the repository. From the directory containing
`verify.py`, run the following commands. Use `python3` if that is the Python 3
executable on your system.

```sh
python verify.py census
python check_distances.py
python -m unittest -v
```

## Classification and witnesses

```sh
python verify.py census
```

Expected output

```text
Through order 80: 16824 parameter triples, 87 in the listed families, 16737 negative certificates checked.
Direct search through order 26: 508 triples, 9 paired, 499 non-paired.
```

The program counts presentations separately. It enumerates integers
`5 <= n <= 80`, `0 < a < b < n/2` and `gcd(n,a,b) = 1`. Its first pass
recognises the positive families in normalised coordinates by Theorem 1.
For every other input it checks the switches, the edge partition, all vertex
degrees and the cycle lists. This pass does not independently verify the 87
positive cases.

For all 508 inputs with `n <= 26`, the direct check uses only the adjacency
list. It fixes the first vertex, removes the duplication due to reversal and
stops on finding a Hamilton cycle whose complement is disconnected. In the
nine positive cases it exhausts the Hamilton cycles.

## Minimum distances

```sh
python check_distances.py
```

Expected output

```text
All alternating 4-cycles, n <= 26: 508 triples.
distance 0: 217
distance 1: 10
distance 2: 270
distance 3: 2
distance inf: 9
```

The breadth-first search represents each state by its red edges. The rest are blue.
It generates every 4-cycle, including those with chords, by choosing two opposite
vertices and two common neighbours. Each expansion tests alternation in the current
state and considers every legal move. Previously seen states need not be explored
again. No depth bound or predicted value is used to stop the search. Infinity means
the reachable states were exhausted. After each search the observed distance is
compared with Theorem 2 and the length returned by the construction.

For a quick run use `python verify.py census --max-order 20 --exhaustive-order 12`
and `python check_distances.py --max-order 12`. Raising the default bounds can require
substantial time and memory.

## Examples

```sh
python verify.py witness 7 1 2
python verify.py witness 12 3 4
python verify.py witness 13 1 5
```

| Example | Section | Figure | Square origins | Complement cycle lengths |
|---|---|---|---|---|
| C7(1,2) | 1 and 3 | 1 | 0, 3 | 3, 4 |
| C12(3,4) | 2 | 2 | 0, 7 | 3, 9 |
| C13(1,5) | 3 | 3 | 0, 4 | 5, 8 |

Each printed cycle closes at its first vertex. The square origins are expressed
using the printed square steps. These steps may be exchanged or a jump may change
sign modulo n when the construction returns from normalised coordinates.

## Interval recursion

To reproduce the comparison in Section 6 separately, run

```sh
python -m unittest -v test_examples.Examples.test_shifts
```

For each normalised pair `(n, k)` with `5 <= n <= 500`, `2 <= k < n/2` and
`gcd(n, k) = 1`, the test compares the result from `first_shift` with a
direct scan of the two splitting tests. If the scan finds no separating shift,
the interval search must return `None`. The two methods agree on all 37,559
pairs, including the 125 with no separating shift. This bound applies only to
the shift comparison. The Hamilton-cycle and breadth-first searches stop at
order 26 by default.

## Further checks

The full suite (`python -m unittest -v`) contains seven tests. These cover
the three figures, small distance instances, all 44,936 admissible shifts for
normalised unit jumps through order 80 (Lemma 4), the modular interval routine
through modulus 30 and the shift comparison above. The suite also checks the
long-scan family including `first_shift(1499, 499) == 501`, enumerates 2-factors
in the paired-vertex construction for 3 to 9 pairs and verifies all 48 undirected
Hamilton cycles of the 3-by-3 rook graph from Section 7.

## Version and licence

Version 1.1 extends [version 1.0](https://github.com/mgalazka84/hamiltonian-paired-circulants/releases/tag/v1.0)
with the interval search, the breadth-first check and regression tests.
The files here reproduce the results without downloading the earlier version.
The [MIT licence](LICENSE) covers this software and its documentation.
See [CITATION.cff](CITATION.cff) for citation metadata.
