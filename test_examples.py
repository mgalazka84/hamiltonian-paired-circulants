"""Small reproducibility and regression tests. Run with python -m unittest -v."""
import unittest
from collections import Counter
from itertools import combinations
from math import gcd

from verify import construct, first_hit, first_shift, magnitude, edge, factor, read_cycles
from check_distances import distance


def circuit(vertices):
    return {edge(x, y) for x, y in zip(vertices, vertices[1:] + vertices[:1])}


class Examples(unittest.TestCase):
    def test_figures(self):
        for n, a, b, squares, lengths in [
                (7, 1, 2, (0, 3), [3, 4]),
                (12, 3, 4, (0, 7), [3, 9]),
                (13, 1, 5, (0, 4), [5, 8])]:
            result = construct(n, a, b)
            self.assertEqual(result.square_origins, squares)
            self.assertEqual(sorted(map(len, result.remaining_cycles)), lengths)
        self.assertEqual(circuit(construct(7, 1, 2).hamilton_cycle),
                         circuit([0, 2, 1, 3, 5, 4, 6]))
        self.assertEqual(circuit(construct(13, 1, 5).hamilton_cycle),
                         circuit([4, 12, 7, 2, 10, 9, 1, 0, 8, 3, 11, 6, 5]))

    def test_modular_search(self):
        for n in range(1, 31):
            for s in range(n):
                if gcd(n, s) != 1:
                    continue
                for b in range(n):
                    for c in range(1, n + 1):
                        direct = next(j for j in range(n) if (s * j + b) % n < c)
                        self.assertEqual(first_hit(n, s, b, c), direct)

    def test_shifts(self):
        tested = no_shift = 0
        for n in range(5, 501):
            for k in range(2, (n + 1) // 2):
                if gcd(k, n) != 1:
                    continue
                u = pow(k, -1, n)
                h = magnitude(u, n)
                direct = next((t for t in range(2, n // 2 + 1)
                               if (t < k) != (2 <= magnitude(u*t, n) < h)), None)
                self.assertEqual(first_shift(n, k), direct, (n, k))
                tested += 1
                no_shift += int(direct is None)
        self.assertEqual((tested, no_shift), (37559, 125))
        print(f"Interval search through order 500: {tested} pairs, "
              f"{no_shift} with no separating shift.")
        for k in range(3, 1002, 2):
            self.assertEqual(first_shift(3*k + 2, k), k + 2)
        self.assertEqual(first_shift(1499, 499), 501)

    def test_bfs(self):
        self.assertEqual(distance(5, 1, 2), float("inf"))
        self.assertEqual(distance(8, 1, 3), float("inf"))
        self.assertEqual(distance(6, 1, 2), 0)
        self.assertEqual(distance(12, 2, 3), 1)
        self.assertEqual(distance(13, 1, 5), 2)
        self.assertEqual(distance(20, 4, 5), 3)

    def test_lemma4(self):
        tested = 0
        for n in range(5, 81):
            for k in range(2, (n + 1) // 2):
                if gcd(n, k) != 1:
                    continue
                u = pow(k, -1, n)
                h = magnitude(u, n)
                squares = [circuit([t, (t+1) % n, (t+1+k) % n, (t+k) % n])
                           for t in range(n)]
                red = factor(n, 1) ^ squares[0]
                blue = factor(n, k) ^ squares[0]
                self.assertEqual(len(read_cycles(n, red)), 1)
                self.assertEqual(len(read_cycles(n, blue)), 1)
                for t, square in enumerate(squares):
                    if square & squares[0]:
                        continue
                    tested += 1
                    self.assertEqual(len(read_cycles(n, red ^ square)),
                                     1 + (2 <= magnitude(t, n) < k))
                    self.assertEqual(len(read_cycles(n, blue ^ square)),
                                     1 + (2 <= magnitude(t*u, n) < h))
        self.assertEqual(tested, 44936)

    def test_complementary_factors(self):
        # Exhaust all 2-factors by choosing edge subsets on successive K_2,2's.
        # The degree already used in a part determines the outgoing degrees.
        for q in range(3, 10):
            n = 2*q
            graph = factor(n, 1) | factor(n, q-1)
            blocks = []
            for j in range(q):
                options = []
                for mask in range(16):
                    pairs = [(r, c) for r in range(2) for c in range(2)
                             if mask & (1 << (2*r+c))]
                    left = tuple(sum(r == i for r, c in pairs) for i in range(2))
                    right = tuple(sum(c == i for r, c in pairs) for i in range(2))
                    edges = {edge(j + q*r, (j+1) % q + q*c) for r, c in pairs}
                    options.append((left, right, edges))
                blocks.append(options)

            def complete(j, need, first, edges):
                if j == q:
                    if need == first:
                        yield edges
                    return
                for left, right, new in blocks[j]:
                    if need is not None and left != need:
                        continue
                    target = (2-right[0], 2-right[1])
                    yield from complete(j+1, target, first if j else left, edges | new)

            unequal, total = 0, 0
            for edges in complete(0, None, None, set()):
                a, b = len(read_cycles(n, edges)), len(read_cycles(n, graph-edges))
                total += 1
                if a != b:
                    self.assertEqual({a, b}, {1, 2})
                    unequal += 1
            self.assertGreater(total, 0)
            self.assertEqual(unequal, 2**q if q % 2 else 0)

    def test_rook_graph(self):
        # Vertex 3*i+j is the cell (i,j).
        E = {(x, y) for x, y in combinations(range(9), 2)
             if x // 3 == y // 3 or x % 3 == y % 3}
        adj = [[y for y in range(9) if edge(x, y) in E] for x in range(9)]
        counts = Counter()

        def walk(path):
            if len(path) == 9:
                if 0 in adj[path[-1]] and path[1] < path[-1]:
                    counts[len(read_cycles(9, E - circuit(path)))] += 1
                return
            for y in adj[path[-1]]:
                if y not in path:
                    walk(path + [y])

        walk([0])
        self.assertEqual(set(counts), {1})
        self.assertTrue(circuit([0, 1, 2, 5, 3, 4, 7, 8, 6]) <= E)
        print(f"Rook graph: {counts[1]} undirected Hamilton cycles, all paired.")


if __name__ == "__main__":
    unittest.main()
