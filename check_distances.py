"""Breadth-first search with arbitrary alternating 4-cycles. Python 3.10+.

A state is a bit mask of red edges. The BFS does not call the witness
construction or the distance formula. They are compared only after it returns.
"""
from __future__ import annotations

from collections import Counter, deque
from itertools import combinations
from math import gcd, inf
import argparse

from verify import construct


def distance(n: int, a: int, b: int) -> int | float:
    """Return the distance from the input jump colouring, or infinity."""
    if not (0 < a < b and 2*b < n and gcd(n, a, b) == 1):
        raise ValueError("Require 0 < a < b < n/2 and gcd(n,a,b)=1.")
    jumps = [{tuple(sorted((i, (i + s) % n))) for i in range(n)}
             for s in (a, b)]
    edges = sorted(jumps[0] | jumps[1])
    index = {e: 1 << i for i, e in enumerate(edges)}
    full = (1 << len(edges)) - 1
    start = sum(index[e] for e in jumps[0])
    adj = [dict() for _ in range(n)]
    for (x, y), bit in index.items():
        adj[x][y] = adj[y][x] = bit

    # Select opposite vertices and two common neighbours. Chords are allowed.
    # Each cycle is found twice. Store its mask and the two possible red masks.
    moves = set()
    for x, z in combinations(range(n), 2):
        for y, w in combinations(sorted(adj[x].keys() & adj[z].keys()), 2):
            r = adj[x][y] | adj[z][w]
            s = adj[y][z] | adj[w][x]
            moves.add((r | s, min(r, s), max(r, s)))
    moves = sorted(moves)
    incident = [list(row.items()) for row in adj]

    def connected(bits: int) -> bool:
        # Each factor is 2-regular. Follow the component of 0 to its return.
        prev, cur, count = -1, 0, 0
        while True:
            for nxt, mask in incident[cur]:
                if nxt != prev and bits & mask:
                    prev, cur = cur, nxt
                    break
            else:
                raise AssertionError("A state is not a two-factor.")
            count += 1
            if cur == 0:
                return count == n
            if count > n:
                raise AssertionError("A walk did not close.")

    queue = deque([(start, 0)])
    seen = {start}
    while queue:
        bits, depth = queue.popleft()
        if connected(bits) != connected(full ^ bits):
            return depth
        for mask, red1, red2 in moves:
            segment = bits & mask
            if segment != red1 and segment != red2:
                continue
            other = bits ^ mask
            if other not in seen:
                seen.add(other)
                queue.append((other, depth + 1))
    return inf


def predicted(n: int, a: int, b: int) -> int | float:
    if n == 5 or (n % 4 == 0 and 2 * (a + b) == n):
        return inf
    x, y = gcd(a, n), gcd(b, n)
    return 2 if x == y else min(x, y) - 1


def census(limit: int) -> None:
    if limit < 5:
        raise ValueError("Use a limit of at least five.")
    counts = Counter()
    for n in range(5, limit + 1):
        for a, b in combinations(range(1, (n + 1) // 2), 2):
            if gcd(n, a, b) != 1:
                continue
            actual = distance(n, a, b)
            expected = predicted(n, a, b)
            witness = construct(n, a, b)
            length = inf if witness is None else len(witness.square_origins)
            if actual != expected or actual != length:
                raise AssertionError((n, a, b, actual, expected, length))
            counts[actual] += 1
    print(f"All alternating 4-cycles, n <= {limit}: {sum(counts.values())} triples.")
    for d, count in sorted(counts.items()):
        print(f"distance {d}: {count}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--max-order", type=int, default=26)
    census(parser.parse_args().max_order)
