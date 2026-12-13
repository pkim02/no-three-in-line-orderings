#!/usr/bin/env python3
"""Cross-check the pair counting on small grids. This is a diagnostic only."""
from collections import Counter
from itertools import combinations
from math import gcd


def late(p):
    return bool(p[0] % 2 or p[1] % 2)


def check(n, uniform):
    sites = [(i, j) for i in range(n) for j in range(n)]
    if not uniform:
        # Alternate tie-breaking directions within columns.
        sites.sort(key=lambda p: (late(p), p[0], p[1] if p[0] % 3 else -p[1]))

    def weight(p):
        # Multiply the site weights by 10n to make them integers.
        return 13 if uniform else 12 if late(p) else 16

    for i, (x, y) in enumerate(sites):
        pairs = sum(weight((u, v))*weight((r, s))
                    for (u, v), (r, s) in combinations(sites[:i], 2)
                    if (u-x)*(s-y) == (v-y)*(r-x))
        by_line = Counter()
        for u, v in sites[:i]:
            a, b = u-x, v-y
            step = gcd(a, b)
            if a < 0 or (not a and b < 0):
                step = -step
            by_line[a//step, b//step] += weight((u, v))

        distinct = (sum(k*k for k in by_line.values())
                    - sum(weight(p)**2 for p in sites[:i]))
        if distinct != 2*pairs:
            raise ValueError(("pair count", n, uniform, x, y))
        if uniform:
            continue

        # Check the alternating-class counts on every nonvertical
        # primitive line, including those with no earlier site.
        for a in range(1, n):
            for b in range(1-n, n):
                if gcd(a, b) != 1:
                    continue
                right = min((n-1-x)//a,
                            (n-1-y)//b if b > 0 else y//(-b) if b < 0 else n)
                left = min(x//a,
                           y//b if b > 0 else (n-1-y)//(-b) if b < 0 else n)
                if not late((x, y)):
                    total = 16*(left//2)
                elif not late((x+a, y+b)):
                    total = 16*((left+1)//2+(right+1)//2) + 12*(left//2)
                else:
                    total = 12*left
                if total != by_line[a, b]:
                    raise ValueError(("alternating counts", n, x, y, a, b))


if __name__ == "__main__":
    for n in range(2, 12):
        check(n, True)
        check(n, False)
    print("PASS  determinants and primitive progressions on grids 2 through 11")
