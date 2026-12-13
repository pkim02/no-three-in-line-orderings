#!/usr/bin/env python3
"""Integer and rational checks for the last pages of transfer.pdf."""
from fractions import Fraction as F
from math import gcd, isqrt


def check(ok):
    if not ok:
        raise ValueError("scale or residue check failed")


def residue_tests():
    # Count incidences for every difference of residues for small moduli.
    # The general argument in the note uses Bezout and reduction of normals.
    for d in range(1, 37):
        normal = [(x, y) for x in range(d) for y in range(d)
                  if gcd(gcd(x, y), d) == 1]
        counts = [[0]*d for _ in range(d)]
        for x, y in normal:
            for i in range(d):
                counts[(i*y) % d][(-i*x) % d] += 1
        for x in range(d):
            for y in range(d):
                q = d // gcd(gcd(x, y), d)
                prob = F(1, q)
                for p in range(2, q+1):
                    if q % p == 0 and all(p % v for v in range(2, p)):
                        prob *= F(p, p+1)
                check(prob == F(counts[x][y], len(normal)))
    check(F(1779680, 10**6) * F(90, 89) < F(9, 5))
    print("Primitive incidences agree for moduli 1 through 36")


def main():
    residue_tests()
    a = [11, 13, 16, 18, 20, 21, 23, 23]
    b = [2, 10, 15, 19, 24, 28, 31, 33]
    A = F(sum(a), 80)

    def anti(s):
        return s-s*s+F(2, 3)*s**3

    B = sum(F(b[j], 5)*(anti(F(j+1, 16))-anti(F(j, 16))) for j in range(8))
    check(A == F(29, 16) and B == F(6151, 5120) and A > B)
    # On 0 <= z <= 1 the positive part is decreasing.  At z=i/L
    # its value is v/(10 L^2).  Round sqrt(10 v) up in integer units.
    L = 4096
    total = 0
    for x, y in zip(a, b):
        for i in range(L):
            v = max(0, x*L*L-y*i*i)
            total += v * (isqrt(10*v)+1)
    G = F(total, 8*100*L**4)
    check(G < F(14021, 10000))
    print("Projection integral at most", G, "< 1.4021")
    G = F(14021, 10000)

    def U(m):
        return A*m-B*F(2, 3)*(1-(1-m/2)**3)

    for s, m, target in [(F(1), F(2), F(1925, 1000)),
                         (F(9, 10), F(2), F(1978, 1000)),
                         (F(1), F(19, 10), F(19, 10))]:
        check(2*s*U(target)**3 > F(355, 113)**2*m*G*G)
        print("For scale", s, "and mass", m, "the test excludes", target)
    check(1+F(1925, 2000) == F(19625, 10000))
    check(2-F(1978, 1000) == F(22, 1000))
    print("PASS")


if __name__ == "__main__":
    main()
