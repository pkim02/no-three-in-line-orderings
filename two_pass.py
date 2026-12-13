#!/usr/bin/env python3
"""Rational inequalities in the two-pass example. No sampling or dependencies."""
from fractions import Fraction as F
from math import factorial


def check(condition):
    if not condition:
        raise ArithmeticError("two-pass margin failed")


def atan_bounds(q):
    partial = sum(F((-1)**j, (2*j+1)*q**(2*j+1)) for j in range(10))
    return partial, partial + F(1, 21*q**21)


def show(label, value, lower=False):
    n = 10**9
    k = (n*value)//1 if lower else -((-n*value)//1)
    print(label, ">=" if lower else "<=", f"{k//n}.{k%n:09d}")


def main():
    # Machin's identity and alternating series at 1/5 and 1/239.
    lo = 16*atan_bounds(5)[0] - 4*atan_bounds(239)[1]
    hi = 16*atan_bounds(5)[1] - 4*atan_bounds(239)[0]
    check(F("3.14159") < lo < hi < F("3.14160"))
    v, h = F(8, 5), F(6, 5)
    rho = (v+3*h)/4
    check(rho == F(13, 10))
    a, b = v/2, (v+h)/2
    base = b*b+2*h*h
    check((base-a*a)/(a*b) == F(15, 4))
    check(base == F(121, 25) and a*b == F(28, 25))
    # Maximum of t(log(1/t)-7/4) is exp(-11/4).
    check(sum(F(11, 4)**j / factorial(j) for j in range(7)) > 15)
    first = 6*a*a/lo**2
    second = 2*(base + a*b/15)/lo**2
    full = 6*rho*rho/hi**2
    check(max(v, h) < 2 and first < second < F(".996"))
    check(full > F("1.027"))
    show("First pass", first)
    show("Second pass", second)
    show("Full cost for the mean at every point", full, True)

    # Each of the three nonzero parity normals matches class 0 to
    # exactly one other residue. No tie convention affects these counts.
    residues = [(0, 0), (0, 1), (1, 0), (1, 1)]
    def match(c, w):
        peers = [r for r in residues if r != c and
                 sum((x-y)*z for x, y, z in zip(c, r, w)) % 2 == 0]
        check(len(peers) == 1)
        return peers[0]
    for c in residues:
        check({match(c,w) for w in residues[1:]} == set(residues)-{c})

    # Four windows in one period of squared radius, each point in just one.
    H = F(26, 5)
    sizes = [F(4, 13)] + [F(3, 13)]*3
    check(sum(sizes) == 1)
    check([H*x for x in sizes] == [v, h, h, h])
    check(max(H-h, v) <= 4)
    root = 10**6
    check(root*root == 10**12)
    # On scaled central interval [-1,1] the cost is at most 8.
    # Each tail costs at most v/2 by the bounded primitive estimate.
    delta = F(10, root)
    check(8+v < 10 and v+delta < 2)
    check((2-delta)**2 > 2*b*b)
    ring = 12*delta/lo
    show("Common ordering on rings", second+ring)

    # Polynomial clock perturbation and smooth compact minorants.
    eps = F(1, 10**16)
    eta = F(1, 10**8)
    check(eta**2 == eps and 2*eps < 1)
    extra = H/2 * (2*eps/eta)
    change = 12*extra/lo + 48*eta/lo**2
    smooth_upper = second+ring+change
    r = F(1, 10**6)
    lost = F(1, 10**12)
    smooth_lower = full - 12/lo**2*(2*hi*rho*r+lost/r)
    check(smooth_upper < F(".996") and smooth_lower > F("1.027"))
    show("Smooth profiles and one polynomial clock", smooth_upper)
    show("Smoothed mean, full cost everywhere", smooth_lower, True)
    print("PASS")


if __name__ == "__main__":
    main()
