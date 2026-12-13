#!/usr/bin/env python3
"""Check the finite inequalities for the three-strip counterexample.
Standard library only. No floating-point operations and no sampling.
"""
from fractions import Fraction as F
from functools import cache

def check(ok):
    if not ok:
        raise ArithmeticError("bound failed")

@cache
def log_interval(x):
    # log(x) = 2 * atanh((x-1)/(x+1)). Bound the positive tail by a
    # geometric series, keeping the first omitted denominator.
    check(x > 1)
    t = (x - 1) / (x + 1)
    n = 32
    lower = 2 * sum(t**j / j for j in range(1, 2*n, 2))
    return lower, lower + 2*t**(2*n+1) / ((2*n+1)*(1-t*t))

@cache
def atan_interval(m):
    r = F(1, m)
    lower = sum((-1)**j * r**(2*j+1) / (2*j+1) for j in range(10))
    return lower, lower + r**21 / 21

def lower(base, *terms):
    # Each term is a rational coefficient times a natural logarithm.
    return base + sum(c * log_interval(x)[c < 0] for c, x in terms)

def upper(base, *terms):
    return -lower(-base, *((-c, x) for c, x in terms))

def show(label, value, below):
    u = 10**9
    n = value*u//1 if below else -((-value)*u//1)
    print(label, ">=" if below else "<=", f"{n//u}.{n%u:09d}")

a, b, c = F(41,100), F(40,100), F(19,100)
h = tuple(map(F, ("0.14", "1.44", "1.811")))
v = tuple(map(F, ("3.858", "0.8", "0")))
g = tuple((x+y)/2 for x,y in zip(h,v))
check(a+b+c == 1 and v[2] == 0 and min(h+v) >= 0)
check(max(h+g) == F(1999,1000))
check(g[0] > g[1] > g[2])
# Machin's formula.
lo = 16*atan_interval(5)[0] - 4*atan_interval(239)[1]
hi = 16*atan_interval(5)[1] - 4*atan_interval(239)[0]
check(F("3.1415926") < lo < hi < F("3.1415927"))

def products(k):
    # Squared norms and u_ij = dot(F_i, F_j - F_i) for F=(sqrt(k)*h,g).
    def dot(i,j):
        return k*h[i]*h[j]+g[i]*g[j]
    norm = [dot(i,i) for i in range(3)]
    total = sum(d*n for d,n in zip((a,b,c), norm))
    def u(i,j):
        return dot(i-1,j-1) - norm[i-1]
    return norm, total, u

def first_two(k):
    norm, total, u = products(k)
    check(u(1,2) < 0)  # Convex on the second strip.
    return [a*norm[0], upper(a*norm[0]+b*norm[1], (b*u(1,2),(a+b)/b))]

def causal():
    norm, total, u = products(2)
    check(u(1,3) < 0 < u(2,3))
    check(lower(norm[2], (u(1,3), (a+b)/b)) > 0)  # Increasing on strip three.
    right = upper(total, (b*u(1,2)+c*u(1,3), 1/(b+c)), (c*u(2,3),(b+c)/c))
    one = max(first_two(0))
    three = max(first_two(2)+[right])/3
    show("One class, unnormalized", one, False)
    show("Each other class, unnormalized", three, False)
    initial = 6*max(one,three)/lo**2
    check(initial < F("0.9996"))
    # T=x+epsilon*y^2 changes the selected ray only inside an angle
    # set of measure at most 4*epsilon. Each squared line load is <=8.
    eps = F(1,10**6)
    final = initial + 96*eps/lo**2
    show("Active causal kernels after perturbation",final,False)
    check(final < F("0.9997"))

def average():
    _, total, u = products(1)
    check(u(2,1)<0 and u(3,1)<u(3,2)<0)
    left = lower(total, (a*u(2,1),(a+b)/a),
                 (b*u(3,2)+a*u(3,1),1/(a+b)))
    # Support the convex middle expression by its tangent at x=0.76.
    r = F(35,100)
    s = b-r
    check(u(1,2)<0 and u(3,2)<0 and 0<r<b)
    def tangent(t):
        q = -u(1,2)*a/(r+a)+u(3,2)*c/(s+c)
        return lower(total+(t-r)*q, (t*u(1,2),(r+a)/r),
                     ((b-t)*u(3,2),(s+c)/s))
    middle = min(tangent(0),tangent(b))
    # On the last strip, use the tangent at c for the convex term
    # and the chord from 0 to c for the positive concave term.
    check(u(2,3)>0 and u(1,3)<u(1,2)<0)
    y = b*u(1,2)+c*u(1,3)
    start = lower(total+c*y*a/(b+c), (b*u(1,2),1/(b+c)))
    end = lower(total, (y,1/(b+c)), (c*u(2,3),(b+c)/c))
    right = min(start,end)
    for name,bound in zip(("First strip","Middle strip","Last strip"),(left,middle,right)):
        show(name+" sum",bound,True)
    final = 3*min(left,middle,right)/hi**2
    show("Four-class full average everywhere",final,True)
    check(final > F("1.0004"))

if __name__ == "__main__":
    causal()
    average()
    print("PASS")
