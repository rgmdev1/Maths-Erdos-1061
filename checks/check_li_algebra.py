#!/usr/bin/env python3
"""Symbolically verify the exact identities in Li's 2026 preprint, sections 2–3.

Requires SymPy. This is not a verification of the analytic proof.
"""
from itertools import combinations
from sympy import symbols, Rational, diff, expand, divisor_sigma, gcd, prod

A, B, C, r, s = symbols('alpha beta gamma r s')
x1 = -1 + (Rational(1, 15) - B)*r - C*s
x2 = -1 - 462*B + (-462*B**2 - B)*r + (A - 462*B*C - C)*s
x3 = -1 - B*r + (Rational(1, 31) - C)*s
x4 = -1 - 462*C + (-A - 462*B*C - B)*r + (-462*C**2 - C)*s
x5 = -1 - B*r - C*s
x6 = (15*(x1+x2) + 31*(x3+x4) - 508*x5 - 462)/508
x = [x1, x2, x3, x4, x5, x6]
assert expand(15*x1*x2 + 31*x3*x4 - 508*x5*x6) == 0
assert expand(15*(x1+x2) + 31*(x3+x4) - 508*(x5+x6) - 462) == 0
expected = [
 -(15*A*B-A+462*B*C+C)/15,
 -(15*B+31*C-1)/465,
 -C*(15*A+462*C+1)/15,
 -C/15,
 -(15*A+462*C+1)*(15*B+31*C-1)/7620,
 B*(31*A-462*B-1)/31,
 A*(A+B-C),
 A*B,
 (A+B-C)*(31*A-462*B-1)/508,
 -(31*A*C-A-462*B*C-B)/31,
 B/31,
 -(31*A-462*B-1)*(15*B+31*C-1)/15748,
 A*C,
 -(A+B-C)*(15*A+462*C+1)/508,
 -(15*A*B+31*A*C+B-C)/508,
]
for (i,j), want in zip(combinations(range(6), 2), expected):
    determinant = diff(x[i], r)*diff(x[j], s) - diff(x[i], s)*diff(x[j], r)
    assert expand(determinant-want) == 0, (i+1,j+1)
for n in (54000, 111600, 1828800):
    assert Rational(divisor_sigma(n), n) == Rational(806, 225)
P0 = prod([2, 3, 5, 7, 11, 31, 127])
W = 508 * P0
assert W == 4619990760 and gcd(3917*239, W) == 1
assert 15*(-2) + 31*(3917-1) + 508 - 462 == 508*239
print('Verified two plane identities, 15 determinants, three abundancy ratios, and fixed local witness arithmetic.')
