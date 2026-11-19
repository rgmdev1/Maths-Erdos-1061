#!/usr/bin/env python3
"""Verify exact identities behind the three local bad systems in Li's ruling."""
from sympy import symbols, diff, expand, Rational
A,B,C,r,s=symbols('A B C r s')
x1=-1+(Rational(1,15)-B)*r-C*s
x2=-1-462*B+(-462*B**2-B)*r+(A-462*B*C-C)*s
x3=-1-B*r+(Rational(1,31)-C)*s
x4=-1-462*C+(-A-462*B*C-B)*r+(-462*C**2-C)*s
x5=-1-B*r-C*s
x6=(15*(x1+x2)+31*(x3+x4)-508*x5-462)/508
E=462*(15*B+31*C)+46
assert expand(508*x6.subs({r:0,s:0})+E)==0
assert expand(508*diff(x6,r)+B*E+31*A-462*B-1)==0
assert expand(508*diff(x6,s)+C*E-15*A-462*C-1)==0
assert expand(x2.subs({B:-Rational(1,462)})-A*s)==0
assert expand(x4.subs({C:-Rational(1,462)})+A*r)==0
# Under both x6 congruences, E is an explicit linear combination.
D1=31*A-462*B-1
D2=15*A+462*C+1
assert expand(15*D1-31*D2+E)==0
print('Exact x2/x4 specializations and x6 zero-form identities verified.')
