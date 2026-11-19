#!/usr/bin/env python3
"""Check fixed-denominator proof's integral congruence and unit witness."""
from sympy import symbols, expand, gcd, factorint
W=4619990760
P0=W//508
A,B,C,y,z=symbols('A B C y z', integer=True)
alpha,beta,gamma=W*A,W*B,W*C
t=-1-15*beta*y-31*gamma*z
y2=-462*beta-6930*beta**2*y+(31*alpha-14322*beta*gamma)*z
y4=-462*gamma+(-15*alpha-6930*beta*gamma)*y-14322*gamma**2*z
x1,x2,x3,x4,x5=y+t,y2+t,z+t,y4+t,t
numerator=expand(15*(x1+x2)+31*(x3+x4)-508*x5-462)
# Divisibility as a polynomial identity proves the congruence for all integers.
quotient=expand((numerator-(15*y+31*z-46))/508)
assert all(term.q==1 for term in quotient.as_poly(A,B,C,y,z).coeffs())
assert gcd(15,508)==1
witness=[expand(v.subs({y:0,z:3918})) for v in (x1,x2,x3,x4,x5)]
expected=[-1,-1,3917,-1,-1]
for actual,want in zip(witness,expected):
 assert all(term.q==1 for term in expand((actual-want)/W).as_poly(A,B,C).coeffs())
num_witness=expand(numerator.subs({y:0,z:3918}))
assert all(term.q==1 for term in expand((num_witness-508*239)/W).as_poly(A,B,C).coeffs())
assert gcd(3917*239,W)==1
print('Verified universal index-508 congruence and unit witness for primes',*factorint(P0))
