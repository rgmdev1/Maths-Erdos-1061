"""Classify equal relative abundancy indices for two prime-power entries (Section 4)."""
from fractions import Fraction
from itertools import combinations
from math import isqrt


# The logarithmic-form bound and the lifting argument in the paper give
# m,n < 10^22 for every pair of distinct primes up to 1000.
PRIME_LIMIT = 1000
EXPONENT_LIMIT = 10**22


def powers(base, limit):
    value = base
    while value <= limit:
        yield value
        value *= base


def lifting_factor(p, q):
    """Return p^v_p(q^d-1) with d=p-1 for odd p and d=2 for p=2."""
    exponent = 2 if p == 2 else p - 1
    factor = p
    while pow(q, exponent, factor * p) == 1:
        factor *= p
    return factor


def lifting_table(p, q):
    """Tabulate how the order of q changes at successive powers of p."""
    order = 1
    while pow(q, order, p) != 1:
        order += 1
    modulus = p
    steps = []
    while order <= EXPONENT_LIMIT:
        previous = modulus
        modulus *= p
        digit = (pow(q, order, modulus) - 1) // previous
        inverse = pow(digit, -1, p) if digit else 0
        steps.append((previous, modulus, order, inverse))
        if digit:
            order *= p
    return steps


def remaining_exponent(p, q, s, t, steps):
    """Solve t(s-1)q^n = t(s-1)-s(t-1) modulo the last p-power."""
    coefficient = t * (s - 1)
    target = coefficient - s * (t - 1)
    target_inverse = pow(target, -1, p)
    residue = 0  # The target divided by the coefficient is 1 modulo p.
    for previous, modulus, order, inverse in steps:
        difference = (target - coefficient * pow(q, residue, modulus)) % modulus
        if difference == 0:
            continue
        if not inverse:
            return None
        digit = (difference // previous) * inverse * target_inverse % p
        residue += digit * order
        if residue > EXPONENT_LIMIT:
            return None
    return residue


def small_matches(p, q, first_shapes, second_shapes, cutoff):
    by_ratio = {}
    for s in first_shapes:
        for x in powers(p, cutoff):
            # The p-adic valuation of the fraction recovers the exponent of s.
            by_ratio[Fraction(s * (x - 1), s - 1)] = (s, x)
    for t in second_shapes:
        for y in powers(q, cutoff):
            match = by_ratio.get(Fraction(t * (y - 1), t - 1))
            if match is not None:
                s, x = match
                yield p, q, s, t, x, y


def classify(p, q):
    first_factor, second_factor = lifting_factor(p, q), lifting_factor(q, p)
    if max(first_factor, second_factor) * EXPONENT_LIMIT >= 2**100:
        raise ArithmeticError("The proof's bound on the shape exponents needs updating")
    first_shapes = list(powers(p, first_factor * EXPONENT_LIMIT))
    second_shapes = list(powers(q, second_factor * EXPONENT_LIMIT))
    first_steps, second_steps = lifting_table(p, q), lifting_table(q, p)
    # Below either final modulus, the partner prime power is less than twice as large.
    cutoff = 2 * max(first_steps[-1][1], second_steps[-1][1])
    matches = list(small_matches(p, q, first_shapes, second_shapes, cutoff))
    for s in first_shapes:
        for t in second_shapes:
            n = remaining_exponent(p, q, s, t, first_steps)
            if n is None or n < len(second_steps) + 1:
                continue
            m = remaining_exponent(q, p, t, s, second_steps)
            if m is None or m < len(first_steps) + 1:
                continue
            # Every exact solution passes this congruence. Stop on any survivor
            # so an unresolved pair cannot enter the count as an exclusion.
            modulus = 2**127 - 1
            left = s * (t - 1) * (pow(p, m, modulus) - 1)
            right = t * (s - 1) * (pow(q, n, modulus) - 1)
            if (left - right) % modulus == 0:
                raise ArithmeticError(f"Verify large candidate {p,q,s,t,m,n} exactly")
    return len(first_shapes) * len(second_shapes), max(first_factor, second_factor), matches


def main():
    primes = [p for p in range(2, PRIME_LIMIT + 1)
              if all(p % d for d in range(2, isqrt(p) + 1))]
    pairs = shapes = largest_factor = 0
    matches = []
    for p, q in combinations(primes, 2):
        count, factor, found = classify(p, q)
        pairs += 1
        shapes += count
        largest_factor = max(factor, largest_factor)
        matches.extend(found)
    if matches != [(2, 5, 2, 5, 16, 25)]:
        raise ArithmeticError(f"Unexpected relative indices: {matches}")
    print(f"Prime pairs {pairs}, shapes {shapes}, largest lifting factor {largest_factor}")
    print(f"Matches {matches}")


if __name__ == "__main__":
    main()
