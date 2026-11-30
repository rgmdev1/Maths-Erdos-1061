"""Verify the four-prime exclusion using the published 17-smooth height bound."""
from collections import Counter
from itertools import combinations, combinations_with_replacement
from math import gcd


# Largest sum in von Känel and Matschke's table for primes up to 17.
HEIGHT = 27_295_744
PRIMES = (2, 3, 5, 7)


def powers(p, limit):
    value = p
    while value <= limit:
        yield value
        value *= p


def height_excludes(s, t, p, q):
    a, b = s * (t - 1), t * (s - 1)
    common = gcd(a, b)
    a, b = a // common, b // common
    delta = a - b
    support = a * b * delta
    for prime in (*PRIMES, 11, 13, 17):
        while support % prime == 0:
            support //= prime
    if support != 1:
        return False
    left = {a * z for z in powers(p, HEIGHT // a)}
    return all(b * z + delta not in left for z in powers(q, HEIGHT // b))


def exclusion(triple, bases):
    if triple[0] == 1:
        return "unit entry"
    pairs = list(combinations((z for z in triple if z in bases), 2))
    for s, t in pairs:
        p, q = bases[s], bases[t]
        if t <= 100_000 and gcd((s - 1) // (p - 1), (t - 1) // (q - 1)) == 1:
            # The exceptional small repunit bases are (2,5) and (2,90).
            # Only (2,5) are both prime powers. Lemma 7 handles those triples.
            if (s, t) == (2, 5) and triple not in ((2, 3, 5), (2, 5, 7)):
                raise ArithmeticError(triple)
            return "repunit exclusion"
    for s, t in pairs:
        if height_excludes(s, t, bases[s], bases[t]):
            return "height exclusion"
    raise ArithmeticError(f"Unresolved reduced triple {triple}")


def main():
    smooth = {1}
    bases = {}
    for p in PRIMES:
        prime_powers = list(powers(p, HEIGHT))
        bases.update((z, p) for z in prime_powers)
        smooth.update({n * z for n in smooth for z in prime_powers if n * z <= HEIGHT})

    counts = Counter()
    for u, v in combinations_with_replacement(sorted(smooth), 2):
        k = u + v
        if k in smooth and gcd(u, v) == 1:
            counts[exclusion((u, v, k), bases)] += 1
    if counts != {"unit entry": 23, "repunit exclusion": 34, "height exclusion": 6}:
        raise ArithmeticError(counts)
    print("All 63 reduced triples excluded:", dict(counts))


if __name__ == "__main__":
    main()
