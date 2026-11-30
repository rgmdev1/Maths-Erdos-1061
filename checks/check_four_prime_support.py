"""Verify the four-prime exclusion using the published 17-smooth height bound."""
from collections import Counter
from itertools import combinations_with_replacement
from math import gcd


# Largest sum in von Känel and Matschke's table for primes up to 17.
HEIGHT = 27_295_744
PRIMES = (2, 3, 5, 7)


def powers(p, limit):
    value = p
    while value <= limit:
        yield value
        value *= p


def exclusion(triple, small_prime_powers):
    if triple[0] == 1:
        return "unit entry"
    if sum(z in small_prime_powers for z in triple) >= 2:
        return "repunit exclusion"
    raise ArithmeticError(f"Unresolved reduced triple {triple}")


def main():
    smooth = {1}
    small_prime_powers = set()
    for p in PRIMES:
        prime_powers = list(powers(p, HEIGHT))
        small_prime_powers.update(z for z in prime_powers if z <= 100_000)
        smooth.update({n * z for n in smooth for z in prime_powers if n * z <= HEIGHT})

    counts = Counter()
    for u, v in combinations_with_replacement(sorted(smooth), 2):
        k = u + v
        if k in smooth and gcd(u, v) == 1:
            counts[exclusion((u, v, k), small_prime_powers)] += 1
    if counts != {"unit entry": 23, "repunit exclusion": 40}:
        raise ArithmeticError(counts)
    print("All 63 reduced triples excluded:", dict(counts))


if __name__ == "__main__":
    main()
