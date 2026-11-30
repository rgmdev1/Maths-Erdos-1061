"""Search for additive equal-abundancy triples by prime exponents (Section 4)."""
import argparse
import subprocess
from collections import Counter, defaultdict
from fractions import Fraction
from functools import cache
from itertools import combinations, count, product
from math import gcd, isqrt, prod

from sympy import factorint, primerange


CAPS = {2: 18, 3: 12, 5: 9, 7: 6, 11: 4, 13: 3}
SMALL_PRIMES = tuple(primerange(2, 1000))


@cache
def prove_prime(n):
    """Verify larger factors by the Lucas primality criterion."""
    if n <= 1000000:
        return n >= 2 and all(n % d for d in range(2, isqrt(n) + 1))
    for q, _ in factors(n - 1):
        for a in count(2):
            if pow(a, n - 1, n) != 1:
                return False
            if gcd(pow(a, (n - 1) // q, n) - 1, n) == 1:
                break
    return True


def factors(n):
    result = tuple((int(p), int(e)) for p, e in factorint(n).items())
    if prod(p**e for p, e in result) != n or not all(prove_prime(p) for p, _ in result):
        raise ArithmeticError("Factorization failed verification")
    return result


def reduce_index(p, e):
    """Remove primes above the cutoff from I(p^e) using I(q)=(q+1)/q."""
    values = Counter(dict(factors((p**(e + 1) - 1) // (p - 1))))
    values[p] -= e
    removed = {}
    while outside := [q for q, d in values.items() if q not in CAPS and d]:
        q = max(outside)
        removed[q] = values.pop(q)
        for r, b in factors(q + 1):
            values[r] += b * removed[q]
    return tuple(values[q] for q in CAPS), removed


def friendly_pairs():
    """Enumerate pairs up to order after stripping identical prime powers."""
    tables = [[reduce_index(p, e) for e in range(cap + 1)] for p, cap in CAPS.items()]
    groups = defaultdict(list)
    for exponents in product(*(range(cap + 1) for cap in CAPS.values())):
        vectors = (table[e][0] for table, e in zip(tables, exponents))
        groups[tuple(map(sum, zip(*vectors)))].append(exponents)

    for group in groups.values():
        for left, right in combinations(group, 2):
            if any(a == b and a for a, b in zip(left, right)):
                continue
            high = Counter()
            for table, a, b in zip(tables, left, right):
                high.update(table[a][1])
                high.subtract(table[b][1])
            if any(abs(d) > 1 for d in high.values()):
                continue
            powers = list(zip(CAPS, left, right))
            powers.extend((q, int(d > 0), int(d < 0)) for q, d in high.items() if d)
            u = v = 1
            first = second = Fraction(1)
            for p, a, b in powers:
                if a == b:
                    continue
                lo, hi = sorted((a, b))
                z = p**(hi - lo)
                increment = Fraction(p**(hi + 1) - 1, z * (p**(lo + 1) - 1))
                if a > b:
                    u *= z
                    first *= increment
                else:
                    v *= z
                    second *= increment
            if first != second or gcd(u, v) != 1:
                raise ArithmeticError("Inconsistent reconstructed pair")
            yield u, v, first, prod(p**min(a, b) for p, a, b in powers)


def multiplier(known, target, tail_bound=Fraction(1)):
    """Find an exact multiplier, or screen using an upper bound for an unfactored tail.

    With a tail_bound above one, a positive result only permits further checking.
    None always excludes the target. Each local increment decreases to one.
    """
    if target <= 1:
        return 1 if target == 1 and not known and tail_bound == 1 else None
    if target <= tail_bound:
        return 1
    if not known:
        return None
    if len(known) == 1:
        p, z = known[0]
        threshold = 1 + (1 - Fraction(1, z)) / (target - 1)
        power = p
        while power < threshold:
            power *= p
        if tail_bound == 1:
            return power // p if power == threshold else None
        if power == threshold:
            power *= p  # The unaccounted nonempty tail exceeds one.
        local = Fraction(z * power - 1, z * (power - 1))
        return power // p if local * tail_bound >= target else None

    for i, (p, z) in enumerate(known):
        power = p
        while True:
            local = Fraction(z * power - 1, z * (power - 1))
            if local**len(known) * tail_bound < target:
                break
            if local < target:
                g = multiplier(known[:i] + known[i + 1:], target / local, tail_bound)
                if g is not None:
                    return g * (power // p)
            power *= p
    return None


def complete(n, target):
    known = []
    remaining = n
    for p in SMALL_PRIMES:
        if remaining % p:
            continue
        z = 1
        while remaining % p == 0:
            remaining //= p
            z *= p
        known.append((p, z))
        if remaining == 1:
            break
    if remaining > 1:
        # At most k further primes can occur, each with index less than 1000/999.
        k = 0
        size = remaining
        while size >= 1000:
            k += 1
            size //= 1000
        if multiplier(known, target, Fraction(1000, 999)**k) is None:
            return None
        known.extend((p, p**e) for p, e in factors(remaining))
    return multiplier(known, target)


def abundancy(n):
    sigma = prod((p**(e + 1) - 1) // (p - 1) for p, e in factors(n))
    return Fraction(sigma, n)


def primitive_pairs(executable, limit):
    """Verify the C++ sieve's output and compute each exact relative index."""
    rows = subprocess.check_output([executable, limit], text=True)
    for row in rows.splitlines():
        n, m, numerator, denominator = map(int, row.split())
        index = Fraction(numerator, denominator)
        if abundancy(n) != index or abundancy(m) != index:
            raise ArithmeticError(f"Invalid friendly pair {n}, {m}")
        common = gcd(n, m)
        yield n // common, m // common, index / abundancy(common), common


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--primitive-pairs", nargs=2, metavar=("EXECUTABLE", "LIMIT"),
                        help="check the pairs returned by the primitive-pair height sieve")
    args = parser.parse_args()
    entries = primitive_pairs(*args.primitive_pairs) if args.primitive_pairs else friendly_pairs()
    pairs = candidates = witnesses = 0
    for u, v, target, g0 in entries:
        pairs += 1
        for w in (abs(u - v), u + v):
            if w <= 1:
                continue
            candidates += 1
            extra = complete(w, target)
            if extra is not None:
                g = g0 * extra
                a, b, c = sorted((g*u, g*v, g*w))
                if a + b != c or not abundancy(a) == abundancy(b) == abundancy(c):
                    raise ArithmeticError("Reconstructed witness failed verification")
                print("Witness", a, b, c, flush=True)
                witnesses += 1
    print(f"Friendly pairs {pairs}, complementary cores {candidates}, witnesses {witnesses}")


if __name__ == "__main__":
    main()
