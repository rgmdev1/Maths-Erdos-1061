"""Check additive completions of primitive odd friendly pairs (Section 4)."""

import argparse
import subprocess
from collections import Counter, defaultdict
from functools import cache
from math import gcd, isqrt, prod

from sympy import primerange

from search_abundancy_by_factors import abundancy, complete, factors


def combine(left, right, scale=1):
    result = left.copy()
    for q, exponent in right.items():
        result[q] = result.get(q, 0) + scale * exponent
        if result[q] == 0:
            del result[q]
    return result


@cache
def prime_vector(p):
    """Coordinates in the basis consisting of 2 and I(q) for odd primes q."""
    if p == 2:
        return {2: 1}
    vector = integer_vector(p + 1)
    vector[p] = -1
    return vector


def integer_vector(n):
    vector = {}
    for p, exponent in factors(n):
        vector = combine(vector, prime_vector(p), exponent)
    return vector


def squarefull_cores(limit):
    primes = list(map(int, primerange(3, isqrt(limit) + 1)))
    atoms = []
    for p in primes:
        powers = []
        power, exponent = p * p, 2
        while power <= limit:
            sigma = (power * p - 1) // (p - 1)
            vector = combine(integer_vector(sigma), prime_vector(p), -exponent)
            powers.append((power, vector))
            power *= p
            exponent += 1
        atoms.append(powers)

    def visit(start, core, powers, vector):
        yield core, powers, vector
        for j in range(start, len(primes)):
            p = primes[j]
            if core * p * p > limit:
                break
            for power, atom in atoms[j]:
                if core * power > limit:
                    break
                yield from visit(j + 1, core * power, powers + ((p, power),),
                                 combine(vector, atom))

    return list(visit(0, 1, (), {}))


def small_core_pairs(cores):
    # If the permitted interval for the other coefficient excludes zero,
    # the other vector must explicitly contain this prime. Select the
    # rarest such condition for each core to shorten the pair search.
    frequency = Counter((v.get(2, 0), p, a) for _, _, v in cores
                        for p, a in v.items() if p != 2)
    anchors = []
    indexed = defaultdict(lambda: defaultdict(list))
    by_height = defaultdict(lambda: defaultdict(list))
    for i, (core, _, vector) in enumerate(cores):
        height = vector.get(2, 0)
        choices = []
        for p, a in vector.items():
            if p == 2:
                continue
            lo, hi = a - 1, a + int(core % p != 0)
            if lo <= 0 <= hi:
                continue
            count = sum(frequency[height, p, b] for b in range(lo, hi + 1))
            choices.append((count, p, lo, hi))
        anchor = min(choices)[1:] if choices else None
        anchors.append(anchor)
        required_prime = anchor[0] if anchor else 0
        by_height[height][required_prime].append(i)
        for p, a in vector.items():
            if p != 2:
                indexed[height, p, a][required_prime].append(i)

    for i, (left, left_powers, v) in enumerate(cores):
        height = v.get(2, 0)
        if anchors[i]:
            p, lo, hi = anchors[i]
            tables = (indexed.get((height, p, b), {}) for b in range(lo, hi + 1))
        else:
            tables = (by_height[height],)
        left_powers = dict(left_powers)
        possible_anchors = [0] + [q for q in v if q != 2]
        for table in tables:
            for q in possible_anchors:
                for j in table.get(q, ()):
                    if i >= j:
                        continue
                    right, right_powers, w = cores[j]
                    if any(left_powers.get(p) == z for p, z in right_powers):
                        continue
                    if any(abs(a - w.get(p, 0)) > 1 for p, a in v.items()):
                        continue
                    if any(abs(b - v.get(p, 0)) > 1 for p, b in w.items()):
                        continue
                    if any(v.get(p, 0) < w.get(p, 0) for p in left_powers):
                        continue
                    if any(v.get(p, 0) > w.get(p, 0) for p, _ in right_powers):
                        continue
                    primes = v.keys() | w.keys()
                    a = left * prod(p for p in primes if v.get(p, 0) < w.get(p, 0))
                    b = right * prod(p for p in primes if v.get(p, 0) > w.get(p, 0))
                    yield min(a, b), max(a, b)


def check_pairs(pairs):
    tested = witnesses = 0
    for a, b in pairs:
        h = gcd(a, b)
        left, right = dict(factors(a)), dict(factors(b))
        index = abundancy(a)
        if (a % 2 == 0 or b % 2 == 0 or a >= b or index != abundancy(b)
                or any(e == right.get(p) for p, e in left.items())):
            raise ArithmeticError("Invalid primitive odd friendly pair")
        u, v = a // h, b // h
        target = index / abundancy(h)
        for w in (v - u, v + u):
            tested += 1
            extra = complete(w, target)
            if extra is not None:
                x, y, z = sorted((a * extra, b * extra, h * extra * w))
                if x + y != z or not abundancy(x) == abundancy(y) == abundancy(z):
                    raise ArithmeticError("Invalid reconstructed witness")
                print("Witness", x, y, z, flush=True)
                witnesses += 1
    print(f"Primitive pairs {len(pairs)}, complementary entries {tested}, witnesses {witnesses}",
          flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--core-limit", type=int, default=10**11)
    parser.add_argument("--height-search", nargs=2, metavar=("EXECUTABLE", "HEIGHT"),
                        help="also check larger cores up to this integer height")
    args = parser.parse_args()
    if args.core_limit < 1:
        parser.error("the core limit must be positive")
    cores = squarefull_cores(args.core_limit)
    print(f"Odd squarefull cores {len(cores)}", flush=True)
    check_pairs(set(small_core_pairs(cores)))
    if args.height_search:
        executable, height = args.height_search
        output = subprocess.check_output([executable, height, str(args.core_limit)], text=True)
        check_pairs({tuple(map(int, line.split())) for line in output.splitlines()})


if __name__ == "__main__":
    main()
