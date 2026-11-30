"""Check common repunits up to 10^35 using Theorems 2–4 of Bennett–Garbuz–Marten."""
from math import gcd, isqrt


def repunit(base, length):
    return (base**length - 1) // (base - 1)


def integer_root(value, degree):
    """Return the floor of the positive real root, using integer arithmetic."""
    if degree == 2:
        return isqrt(value)
    root = 1 << ((value.bit_length() + degree - 1) // degree)
    while True:
        next_root = ((degree - 1) * root + value // root**(degree - 1)) // degree
        if next_root >= root:
            return root
        root = next_root


def covered_lengths(longer, shorter):
    return (longer <= 5
            or (longer == shorter + 1 and shorter <= 17)
            or (longer <= 50 and gcd(longer - 1, shorter - 1) > 1)
            or (shorter == 3 and longer in (6, 8)))


def common_repunits(limit, use_theorems):
    # R_m(2) = 2^m - 1 is the least value of length m.
    max_length = (limit + 1).bit_length() - 1
    # Discard a residue only if R_m(x) cannot equal any R_n(y) modulo 63.
    modulus = 63
    residues = [tuple(0 for _ in range(modulus))]
    for _ in range(max_length):
        residues.append(tuple((base * previous + 1) % modulus
                              for base, previous in enumerate(residues[-1])))
    matches = set()
    for longer in range(4, max_length + 1):
        max_base = integer_root(limit, longer - 1)
        for shorter in range(3, longer):
            if use_theorems:
                if covered_lengths(longer, shorter):
                    continue
                # Theorem 3 classifies all pairs with larger base <= 10^5.
                if repunit(100_001, shorter) > limit:
                    continue
            attainable = set(residues[shorter])
            for first in range(2, min(max_base + 1, modulus + 2)):
                if residues[longer][first % modulus] not in attainable:
                    continue
                for base in range(first, max_base + 1, modulus):
                    value = repunit(base, longer)
                    if value > limit:
                        break
                    # y^(n-1) < R_n(y) < (y+1)^(n-1) for n >= 3.
                    partner = integer_root(value, shorter - 1)
                    if use_theorems and partner <= 100_000:
                        continue
                    if partner > base and repunit(partner, shorter) == value:
                        matches.add((value, base, longer, partner, shorter))
    return matches


if __name__ == "__main__":
    expected = {(31, 2, 5, 5, 3), (8191, 2, 13, 90, 3)}
    if common_repunits(10_000, use_theorems=False) != expected:
        raise ArithmeticError("Small unrestricted search failed")
    extra = common_repunits(10**35, use_theorems=True)
    if extra:
        raise ArithmeticError(f"Additional common repunits: {sorted(extra)}")
    print("Common repunits through 10^35:", sorted(expected))
