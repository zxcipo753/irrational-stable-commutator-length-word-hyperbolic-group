#!/usr/bin/env python3
"""Finite checks for irrational stable commutator length in a hyperbolic group.

Run from any directory. A copy of the two words is included for standalone use.
If main.tex is present next to this file, also compare the two printed words.
The group, surface and limiting arguments are proved in the text.
"""

import re
from fractions import Fraction as F
from itertools import combinations
from math import gcd, isqrt
from pathlib import Path

A = "abbbabaaabbaabaabababbaabbbbbbbaababaababbabaabbbababaaababaabbaabaaabbababababa"
B = "bbababbbbabbbbbaabbaaababaaabaabbabbaabbabbbabaabaaaaaababbabbaaaaaabaabbbaaabbab"
P, R = 119, 120
D = P * R
H = 3358
RAD = 1640


def require(condition, explanation):
    if not condition:
        raise AssertionError(explanation)


def inverse(word):
    return word[::-1].swapcase()


def common_prefix(x, y):
    for i, (c, d) in enumerate(zip(x, y)):
        if c != d:
            return i
    return min(len(x), len(y))


def check_words():
    proof = Path(__file__).resolve().with_name("main.tex")
    if proof.exists():
        pairs = re.findall(
            r"^([AB]) = ([ab]+)$", proof.read_text(encoding="utf-8"), re.MULTILINE
        )
        require(pairs == [("A", A), ("B", B)], "word mismatch with main.tex")
        print("The two words agree with main.tex.")
    for letter, word in zip("ab", (A, B)):
        require(set(word) == {"a", "b"}, "positive alphabet")
        require(word[0] == word[-1] == letter, "first and last letters")
    counts = tuple(tuple(w.count(c) for w in (A, B)) for c in "ab")
    require(counts == ((40, 41), (40, 40)), "incidence matrix")
    require((len(A), len(B)) == (80, 81), "block lengths")
    windows = [w[i : i + 10] for w in (A, B) for i in range(len(w) - 9)]
    require(len(set(windows)) == len(windows) == 143, "window uniqueness")
    shortest, longest = sorted((len(A), len(B)))
    require(shortest + 2 > longest, "a block cannot meet three blocks")
    require(shortest >= 2 * 10, "one of the two overlaps contains a full window")
    # Also test every possible shifted occurrence across a single join.
    for x in (A, B):
        for y in (A, B):
            for offset in range(1, len(x)):
                require(not (x + y).startswith((A, B), offset), "false block start")
    print("Block lengths 80, 81. All 143 length-ten windows are distinct.")

    relators = ("taT" + inverse(A), "tbT" + inverse(B))
    require(tuple(map(len, relators)) == (83, 84), "relator lengths")
    rotations = []
    for rel in relators:
        require(
            all(c != d.swapcase() for c, d in zip(rel, rel[1:] + rel[:1])),
            "cyclic reduction",
        )
        for w in (rel, inverse(rel)):
            rotations.extend(w[i:] + w[:i] for i in range(len(w)))
    require(len(rotations) == len(set(rotations)) == 334, "indexed rotations")
    largest = 0
    num_pairs = 0
    for x, y in combinations(rotations, 2):
        length = common_prefix(x, y)
        require(6 * length < min(len(x), len(y)), "C'(1/6) violation")
        largest = max(largest, length)
        num_pairs += 1
    require(largest == 9 and num_pairs == 55611, "overlap count")
    print(f"C'(1/6) holds for H. Checked {num_pairs} pairs, maximum overlap {largest}.")

    # The proper powers on the central side preclude the same test for G.
    for base, exponent, torus in (("az", P, "pqPQ"), ("bz", R, "rsRS")):
        rel = base * exponent + inverse(torus)
        overlap = common_prefix(rel, rel[2:] + rel[:2])
        require(
            overlap == 2 * (exponent - 1) and 6 * overlap >= len(rel),
            "overlap of the attaching relator with its two-letter shift",
        )

    balanced = "a" * P + inverse(relators[0]) * 39 + relators[1] * 40
    require(len(balanced) == 2 * H, "balanced word length")
    require(
        all(balanced.count(c) == balanced.count(c.upper()) for c in "abt"),
        "exponent sums of the balanced word",
    )
    # Exponent rows in a,b,z. The remaining generator coordinates vanish.
    rows = [
        tuple(w.count(c) - w.count(c.upper()) for c in "abz")
        for w in (*relators, "az" * P, "bz" * R)
    ]
    certificate = tuple(-39 * x + 40 * y + z for x, y, z in zip(*rows[:3]))
    require(certificate == (0, 0, 119), "integral commutator subgroup certificate")
    require(
        all((x + 2 * y - 2 * z) % P == 0 for x, y, z in rows) and gcd(2, P) == 1,
        "cyclic quotient detecting the order of z",
    )
    print(f"The balanced word has length {2 * H}, giving genus at most {H}.")
    return counts


# Exact arithmetic in Q(sqrt(1640)). Pairs stand for x + y sqrt(1640).
def pair(t):
    return t if isinstance(t, tuple) else (F(t), F(0))


def add(a, b):
    x, y = pair(a)
    u, v = pair(b)
    return x + u, y + v


def mul(a, b):
    x, y = pair(a)
    u, v = pair(b)
    return x * u + RAD * y * v, x * v + y * u


def sub(a, b):
    return add(a, mul(-1, b))


def positive(a):
    x, y = pair(a)
    if y == 0:
        return x > 0
    if y > 0:
        return x >= 0 or RAD * y * y > x * x
    return x > 0 and x * x > RAD * y * y


def check_arithmetic(matrix):
    require(isqrt(RAD) == 40 and 40**2 < RAD < F(81, 2) ** 2, "radical bounds")
    root = (F(0), F(1))
    rho = mul(root, F(1, 40))
    lam = sub(40, root)
    alpha = sub(41, root)
    require(positive(sub(rho, 1)) and positive(sub(2, rho)), "rho interval")
    require(positive(mul(-1, lam)) and positive(add(lam, F(1, 2))), "contraction")
    require(positive(alpha) and positive(sub(1, alpha)), "interior optimum")
    require(mul(alpha, add(1, rho)) == rho, "zero discrepancy")
    for i, v in enumerate((1, mul(-1, rho))):
        require(
            sub(matrix[0][i], mul(rho, matrix[1][i])) == mul(lam, v), "left eigenvector"
        )
    ends = 2 * max(len(A), len(B)) * 2
    factor_bound = 2 * ends
    block_bound = factor_bound + 2
    defect = 4 * 3
    penalty = defect * block_bound
    require(
        (ends, factor_bound, block_bound, penalty) == (324, 648, 650, 7800),
        "discrepancy estimates",
    )
    slope = F(1, P) - F(1, R)
    require(slope == F(1, 14280) and F(P, 2) * slope == F(1, 240), "attaching slopes")
    require(positive(sub(mul(add(1, rho), F(1, penalty)), slope)), "strict global minimum")
    value = mul(F(P, 2), add(1, add(mul(F(1, P), alpha), mul(F(1, R), sub(1, alpha)))))
    require(value == (F(14440, 240), F(-1, 240)), "exact final value")
    require(
        positive(sub(value, F(59997, 1000))) and positive(sub(60, value)),
        "rational enclosure",
    )
    print("Eigenvector, discrepancy bounds, slope comparison and irrational value pass.")
    return rho, lam, alpha, value


def check_covers(matrix, rho, lam, alpha, value):
    require(gcd(P, R) == 1 and D == 14280, "connected cyclic cover")
    require(D // gcd(D, R) == P and D // gcd(D, P) == R, "orders of residues")
    # The following finite depth tests supplement the all-depth proof.
    a, b = 1, 0
    power = pair(1)
    for j in range(1, 65):
        a, b = tuple(row[0] * a + row[1] * b for row in matrix)
        length = a + b
        power = mul(power, lam)
        require(a > 0 and b > 0 and length >= 80**j, "positive growth")
        require(sub(a, mul(rho, b)) == power, "discrepancy recurrence")
        require(
            mul(sub(F(a, length), alpha), mul(length, add(1, rho))) == power,
            "letter proportion",
        )
        u, v, n = P * a, P * b, P * length
        last = (-u * R - v * P) % D
        require((u * R + v * P + last) % D == 0, "boundary relation")
        require(last == (P * b) % D, "signed exterior residue")
        ext = gcd(last, D)
        require(ext == P * gcd(R, b), "number of exterior components")
        tori_u, tori_v = u * gcd(D, R), v * gcd(D, P)
        require(tori_u * P == D * u and tori_v * R == D * v, "total covering degrees")
        exterior_degree = D // ext
        require(ext * exterior_degree * n == P * D * length, "exterior exponent in z")
        cost = D * (n + 2 * H - 1) + tori_u + tori_v
        require((cost + ext) % 2 == 0, "integral one-boundary genus")
        ratio = F(cost + ext, 2 * D * length)
        expanded = (
            F(P, 2) * (1 + F(a, P * length) + F(b, R * length))
            + F(2 * H - 1, 2 * length)
            + F(ext, 2 * D * length)
        )
        require(ratio == expanded, "covered Euler characteristic")
        require(positive(sub(ratio, value)), "finite estimate lies above the limit")
        require(
            positive(sub(add(value, F(240 * H + 1, 240 * length)), ratio)),
            "upper error estimate",
        )
    print("Cover orders pass. Exact finite checks for depths 1 through 64 pass.")


def main():
    matrix = check_words()
    check_covers(matrix, *check_arithmetic(matrix))
    print("PASS. The finite checks agree with (14440 - sqrt(1640))/240.")


if __name__ == "__main__":
    main()
