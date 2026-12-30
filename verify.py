#!/usr/bin/env python3
"""Exact finite checks for algebraic stable commutator length.

Uses only the Python standard library. If main.tex is present alongside this
file, compare the printed substitutions, radical table and factored cubic rows.
Topology, the general existence argument and the limits are proved in the paper.
"""

import re
from fractions import Fraction as F
from itertools import combinations, product
from math import gcd, isqrt
from pathlib import Path


SOURCE = Path(__file__).resolve().with_name("main.tex")
TEX = SOURCE.read_text(encoding="utf-8") if SOURCE.is_file() else None


def inverse(word):
    return word[::-1].swapcase()


# Integral substitutions for the general filling criterion.
CUBIC = (
    "accbcbccababbccbccabcccacbcbcbacacbcacbacaacbbbccbccccababbcbcbaacacaacbacbcaacbcbcbbcabbbbbaaabbbacbcaccababbbacbacbccaaccabcccabcaaaccacbcabcbaacccbacabcbbbbcaacabbccaaaaabcccaccaccbcbbccbbcbcbccacbcbabbbccbbcacaabcacbcabcbcabccccbccaacbccaabcbbbcaccbbcbaccaabbbacbbcbccbcccbacca",
    "bcbcabcabbbbbcccccaaccbaccbbcbabbcacabbbcbcccbababcbcccbacbccbccabccabcabaabbcbaaaaccaabcbccabbbccbbababbcabbcaacbacaccccbacabccbcbccbccaccacabbbbaaabbaacbbbbcccbccbacaacacbccccababbaacbbcacbbaccacacccccccaabccbaacaccabcccb",
    "cbccabcacbacacbccccbaccabccbcccbbccaaacbbabaccccbcccababcbacaabbbbbbbbcbcbaaaccaccaabacbcbcbacbaabbcbccabcbbcbccbabbacacbaaccbaacbccbccbbcbbaabbcccbbcacacaccbcbcaabcabcabcacaacc",
)
# M = sum coeffs[i] T^i, where the superdiagonal shift has T[d-1,0]=2.
# The second entry is the internal window length.
DATA = {
    2: ((256, 181), 32),
    3: ((73, 58, 46), 12),
    4: ((89, 75, 63, 53), 20),
    5: ((71, 62, 54, 47, 41), 20),
    6: ((843, 751, 669, 596, 531, 473), 20),
}


def check(ok, claim):
    if not ok:
        raise AssertionError(claim)


def radical_field(d):
    """Elements of Q[r]/(r^d-2), with a certified interval for r > 0."""
    # Eisenstein's criterion at 2 applies to X^d - 2.
    scale = 10 ** 260
    lo, hi = scale, 2 * scale
    target = 2 * scale ** d
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if mid ** d < target:
            lo = mid
        else:
            hi = mid
    check(lo ** d < target < hi ** d, "strict isolator")
    lower, upper = F(lo, scale), F(hi, scale)
    fine = [(lower ** i, upper ** i) for i in range(d)]
    if d == 3:
        a, b = F(1259921, 10**6), F(1259922, 10**6)
        check(a ** 3 < 2 < b ** 3, "cubic coarse isolator")
        coarse = [(a ** i, b ** i) for i in range(d)]
    else:
        coarse = fine

    class R:
        __slots__ = ("c",)

        def __init__(self, a=0):
            if isinstance(a, R):
                self.c = a.c
            elif isinstance(a, (tuple, list)):
                check(len(a) == d, "field dimension")
                self.c = tuple(map(F, a))
            else:
                self.c = (F(a),) + (F(0),) * (d-1)

        def __add__(self, y):
            return R(tuple(a + b for a, b in zip(self.c, R(y).c)))

        __radd__ = __add__

        def __neg__(self):
            return R(tuple(-a for a in self.c))

        def __sub__(self, y):
            return self + (-R(y))

        def __rsub__(self, y):
            return R(y) + (-self)

        def __mul__(self, y):
            if isinstance(y, (int, F)):
                return R(tuple(a * y for a in self.c))
            out = [F(0)] * d
            for i, a in enumerate(self.c):
                for j, b in enumerate(y.c):
                    if a and b:
                        out[(i+j) % d] += a * b * (2 if i+j >= d else 1)
            return R(out)

        __rmul__ = __mul__

        def __truediv__(self, scalar):
            return self * (F(1) / scalar)

        def __pow__(self, n):
            check(isinstance(n, int) and n >= 0, "nonnegative exponent")
            out = R(1)
            for _ in range(n):
                out *= self
            return out

        def __eq__(self, y):
            return self.c == R(y).c

        def bounds(self, short=False):
            a = b = F(0)
            for coeff, (x, y) in zip(self.c, coarse if short else fine):
                if coeff < 0:
                    x, y = y, x
                a += x * coeff
                b += y * coeff
            return a, b

        def abs_bound(self, short=False):
            a, b = self.bounds(short)
            return max(abs(a), abs(b))

    rho = R([0, 1] + [0] * (d-2))
    check(rho ** d == 2, "field reduction")
    return R, rho


def dot(x, y):
    check(len(x) == len(y), "dot dimensions")
    return sum(a*b for a, b in zip(x, y))


def mm(A, B):
    cols = list(zip(*B))
    return [[dot(r, c) for c in cols] for r in A]


def mv(A, v):
    return [dot(r, v) for r in A]


def vm(v, A):
    return [dot(v, c) for c in zip(*A)]


def eye(d):
    return [[int(i == j) for j in range(d)] for i in range(d)]


def add(*mats):
    return [[sum(entries) for entries in zip(*rows)] for rows in zip(*mats)]


def scale(A, s):
    return [[v*s for v in row] for row in A]


def power(A, n):
    R = eye(len(A))
    for _ in range(n):
        R = mm(R, A)
    return R


def word_data(M):
    """Deterministic integer shuffle for the supplementary examples."""
    abc = "abcdef"[:len(M)]
    state = 101
    words = []
    for i, c in enumerate(abc):
        letters = list("".join(x*(M[j][i] - 2*(j == i))
                               for j, x in enumerate(abc)))
        for j in range(len(letters)-1, 0, -1):
            state = (state * 48271) % 2147483647
            k = state % (j+1)
            letters[j], letters[k] = letters[k], letters[j]
        words.append(c + "".join(letters) + c)
    return tuple(words)


def check_words(M, w0):
    d = len(M)
    abc = "abcdef"[:d]
    words = CUBIC if d == 3 else word_data(M)
    counts = [[w.count(x) for w in words] for x in abc]
    check(counts == M, "incidence matrix")
    check(all(set(w) == set(abc) and w[0] == w[-1] == c
              for c, w in zip(abc, words)), "alphabet and endpoints")
    L, m = max(map(len, words)), min(map(len, words))
    check(2 <= w0 and 3*w0 <= m and L < 2*m, "alignment lengths")
    windows = [w[i:i+w0] for w in words for i in range(len(w)-w0+1)]
    check(len(set(windows)) == len(windows), "internal window collision")
    rels = ["t"+x+"T"+inverse(w) for x, w in zip(abc, words)]
    check(all(all(x != y.swapcase() for x, y in zip(r, r[1:]+r[:1]))
              for r in rels), "cyclic reduction")

    # Prefix injection proves the simultaneous strict bound for every pair,
    # including shifts from a single cyclic relator. For the cubic find the
    # exact maximum by checking a collision one symbol earlier.
    width = 12 if d == 3 else 2*w0 + 3
    check(6*(width-1) < min(map(len, rels)), "strict overlap threshold")
    prefixes = set()
    for r in rels:
        for s in (r, inverse(r)):
            cyclic = s + s[:width-1]
            for j in range(len(s)):
                w = cyclic[j:j+width]
                check(w not in prefixes, "two shifts share a forbidden prefix")
                prefixes.add(w)
    check(len(prefixes) == 2*sum(map(len, rels)), "all shifts counted")
    if d == 3:
        check((len(windows), len(prefixes)) == (648, 1380), "cubic counts")
        check(len({w[:11] for w in prefixes}) < 1380, "overlap 11 attained")
        if TEX is not None:
            blocks = re.findall(r"^([abc]) -> ([abc]+(?:\n     [abc]+)*)$", TEX, re.M)
            check([key for key, _ in blocks] == list("abc"), "printed cubic labels")
            listed = tuple("".join(block.split()) for _, block in blocks)
            check(listed == CUBIC, "cubic substitution differs from main.tex")
        b = [19, -13, -14]
        check(mv(add(eye(3), scale(M, -1)), b) == [30, 0, 0], "homology")
        balanced = "a"*30 + "".join((inverse(r) if y > 0 else r)*abs(y)
                                    for r, y in zip(rels, b))
        check(len(balanced) == 2*5442, "genus bound")
        check(all(balanced.count(x) == balanced.count(x.upper()) for x in "abct"),
              "relator certificate")
    print("d=%d: lengths %d..%d, %d unique windows, %d distinct shift prefixes" %
          (d, m, L, len(windows), len(prefixes)))
    return 2*(4*L+2)


def matrix_data(d, coeffs, rho, R):
    T = [[int(j == i+1) for j in range(d)] for i in range(d)]
    T[-1][0] = 2
    check(power(T, d) == scale(eye(d), 2), "shift identity")
    M = add(*(scale(power(T, i), c) for i, c in enumerate(coeffs)))
    mu = sum(c*(rho**i) for i, c in enumerate(coeffs))
    check(mu.bounds()[0] > 1, "dominant eigenvalue")
    check(all(x > 0 for row in M for x in row), "positive integral matrix")
    if d == 3:
        check(M == power(add(eye(3), T, power(T, 2)), 4), "cubic matrix")
        check(mu == (1+rho+rho**2)**4, "cubic scalar")
    # P[i,j] = rho^(i-j)/d, so P has rank one.
    v = [(rho-1)*rho**i for i in range(d)]
    row = [R(1)] + [rho**(d-i)/2 for i in range(1, d)]
    P = [[rho**i * x/d for x in row] for i in range(d)]
    check(sum(v) == 1 and min(x.bounds()[0] for x in v) > 0, "positive v")
    check(all(x.bounds()[0] > 0 for r in P for x in r), "positive P")
    check(mm(P, P) == P and mv(P, v) == v, "projection")
    check(mm(T, P) == mm(P, T) == scale(P, rho), "compatibility")
    check(mv(M, v) == [mu*x for x in v], "right eigenvector")
    B = add(M, scale(P, -mu))
    check(mm(B, P) == mm(P, B) == scale(eye(d), 0), "cross terms")
    bound = F(1, 8) if d == 3 else F(1, 2)
    norm = max(sum(x.abs_bound(True) for x in col) for col in zip(*B))
    check(norm < bound, "induced column contraction")
    return T, M, v, bound


def check_covers(genera):
    # For huge degrees work with affine permutations (a,b): x -> ax+b.
    # Represent the inverse reflection by itself. Composition is left after right.
    def compose(f, g, modulus):
        a, b = f
        c, e = g
        return (a*c) % modulus, (a*e+b) % modulus

    for genus in genera:
        degree = 2*genus-1
        check(degree > 0 and gcd(2, degree) == 1, "odd degree")
        perm = (1, 0)
        for g in [(1, 1), (-1, 0), (1, -1), (-1, 0)]:
            perm = compose(perm, g, degree)
        check(perm == (1 % degree, 2 % degree), "boundary translation")
        check(gcd(perm[1], degree) == 1, "one boundary cycle")
        check(1-2*genus == -degree, "covered Euler characteristic")


def criterion(v, s, k, h, C, h0=1):
    check(all(type(x) is int and x > 0 for x in k+h), "positive integral weights")
    low, high = s.bounds()
    check(0 < low <= high and 2*h0-3 < 2*low <= 2*high <= 2*h0-1,
          "minimal genus at z")
    check_covers([h0] + h)
    errors = [b-s*a for a, b in zip(k, h)]
    check(dot(errors, v) == 0, "exact target on frequency vector")
    E = max(x.abs_bound() for x in errors)
    check(E*C <= 1, "penalty comparison")
    return E


def check_depths(M, v, k, h, s, E):
    u = [30, 0, 0]
    for j in range(65):
        b, n = sum(u), dot(k, u)
        check(b >= 30*177**j and n >= min(k)*b, "degree growth")
        disc = sum((x-b*y).abs_bound() for x, y in zip(u, v))
        check(disc <= F(60, 2**j), "discrepancy decay")
        genus = 5442 + dot(h, u)
        cost = b + 2*5442 - 1 + dot([2*x-1 for x in h], u)
        check(cost == 2*genus-1, "Euler characteristic")
        gap = genus - s*n
        bottom, top = gap.bounds()
        check(bottom >= F(1, 2), "lower bound on the constructed surface")
        check(top <= 5442 + F(60, 2**j)*E, "upper error bound")
        u = mv(M, u)


def check_signed_costs(v, k, s, C):
    """Test only the numerical inequality, without assuming realizability."""
    # For this example h and h0 are all one. With a fixed rational
    # enclosure of v, use lower bounds on the true L1 discrepancy.
    freq = [x.bounds(short=True) for x in v]
    slow, shigh = s.bounds(short=True)
    tested = 0
    for u in product(range(-5, 6), repeat=3):
        total = sum(u)
        error = F(0)
        for x, (lo, hi) in zip(u, freq):
            a, b = sorted((total*lo, total*hi))
            error += max(0, a-x, x-b)
        for seam in (-1, 0, 1):
            m = dot(k, u) + seam
            cost = total + error/C + sum(map(abs, u)) + abs(seam)
            check(cost >= 2*m*(shigh if m >= 0 else slow), "signed cost inequality")
            tested += 1
    check(tested == 3993, "signed test grid")
    print("  Small cubic: 3993 signed cost comparisons pass.")


def prefix_counts(images, M):
    """Compare actual positive suffixes with the count-vector recurrence."""
    letters = "abc"[:len(images)]
    fixed = images[0]
    while len(fixed) < 256:
        fixed = "".join(images[letters.index(c)] for c in fixed)
    expanded = ""
    old = [0] * len(images)
    for length, c in enumerate(fixed[:256], start=1):
        i = letters.index(c)
        expanded += images[i]
        check(expanded.startswith(fixed[:length]), "fixed prefix")
        suffix = expanded[length:]
        counts = [suffix.count(x) for x in letters]
        check(counts == [x + M[j][i] - (i == j) for j, x in enumerate(old)],
              "positive suffix counts")
        yield i, counts
        old = counts


def check_cubic(rho, M, v, C):
    N = 65536
    t = N + 2
    # Invert t-rho^2 by multiplying by t^2 + t*rho^2 + rho^4.
    s = (t*t + t*rho**2 + rho**4)/(t**3-4)
    k, h = [N, N, N+1], [1, 1, 1]
    check(C == 2252 and C < N, "cubic penalty")
    low, high = (C*(1-v[2])-v[2]).bounds(short=True)
    check(1322 < low <= high < 1323, "threshold for the all-genus-one test")
    check(v[2] == 2-rho**2 and s*(N+v[2]) == 1, "cubic value")
    check((t*s-1)**3 == 4*s**3, "cubic equation")
    check((t*s-1)**2 == 2*rho*s**2, "recover the field generator")
    E = criterion(v, s, k, h, C)
    check_depths(M, v, k, h, s, E)
    last = 0
    for i, counts in prefix_counts(CUBIC, M):
        degree = dot(k, counts)
        check(degree-last == dot(k, [row[i] for row in M])-k[i] > 0,
              "positive bounded step")
        last = degree
        genus = 1 + dot(h, counts)
        low, high = (genus-s*degree).bounds()
        check(F(3, 4) < low <= high < F(5, 4), "prefix genus and rounding")
    print("  Cubic prefixes of lengths 1..256 pass.")
    # Check even the weaker coefficient 1/27000 on this particular grid.
    check_signed_costs(v, k, s, 27000)
    print("  13 generators: scl(z) = 1/(65538 - 4^(1/3)); depths 0..64 pass.")


def check_other_targets(rho, T, M, v, C):
    # For s=a/q - b*rho, use qS=aI-bqT, including negative entries.
    for a, q, b, h0 in [(63, 50, 1, 1), (3, 1, 1, 3), (7, 3, 0, 3)]:
        s = a*rho**0/q - b*rho
        row = vm([1, 1, 1], power(M, 9))
        k = [q*x for x in row]
        h = vm(row, add(scale(eye(3), a), scale(T, -b*q)))
        E = criterion(v, s, k, h, C, h0)
        check_depths(M, v, k, h, s, E)
    print("  Signed matrix coefficients and targets 63/50 - rho, 3 - rho, 7/3 pass.")


def check_field(d):
    coeffs, window = DATA[d]
    R, rho = radical_field(d)
    T, M, v, bound = matrix_data(d, coeffs, rho, R)
    C = check_words(M, window)
    if d == 3:
        check_cubic(rho, M, v, C)
        check_other_targets(rho, T, M, v, C)
    # First passing depth in the printed family. Search using integers only.
    old_depth = {2: 19, 3: 6, 4: 19, 5: 19, 6: 23}[d]
    w = [1]*d
    for depth in range(1, old_depth+1):
        w = vm(w, M)
        h = vm(w, T)
        if all((C*y-1)**d <= 2*(C*x)**d <= (C*y+1)**d for x, y in zip(w, h)):
            break
    else:
        raise AssertionError("no passing weight rows")
    k = [4*x for x in w]
    if TEX is not None:
        coeff_text = ", ".join(map(str, coeffs))
        row = f"{d} & {coeff_text} & {window} & {depth} & {3*d+4} " + r"\\"
        check(TEX.splitlines().count(row) == 1, "table row differs from main.tex")
    s = rho/4
    E = criterion(v, s, k, h, C)
    check(E < 4*bound**depth, "prescription estimate")
    check((4*s)**d == 2, "radical prescription")
    if d == 3:
        if TEX is not None:
            entry = r"w=\one M^3,\qquad k=4w,\qquad h=wT"
            check(TEX.count(entry) == 1, "factored cubic rows")
        check(depth == 3 and w == [13487761, 10705243, 8496757], "cubic power")
        check_depths(M, v, k, h, s, E)
    # Keep the larger examples as independent regression checks.
    conservative = 12*(8*max(map(sum, zip(*M)))+2)
    check(8*conservative*bound**old_depth < 1, "conservative exponent")
    e = vm([1]*d, power(M, old_depth))
    k, h = [4*x for x in e], vm(e, T)
    E = criterion(v, s, k, h, C)
    check(E < 4*bound**old_depth and 2*E*conservative < 1, "large rows")
    if d == 3:
        check(k == [567417103045924, 450359253139924, 357450376098964], "cubic k")
        check(h == [178725188049482, 141854275761481, 112589813284981], "cubic h")
        check_depths(M, v, k, h, s, E)
    print("  2^(1/%d)/4: first passing r=%d, also checked r=%d." % (d, depth, old_depth))


def check_rational_search():
    """Two explicit candidates with P the constant two-by-two projection."""
    def candidate(N):
        # For even N take M = NP. Thus mu=N, B=0 and the column
        # bounds follow from the entry bounds. Inspect the actual lengths.
        if N <= 1 or N % 2:
            return None
        M = [[N//2]*2 for _ in range(2)]
        if any(not 9*N < 20*x < 11*N for row in M for x in row):
            return None
        lengths = list(map(sum, zip(*M)))
        w = N // 32
        denominator = F(9, 10)*N - 2 - 2*w
        if (min(M[i][i] for i in range(2)) < 2 or w < 2
                or 3*w > min(lengths) or max(lengths) >= 2*min(lengths)
                or denominator <= 0 or F(11*N, 20)/denominator >= F(3, 4)
                or F(22*N, 10)**2 * F(3, 4)**(w-2) >= 1
                or 6*(2*w+3) >= F(9*N, 10)):
            return None
        return M

    N = 4096
    M = candidate(N)
    check(candidate(64) is None and M is not None, "candidate rejection and acceptance")
    check(mm(M, M) == scale(M, N), "rational projection")
    C = check_words(M, N//32)
    # Rational constants in the same exact arithmetic as the radical tests.
    Scalar, _ = radical_field(2)
    for numerator in [1, 3, 5]:
        s = Scalar(numerator)/2
        v = [Scalar(1)/2]*2
        k, h = [2*N]*2, [numerator*N]*2
        E = criterion(v, s, k, h, C, (numerator+1)//2)
        check(E == 0, "exact half-integer endpoint")
    print("  Rational search rejects N=64 and accepts N=4096. Half-integer tests pass.")


def check_free_family():
    # Test hypotheses and substitutions into the published formulas.
    # Python does not prove the free-group scl formula.
    prev = F(0)
    for n in range(3, 129):
        check(gcd(n, n-1) == 1 and n > 1 > 0 > 1-n, "Calegari signs")
        check(F(n-1, n) > F(1, n), "Calegari Proposition 4.5, case 2")
        w = "AcBCd" + "a"*n + "b"*n + "A"*(n-1) + "B"*(n-1) + "D"
        check(all(w.count(x) == w.count(x.upper()) for x in "abcd"), "balanced")
        check(all(x != y.swapcase() for x, y in zip(w, w[1:]+w[:1])), "reduced")
        chain = 1 - (F(1, n) + F(1, n))/2
        shift = chain + 2*F(1, 2) + F(1, 2)
        check(prev < shift == F(5, 2)-F(1, n) < F(5, 2), "accumulation shifts")
        prev = shift
    print("Free-factor parameter checks for n=3..128 pass.")


# The eight-generator example has two different central attaching powers.
A = "abbbabaaabbaabaabababbaabbbbbbbaababaababbabaabbbababaaababaabbaabaaabbababababa"
B = "bbababbbbabbbbbaabbaaababaaabaabbabbaabbabbbabaabaaaaaababbabbaaaaaabaabbbaaabbab"
P, R = 119, 120
D = P * R
H = 3358
RAD = 1640


def common_prefix(x, y):
    for i, (c, d) in enumerate(zip(x, y)):
        if c != d:
            return i
    return min(len(x), len(y))


def quadratic_words():
    if TEX is not None:
        pairs = re.findall(
            r"^([AB]) = ([ab]+)$", TEX, re.MULTILINE
        )
        check(pairs == [("A", A), ("B", B)], "word mismatch with main.tex")
        print("The two words agree with main.tex.")
    for letter, word in zip("ab", (A, B)):
        check(set(word) == {"a", "b"}, "positive alphabet")
        check(word[0] == word[-1] == letter, "first and last letters")
    counts = tuple(tuple(w.count(c) for w in (A, B)) for c in "ab")
    check(counts == ((40, 41), (40, 40)), "incidence matrix")
    check((len(A), len(B)) == (80, 81), "block lengths")
    windows = [w[i : i + 10] for w in (A, B) for i in range(len(w) - 9)]
    check(len(set(windows)) == len(windows) == 143, "window uniqueness")
    shortest, longest = sorted((len(A), len(B)))
    check(shortest + 2 > longest, "a block cannot meet three blocks")
    check(shortest >= 3 * 10, "one of the two overlaps contains a full window")
    # Also test every possible shifted occurrence across a single join.
    for x in (A, B):
        for y in (A, B):
            for offset in range(1, len(x)):
                check(not (x + y).startswith((A, B), offset), "false block start")
    print("Block lengths 80, 81. All 143 length-ten windows are distinct.")

    relators = ("taT" + inverse(A), "tbT" + inverse(B))
    check(tuple(map(len, relators)) == (83, 84), "relator lengths")
    rotations = []
    for rel in relators:
        check(
            all(c != d.swapcase() for c, d in zip(rel, rel[1:] + rel[:1])),
            "cyclic reduction",
        )
        for w in (rel, inverse(rel)):
            rotations.extend(w[i:] + w[:i] for i in range(len(w)))
    check(len(rotations) == len(set(rotations)) == 334, "indexed rotations")
    largest = 0
    num_pairs = 0
    for x, y in combinations(rotations, 2):
        length = common_prefix(x, y)
        check(6 * length < min(len(x), len(y)), "C'(1/6) violation")
        largest = max(largest, length)
        num_pairs += 1
    check(largest == 9 and num_pairs == 55611, "overlap count")
    print(f"C'(1/6) holds for H. Checked {num_pairs} pairs, maximum overlap {largest}.")

    # The proper powers on the central side preclude the same test for G.
    for base, exponent, torus in (("az", P, "pqPQ"), ("bz", R, "rsRS")):
        rel = base * exponent + inverse(torus)
        overlap = common_prefix(rel, rel[2:] + rel[:2])
        check(
            overlap == 2 * (exponent - 1) and 6 * overlap >= len(rel),
            "overlap of the attaching relator with its two-letter shift",
        )

    balanced = "a" * P + inverse(relators[0]) * 39 + relators[1] * 40
    check(len(balanced) == 2 * H, "balanced word length")
    check(
        all(balanced.count(c) == balanced.count(c.upper()) for c in "abt"),
        "exponent sums of the balanced word",
    )
    # Exponent rows in a,b,z. The remaining generator coordinates vanish.
    rows = [
        tuple(w.count(c) - w.count(c.upper()) for c in "abz")
        for w in (*relators, "az" * P, "bz" * R)
    ]
    certificate = tuple(-39 * x + 40 * y + z for x, y, z in zip(*rows[:3]))
    check(certificate == (0, 0, 119), "integral commutator subgroup certificate")
    check(
        all((x + 2 * y - 2 * z) % P == 0 for x, y, z in rows) and gcd(2, P) == 1,
        "cyclic quotient detecting the order of z",
    )
    print(f"The balanced word has length {2 * H}, giving genus at most {H}.")
    return counts


# Exact arithmetic in Q(sqrt(1640)). Pairs stand for x + y sqrt(1640).
def pair(t):
    return t if isinstance(t, tuple) else (F(t), F(0))


def qadd(a, b):
    x, y = pair(a)
    u, v = pair(b)
    return x + u, y + v


def qmul(a, b):
    x, y = pair(a)
    u, v = pair(b)
    return x * u + RAD * y * v, x * v + y * u


def qsub(a, b):
    return qadd(a, qmul(-1, b))


def positive(a):
    x, y = pair(a)
    if y == 0:
        return x > 0
    if y > 0:
        return x >= 0 or RAD * y * y > x * x
    return x > 0 and x * x > RAD * y * y


def quadratic_arithmetic(matrix):
    check(isqrt(RAD) == 40 and 40**2 < RAD < F(81, 2) ** 2, "radical bounds")
    root = (F(0), F(1))
    rho = qmul(root, F(1, 40))
    lam = qsub(40, root)
    alpha = qsub(41, root)
    check(positive(qsub(rho, 1)) and positive(qsub(2, rho)), "rho interval")
    check(positive(qmul(-1, lam)) and positive(qadd(lam, F(1, 2))), "contraction")
    check(positive(alpha) and positive(qsub(1, alpha)), "interior optimum")
    check(qmul(alpha, qadd(1, rho)) == rho, "zero discrepancy")
    for i, v in enumerate((1, qmul(-1, rho))):
        check(
            qsub(matrix[0][i], qmul(rho, matrix[1][i])) == qmul(lam, v), "left eigenvector"
        )
    # The scalar discrepancy and the vector formulation share this M.
    # Use delta^(-1) = delta / 1640 to compute the projection exactly.
    diag = pair(F(1, 2))
    upper = qmul(root, F(41, 2*RAD))
    lower = qmul(root, F(40, 2*RAD))
    proj = [[diag, upper], [lower, diag]]
    mu = qadd(40, root)
    for i, j in product(range(2), repeat=2):
        square = qadd(*(qmul(proj[i][k], proj[k][j]) for k in range(2)))
        check(square == proj[i][j] and positive(square), "positive projection")
        other = qsub(int(i == j), proj[i][j])
        check(qsub(matrix[i][j], qmul(mu, proj[i][j])) == qmul(lam, other),
              "quadratic spectral decomposition")
    check(positive(qsub(upper, lower)), "larger absolute column sum")
    check(qmul(qsub(root, 40), qadd(diag, upper)) == pair(F(1, 2)),
          "transverse norm equals one half")
    ends = 2 * max(len(A), len(B))
    factor_bound = 2 * ends
    block_bound = factor_bound + 2
    defect = 2
    penalty = defect * block_bound
    check(
        (ends, factor_bound, block_bound, penalty) == (162, 324, 326, 652),
        "discrepancy estimates",
    )
    slope = F(1, P) - F(1, R)
    check(slope == F(1, 14280) and F(P, 2) * slope == F(1, 240), "attaching slopes")
    check(positive(qsub(qmul(qadd(1, rho), F(1, penalty)), slope)), "strict global minimum")
    s0 = qadd(1, qadd(qmul(F(1, P), alpha), qmul(F(1, R), qsub(1, alpha))))
    value = qmul(F(P, 2), s0)
    # Compare coefficients of u and v in the assigned central boundary sum.
    check(qsub(F(1, P), s0) == qadd(-1, qmul(slope, qsub(1, alpha))),
          "dual coefficient at U")
    check(qsub(F(1, R), s0) == qsub(-1, qmul(slope, alpha)),
          "dual coefficient at V")
    check(value == (F(14440, 240), F(-1, 240)), "exact final value")
    check(
        positive(qsub(value, F(59997, 1000))) and positive(qsub(60, value)),
        "rational enclosure",
    )
    print("Eigenvector, discrepancy bounds, slope comparison and irrational value pass.")
    return rho, lam, alpha, value


def quadratic_covers(matrix, rho, lam, alpha, value):
    check(gcd(P, R) == 1 and D == 14280, "connected cyclic cover")
    check(D // gcd(D, R) == P and D // gcd(D, P) == R, "orders of residues")
    previous = 0
    for _, (a, b) in prefix_counts((A, B), matrix):
        length = a + b
        exponent = D*length//P
        check(exponent-previous in (120*79, 120*80), "quadratic prefix gaps")
        previous = exponent
        ext = gcd(-a*R-b*P, D)
        cost = D*(length+1) + a*R + b*P
        check((cost+ext) % 2 == 0, "prefix genus parity")
        excess = qsub((cost+ext)//2, qmul(exponent, value))
        check(positive(excess) and positive(qsub(162, qmul(qsub(excess, D), qadd(1, rho)))),
              "quadratic prefix bound")
    print("Quadratic prefix covers of lengths 1..256 pass.")
    # The following finite depth tests supplement the all-depth proof.
    a, b = 1, 0
    power = pair(1)
    for j in range(1, 65):
        a, b = tuple(row[0] * a + row[1] * b for row in matrix)
        length = a + b
        power = qmul(power, lam)
        check(a > 0 and b > 0 and length >= 80**j, "positive growth")
        check(qsub(a, qmul(rho, b)) == power, "discrepancy recurrence")
        check(
            qmul(qsub(F(a, length), alpha), qmul(length, qadd(1, rho))) == power,
            "letter proportion",
        )
        u, v, n = P * a, P * b, P * length
        last = (-u * R - v * P) % D
        check((u * R + v * P + last) % D == 0, "boundary relation")
        check(last == (P * b) % D, "signed exterior residue")
        ext = gcd(last, D)
        check(ext == P * gcd(R, b), "number of exterior components")
        tori_u, tori_v = u * gcd(D, R), v * gcd(D, P)
        check(tori_u * P == D * u and tori_v * R == D * v, "total covering degrees")
        exterior_degree = D // ext
        check(ext * exterior_degree * n == P * D * length, "exterior exponent in z")
        cost = D * (n + 2 * H - 1) + tori_u + tori_v
        check((cost + ext) % 2 == 0, "integral one-boundary genus")
        ratio = F(cost + ext, 2 * D * length)
        expanded = (
            F(P, 2) * (1 + F(a, P * length) + F(b, R * length))
            + F(2 * H - 1, 2 * length)
            + F(ext, 2 * D * length)
        )
        check(ratio == expanded, "covered Euler characteristic")
        check(positive(qsub(ratio, value)), "finite estimate lies above the limit")
        check(
            positive(qsub(qadd(value, F(240 * H + 1, 240 * length)), ratio)),
            "upper error estimate",
        )
    print("Cover orders pass. Exact finite checks for depths 1 through 64 pass.")


def main():
    print("Algebraic prescriptions and the free-product family")
    for degree in sorted(DATA):
        check_field(degree)
    check_rational_search()
    check_covers(range(1, 129))
    check_free_family()
    print("Eight-generator quadratic presentation")
    matrix = quadratic_words()
    quadratic_covers(matrix, *quadratic_arithmetic(matrix))
    print("Quadratic value: (14440 - sqrt(1640))/240.")
    if TEX is not None:
        print("All five printed words, five parameter rows and factored cubic rows agree.")
    print("PASS: all finite checks. General proofs are in the manuscript.")


if __name__ == "__main__":
    main()
