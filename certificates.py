"""Rational checks for Explicit thresholds for Yang's eigenvalue conjecture.

Default: verify the supplied rational row certificates and all scalar checks.
Use --generate to recompute the rational multipliers by exact elimination.
Python 3.11+, standard library only. Run without -O.
"""

from fractions import Fraction as Q
from math import comb, factorial, isqrt
from pathlib import Path
import argparse
import json

if not __debug__:
    raise RuntimeError("Assertions are required. Run without -O.")

FILE = Path(__file__).with_name("certificates.json")


def unit(n, i):
    return [int(h == i) for h in range(n)]


def linear(row, M):
    return [sum(a * b for a, b in zip(row, col) if a and b) for col in zip(*M)]


def solve_transpose(M):
    """Solve x M = (1,0,...,0) with exact pivoting."""
    n = len(M)
    A = [[Q(t) for t in r] + [Q(i == 0)] for i, r in enumerate(zip(*M))]
    for j in range(n):
        p = next(i for i in range(j, n) if A[i][j])
        A[p], A[j] = A[j], A[p]
        div = A[j][j]
        A[j] = [x / div for x in A[j]]
        for i in range(n):
            if i != j and A[i][j]:
                t = A[i][j]
                A[i] = [a - t * b for a, b in zip(A[i], A[j])]
    return [r[-1] for r in A]


def transfer(p, d):
    return [
        [
            Q((-1) ** (r - l) * comb(r, l) ** 2, comb(2 * d + l + r + 1, r - l))
            if r >= l
            else Q(0)
            for r in range(p + 1)
        ]
        for l in range(p + 1)
    ]


def verify_inverse(p, d):
    inverse = [
        [
            Q(comb(h, i) ** 2, comb(2 * d + 2 * h, h - i)) if h >= i else Q(0)
            for h in range(p + 1)
        ]
        for i in range(p + 1)
    ]
    for i, r in enumerate(transfer(p, d)):
        assert linear(r, inverse) == unit(p + 1, i)
    for h in range(p + 1):
        assert inverse[1][h] <= (h == 1) + Q(4, 2 * d + 4) * inverse[2][h]


def system(j, A, B):
    p = 2 * j
    assert min(A, B) >= 10**6 * j**3
    D = [
        [(-1) ** r * comb(p - r, i - r) if r <= i else 0 for r in range(p + 1)]
        for i in range(p + 1)
    ]
    assert all(linear(row, D) == unit(p + 1, i) for i, row in enumerate(D))
    zeta = Q(1, 2 * B) + Q(1, 2 * (A - j))
    alpha = Q(1, 2 * B) / zeta
    beta = 1 - alpha
    e0 = p**3 * zeta
    assert e0 < Q(1, 10**5)
    s = [Q(1)]
    for i in range(1, p + 1):
        s.append(s[-1] * (p + 1 - i if i % 2 else 1 / (i * i * zeta)))
    # Rows are ordered R_0,...,R_{j-1}, S_0,...,S_j.
    R = transfer(p, B)[1::2]
    S = [linear(row, D) for row in transfer(p, A - j)[1::2]]
    rows = R + S + [D[-1]]
    levels = list(range(j)) + list(range(j + 1))
    norming = [s[2 * i + 1] for i in levels[:-1]] + [s[p]]
    scaled = [
        [v * s[l] / norming[i] for l, v in enumerate(row)] for i, row in enumerate(rows)
    ]
    leading = [[0] * (p + 1) for _ in range(p + 1)]
    for i in range(j):
        leading[i][2 * i + 1 : 2 * i + 3] = [1, -alpha]
        leading[j + i][2 * i : 2 * i + 3] = [1, -1, -beta]
    leading[p][p] = 1
    assert linear([1] * (p + 1), leading) == unit(p + 1, 0)
    for l in range(p + 1):
        err = sum(
            abs(scaled[i][l] - leading[i][l]) * 2 ** abs(l // 2 - levels[i])
            for i in range(p + 1)
        )
        assert err <= 100 * e0
    return rows, norming


def parameter_list():
    for j in (1, 2, 3, 4, 5, 6, 8, 10, 12, 14, 16):
        c = 10**6 * j**3
        for A, B in ((c, c), (c, 12345 * c + 7), (567 * c + 3, c), (c + 1, c + 7)):
            yield j, A, B


def verify_duals(generate):
    supplied = [] if generate else json.loads(FILE.read_text(encoding="utf8"))
    cases = list(parameter_list())
    if not generate:
        assert len(supplied) == len(cases)
    for pos, (j, A, B) in enumerate(cases):
        rows, norming = system(j, A, B)
        if generate:
            multipliers = solve_transpose(rows)
            supplied.append(dict(j=j, A=A, B=B, weights=[str(t) for t in multipliers]))
        else:
            cert = supplied[pos]
            assert (cert["j"], cert["A"], cert["B"]) == (j, A, B)
            multipliers = list(map(Q, cert["weights"]))
        assert len(multipliers) == 2 * j + 1
        assert linear(multipliers, rows) == unit(2 * j + 1, 0)
        assert min(multipliers) > 0
        Y = Q(comb(j + A, j) * comb(j + B, j), comb(j + A + B, j))
        assert multipliers[-1] * Y == 1
        x = [q * w for q, w in zip(multipliers, norming)]
        assert min(x[0], x[j]) >= Q(1, 2)
        for i in range(j):
            assert x[j + i] / 2 < x[i] < 2 * x[j + i]
            assert x[j + i] / 2 < x[j + i + 1] < 2 * x[j + i]
        # A unit change in the last numerator destroys the row equation.
        bad = multipliers[:]
        bad[-1] += Q(1, bad[-1].denominator)
        assert linear(bad, rows) != unit(2 * j + 1, 0)
    if generate:
        FILE.write_text(
            json.dumps(supplied, indent=2) + "\n", encoding="utf8", newline="\n"
        )
    print("Positive rational dual certificates and corruption controls:", len(cases))


def sqrt_up(q):
    """Upper bound for a square root, rounded up in units of 10^-35."""
    q = Q(q)
    n = 10**35
    return Q(isqrt((q.numerator * n * n) // q.denominator) + 1, n)


def scalar_checks():
    """Check the fixed envelopes used after the analytic inequalities."""
    B = 5 * 10**22
    c = Q(99, 100) * B
    K = 6 * 10**10
    eps = Q(1, 10**10)
    # Bounds for e, log(4), log(B) and log(K+1).
    e_lo = sum(Q(1, factorial(i)) for i in range(10))
    e_hi = e_lo + Q(11, 10 * factorial(10))
    assert e_lo > Q("2.718") and e_hi < Q("2.719")
    assert e_lo**7 > 4**5 and e_lo**53 > B and e_lo**25 > K + 1
    # Section 4. A geometric bound dominates the factorial tails.
    e0 = Q(1, 10**5)
    assert 4 * (Q(1, 10**6) + Q(1, 10**6 - 1)) < e0
    tail = 2 * e0 * (Q(1, 2) + Q(1, 6)) / (1 - 2 * e0)
    assert 2 * e0 + tail < 5 * e0 and 2 * e0 + 2 * tail < 8 * e0
    assert 8 + 8 * (2 + 5 * e0) + 3 * 5 < 100 and 200 * e0 == Q(".002")
    # Section 5. k has been removed using the two exponential envelopes.
    assert e_hi**2 + 4 < Q("3.5") ** 2
    assert 3**3 < Q("1.55") ** 3 * e_lo**2
    assert 5 + Q(7, 5) <= Q("6.4")
    assert 1 + Q("2.50025") + Q("1.50015") * eps < 4
    assert 14 * Q("1.55") * sqrt_up(Q("1.6") / B) < Q("1.23") * eps
    assert (19 + 12 * 53) * 4 / (B * e_lo) < Q("1e-18")
    assert Q("1.23") * eps + Q("1e-18") < Q("1.25") * eps
    # Section 6. Use exp(t)-1 <= t/(1-t), 0 <= t < 1.
    assert 2 * (30 + 2 * (K + 1)) < Q(B, 100)
    assert Q(25, B - 25) < Q("1e-15")
    assert (K + 6) / (c - K - 6) < Q("1.3e-12")
    assert 48 / (1 - 16 / c) < 50
    assert 50 * (K + 1) / c < Q("6.1e-11")
    assert 50 * 272 / c < Q("3e-19")
    assert Q("6.1e-11") + Q("1.3e-12") < Q("7e-11")
    assert Q(4, K) * (1 + Q("1.3e-12")) + Q("3e-19") < Q("7e-11")
    assert Q("7e-11") * (1 + Q("1e-15")) + Q("1e-15") < Q("7.5e-11")
    # Sections 7-10. All losses below are per unit E.
    occ = Q("1.25e-10")
    assert Q(4, 10**11) <= occ
    assert 2 * occ / (1 + Q(".999")) < Q("1.26e-10")
    df = Q("1.26e-10")
    delta = Q(1, 3 * 10**11) + df / 2 + sqrt_up(df * (Q(2, 3 * 10**11) + Q("1e-15")))
    assert delta < eps
    theta = Q("1e-13")
    assert 3 * theta + (4 * (1 + theta) + 1) * occ < Q("8e-10")
    assert Q("8e-10") + Q("1.5e-10") < Q("1e-9")
    assert 4 * eps + Q("1e-9") + Q(3, B) < Q("2e-9")
    r = Q(".425")
    assert r * r > Q(".18")
    assert 100 * (sqrt_up(5) / (1 - r) + r * sqrt_up(Q(1, 5)) / (1 - r) ** 2) < 460
    assert 3 * sqrt_up(8 * e_hi * 144 * Q("2e-9")) < Q(".008")
    assert sqrt_up(3 * Q("2e-9") * 72) < Q(".001")
    assert Q(8, B) + 2400 * Q("1e-9") < Q("3e-6")
    loss = (
        53120 * sqrt_up(eps) + 11040 * sqrt_up(Q(1, B)) + Q(".009") + sqrt_up(Q("3e-6"))
    )
    assert loss < Q(".55")
    assert Q(".55") / 2 + occ * sqrt_up(2) < Q(".28")
    assert Q(".5") - Q(".28") * sqrt_up(2) > Q(".1")
    # Section 11.
    assert Q(18, B - 9) < Q("1e-15")
    assert Q("1.5e-10") + Q("2e-15") < 2 * eps
    assert Q(".998") - sqrt_up(Q(".0021") * (1 + 2 * eps)) > Q(".95")
    assert 1 - Q(".95") ** 2 + 2 * eps < Q(".1")
    assert Q(".1") + (2 + 2 * eps) * Q(".1") + sqrt_up(Q(".1")) < Q(".63")
    print("Rational constant envelopes for Sections 4-11: passed")


if __name__ == "__main__":
    arg = argparse.ArgumentParser(description=__doc__)
    arg.add_argument("--generate", action="store_true")
    options = arg.parse_args()
    scalar_checks()
    for p in (2, 4, 8, 16, 32, 64):
        for d in (0, 1, 7, 123456):
            verify_inverse(p, d)
    print("Exact transfer inverses and first-row comparisons: 24")
    verify_duals(options.generate)
    print("All rational checks passed.")
