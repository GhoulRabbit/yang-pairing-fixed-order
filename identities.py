"""Checks of exterior-algebra identities and complex sphere moments.

Requires Python 3.11+ and NumPy. All sign counts are exact integers.
The small matrix checks use a fixed seed and normalize residuals by
max(1, largest modulus on either side). Run without -O.
"""

from math import factorial, comb, sqrt, e, prod, log
from fractions import Fraction as Q
from collections import defaultdict
from functools import lru_cache
from itertools import product, combinations
import numpy as np
from certificates import transfer

if not __debug__:
    raise RuntimeError("Assertions are required. Run without -O.")
rng = np.random.default_rng(12262026)


def bitlist(a):
    while a:
        b = a & -a
        yield b
        a ^= b


def subs(a):
    i = a
    while i:
        yield i
        i = (i - 1) & a
    yield 0


@lru_cache(None)
def sign(a, b):
    return (-1) ** sum((b & (k - 1)).bit_count() for k in bitlist(a))


def mon(a, b):
    return (0, 0) if a & b else (a | b, sign(a, b))


def adj(a, b):
    return (0, 0) if a & b != a else (a ^ b, sign(a, a ^ b))


def adjop(s, a, b):
    c, t = adj(a, b)
    return c, s * t


def mon_op(s, a, b):
    c, t = mon(a, b)
    return c, s * t


def normal(M):
    checks = 0
    for g, f in product(range(1 << M), repeat=2):
        r, p = g.bit_count(), f.bit_count()
        if r != p and r + 1 != p:
            continue
        z = [
            (
                g ^ x,
                f ^ x,
                (-1) ** ((r - x.bit_count()) * (p - x.bit_count()))
                * sign(x, g ^ x)
                * sign(x, f ^ x),
            )
            for x in subs(g & f)
        ]
        for v in range(1 << M):
            j, h = mon(f, v)
            q, b = adjop(h, g, j)
            a = 0
            for k, l, t in z:
                j, h = adj(k, v)
                m, w = mon_op(h * t, l, j)
                if w:
                    assert m == v ^ g ^ f
                a += w
            assert a == b
            if b:
                assert q == v ^ g ^ f
            checks += 1
    print("Normal ordering on monomials", M, checks)


def pairs(S, M):
    p = 0
    D = 0
    for i in range(0, M, 2):
        x = S & (3 << i)
        if x == (3 << i):
            p |= 1 << (i // 2)
        else:
            D |= x
    return p, D


def recover(p, D, M):
    return D | sum(3 << (2 * (x.bit_length() - 1)) for x in bitlist(p))


def torus(M):
    ok = 0
    exchanges = 0
    blocked = 0
    for a, b in product(range(1 << M), repeat=2):
        if a.bit_count() % 2:
            continue
        z, J = pairs(a, M)
        w, R = pairs(b, M)
        t, h = mon(a, b)
        u = 1
        if z & w:
            u = 0
        P = z | w
        for j in reversed(list(bitlist(J))):
            k = j.bit_length() - 1
            other = 1 << (k ^ 1)
            if R & other:
                if P & (1 << (k // 2)):
                    u = 0
                P |= 1 << (k // 2)
                R, u = adjop(u * (-1) ** (k % 2), other, R)
            else:
                R, u = mon_op(u, j, R)
        if any(P & (1 << (i // 2)) and R & (3 << i) for i in range(0, M, 2)):
            u = 0
        if h:
            assert recover(P, R, M) == t
            if (
                R.bit_count() == 1
                and pairs(b, M)[1].bit_count() == 1
                and J.bit_count() == 2
            ):
                exchanges += 1
        else:
            blocked += 1
        assert h == u, (a, b, h, u)
        ok += 1
    print(
        "Torus compression on basis",
        M,
        ok,
        "blocked",
        blocked,
        "one-singleton exchanges",
        exchanges,
    )


def base(M, p):
    return [sum(1 << x for x in t) for t in combinations(range(M), p)]


@lru_cache(None)
def left(M, p, k):
    X = base(M, p)
    Y = base(M, k)
    Z = {s: j for j, s in enumerate(base(M, p + k))}
    a = np.zeros((len(X), len(Z), len(Y)))
    for i, x in enumerate(X):
        for j, y in enumerate(Y):
            z, t = mon(x, y)
            if t:
                a[i, Z[z], j] = t
    return a


def creator(M, p, k, x):
    return np.einsum("ijk,i->jk", left(M, p, k), x)


def rd(M, n, k, x):
    L = left(M, k, n - k)
    v = np.einsum("ijk,j->ik", L, x)
    return v @ v.conj().T


def random(s):
    x = rng.normal(size=s) + 1j * rng.normal(size=s)
    return x / np.linalg.norm(x)


def star(M, n, U):
    m = (1 << M) - 1
    idx = {i: k for k, i in enumerate(base(M, M - n))}
    z = np.zeros_like(U)
    for i, s in enumerate(base(M, n)):
        z[idx[m ^ s]] = np.conj(U[i]) * sign(s, m ^ s)
    return z


checks = 0
maxres = 0.0


def compare(a, b):
    global checks, maxres
    u = np.max(np.abs(a - b)) / max(1, np.max(np.abs(a)), np.max(np.abs(b)))
    maxres = max(maxres, u)
    assert u < 1e-10, (a, b, u)
    checks += 1


def rotation(M, n):
    V = random(comb(M, n))
    S = list(combinations(range(M), n))
    pair = [a + tuple(x + M for x in b) for a, b in product(S, repeat=2)]
    v = np.kron(V, V)
    for t in [0.01, 0.33, 1.0, 2.0, 8.0]:
        G = np.kron([[1, sqrt(t)], [-sqrt(t), 1]], np.eye(M))
        ind = np.array(pair)
        W = G[ind[:, None, :, None], ind[None, :, None, :]]
        A = np.linalg.det(W)
        ans = sum(np.linalg.norm(rd(M, n, k, V)) ** 2 * t**k for k in range(n + 1))
        compare(np.vdot(v, A @ v), ans)
        assert ans <= (1 + t) ** n + 1e-9


def gram(M):
    for n in range(M + 1):
        for j in range(n + 1):
            V = random(comb(M, n))
            g = random(comb(M, j))
            G = rd(M, n, j, V)
            y = creator(M, j, n - j, g).conj().T @ V
            compare(np.vdot(g, G @ g), np.vdot(y, y))
            z = creator(M, j, M - n, g) @ star(M, n, V)
            compare(np.vdot(z, z), np.vdot(y, y))
            compare(np.trace(G), comb(n, j))
            if j:
                assert np.linalg.norm(G) <= (e * n / j) ** (j / 2) + 1e-9


def sphere(M, j, n, h, smax):
    p = 2 * j
    g = np.linalg.qr(np.array([random(comb(M, p)) for _ in range(h)]).T)[0].T

    @lru_cache(None)
    def B(m):
        if m < p:
            return np.zeros((h, 0, comb(M, m)), dtype=complex)
        return np.array([creator(M, p, m - p, w).conj().T for w in g])

    words = {(): random(comb(M, n))}
    c0 = 1.0
    for s in range(1, smax + 1):
        m = n - s * p
        top, lower = B(m + p), B(m)
        C = {
            (i, j): top[i] @ top[j].conj().T - lower[j].conj().T @ lower[i]
            for i, j in product(range(h), repeat=2)
        }
        T = sum(t.conj().T @ t for t in top)
        old = words
        words = {(i,) + u: top[i] @ w for u, w in old.items() for i in range(h)}
        c = sum(np.vdot(v, v).real for v in words.values())
        G = sum(
            np.vdot(words[i, *u], C[i, j] @ words[j, *u]) for u in old for i, j in C
        )
        trace = sum(np.vdot(w, C[i, i] @ w) for i in range(h) for w in words.values())
        cnew = sum(
            np.linalg.norm(lower[i] @ v) ** 2 for v in words.values() for i in range(h)
        )
        compare(sum(np.linalg.norm(T @ v) ** 2 for v in old.values()) - G, cnew)
        assert cnew + 1e-10 >= (c * c / c0 - G).real and abs(G.imag) < 1e-9
        c0 = c

        def normmon(q):
            return (
                prod(factorial(q.count(i)) for i in set(q))
                * factorial(h - 1)
                / factorial(h + len(q) - 1)
            )

        pol = defaultdict(lambda: np.zeros(comb(M, m), dtype=complex))
        for u, w in words.items():
            pol[tuple(sorted(u))] += w
        D = comb(h + s - 1, s)
        unscaled = sum(normmon(u) * np.vdot(x, x) for u, x in pol.items())
        compare(D * unscaled, c)
        tot = 0.0
        for u, x in pol.items():
            for v, y in pol.items():
                for i, l in C:
                    if sorted((l,) + u) != sorted((i,) + v):
                        continue
                    tot += normmon((l,) + u) * np.vdot(x, C[i, l] @ y)
        compare((h + s) * D * tot, s * G + trace)


def odd(M, p, n):
    e = random(comb(M, p))
    U = random(comb(M, n))
    left = np.linalg.norm(creator(M, p, n, e) @ U) ** 2 if p + n <= M else 0.0
    right = np.linalg.norm(creator(M, p, n - p, e).conj().T @ U) ** 2 if p <= n else 0.0
    direct = 0.0
    positive = 0.0
    k = p // 2
    for d in range(1, p + 1):
        j = p - d
        if j > n:
            continue
        A = rd(M, p, j, e)
        C = rd(M, n, j, U)
        term = np.trace(A @ C).real
        direct += (-1) ** (d + 1) * term
        ej = 4 * k
        m = np.linalg.eigvalsh(A)[-1]
        t = comb(p, d) / ej
        fan = np.linalg.eigvalsh(C)[-ej:].sum()
        assert term <= max(m, t) * fan + 1e-10
        if d == 1:
            compare(m, np.linalg.eigvalsh(rd(M, p, 1, e))[-1])
        if d % 2:
            positive += term
            if d >= 3:
                s = d // 2
                assert max(m, t) <= (3 * k) ** (2 * s)
    compare(left + right, direct)
    assert left + right <= positive + 1e-10


def paired(M, t):
    v = np.zeros(comb(M, 2 * t))
    for i, r in enumerate(base(M, 2 * t)):
        if pairs(r, M)[1] == 0:
            v[i] = 1.0
    return v / np.linalg.norm(v)


def small(j, A, B):
    p = 2 * j
    M = 2 * (j + A + B)
    D = np.array(
        [
            [(-1) ** i * comb(p - i, h - i) if h >= i else 0 for i in range(p + 1)]
            for h in range(p + 1)
        ],
        dtype=float,
    )
    L = np.array(transfer(p, B)).astype(float)
    R = np.array(transfer(p, A - j)).astype(float)
    for trial in range(5):
        f = random(comb(M, p)) if trial else paired(M, j)
        X = random(comb(M, 2 * A)) if trial else paired(M, A)
        Z = star(M, 2 * A, X)

        def ts(X, n):
            return np.array(
                [np.trace(rd(M, p, d, f) @ rd(M, n, d, X)).real for d in range(p + 1)]
            )

        T = ts(X, 2 * A)
        U = ts(Z, M - 2 * A)
        compare(D @ T, U)
        compare(U[p], np.linalg.norm(creator(M, p, 2 * A, f) @ X) ** 2)
        assert min(L @ T) > -1e-9 and min(R @ U) > -1e-9
        if not trial:
            compare((L @ T)[1::2], 0)
            compare((R @ U)[1::2], 0)
            compare(U[p], float(Q(comb(j + A, j) * comb(j + B, j), comb(j + A + B, j))))


def repeated(M, k):
    """Lemma 7.1 for a random two-form and a top-occupation test vector."""
    g = random(comb(M, 2))
    f = np.ones(1, dtype=complex)
    maps = []
    for j in range(1, k + 1):
        B = creator(M, 2, 2 * j - 2, g)
        maps.append(B)
        f = B @ f / sqrt(j)
        assert np.linalg.norm(f) <= 1 + 1e-12
    # An independent test vector from singular-value decomposition.
    u, sv, _ = np.linalg.svd(maps[-1], full_matrices=False)
    for y in (u[:, 0], random(len(f))):
        w = y
        c = [1.0]
        for B in reversed(maps):
            w = B.conj().T @ w
            c.append(np.linalg.norm(w) ** 2)
            if len(c) >= 3:
                assert c[-2] ** 2 <= c[-3] * (c[-1] + c[-2]) + 1e-10
        compare(abs(np.vdot(f, y)) ** 2, c[-1] / factorial(k))
        assert abs(np.vdot(f, y)) ** 2 >= 1 - (1 + log(k)) * (k - c[1]) - 1e-10
    compare(np.linalg.norm(maps[-1].conj().T @ u[:, 0]), sv[0])


if __name__ == "__main__":
    normal(7)
    for M in (8, 9, 10):
        torus(M)
    for n in range(1, 5):
        rotation(5, n)
    for M in range(2, 11):
        gram(M)
        for k in range(1, M // 2 + 1):
            repeated(M, k)
    for h in (1, 2, 3, 4, 5):
        for M, j, n in (
            (6, 1, 6),
            (7, 1, 7),
            (8, 1, 7),
            (9, 1, 8),
            (8, 2, 8),
            (9, 2, 9),
        ):
            sphere(M, j, n, h, min(n // (2 * j), 4))
    for j, A, B in [(1, 1, 1), (1, 1, 2), (1, 2, 1), (2, 2, 1)]:
        small(j, A, B)
    tests = 0
    for M in range(4, 11):
        for p in range(3, M + 1, 2):
            for n in range(M + 1):
                for _ in range(2):
                    odd(M, p, n)
                    tests += 1
    print("Odd anticommutator test vectors:", tests)
    print("Matrix comparisons:", checks)
    assert maxres < 1e-10
    print("All normalized residuals below 1e-10.")
    print("All identity checks passed.")
