"""Finite checks for exterior multiplication and paired encodings.

Use a normal run of Python 3.11 or later. Only standard libraries are used.
Coordinates for the matrix checks are Gaussian integers below 2**52.
All asserted equalities are exact. This is a sign and normalization test,
not a numerical criterion for the asymptotic threshold in the theorem.
"""
from collections import defaultdict
from itertools import combinations
from math import comb, factorial
from fractions import Fraction as Q
from random import Random

if not __debug__:
    raise RuntimeError("Run without -O")

rng = Random(1947036)


def basis(m, r):
    return [sum(1 << i for i in s) for s in combinations(range(m), r)]


def bits(s):
    while s:
        b = s & -s
        yield b.bit_length() - 1
        s -= b


def sign(p, x):
    return (-1) ** sum((x & ((1 << i) - 1)).bit_count() for i in bits(p))


def product(p, x, adjoint=False):
    v = defaultdict(complex)
    for i, a in p.items():
        for j, b in x.items():
            if adjoint:
                if (i & j) == i:
                    v[i ^ j] += sign(i, i ^ j) * a.conjugate() * b
            elif i & j == 0:
                v[i | j] += sign(i, j) * a * b
    return {i: x for i, x in v.items() if x}


def dot(x, y):
    return sum(t.conjugate() * y.get(i, 0) for i, t in x.items())


def norm2(x):
    n = dot(x, x)
    assert not n.imag and 0 <= n.real < 2**52
    return int(n.real)


def star(m, x):
    u = (1 << m) - 1
    return {u ^ i: sign(i, u ^ i) * a.conjugate() for i, a in x.items()}


def random_form(m, r):
    return {i: complex(rng.randrange(-2, 3), rng.randrange(-2, 3))
            for i in basis(m, r)}


def test_normal():
    count = 0
    for m in range(2, 9):
        for k in range(1, min(6, m)+1):
            p = random_form(m, k)
            for r in range(m+1):
                x = random_form(m, r)
                y = product(p, x)
                assert norm2(y) == norm2(product(p, star(m, x), True))
                assert norm2(product(p, x, True)) == norm2(product(p, star(m, x)))
                if r+k <= m:
                    z = random_form(m, r+k)
                    assert dot(z, y) == dot(product(p, z, True), x)
                    v = dot(star(m, x), product(p, star(m, z)))
                    assert dot(z, y) in (v, -v)
                rhs = 0
                for j in range(k+1):
                    for I in basis(m, k-j):
                        f = product({I: 1}, p, True)
                        rhs += (-1)**j * norm2(product(f, x, True))
                assert norm2(y) == rhs
                count += 1
    return count


def full(sites):
    return sum(3 << (2*i) for i in bits(sites))


def split(m, x):
    sites = sum(1 << i for i in range(m//2) if ((x >> (2*i)) & 3) == 3)
    return sites, x ^ full(sites)


def flips(m, J, S, x):
    # Keep Fourier powers as a list, with repetitions. Do not discard
    # inadmissible terms until all orbital operators have been applied.
    tx, u = split(m, x)
    acc = [(tuple(bits(tx)) + tuple(bits(S)), u, 1)]
    for i in reversed(list(bits(J))):
        j = i ^ 1
        tmp = []
        for t, v, a in acc:
            if v & (1 << i) == 0:
                tmp.append((t, v | (1 << i), a * sign(1 << i, v)))
            if j < m and v & (1 << j):
                w = v ^ (1 << j)
                tmp.append((t+(i//2,), w, a * (-1)**(i % 2) * sign(1 << j, w)))
        acc = tmp
    out = defaultdict(int)
    for powers, v, a in acc:
        if len(set(powers)) != len(powers) or split(m, v)[0]:
            continue
        f = full(sum(1 << i for i in powers))
        if f & v == 0:
            out[f | v] += a
    return {i: u for i, u in out.items() if u}


def test_flip():
    count = 0
    closures, exchanges = 0, 0
    for m in range(1, 9):
        for p in range(1 << m):
            S, J = split(m, p)
            q = J.bit_count()
            for x in range(1 << m):
                ans = flips(m, J, S, x)
                target = {} if p & x else {p | x: sign(p, x)}
                assert ans == target, (m, p, x)
                if target:
                    _, D = split(m, x)
                    U, E = split(m, p | x)
                    l, t = D.bit_count(), E.bit_count()
                    assert abs(l-t) <= q
                    if t == l % 2 and l > t and q == 2:
                        assert all(D & (1 << (i ^ 1)) for i in bits(J))
                        closures += 1
                    if q and l == t == 1:
                        i, = bits(D)
                        j, = bits(E)
                        assert q == 2 and i//2 != j//2
                        assert U & (1 << (i//2))
                        assert J == (1 << (i ^ 1)) | (1 << j)
                        exchanges += 1
                count += 1
    assert min(closures, exchanges) > 0
    return count, closures, exchanges


def value(k, a, b):
    return Q(factorial(k+a)*factorial(k+b)*factorial(a+b),
             factorial(k)*factorial(a)*factorial(b)*factorial(k+a+b))


def test_paired():
    count = 0
    for m in range(1, 9):
        for k in range(1, m+1):
            for a in range(m-k+1):
                b = m-a-k
                z = value(k, a, b)
                if a:
                    assert value(k, a-1, b)/z == 1-Q(k*b, (k+a)*(a+b))
                assert value(k-1, a, b)/z == Q(k*(k+a+b), (k+a)*(k+b))
                for t in (0, 1):
                    for e in (0, 1):
                        for h in (0, 1):
                            M = 2*m+t+e+h
                            K, L = 2*k+t, 2*a+e
                            v, w = t << (2*m), e << (2*m+t)
                            phi = {full(s) | v: 1 for s in basis(m, k)}
                            x = {full(s) | w: 1 for s in basis(m, a)}
                            y = product(phi, x)
                            assert norm2(y) == z*norm2(phi)*norm2(x)
                            assert norm2(product(phi, star(M, y))) == z*norm2(phi)*norm2(y)
                            assert set(y.values()) == {comb(k+a, k)}
                            assert all(mask.bit_count() == K+L for mask in y)
                            assert all(mask < (1 << M) for mask in y)
                            count += 1
    return count


def test_support():
    # The pair and nonpair blocks in the proof for mixed states.
    cases = 0
    for m in range(2, 7):
        orbitals = list(combinations(range(2*m), 2))
        for k in range(1, m):
            p = {full(I): 1 for I in basis(m, k)}
            vectors = [product({(1 << i) | (1 << j): 1}, p, True)
                       for i, j in orbitals]
            for r, (i, j) in enumerate(orbitals):
                for s, (u, v) in enumerate(orbitals):
                    if i//2 == j//2 and u//2 == v//2:
                        expected = Q(k, m) if r == s else Q(k*(m-k), m*(m-1))
                    else:
                        expected = Q(k*(k-1), m*(m-1)) if r == s else 0
                    assert dot(vectors[r], vectors[s]) == expected*norm2(p)
                    cases += 1
    return cases


def test_projection():
    checked = 0
    for m in range(3, 9):
        for ell in range(0, 4):
            if ell > m:
                continue
            for a in range(m-ell+1):
                x = defaultdict(complex)
                for F in basis(m, a):
                    for D in basis(m, ell):
                        if D & F:
                            continue
                        label = sum(1 << (2*i+rng.randrange(2)) for i in bits(D))
                        x[full(F) | label] = complex(rng.randrange(-1, 2), rng.randrange(-1, 2))
                for d in range(1, min(3, m)+1):
                    p = random_form(m, d)
                    incoming = defaultdict(list)
                    for I, u in p.items():
                        for mask, v in x.items():
                            S, D = split(2*m, mask)
                            incoming[I & S, I | S, D].append(u*v)
                    projected = {}
                    err = 0
                    for (R, T, D), dec in incoming.items():
                        coef = sum(dec)
                        assert len(dec) <= comb(a+d, d)
                        if R or full(T) & D:
                            assert len(dec) <= comb(a+d-1, d-1)
                            err += int((coef.conjugate()*coef).real)
                        elif coef:
                            projected[full(T) | D] = coef
                    q = {full(I): v for I, v in p.items()}
                    assert projected == product(q, x)
                    assert err <= comb(a+d-1, d-1)*norm2(q)*norm2(x)
                    checked += 1
    return checked


if __name__ == '__main__':
    print("Normal-order and Hodge tests:", test_normal())
    f, c, x = test_flip()
    print("All monomial transitions in dimensions 1 through 8:", f)
    print("Double closures and singleton exchanges among these:", c, x)
    print("Equality states with all eight parity choices:", test_paired())
    print("Two-body entries in the support calculation:", test_support())
    print("Polynomial coefficients and projection bounds, random forms:", test_projection())
    print("All finite checks passed.")
