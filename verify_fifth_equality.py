"""Exact tests for equality at the fifth cut in even orbital dimension.

Python >= 3.11, python-flint 0.9.0. Run with assertions enabled alongside
verify_reduction.py, verify_20.py, verify_finite.py and fifth-equality.json.
"""
from collections import defaultdict
from functools import cache
from math import factorial, prod
from pathlib import Path
import json

from flint import fmpz_poly as Poly
from verify_finite import (angular, canonical, crossing, enc, fac,
                           mult, plus, tables)
from verify_20 import (adjoint, allocate, coordinates, mon, orbit, subtract)
from verify_reduction import symmetric, verify


HERE = Path(__file__).resolve().parent
ZERO = Poly([])
ONE = Poly([1])


def nonnegative(P):
    return all(x >= 0 for x in P.coeffs())


def values(rows, arg, n):
    assert rows and all(len(row) == n for row in rows)
    assert all(type(v) is int for row in rows for v in row)
    return [sum((v*arg**i for i, v in enumerate(col)), ZERO)
            for col in zip(*rows)]


def functional(tabs, weights):
    out = {}
    for t, v in zip(tabs, weights):
        a, b = enc(t), enc(adjoint(t))
        assert a not in out and b not in out
        out[a] = out[b] = (2 if a == b else 1)*v
    return out


def identity(q, r, b, weights, reps, sign):
    A = (q+1)*(q+3)*(r+2)*(r+4)
    B = 8*(q+r+1)*(q+r+3)
    X = (q-1)*(q-3)*(r+6)*(r+8)
    H = 48*(q+r-3)*(q+r-1)
    assert all(v[0] > 0 and nonnegative(v) for v in b[7:10]+[sign*b[10]])

    # In the complemented channel the term n00*[n11=0] vanishes for a
    # negative last diagonal at r=4. The minimal third margin is 9.
    m = (5, 5, 9)
    exchange = {enc(t): t[0] for t in tables(m, m) if t[4] == 0}
    residual = defaultdict(Poly)
    for c in (-1, 2, 0):
        for t, v in zip(reps[c], weights[c]):
            a, s = orbit(5, t)
            if s:
                residual[a] -= s*v
    m = (5, 5, q)
    for t in tables(m, m):
        a, s = orbit(5, t)
        if not s:
            continue
        g = [0]*7
        h = [0]*7
        for i, u, v in angular(t, 5, q):
            assert i < 7
            g[i] += u
            h[i] += v
        val = sum(b[i]*(A*g[i]-B*h[i]) for i in range(7))
        V = 5*g[0]-3*g[1]+g[2]
        T = g[6]
        U = -int(t == (0, 1, 4, 1, 4, 0, 4, 0, q-4))
        Z = -sum(w*exchange.get(j, 0) for j, w in crossing(t, 2).items())
        val -= b[7]*(X*V-H*T)+b[8]*(X*T-B*Z)
        val += b[9]*(U-T)+b[10]*(X*g[0]-B*T)
        residual[a] += s*val
    assert all(not v for v in residual.values())


def sectors(q, c, anchor):
    d = q+19
    m = {0: (q+14, 5, q), 2: (5, 5, 19), -1: (5, 5, q)}[c]
    for h in range(6):
        for v in range(max(0, sum(m)-d-2*h), sum(m)-max(m)-2*h+1):
            u = sum(m)-2*v-3*h
            a = [max(t-v-h, 0) for t in m]
            b = [max(v+h-t, 0) for t in m]
            k = u-sum(a)
            if k < 0:
                continue
            assert k == v-sum(b)
            if c >= 0 and u+anchor-14 < 0:
                assert anchor == 4
                continue
            if c < 0 and u+v+h > q+5+anchor:
                assert anchor == 4
                continue
            cols = []
            for j in range(k+1):
                l = (0, k-j, j) if c == 0 else (j, k-j, 0)
                cols.append((tuple(t+s for t, s in zip(a, l)),
                             tuple(t+s for t, s in zip(b, l))))
            if c == 0:
                edge = int(v == q-2*h and k+h == 5)
                use = [{j: 1} for j in range(k+1-edge)]
            else:
                edge = int(c == 2 and h == 0 and v <= 5)
                s = (-1)**(5+v+h)
                use = [{j: 1, k-j: s} for j in range(edge, k//2+1)
                       if 2*j != k or s == 1]
            if use:
                yield (c, u, v, h, k, a[c] if c >= 0 else 0), cols, use


@cache
def entry(label, first, second):
    c, u, v, h, k, X = label
    x0, y0 = first
    x1, y1 = second
    L = 2*(u-X) if c >= 0 else u
    terms = []
    for l in range(k+1):
        det = mon(c, 2, 0, h+l)
        parts = defaultdict(dict)
        for I in allocate(l, tuple(map(min, x0, y0))):
            for J in allocate(l, tuple(map(min, x1, y1))):
                F = symmetric(c, 0, subtract(x0, I), subtract(x1, J), c, X, L)
                G = symmetric(c, 1, subtract(y0, I), subtract(y1, J), -1, 0, v)
                wt, rem = divmod(factorial(k)**2, fac(I)*fac(J))
                assert not rem and G.keys() == {0}
                for i, A in F.items():
                    plus(parts[i], mult(A, G[0]), wt)
        for i, W in parts.items():
            terms.append((l, i, mult(det, W)))
    return terms


def gram(label, cols, use, r, form):
    c, u, v, h, k, X = label
    dx = r-14 if c >= 0 else ZERO
    M = [[ZERO]*len(cols) for _ in cols]
    for i, row in enumerate(cols):
        for j, col in enumerate(cols[:i+1]):
            val = ZERO
            for l, a, pol in entry(label, row, col):
                F = factorial(l)*(-1)**l*prod(X+dx-t for t in range(a))
                F *= prod(u+v+1+dx-t for t in range(l, k))
                val += F*sum((z*form[b] for b, z in pol.items() if b in form), ZERO)
            M[i][j] = M[j][i] = val
    return [[sum((a*b*M[i][j] for i, a in v.items() for j, b in w.items()),
                 ZERO) for w in use] for v in use]


def elementary(M):
    """Newton's identities give all coefficients of det(I+t M)."""
    n = len(M)
    P, E, traces = M, [ONE], []
    for k in range(1, n+1):
        traces.append(sum(P[i][i] for i in range(n)))
        num = sum((-1)**j*E[k-1-j]*traces[j] for j in range(k))
        assert all(x % k == 0 for x in num.coeffs())
        E.append(Poly([x // k for x in num.coeffs()]))
        assert nonnegative(E[-1])
        if k < n:
            P = [[sum(P[i][h]*M[h][j] for h in range(n))
                  for j in range(n)] for i in range(n)]
    return sum(bool(t) for t in E[1:])


def check(q, anchor, ray, pair):
    assert len(pair) == 2
    r = Poly([anchor, int(ray)])
    m = (5, 5, q)
    small = sorted({a for t in tables(m, m) for a, s in [canonical(t)] if s})
    reps = {-1: small, 2: small, 0: coordinates(m)[1]}
    matrices = polys = 0
    for sign, packet in zip((1, -1), pair):
        b = values(packet["8"], r, 11)
        weights = {c: values(packet[str(c)], r, len(t)) for c, t in reps.items()}
        identity(q, r, b, weights, reps, sign)
        for c in (-1, 2, 0):
            form = functional(reps[c], weights[c])
            for label, cols, use in sectors(q, c, anchor):
                M = gram(label, cols, use, r, form)
                matrices += int(any(any(row) for row in M))
                polys += elementary(M)
    print(f"  q={q:2d}  r{'>' if ray else ''}={anchor:2d}   "
          f"{matrices} nonzero matrices   {polys} nonzero polynomials")
    return matrices, polys


if __name__ == "__main__":
    contacts, reductions = json.loads((HERE/"fifth-equality.json").read_text(
        encoding="ascii"))
    expected = [(q, 4, False) for q in range(5, 13, 2)]
    expected += [(q, 6, True) for q in range(5, 13, 2)]
    expected += [(q, r, False) for q in range(13, 21, 2)
                 for r in range(4, 25-q, 2)]
    assert sorted((q, r, ray) for q, r, ray, pair in contacts) == sorted(expected)
    assert all(type(ray) is bool for q, r, ray, pair in contacts)
    counts = [check(*arg) for arg in contacts]
    assert [(v["p"], v["q"], v["r"], v["chart"]) for v in reductions] == [
        (5, 13, 12, 7), (4, 13, 12, 7)]
    extra = sum(verify(v) for v in reductions)
    print("PASS", len(contacts)*2, "identities,", sum(i for i, j in counts),
          "nonzero matrices,", sum(j for i, j in counts),
          "nonzero polynomials,", extra, "further positive coefficient matrices")

