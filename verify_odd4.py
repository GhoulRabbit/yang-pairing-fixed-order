"""Equality at the fourth cut in odd dimension, remaining rays.

Run with assertions enabled after verify_cones.py and verify_equality.py.
The sector lists here use the actual fixed odd degree q, including q=5,7.
"""
from collections import defaultdict
from functools import cache
from math import factorial as f, prod
from pathlib import Path
import json

from verify_finite import angular, crossing, enc, fac, mult, plus
from verify_20 import allocate, mon, positive, subtract
from verify_reduction import ZERO, symmetric, x
from verify_cones import (ALL, LARGE, SMALL, coefficients, congruence,
                          functional, nonnegative, orbit, polynomials, transform)
from verify_equality import WITH_KERNEL, WITHOUT_KERNEL, trace_weights


HERE = Path(__file__).resolve().parent


def identity(beta, minus, zero, q, r):
    A = (q+1)*(q+3)*(r+2)*(r+4)
    B = 8*(q+r+1)*(q+r+3)
    X = (q-1)*(q-3)*(r+6)*(r+8)
    assert all(nonnegative(W, 4)[1] > 0 for W in beta[7:])
    exchanged = {enc(t) for t in ALL if t[4] == 0}
    rem = dict(zip(SMALL, minus))
    for t, w in zip(LARGE, zero):
        rem[orbit(t)] += w
    for t in ALL:
        value = ZERO
        for i, g, h in angular(t, 4, 15):
            value += beta[i]*(A*g-B*h)
            if i == 0:
                value -= beta[7]*X*g
            if i == 6:
                value += (beta[7]*B-beta[8]*X)*g
        z = sum(w for a, w in crossing(t, 2).items() if a in exchanged)
        value += beta[8]*B*z
        rem[orbit(t)] -= value
    assert all(not v for v in rem.values())


def sectors(q, c):
    d = q+18
    m = (4, 4, q) if c == -1 else (q+14, 4, q)
    for h in range(5):
        for v in range(max(0, sum(m)-d-2*h), sum(m)-max(m)-2*h+1):
            u = sum(m)-2*v-3*h
            a = [max(t-v-h, 0) for t in m]
            b = [max(v+h-t, 0) for t in m]
            k = u-sum(a)
            if k < 0:
                continue
            assert k == v-sum(b)
            cols = []
            for j in range(k+1):
                l = (j, k-j, 0) if c < 0 else (0, k-j, j)
                cols.append((tuple(t+s for t, s in zip(a, l)),
                             tuple(t+s for t, s in zip(b, l))))
            yield (c, u, v, h, k, a[0] if c == 0 else 0), cols


@cache
def entry(label, first, second):
    c, u, v, h, k, X = label
    x0, y0 = first
    x1, y1 = second
    L = 2*(u-X) if c == 0 else u
    terms = []
    for l in range(k+1):
        det = mon(c, 2, 0, h+l)
        parts = defaultdict(dict)
        for I in allocate(l, tuple(map(min, x0, y0))):
            for J in allocate(l, tuple(map(min, x1, y1))):
                F = symmetric(c, 0, subtract(x0, I), subtract(x1, J), c, X, L)
                G = symmetric(c, 1, subtract(y0, I), subtract(y1, J), -1, 0, v)
                wt, rem = divmod(f(k)**2, fac(I)*fac(J))
                assert not rem and G.keys() == {0}
                for i, A in F.items():
                    plus(parts[i], mult(A, G[0]), wt)
        for i, W in parts.items():
            terms.append((l, i, mult(det, W)))
    return terms


def gram(label, cols, r, form):
    c, u, v, h, k, X = label
    dx = r-14 if c == 0 else ZERO
    M = [[ZERO]*len(cols) for _ in cols]
    for i, row in enumerate(cols):
        for j, col in enumerate(cols[:i+1]):
            val = ZERO
            for l, a, pol in entry(label, row, col):
                F = f(l)*(-1)**l*prod(X+dx-t for t in range(a))
                F *= prod(u+v+1+dx-t for t in range(l, k))
                val += F*sum((z*form[b] for b, z in pol.items() if b in form), ZERO)
            M[i][j] = M[j][i] = val
    if c == 0:
        return M
    sig = (-1)**(v+h)
    U = [{j: 1, k-j: sig} for j in range(k//2+1) if 2*j != k or sig == 1]
    return congruence(M, U)


def check(chart, vectors, q):
    r = x
    beta, minus, zero = [polynomials(chart[str(c)], n, ZERO+q, r, True)
                         for c, n in ((8, 9), (-1, 38), (0, 105))]
    identity(beta, minus, zero, q, r)
    T = trace_weights(ZERO+q, r)
    total = 0
    active = []
    for c, reps, vals in [(-1, SMALL, minus), (0, LARGE, zero)]:
        form = functional(reps, vals)
        for label, cols in sectors(q, c):
            _, u, v, h, k, X = label
            key = (c, u+15-q, v, h) if c < 0 else (c, u, v+15-q, h)
            M = gram(label, cols, r, form)
            if c == 0:
                W = gram(label, cols, r, T)
                if key not in (WITH_KERNEL, WITHOUT_KERNEL):
                    assert not any(y for row in W for y in row)
                else:
                    active.append(key)
            if not any(y for row in M for y in row):
                assert key not in (WITH_KERNEL, WITHOUT_KERNEL)
                continue
            if key in vectors:
                V = [sum((a*q**i*r**j for i, j, a in t), ZERO)
                     for t in vectors[key][:len(M)]]
                assert len(V) == len(M)
                assert all(not sum((a*b for a, b in zip(row, V)), ZERO)
                           for row in M)
                if key == WITH_KERNEL:
                    assert nonnegative(V[0], 4)[1] > 0
                    assert all(not sum((a*b for a, b in zip(row, V)), ZERO)
                               for row in W)
                assert V[0], key
                M = [row[1:] for row in M[1:]]
            if key in (WITH_KERNEL, WITHOUT_KERNEL):
                assert len(M) == 4 and positive([[int(v(4, 0)) for v in row] for row in M])
            if M:
                M = transform(key, M, 7, ZERO+q, r)
                total += coefficients(M, 4, 7, key)
    assert set(active) == {WITH_KERNEL, WITHOUT_KERNEL}
    print(f"q={q:2d}   {total} nonzero coefficient matrices")
    return total


if __name__ == "__main__":
    records = json.loads((HERE/"eq-rays.json").read_text(encoding="ascii"))
    v = json.loads((HERE/"four-cones.json").read_text(encoding="ascii"))
    vectors = {tuple(k): V for k, V in v["vectors"][0]}
    assert len(records) == 8
    print("PASS", sum(check(W, vectors, q) for W, q in zip(records, range(5, 21, 2))))

