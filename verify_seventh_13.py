"""Seventh-cut certificates for the triple (7,13,r), r even and at least 10.

Run with assertions enabled and the other verification modules present.
"""

from collections import defaultdict
from math import comb, gcd
from pathlib import Path
import json

from flint import fmpz_mat
from verify_finite import angular, canonical, tables
from verify_20 import coordinates
from verify_fifth_equality import (
    ZERO, Poly, elementary, functional, gram, nonnegative, values,
)


HERE = Path(__file__).resolve().parent


def exchange_rows(q):
    # Columns are indexed by j, in increasing order.
    def choose(n, k):
        return comb(n, k) if 0 <= k <= n else 0
    T = fmpz_mat([[sum((-1)**s * choose(7-j, s) * choose(q-j, s)
                       * choose(j, i-s) for s in range(i+1))
                   for j in range(8)] for i in range(8)])
    inv = T.inv()
    rows = []
    for j in range(7, -1, -1 if q == 13 else -2):
        v = [int(inv[j, i]*abs(T.det())) for i in range(8)]
        v = [t//gcd(*v) for t in v]
        u = fmpz_mat([v])*T
        assert all((u[0, i] > 0 if i == j else u[0, i] == 0)
                   for i in range(8))
        if q == 7:
            rows.append([v[i]+v[7-i] for i in range(4)] + [0]*6)
        else:
            rows.append(v[:1]+[0]*3+v[1:7])
    return rows


def orbit(t):
    if any(t[i] == 7 for i in (2, 5, 6, 7)):
        return None, 0
    return canonical(t)


def sectors(c):
    m = {0: (27, 7, 13), 2: (7, 7, 21), -1: (7, 7, 13)}[c]
    for h in range(8):
        for v in range(max(0, sum(m)-34-2*h), sum(m)-max(m)-2*h+1):
            u = sum(m)-2*v-3*h
            a = [max(t-v-h, 0) for t in m]
            b = [max(v+h-t, 0) for t in m]
            k = u-sum(a)
            if k < 0:
                continue
            assert k == v-sum(b)
            cols = []
            for j in range(k+1):
                l = (0, k-j, j) if c == 0 else (j, k-j, 0)
                cols.append((tuple(t+s for t, s in zip(a, l)),
                             tuple(t+s for t, s in zip(b, l))))
            if c == 0:
                edge = int(v == 13-2*h and k+h == 7)
                use = [{j: 1} for j in range(k+1-edge)]
            else:
                edge = int(c == 2 and h == 0 and v <= 7)
                s = (-1)**(7+v+h)
                use = [{j: 1, k-j: s} for j in range(edge, k//2+1)
                       if 2*j != k or s == 1]
            if use:
                yield (c, u, v, h, k, a[c] if c >= 0 else 0), cols, use


def check(r0, ray, packet):
    r = Poly([r0, int(ray)])
    m = (7, 7, 13)
    small = sorted({a for t in tables(m, m) for a, s in [canonical(t)] if s})
    reps = {-1: small, 2: small, 0: coordinates(m)[1]}
    weights = {c: values(packet[str(c)], r, len(t)) for c, t in reps.items()}
    b = values(packet['8'], r, 25)
    assert all(nonnegative(x) for x in b)
    assert b[0][0] > 0 and b[10][0] > 0 and b[11][0] > 0 and b[12][0] > 0
    for f, row in zip(b[13:], exchange_rows(7)+exchange_rows(13)):
        for j, a in enumerate(row):
            b[j] += f*a
    A = 14*16*18*(r+2)*(r+4)*(r+6)
    B = 48*(r+14)*(r+16)*(r+18)
    X = 8*10*12*(r+8)*(r+10)*(r+12)
    residual = defaultdict(Poly)
    for c in reps:
        for t, v in zip(reps[c], weights[c]):
            a, s = orbit(t)
            if s:
                residual[a] -= s*v
    for t in tables(m, m):
        a, s = orbit(t)
        if not s:
            continue
        g = [0]*10
        h = [0]*10
        for i, u, v in angular(t, 7, 13):
            assert i < 10
            g[i] += u
            h[i] += v
        V = 7*g[0]-5*g[1]+3*g[2]-g[3]
        T = g[9]
        U = -int(t == (0, 1, 6, 1, 6, 0, 6, 0, 7))
        Z = int(t[0] == 1 and t[1] == t[3] == 0)
        val = sum(b[i]*(A*g[i]-B*h[i]) for i in range(10))
        val -= b[10]*(V-T)+b[11]*(X*T-B*Z)+b[12]*(T-U)
        residual[a] += s*val
    assert all(not v for v in residual.values())
    count = polynomials = 0
    for c in reps:
        form = functional(reps[c], weights[c])
        for label, cols, use in sectors(c):
            M = gram(label, cols, use, r, form)
            count += int(any(any(row) for row in M))
            polynomials += elementary(M)
    print(f"  r{'>' if ray else ''}={r0:2d}   "
          f"{count} matrices   {polynomials} nonzero polynomials")
    return count, polynomials


if __name__ == '__main__':
    data = json.loads((HERE/'seventh-13.json').read_text('ascii'))
    anchor = data[-1][0]
    assert anchor >= 10 and anchor % 2 == 0
    assert [t for t, _ in data] == list(range(10, anchor+1, 2))
    costs = [check(r, r == anchor, packet) for r, packet in data]
    print('PASS', len(data), 'identities,', sum(n for n, _ in costs),
          'matrices,', sum(k for _, k in costs), 'nonzero polynomials')

