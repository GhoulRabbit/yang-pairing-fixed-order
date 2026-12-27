"""Exact tests for the ninth cut of twenty particles.

Run with assertions enabled and the preceding verification modules present.
"""

from collections import defaultdict
from pathlib import Path
import json

from verify_finite import angular, canonical, tables
from verify_20 import coordinates
from verify_fifth_equality import (
    Poly, elementary, functional, gram, nonnegative, values,
)


HERE = Path(__file__).resolve().parent


def orbit(t):
    if any(t[j] == 9 for j in (2, 5, 6, 7)):
        return None, 0
    return canonical(t)


def sectors():
    m = (25, 9, 11)
    for h in range(10):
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
                l = (0, k-j, j)
                cols.append((tuple(t+s for t, s in zip(a, l)),
                             tuple(t+s for t, s in zip(b, l))))
            edge = int(v == 11-2*h and k+h == 9)
            use = [{j: 1} for j in range(k+1-edge)]
            if use:
                yield (0, u, v, h, k, a[0]), cols, use


def check(anchor, ray, packet):
    r = Poly([anchor, int(ray)])
    m = (9, 9, 11)
    reps = coordinates(m)[1]
    weights = values(packet['0'], r, len(reps))
    b = values(packet['8'], r, 16)
    assert all(nonnegative(x) for x in b)
    assert b[0][0] > 0
    A = 126*(r+2)*(r+4)*(r+6)*(r+8)
    B = (r+12)*(r+14)*(r+16)*(r+18)
    C = 14*(r+4)*(r+6)*(r+8)
    D = (r+12)*(r+14)*(r+16)
    X = 5*(r+10)
    residual = defaultdict(Poly)
    for t, f in zip(reps, weights):
        key, sign = orbit(t)
        if sign:
            residual[key] -= sign*f
    for t in tables(m, m):
        key, sign = orbit(t)
        if not sign:
            continue
        g = [0]*13
        h = [0]*13
        for i, u, v in angular(t, 9, 11):
            assert i < 13
            g[i] += u
            h[i] += v
        T = g[12]
        U = -int(t == (0, 1, 8, 1, 8, 0, 8, 0, 3))
        V = 9*g[0]-7*g[1]+5*g[2]-3*g[3]+g[4]
        Z = int(t[0] == 1 and t[1] == t[3] == 0)
        val = sum(b[i]*(A*g[i]-B*h[i]) for i in range(13))
        val -= b[13]*(D*V-C*T)+b[14]*(X*T-(r+18)*Z)+b[15]*(T-U)
        residual[key] += sign*val
    assert all(not v for v in residual.values())
    count = polynomials = 0
    form = functional(reps, weights)
    for label, cols, use in sectors():
        M = gram(label, cols, use, r, form)
        count += int(any(any(row) for row in M))
        polynomials += elementary(M)
    print(f"  r{'>' if ray else ''}={anchor:2d}   "
          f"{count} matrices   {polynomials} nonzero polynomials")
    return count, polynomials


if __name__ == '__main__':
    data = json.loads((HERE/'ninth-11.json').read_text('ascii'))
    anchor = data[-1][0]
    assert anchor >= 10 and anchor % 2 == 0
    assert [t for t, _ in data] == list(range(10, anchor+1, 2))
    checks = [check(r, r == anchor, packet) for r, packet in data]
    print('PASS', len(data), 'identities,', sum(n for n, _ in checks),
          'matrices,', sum(k for _, k in checks), 'nonzero polynomials')

