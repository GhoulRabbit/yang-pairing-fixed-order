"""Exact certificates at the third cut with three odd degrees.

Python >= 3.11, python-flint 0.9.0. Run with assertions enabled alongside
verify_finite.py, verify_20.py, verify_reduction.py and third-odd.json.
"""
from collections import defaultdict
from functools import cache
from math import factorial, lcm, prod
from pathlib import Path
import json

from verify_finite import angular, canonical, enc, fac, mult, plus, tables
from verify_20 import adjoint, allocate, coordinates, mon, positive, subtract
from verify_reduction import ZERO, entry, symmetric, x, y


HERE = Path(__file__).resolve().parent


def chart(q, r, mode):
    q0 = 9 if mode == 4 else q
    Q = q + (8*x if mode == 4 else ZERO)
    R = r + (8*x if mode else ZERO) + (8*y if mode == 4 else ZERO)
    A, B = (Q+1)*(R+1), 2*(Q+R)
    a, b = int(A[0, 0]), int(B[0, 0])
    if mode == 4:
        polys = [A*A, A*B, B*B, 8*y*A, 8*y*B]
        scales = [a*a, a*b, b*b, 8*a, 8*b]
    else:
        polys = [x**i for i in range(3 if mode == 7 else 1)]
        scales = [1]*len(polys)
    z = lcm(a*a, *scales)
    return q0, Q, R, [P*(z//s) for P, s in zip(polys, scales)], A, B, z//(a*a)


def sectors(p, q0, c):
    d = p+q0+9
    m = tuple(d-t if j == c else t for j, t in enumerate((p, 3, q0)))
    g = c if c >= 0 else 2
    s = 1-c if c in (0, 1) else -1
    assert m[g] == max(m)
    for h in range(min(m)+1):
        lo = max(0, sum(m)-d-2*h)
        hi = sum(m)-max(m)-2*h
        for v in range(lo, hi+1):
            u = sum(m)-2*v-3*h
            a = [max(t-v-h, 0) for t in m]
            b = [max(v+h-t, 0) for t in m]
            k = u-sum(a)
            if k < 0:
                continue
            assert k == v-sum(b)
            if c >= 0 or q0 == 9:
                assert b[g] == 0
            if s >= 0 and q0 == 9:
                assert a[s] == 0
            cols = []
            for j in range(k+1):
                if s < 0:
                    L = (j, k-j, 0)
                else:
                    L = (0, k-j, j) if s == 1 else (k-j, 0, j)
                cols.append((tuple(t+i for t, i in zip(a, L)),
                             tuple(t+i for t, i in zip(b, L))))
            X = max(row[g] for row, col in cols)
            Y = max(col[s] for row, col in cols) if s >= 0 else 0
            yield (c, u, v, h, k, X, Y), cols


@cache
def fixed_entry(label, row, col):
    """Harmonic formula at fixed q = 3,5. Only r may vary."""
    c, u, v, h, k, X, Y = label
    x0, y0 = row
    x1, y1 = col
    Lx = 2*(u-X+k) if c >= 0 else u
    result = []
    for ell in range(k+1):
        D = mon(c, 2, 0, h+ell)
        parts = defaultdict(dict)
        for I in allocate(ell, tuple(map(min, x0, y0))):
            for J in allocate(ell, tuple(map(min, x1, y1))):
                one = symmetric(c, 0, subtract(x0, I), subtract(x1, J),
                                c, X if c >= 0 else 0, Lx)
                two = symmetric(c, 1, subtract(y0, I), subtract(y1, J), -1, 0, v)
                w, rem = divmod(factorial(k)**2, fac(I)*fac(J))
                assert not rem and two.keys() == {0}
                for i, A in one.items():
                    plus(parts[i], mult(A, two[0]), w)
        for i, W in parts.items():
            result.append((ell, i, 0, mult(D, W)))
    return result


def test_sector(label, columns, q0, Q, R, form, levels):
    c, u, v, h, k, X, Y = label
    dx = Q-q0 if c == -1 else R-9
    dy = Q-q0 if c in (0, 1) else ZERO
    fn = entry if q0 == 9 else fixed_entry
    if q0 == 9 and c in (0, 1):
        powers = levels[str(label[:4])]
        assert len(powers) == len(columns)
        assert all(type(z) is int and 0 <= z <= 3 for z in powers)
    else:
        powers = [0]*len(columns)

    @cache
    def factor(ell, i, j):
        a = prod(X+dx-t for t in range(i))
        b = prod(Y+dy-t for t in range(j))
        d = prod(u+v+1+dx+dy-t for t in range(ell, k))
        return a*b*d*factorial(ell)*(-1)**ell

    coefficients = defaultdict(lambda: [[0]*len(columns) for _ in columns])
    for i, row in enumerate(columns):
        for j, col in enumerate(columns[:i+1]):
            P = ZERO
            for ell, a, b, pol in fn(label, row, col):
                P += factor(ell, a, b)*sum((z*form[key] for key, z in pol.items()
                                             if key in form), ZERO)
            P *= Q**(powers[i]+powers[j])
            for key, z in P.terms():
                coefficients[key][i][j] = coefficients[key][j][i] = int(z)
    for key, M in coefficients.items():
        keep = [i for i, row in enumerate(M) if any(row)]
        assert positive([[M[i][j] for j in keep] for i in keep]), (label, key)
    return len(coefficients)


def orbit(p, q0, t):
    if p == 3:
        if any(t[i] == 3 for i in (2, 5, 6, 7)):
            return None, 0
        return canonical(t)
    if t[1] == 2 or t[3] == 2:
        return None, 0
    if q0 == 3 and (t[5] == 3 or t[7] == 3):
        return None, 0
    return min(t, adjoint(t)), 1


def identity(p, q0, A, B, z, forms, den, w, n):
    # A common numerical factor clears the fixed rational constants.
    L = 420000
    assert all(type(i) is int and i >= 0 for i in w)
    assert len(w) == (8 if p == 3 else 3)
    assert all(type(t) is int and t > 0 for t in (n, den))
    m = (p, 3, q0)
    residual = defaultdict(lambda: ZERO)
    for t in tables(m, m):
        key, sign = orbit(p, q0, t)
        if not sign:
            continue
        g = int(t[0] == p and t[4] == 3 and t[8] == q0)
        if p == 3:
            T = int(t[4] == 3 and t[6] == 2)
            U = -int(t == (0, 1, 2, 1, 2, 0, 2, 0, q0-2))
            alpha = (L*19//25 if q0 == 3 else L*11//15)
            goal = n*(A*B*(L*U-alpha*T)-A*A*g*(L//10000))
            for j, a, b in angular(t, 3, q0):
                assert j < 4
                goal += L*(A*w[j]+B*w[4+j])*(A*a-B*b)
        else:
            X = int(t[4] == 3)
            V = int(t[0] == 2)
            Z = -int(t[4] == 0)
            C = int(t[1] == 0)
            beta = L*63//10 if q0 == 3 else L*11//2
            delta = L*981//1000 if q0 == 3 else L*975//1000
            K = L//2 + L*25//14
            goal = n*(A*A*g*(L*997//1000+beta)-A*B*(L*V+beta*X)-B*B*L*Z)
            goal += w[0]*A*(A*delta*g-B*L*X)+w[1]*A*L*(B*X-A*g)
            goal += w[2]*(A*B*(L*V+K*X)-A*A*(K+L*7//200)*g-B*B*L*C)
        value = sum(W[enc(t)] for W in forms)
        residual[key] += sign*(L*n*value-den*z*goal)
    assert all(not P for P in residual.values())


def verify(packet):
    p, q, r, mode = [packet[k] for k in ("p", "q", "r", "mode")]
    q0, Q, R, basis, A, B, z = chart(q, r, mode)
    channels = (-1, 2, 0) if p == 3 else (-1, 2, 1, 0)
    data = packet["forms"]
    ids, tabs = coordinates((p, 3, q0))
    assert len(data) == len(channels)
    forms = []
    for rows in data:
        assert len(rows) == len(basis)
        assert all(len(row) == len(tabs) and all(type(i) is int for i in row)
                   for row in rows)
        W = [sum((b*v for b, v in zip(basis, col)), ZERO) for col in zip(*rows)]
        forms.append({key: W[i] for key, i in ids.items()})
    identity(p, q0, A, B, z, forms, packet["denominator"],
             packet["weights"], packet["scale"])
    counts = []
    for c, W in zip(channels, forms):
        counts.append(sum(test_sector(label, cols, q0, Q, R, W, packet["levels"])
                          for label, cols in sectors(p, q0, c)))
    print(f"  p={p}  q={q}  r={r}  chart={mode}  {counts}  total {sum(counts)}")
    return sum(counts)


if __name__ == "__main__":
    packets = json.loads((HERE/"third-odd.json").read_text(encoding="ascii"))
    expected = [(p, *a) for p in (3, 2) for a in
                [(3, 3, 0), (3, 5, 7), (5, 5, 7), (7, 7, 4)]]
    keys = [tuple(v[k] for k in ("p", "q", "r", "mode")) for v in packets]
    assert all(type(t) is int for a in keys for t in a) and keys == expected
    total = sum(verify(v) for v in packets)
    print(f"PASS  {len(packets)} polynomial identities  {total} positive coefficient matrices")
