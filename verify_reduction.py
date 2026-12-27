"""Exact verification of the reduction of the fifth cut to the fourth cut.

Python 3.11 or later with python-flint (tested with 0.9.0), assertions
enabled. Uses only exact integers, rational numbers and bivariate integer
polynomials. No numerical solver. Run next to verify_20.py, verify_finite.py
and reduction.json.
"""
from collections import defaultdict
from fractions import Fraction
from functools import cache
from math import factorial as f, lcm, prod
from pathlib import Path
import json

from flint import fmpz_mpoly_ctx
from verify_finite import ONE, angular, enc, fac, mult, plus, tables
from verify_20 import allocate, coordinates, mon, orbit, positive, subtract


HERE = Path(__file__).resolve().parent
CTX = fmpz_mpoly_ctx.get(["x", "y"])
x, y = CTX.gens()
ZERO = CTX.constant(0)


def sectors(p, c, mode):
    """List the sectors and divided columns at the reference (15,14)."""
    d = p + 29
    m = tuple(d-i if j == c else i for j, i in enumerate((p, 5, 15)))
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
            assert k == v-sum(b) and b[g] == 0
            if s >= 0:
                assert a[s] == 0
            pivot = s if s >= 0 and mode in (5, 6) else g
            t = 2 if s >= 0 else 0
            z = 3-pivot-t
            columns = []
            for j in range(k+1):
                w = [0, 0, 0]
                w[t], w[z] = j, k-j
                row = tuple(i+l for i, l in zip(a, w))
                col = tuple(i+l for i, l in zip(b, w))
                columns.append((row, col))
            X = max(row[g] for row, col in columns)
            Y = max(col[s] for row, col in columns) if s >= 0 else 0
            yield (c, u, v, h, k, X, Y), columns


@cache
def symmetric(c, kind, a, b, pivot, top, L):
    """L! times the divided table sum with the varying factorial omitted.

    Both pivot margins are at least half the total at the reference.
    All possible off-pivot data are therefore present in this list.
    """
    out = defaultdict(dict)
    if pivot >= 0:
        assert 2*a[pivot] >= sum(a) and 2*b[pivot] >= sum(b)
        assert mon(c, kind, 4*pivot, 1) == ONE
    for table in tables(a, b):
        pol = ONE
        for i, j in enumerate(table):
            if j:
                pol = mult(pol, mon(c, kind, i, j))
        m = table[4*pivot] if pivot >= 0 else 0
        value, rem = divmod(f(L), fac(table)//f(m))
        assert not rem and top >= m
        plus(out[top-m], pol, value)
    return dict(out)


@cache
def entry(label, row, col):
    """Group the harmonic projector terms by their falling products."""
    c, u, v, h, k, X, Y = label
    x0, y0 = row
    x1, y1 = col
    g = c if c >= 0 else 2
    s = 1-c if c in (0, 1) else -1
    Lx = 2*(u-X+k)
    Ly = 2*(v-Y+k) if s >= 0 else v
    first = tuple(map(min, x0, y0))
    second = tuple(map(min, x1, y1))
    results = []
    for ell in range(k+1):
        det = mon(c, 2, 0, h+ell)
        parts = defaultdict(dict)
        for I in allocate(ell, first):
            for J in allocate(ell, second):
                one = symmetric(c, 0, subtract(x0, I), subtract(x1, J), g, X, Lx)
                two = symmetric(c, 1, subtract(y0, I), subtract(y1, J), s, Y, Ly)
                wt, rem = divmod(f(k)**2, fac(I)*fac(J))
                assert not rem
                for i, A in one.items():
                    for j, B in two.items():
                        plus(parts[i, j], mult(A, B), wt)
        for (i, j), pol in parts.items():
            results.append((ell, i, j, mult(det, pol)))
    return results


def region(p, q, r, mode):
    """Return the actual degrees and a common scaling of the row basis."""
    Q = q + (20*x if mode != 7 else ZERO) + (20*y if mode == 5 else ZERO)
    R = r + (20*x if mode != 6 else ZERO) + (20*y if mode == 4 else ZERO)
    D, E = (Q+1)*(R+2), (Q+3)*(R+4)
    G, H = Q+R+1, Q+R+3
    A, B = D*E, G*H
    if mode in (6, 7):
        # The identity uses powers of x. Its target is expressed in
        # powers of the two normalized polynomials A/A(0) and B/B(0).
        return Q, R, [x**i for i in range(3 if p == 5 else 5)], A, B
    basis = [A*A, A*B, B*B, D*D*E*G, D*G*G*H]
    assert all(not (P % G) for P in basis[1:])
    common = lcm(*(int(P[0, 0]) for P in basis))
    scales = [common//int(P[0, 0]) for P in basis]
    basis += [20*y*(P//G) for P in basis[1:]]
    return Q, R, [P*z for P, z in zip(basis, scales+scales[1:])], A, B


def restriction(p, mode, label, R, mx, T):
    """Columns spanning the subspace to be tested, with positive rescaling.

    On the rays (6,7) the full space is tested.
    """
    c, u, v, h, k, X, Y = label
    full = [{i: 1} for i in range(k+1)]
    if mode in (6, 7):
        return full
    if p == 5 and c in (-1, 2):
        sig = (-1)**(5+v+h)
        edge = int(c == 2 and h == 0 and v <= 5)
        U = []
        for j in range(edge, k//2+1):
            if k == 2*j and sig < 0:
                continue
            U.append({j: 1, k-j: sig})
        return U
    if p == 5 and c == 0 and u+v+h == 34:
        assert k == 5-h
        if mode == 4:
            U = full[:-1]
        else:
            U = [{i: (k-i)*(X+R-14-i), i+1: (h+i+1)*(i+1)} for i in range(k)]
    else:
        U = full
    if U and c in (0, 1):
        levels = mx[str(label[:4])]
        assert len(levels) == len(U)
        assert all(type(d) is int and 0 <= d <= 2 for d in levels)
        for row, d in zip(U, levels):
            for i in row:
                row[i] *= (T+20*x)**d*T**(max(levels)-d)
        if p == 4 and k == 4:
            U = U[1:]
    return U


def verify_sector(label, columns, U, Q, R, basis, form, ids):
    c, u, v, h, k, X, Y = label
    dx = Q-15 if c == -1 else R-14
    dy = Q-15 if c in (0, 1) else ZERO

    @cache
    def falling(ell, i, j):
        a = prod(X+dx-t for t in range(i))
        b = prod(Y+dy-t for t in range(j))
        d = prod(u+v+1+dx+dy-t for t in range(ell, k))
        return a*b*d*f(ell)*(-1)**ell

    matrix = [[ZERO for _ in columns] for _ in columns]
    for i, row in enumerate(columns):
        for j, col in enumerate(columns[:i+1]):
            terms = [ZERO for _ in basis]
            for ell, a, b, pol in entry(label, row, col):
                coords = [(ids[key], val) for key, val in pol.items() if val]
                factor = falling(ell, a, b)
                for t, W in enumerate(form):
                    terms[t] = terms[t] + factor*sum(z*W[t0] for t0, z in coords)
            matrix[i][j] = matrix[j][i] = sum(z*w for z, w in zip(basis, terms))
    out = defaultdict(lambda: [[0]*len(U) for _ in U])
    for i, row in enumerate(U):
        for j, col in enumerate(U[:i+1]):
            pol = sum(a*b*matrix[u0][v0] for u0, a in row.items()
                      for v0, b in col.items())
            for key, val in pol.terms():
                out[key][i][j] = out[key][j][i] = int(val)
    for key, mat in out.items():
        keep = [i for i, row in enumerate(mat) if any(row)]
        assert positive([[mat[i][j] for j in keep] for i in keep]), (label, key)
    return len(out)


def identity(obj, A, B, channels):
    """Verify the identities on real table orbits using rational arithmetic."""
    p, mode = obj["p"], obj["chart"]
    data = obj["forms"]
    w, den = obj["weights"], obj["denominator"]
    n, tau = obj["scale"], obj["tau"]
    assert all(type(t) is int for t in [den, n, tau]) and den > 0 and n > 0
    assert all(type(t) is int and t >= 0 for t in w)
    assert len(w) == (1 if p == 4 else 10 if mode < 6 else 7)
    assert 100*tau <= 99*n if p == 4 else 1000*tau <= -n
    m = (p, 5, 15)
    ids, tabs = coordinates(m)
    slots = 9 if mode < 6 else 3 if p == 5 else 5
    assert len(data) == len(channels)
    assert all(len(form) == slots for form in data)
    assert all(len(row) == len(tabs) and all(type(i) is int for i in row)
               for form in data for row in form)
    y0 = Fraction(int(A[0, 0]), 8*int(B[0, 0]))
    if mode >= 6:
        ray = [A, B] if p == 5 else [A*A, A*B, B*B]
        assert all(P.total_degree() < slots for P in ray)
    out = defaultdict(lambda: [0]*slots)
    for table in tables(m, m):
        tag, sign = orbit(p, table)
        if not sign:
            continue
        j = ids[enc(table)]
        val = [sum(form[h][j] for form in data) for h in range(slots)]
        g = int(table[0] == p and table[4] == 5 and table[8] == 15)
        if p == 4:
            goal = [Fraction((1000*tau+981*w[0])*g, 1000*n),
                    -(w[0]*int(table[4] == 5)+n*int(table[0] == 4))/y0/n,
                    int(table[4] == 0)/(y0*y0)]
        else:
            U = -int(table == (0, 1, 4, 1, 4, 0, 4, 0, 11))
            T = int(table[4] == 5 and table[6] == 4)
            goal = [Fraction(tau*g, n), (U-Fraction(19*T, 25))/y0, 0]
            a, b = (w[:3]+[0]*4, w[3:]) if mode < 6 else (w, [0]*7)
            for i, z, t in angular(table, p, 15):
                goal[0] += Fraction(a[i]*z, n)
                goal[1] += Fraction(b[i]*z, n)-a[i]*t/y0/n
                goal[2] -= b[i]*t/y0/n
        if mode >= 6:
            assert len(ray) == 3 or not goal[2]
            goal = [sum(z*Fraction(int(P[i, 0]), int(P[0, 0]))
                        for P, z in zip(ray, goal)) for i in range(slots)]
        for i, z in enumerate(goal):
            val[i] -= den*z
        for i, z in enumerate(val):
            out[tag][i] += sign*z
    assert len(out) == (51 if p == 5 else 130)
    assert all(not any(row) for row in out.values())
    return ids


def verify(obj):
    p, q, r, mode = [obj[k] for k in ("p", "q", "r", "chart")]
    channels = (-1, 2, 0) if p == 5 else (-1, 2, 1, 0)
    Q, R, basis, A, B = region(p, q, r, mode)
    ids = identity(obj, A, B, channels)
    T = r if mode == 5 else q
    counts = []
    for c, form in zip(channels, obj["forms"]):
        n = 0
        for label, columns in sectors(p, c, mode):
            U = restriction(p, mode, label, R, obj.get("mx"), T)
            if U:
                n += verify_sector(label, columns, U, Q, R, basis, form, ids)
        counts.append(n)
    print(f"  p={p}, chart={mode}, anchor=({q},{r})   {counts}   total {sum(counts)}",
          flush=True)
    return sum(counts)


if __name__ == "__main__":
    packets = json.loads((HERE/"reduction.json").read_text(encoding="ascii"))
    expected = set()
    for p, (q0, r0) in [(5, (19, 14)), (4, (25, 20))]:
        expected.update((p, q0, r0, mode) for mode in (4, 5))
        expected.update((p, max(15, 25-r), r, 6) for r in range(4, r0, 2))
        expected.update((p, q, 10, 7) for q in range(15, q0, 2))
    keys = [tuple(obj[k] for k in ("p", "q", "r", "chart")) for obj in packets]
    assert all(type(z) is int for key in keys for z in key)
    assert len(keys) == len(expected) and set(keys) == expected
    total = sum(verify(obj) for obj in packets)
    print(f"PASS    {len(keys)} regions    {total} positive coefficient matrices")

