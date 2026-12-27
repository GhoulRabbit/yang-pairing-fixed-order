"""Check the sharp fourth-cut comparison in odd dimension.

Requires Python 3.11+, python-flint (tested with 0.9.0), verify_finite.py,
verify_20.py, verify_reduction.py and four-cones.json. All tests use exact
integers and polynomials. Run with assertions enabled, without -O.
"""
from collections import defaultdict
from functools import cache
from itertools import product
from math import factorial as fac, prod
from pathlib import Path
import json

from verify_finite import R, angular, crossing, enc, tables
from verify_20 import adjoint, coordinates, positive
from verify_reduction import CTX, ZERO, entry, x, y

HERE = Path(__file__).resolve().parent
ONE = CTX.constant(1)
MARGINS = (4, 4, 15)


def orbit(t):
    images = []
    for a, b in product(((0, 1, 2), (1, 0, 2)), repeat=2):
        s = tuple(t[3*i+j] for i in a for j in b)
        images.extend((s, adjoint(s)))
    return min(images)


ALL = list(tables(MARGINS, MARGINS))
SMALL = sorted({orbit(t) for t in ALL})
LARGE = coordinates(MARGINS)[1]
assert (len(ALL), len(SMALL), len(LARGE)) == (155, 38, 105)


def arguments(mode, anchor, fixed=0):
    if mode == 4:
        return x, x-1+y, anchor
    if mode == 5:
        return x+1+y, x, anchor
    if mode == 6:
        return x, ZERO+fixed, anchor
    assert mode == 7
    return ZERO+fixed, x, anchor


def polynomials(rows, count, q, r, ray):
    vals = [ZERO]*count
    for i, j, coeffs in rows:
        assert type(i) is int and type(j) is int and min(i, j) >= 0
        assert i+j <= (3 if ray else 9) and (not ray or j == 0)
        assert len(coeffs) == count and all(type(v) is int for v in coeffs)
        mon = x**i if ray else q**i*r**j
        vals = [p+v*mon for p, v in zip(vals, coeffs)]
    return vals


def functional(reps, coeffs):
    # On a monomial read twice the real coefficient. A pair exchanged by
    # transpose receives the weight once at each of its two members.
    result = {}
    for t, v in zip(reps, coeffs):
        tt = adjoint(t)
        assert enc(t) not in result and enc(tt) not in result
        result[enc(t)] = result[enc(tt)] = (2 if t == tt else 1)*v
    return result


def nonnegative(p, anchor):
    P = p.compose(x+anchor, y)
    assert all(v >= 0 for ij, v in P.terms())
    return sum(1 for _ in P.terms()), int(P[0, 0])


def identity(beta, minus, zero, q, r, anchor):
    A = (q+1)*(q+3)*(r+2)*(r+4)
    B = 8*(q+r+1)*(q+r+3)
    X = (q-1)*(q-3)*(r+6)*(r+8)
    signs = beta[:6]+beta[7:]+[B*beta[0]+X*beta[6]]
    counts = [nonnegative(t, anchor) for t in signs]
    assert all(c > 0 for n, c in counts)
    # The middle diagonal vanishes in the complemented last-color sum.
    # The diagonal exponents follow from the margins. The code encodes
    # the six remaining exponents of a table.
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
    return sum(n for n, _ in counts)


def sectors(c, ray_q):
    # Reference q=15, r=14. The first color is complemented for c=0.
    d = 33
    m = (29, 4, 15) if c == 0 else MARGINS
    for h in range(5):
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
            cols = []
            for j in range(k+1):
                l = (j, k-j, 0) if c < 0 else (
                    (k-j, 0, j) if ray_q else (0, k-j, j))
                cols.append((tuple(t+s for t, s in zip(a, l)),
                             tuple(t+s for t, s in zip(b, l))))
            X = max(i[2 if c < 0 else 0] for i, j in cols)
            Y = max(j[1] for i, j in cols) if c == 0 else 0
            yield (c, u, v, h, k, X, Y), cols


def gram(label, cols, q, r, form):
    c, u, v, h, k, X, Y = label
    dx, dy = (q-15, ZERO) if c < 0 else (r-14, q-15)

    @cache
    def factor(l, a, b):
        return (prod(X+dx-t for t in range(a))
                * prod(Y+dy-t for t in range(b))
                * prod(u+v+1+dx+dy-t for t in range(l, k))
                * fac(l)*(-1)**l)

    M = [[ZERO]*len(cols) for _ in cols]
    for i, row in enumerate(cols):
        for j, col in enumerate(cols[:i+1]):
            t = ZERO
            for l, a, b, pol in entry(label, row, col):
                val = sum((z*form[key] for key, z in pol.items()
                           if z and key in form), ZERO)
                t += factor(l, a, b)*val
            M[i][j] = M[j][i] = t
    if c == 0:
        return M
    sig = (-1)**(v+h)
    keep = [j for j in range(k//2+1) if k != 2*j or sig == 1]
    U = [{j: 1, k-j: sig} for j in keep]
    return congruence(M, U)


def congruence(M, cols):
    return [[sum((a*b*M[i][j] for i, a in v.items() for j, b in w.items()),
                 ZERO) for w in cols] for v in cols]


def compress(label, M, vectors, mode, q, r):
    key = label[:4]
    if key not in vectors:
        return M
    v = [sum((a*q**i*r**j for i, j, a in t), ZERO) for t in vectors[key]]
    assert len(v) == len(M)
    assert all(not sum((a*b for a, b in zip(row, v)), ZERO) for row in M)
    j = int(key == (0, 19, 13, 1) and mode <= 5)
    assert v[j]
    keep = [i for i in range(len(M)) if i != j]
    return [[M[i][k] for k in keep] for i in keep]


def transform(label, M, mode, q, r):
    """Invertible column operations. The indices start at zero."""
    key = label[:4]
    cols = [{i: 1} for i in range(len(M))]
    if mode == 7 and key == (0, 19, 13, 1):
        cols[2] = {0: r*(q-4), 2: 9*r}
    if mode <= 5:
        if key == (0, 18, 15, 0):
            cols[2] = {0: -3*q, 1: q, 2: 9}
        if key in ((0, 14, 17, 0), (0, 20, 11, 2), (0, 16, 13, 2)):
            cols[0] = {0: -1, 1: 1}
            if mode == 5:
                cols[1] = {0: q}
    M = congruence(M, cols)
    if mode == 5:
        # y=q-r-1. Multiply the ith column by q^((max e-e_i)/2)
        # where e_i is the y-degree of its diagonal entry.
        e = [max(int(ij[1]) for ij, z in M[i][i].terms())
             for i in range(len(M))]
        assert all((max(e)-v) % 2 == 0 for v in e)
        M = congruence(M, [{i: q**((max(e)-v)//2)} for i, v in enumerate(e)])
    return M



def coefficients(M, anchor, mode, label):
    d = len(M)
    layers = defaultdict(lambda: [[ZERO]*d for _ in range(d)])
    for i, row in enumerate(M):
        for j, pol in enumerate(row):
            for (s, t), a in pol.terms():
                L = layers[int(t)]
                L[i][j] = L[i][j]+int(a)*x**int(s)
    count = 0
    for t, A in layers.items():
        if mode <= 5:
            deg = [int(A[i][i].total_degree()) for i in range(d)]
            assert min(deg) >= 0
            A = congruence(A, [{i: x**((max(deg)-a)//2)}
                                for i, a in enumerate(deg)])
        mats = defaultdict(lambda: [[0]*d for _ in range(d)])
        for i, row in enumerate(A):
            for j, pol in enumerate(row):
                for (s, z), a in pol.compose(x+anchor, y).terms():
                    assert z == 0
                    mats[int(s)][i][j] = int(a)
        for s, B in mats.items():
            assert all(B[i][j] == B[j][i] for i in range(d) for j in range(d))
            keep = [i for i, row in enumerate(B) if any(row)]
            assert keep and positive([[B[i][j] for j in keep] for i in keep]), (
                mode, label, s, t)
            count += 1
    return count


def check(obj, vec, mode, anchor, fixed):
    q, r, start = arguments(mode, anchor, fixed)
    beta, minus, zero = [polynomials(obj[str(c)], n, q, r, mode > 5)
                         for c, n in ((8, 9), (-1, 38), (0, 105))]
    scalars = identity(beta, minus, zero, q, r, start)
    blocks = 0
    used = 0
    for c, reps, vals in [(-1, SMALL, minus), (0, LARGE, zero)]:
        form = functional(reps, vals)
        for label, cols in sectors(c, mode == 6):
            M = gram(label, cols, q, r, form)
            if not M:
                continue
            used += int(label[:4] in vec)
            M = compress(label, M, vec, mode, q, r)
            if M:
                M = transform(label, M, mode, q, r)
                blocks += coefficients(M, start, mode, label)
    assert used == len(vec) == 38
    print(f"{mode:5d} {anchor:6d} {fixed:5d} {used:7d} {scalars:7d} {blocks:7d}",
          flush=True)
    return used, scalars, blocks


def main():
    data = json.loads((HERE/"four-cones.json").read_text(encoding="ascii"))
    assert data["start"] == [25, 14]
    charts = [(4, 25, 0), (5, 14, 0)]
    charts += [(6, max(15, 25-r), r) for r in range(4, 14, 2)]
    charts += [(7, max(4, 25-q), q) for q in range(15, 25, 2)]
    vectors = [{tuple(t): v for t, v in a} for a in data["vectors"]]
    assert len(vectors) == 2 and len(charts) == len(data["charts"])
    print("chart anchor fixed vectors scalars  blocks")
    stats = []
    for (mode, anchor, fixed), obj in zip(charts, data["charts"]):
        stats.append(check(obj, vectors[int(mode == 6)], mode, anchor, fixed))
    print("totals", *(sum(v) for v in zip(*stats)))
    print(f"PASS {38*len(charts)} orbit identities and all sign tests")


if __name__ == "__main__":
    main()

