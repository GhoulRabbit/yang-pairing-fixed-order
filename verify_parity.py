"""Standalone exact rational verifier. Run python verify_parity.py next to blocks.json."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import comb, prod
from pathlib import Path
import json


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


@lru_cache(None)
def Y(a, b, c):
    return F(comb(a+b, a)*comb(a+c, a), comb(a+b+c, a))


@lru_cache(None)
def coefficient(n, j, d, k, pre):
    return sum(comb(n-j, k-r)*pre**(n-j-k+r)*comb(j, r) *
               (pre+d)**(j-r)*(1-d)**r
               for r in range(max(0, k+j-n), min(k, j)+1))


def ranges(counts):
    return list(product(*(range(c+1) for c in counts)))


def certified(row):
    n, scale, lambdas, data = row
    require(len(n) == 4 and n == sorted(n[:3], reverse=True)+[n[3]]
            and min(n) >= 0 and all(type(v) is int for v in n), "counts")
    require(type(scale) is int and scale > 0 and len(lambdas) == 3
            and sum(lambdas) == scale and all(type(v) is int for v in lambdas),
            "objective weights")
    J = ranges(n)
    m = len(J)
    require(all(type(v) is int and v >= 0 for v in data)
            and len(data) == 3*m+6*sum(c > 0 for c in n), "multipliers")
    total = 0
    for a in range(3):
        D = [2 if b in (a, 3) else 3 for b in range(4)]
        unit = prod(v**u for u, v in zip(n, D))
        values = []
        for j in J:
            value = F(lambdas[a]*unit if list(j) == n else 0)
            for i, k in enumerate(J):
                c = data[a*m+i]
                if c:
                    value += c*prod(coefficient(u, v, d, w, 2+int(a == b))
                                    for b, (u, v, d, w) in enumerate(zip(n, j, D, k)))
            cursor = 3*m
            for b, u in enumerate(n):
                if not u:
                    continue
                ell = 1-F(D[b]*j[b], u)
                value += data[cursor+a]*ell
                for f in range(3):
                    if a != f:
                        value -= data[cursor+3+f]*ell
                cursor += 6
            values.append(value)
        total += max(values)
    cursor = 3*m
    for b, u in enumerate(n):
        if not u:
            continue
        for f in range(3):
            cap = F(2, 3) if b == 3 else (1 if f == b else F(3, 4))
            total += data[cursor+3+f]*cap
        cursor += 6
    return (tuple(n[:3]), n[3]), total/scale


RAW = [((0, 0, 0), h) for h in (1, 2, 3)]
RAW += [((t, 0, 0), h) for (t, h) in
        ((1, 0), (2, 0), (3, 0), (5, 0), (1, 1), (2, 1), (1, 2))]
BASIC = {(t, h): Y(t[0]+h//2, (t[0]+h)//2, (t[0]+h)//2) for t, h in RAW}
BASIC[(1, 1, 0), 0] = F(4, 3)


@lru_cache(None)
def ppt(t, h):
    return F(9, 7)**(t[0]+t[1])*F(4, 3)**t[2]*F(6, 5)**h


@lru_cache(None)
def bound(t, h):
    return min(ppt(t, h), BASIC.get((t, h), ppt(t, h)))


def splits(n):
    for i in range(n+1):
        for j in range(n-i+1):
            yield i, j, n-i-j


@lru_cache(None)
def group(m, h):
    s = sum(m)
    shift = tuple((s-v+h)//2 for v in m)
    values = {}
    for a in splits(s):
        T = tuple(sorted((min(i, j) for i, j in zip(a, m)), reverse=True))
        q = Y(*(i+j for i, j in zip(a, shift))) / Y(*a)
        if T not in values or q < values[T]:
            values[T] = q
    return tuple(values.items())


def partitions(m, h):
    yield [(m, h)]
    if h:
        yield [(m, 0), ((0, 0, 0), h)]
    for i in range(3):
        one = (m[i], 0, 0)
        two = tuple(sorted(m[:i]+m[i+1:]+(0,), reverse=True))
        yield [(one, h), (two, 0)]
        if h:
            yield [(one, 0), (two, h)]
            yield [(one, 0), (two, 0), ((0, 0, 0), h)]
    groups = [((s, 0, 0), 0) for s in m]
    yield groups+([((0, 0, 0), h)] if h else [])
    if h:
        for i in range(3):
            yield [(v, h if j == i else 0) for j, (v, _) in enumerate(groups)]


@lru_cache(None)
def target(t, h, spare):
    if h == 8:  # h at least eight, using a separate group
        v = F(2, 3)*ppt(t, 0)
        return v
    v = bound(t, h)
    if spare:
        v = max(v, F(3, 4)*F(9, 7)**sum(t)*F(6, 5)**h)
    return v


def sufficient(groups, h, spare):
    for choices in product(*(group(*g) for g in groups)):
        t = tuple(sorted((v for pair in choices for v in pair[0]),
                         reverse=True)[:3])
        if prod(pair[1] for pair in choices) < target(t, h, spare):
            return False
    return True


def exceptional(m, h, T, U):
    s = sum(m)
    for a in splits(s):
        V = Y(*(a[i]+(s-m[i]+h)//2 for i in range(3)))
        if a != m:
            t = tuple(sorted((min(i, j) for i, j in zip(a, m)), reverse=True))
            require(bound(t, h)*Y(*a) <= V, ("other counts", m, h, a))
            continue
        require(V == T, ("target", m, h))
        # Singleton choices for slots two and three. The first slot is
        # their complement. Measure the largest admissible coefficient
        # for each ordered choice and verify the two orientation bounds.
        labels = [i for i in range(3) for _ in range(m[i])]
        def local(i, j):
            t = (m[0]-int(labels[i] == 0)-int(labels[j] == 0),
                 int(labels[i] == 1), int(labels[j] == 2))
            return bound(tuple(sorted(t, reverse=True)), h)
        for i in range(s):
            for j in range(i):
                large, small = sorted([local(i, j), local(j, i)], reverse=True)
                require((large <= F(11, 5) and small <= U or large <= F(7, 4)) if s == 4 else (large <= F(41, 20) and small <= U), ("orientation", m, h, i, j))


def differences(row):
    ans = []
    while row:
        ans.append(row[0])
        row = [v-u for u, v in zip(row, row[1:])]
    return ans


def step(t, u, v):
    return ((t+u+1)*(t+v+1)*(u+v+1)*(u+v+2),
            (u+1)*(v+1)*(t+u+v+1)*(t+u+v+2))


def increase(k, u, parity, delta):
    t, v = 2*k+parity, u+delta
    l = k+u+(parity+delta)//2
    a, b = step(t, u+l, v+l)
    c, d = step(t, u+l+1, v+l+1)
    e, f = step(t, u, v)
    return a*c*f-b*d*e


def large():
    def rising(x, n):
        return prod(x+i for i in range(1, n+1))
    def step_ratio(k, parity):
        t = 2*k+parity
        a = rising(t+k, 3)**2*rising(2*k, 2)
        b = rising(t, 2)*(k+1)**2*rising(t+2*k, 4)
        c = rising(2*k, 2)**3
        d = (k+1)**3*rising(3*k, 3)
        return 9*a-16*b, 25*c-36*d
    for e in (0, 1):
        for f in (0, 1):
            rows = [differences([increase(i, j, e, f) for j in range(13)])
                    for i in range(13)]
            for column in zip(*rows):
                require(min(differences(list(column))) >= 0, "step")
            require(min(differences([step_ratio(i+1, e)[f] for i in range(9)]))
                    >= 0, "ratio")
    for h in (8, 9):
        require(Y(h//2, h//2, h//2) >= F(3, 2)*F(6, 5)**h, "large h")
    for t in range(1, 10):
        for s in (12, 13) if t < 8 else (t, t+1):
            u = (s-t)//2
            v = s-t-u
            require(Y(t, u+s//2, v+s//2) >= Y(t, u, v)*F(4, 3)**(t+1),
                    ("large group", t, s))


def run():
    large()
    rows = json.loads(Path(__file__).with_name("blocks.json").read_text())
    for row in rows:
        key, value = certified(row)
        BASIC[key] = min(value, BASIC.get(key, value))
    print(len(rows), "partial transpose certificates verified.")
    exceptions = [((2, 1, 1), 0), ((1, 1, 1), 1)]
    exceptional(*exceptions[0], F(20, 7), F(3, 2))
    exceptional(*exceptions[1], F(12, 5), F(4, 3))
    print("Two exceptional orientation sums verified.")
    for h in range(9):
        total = 0
        for m in product(range(12), repeat=3):
            if not m[0] >= m[1] >= m[2] or (m, h) in exceptions:
                continue
            require(any(sufficient(g, h, m[2] == 0)
                        for g in partitions(m, h if h < 8 else 0)), (m, h))
            total += 1
        print("h =", h if h < 8 else "8+", "configurations", total)
    print("All exact parity checks passed.")


if __name__ == "__main__":
    run()

