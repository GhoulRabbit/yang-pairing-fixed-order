"""Two harmonic sectors for the equality statement at degrees four and five.

Run with assertions enabled, next to verify_cones.py and its input.
Run verify_cones.py separately for all the positivity checks.
"""
import json
from verify_cones import (
    HERE, LARGE, ZERO, adjoint, arguments, compress, functional, gram,
    nonnegative, polynomials, positive, sectors,
)

WITH_KERNEL = (0, 18, 15, 0)
WITHOUT_KERNEL = (0, 16, 16, 0)


def trace_weights(q, r):
    d = q+r+4
    F = (0, 4, 0, 4, 0, 0, 0, 0, 15)
    A = (1, 3, 0, 3, 1, 0, 0, 0, 15)
    B = (1, 3, 0, 3, 0, 1, 0, 1, 14)
    C = (0, 3, 1, 4, 0, 0, 0, 1, 14)
    coeff = [ZERO]*len(LARGE)
    for t, w in [(A, -(d-1)**2), (B, -(d-1)**2), (C, -8*(d-1)),
                 (F, 16*(d-q)-32*(d-1))]:
        coeff[LARGE.index(min(t, adjoint(t)))] += w
    return functional(LARGE, coeff)


def test(chart, vectors, mode, anchor, fixed):
    q, r, _ = arguments(mode, anchor, fixed)
    T = trace_weights(q, r)
    L = functional(LARGE, polynomials(chart["0"], len(LARGE), q, r, mode > 5))
    active = []
    count = 0
    for label, cols in sectors(0, mode == 6):
        key = label[:4]
        W = gram(label, cols, q, r, T)
        count += 1
        if key not in (WITH_KERNEL, WITHOUT_KERNEL):
            assert not any(v for row in W for v in row)
            continue
        assert any(v for row in W for v in row)
        active.append(key)
        M = gram(label, cols, q, r, L)
        if key == WITH_KERNEL:
            V = [sum((a*q**i*r**j for i, j, a in t), ZERO)
                 for t in vectors[key]]
            assert len(V) == len(W) == 5
            assert nonnegative(V[0], anchor)[1] > 0
            assert all(not sum((a*b for a, b in zip(row, V)), ZERO)
                       for row in W)
        else:
            assert key not in vectors
        M = compress(label, M, vectors, mode, q, r)
        assert len(M) == 4
        assert positive([[int(v(anchor, 0)) for v in row] for row in M])
    assert set(active) == {WITH_KERNEL, WITHOUT_KERNEL}
    return count


def main():
    data = json.loads((HERE/"four-cones.json").read_text(encoding="ascii"))
    charts = [(4, 25, 0), (5, 14, 0)]
    charts += [(6, max(15, 25-r), r) for r in range(4, 14, 2)]
    charts += [(7, max(4, 25-q), q) for q in range(15, 25, 2)]
    vectors = [{tuple(t): v for t, v in a} for a in data["vectors"]]
    assert len(vectors) == 2 and len(charts) == len(data["charts"]) == 12
    counts = [test(chart, vectors[int(mode == 6)], mode, anchor, fixed)
              for (mode, anchor, fixed), chart in zip(charts, data["charts"])]
    print("PASS", len(charts), "charts,", sum(counts), "sector matrices")
    print("PASS 24 positive definite constant matrices of order four")
    print("PASS 12 common null vectors with positive first coordinate")


if __name__ == "__main__":
    main()

