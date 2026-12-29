"""Exact finite checks for the real-line example following Theorem 5.

Only rational arithmetic is used. These are regression tests. The proof for
all dimensions and the limiting argument are in the article.
"""
from fractions import Fraction as F


def check_line():
    grid = [F(i, 32) for i in range(-32, 33)]
    best = [F(1)] * len(grid)
    for x in grid:
        for y in grid:
            d = abs(x - y)
            loss = 1 - abs(x + y) / 2
            assert abs(x + y) + d == 2 * max(abs(x), abs(y))
            assert loss >= d / 2
            k = 32 * d
            assert k.denominator == 1
            best[int(k)] = min(best[int(k)], loss)
    for j in range(len(grid)):
        d = F(j, 32)
        assert best[j] == d / 2
        # The closed-ball inequality delta(d) >= d^(3/2)/4, squared.
        assert best[j] ** 2 >= d ** 3 / 16
    for x in grid:
        for k in range(1, 49):
            assert 1 - x ** k <= k * (1 - x)
    print("Line modulus on 65 distances and the spectral inequality on 3120 rational tests passed")


def check_exponent():
    # For q=3/2 and p=2, choose t=1-h^4. The unjustified bound would
    # force h^4 >= C h^3. There is an exact witness for every proposed C.
    for i in range(1, 129):
        C = F(1, 2 ** (i - 1))
        h = C / 2
        t = 1 - h ** 4
        gap = 1 - t
        assert 0 < t < 1 and (h ** 3) ** 4 == gap ** 3
        assert gap < C * h ** 3
        assert gap / h ** 3 == h
        assert gap >= C * (1 - t)
        # When q >= 2 and 1 < p <= 2 the gap dominates gap^(q/p).
        for p in (F(3, 2), F(7, 4), F(2)):
            for q in (F(2), F(5, 2), F(3)):
                exponent = q / p
                assert gap ** exponent.denominator >= gap ** exponent.numerator
    print("128 exact failures of the old exponent and 1152 corrected-range comparisons passed")


def check_summation():
    # The unit-ball example is checked in a two-dimensional norm with
    # rational values. The inequalities involving the modulus itself
    # are proved in the paper. No power modulus is assumed for this norm.
    def norm(x):
        return max(abs(x[0]), abs(x[1]), abs(x[0] / 2 + x[1]))

    for m in range(2, 65):
        grid = [F(i, m) for i in range(m + 1)]
        g = [norm((F(1), s)) for s in grid]
        u = [(F(1) / z, s / z) for z, s in zip(g, grid)]
        for i in range(1, m):
            d = norm(tuple(a - b for a, b in zip(u[i - 1], u[i + 1])))
            assert abs(g[i + 1] - g[i - 1]) <= 4 * d
            assert F(2, m) <= 6 * d
        total = sum(g[i - 1] + g[i + 1] - 2 * g[i] for i in range(1, m))
        assert total == (g[-1] - g[-2]) - (g[1] - g[0])
        assert 0 <= total <= F(2, m)
    print("Normalized directions and second-difference sums on 63 meshes passed")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    check_line()
    check_exponent()
    check_summation()
