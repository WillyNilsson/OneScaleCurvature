"""Small exact checks for the vector-valued curvature argument, using Python 3.

Each block is real two-dimensional with norm squared
max(x1^2,x2^2) + c*(x1^2+x2^2). At c=0 the norm is not uniformly convex.
At c>0 the squared midpoint loss is at least c/(4*(1+c)) times the
squared distance. All comparisons use fractions, including the square roots.
"""
from fractions import Fraction as F
from itertools import product
from math import isqrt


def root(z):
    z = F(z)
    assert z >= 0
    candidate = F(isqrt(z.numerator), isqrt(z.denominator))
    assert candidate**2 == z
    return candidate


def transpose(A):
    return list(zip(*A))


def apply(A, x):
    # Apply the scalar matrix to the outer list of two-dimensional blocks.
    assert all(len(row) == len(x) for row in A)
    return [tuple(sum(a * z for a, z in zip(row, col)) for col in transpose(x))
            for row in A]


def combine(x, y, sign, denominator=1):
    assert len(x) == len(y)
    return [tuple(F(a + sign * b, denominator) for a, b in zip(u, v))
            for u, v in zip(x, y)]


def squared(x, c):
    return sum(max(a*a, b*b) + c*(a*a + b*b) for a, b in x)


def factor(T, a, b):
    # Pair entries followed by two disjoint sets of spare coordinates.
    U, V = ([[F(0), F(0)] for _ in range(8)] for _ in range(2))
    for i, j in product(range(2), repeat=2):
        z = T[i][j]
        U[2*i+j][j] = (-1 if z < 0 else 1) * root(abs(z)*a[i]/b[j])
        V[2*i+j][i] = root(abs(z)*b[j]/a[i])
    for offset, W in ((4, U), (6, V)):
        for j in range(2):
            W[offset+j][j] = root(1 - sum(row[j]**2 for row in W))
    return U, V


def cases():
    one = (F(1), F(1))
    # A has regular norm exactly 1 and A^T A = (337/625) I.
    A = [[F(9, 25), F(16, 25)], [F(16, 25), -F(9, 25)]]
    assert all(sum(map(abs, row)) == 1 for row in A + transpose(A))
    assert apply(transpose(A), A) == [(F(337, 625), 0), (0, F(337, 625))]
    yield A, one, one, F(337, 625)
    # B has regular norm 144/169 < 1 but first row sum > 1.
    # B and B^T test unequal weights, spare coordinates and zero rows/columns.
    p = (F(3, 5), F(4, 5))
    t = F(144, 169)
    B = [[t*z for z in p], [F(0), F(0)]]
    assert sum(B[0]) > 1 and sum(z*z for z in B[0]) == t*t
    yield B, one, p, t*t
    yield transpose(B), p, one, t*t


def run():
    if not __debug__:
        raise SystemExit("Run with Python assertions enabled")
    vectors = list(product((-1, 0, 1), repeat=2))
    trials = powers = witnesses = 0
    for A, a, b, t2 in cases():
        U, V = factor(A, a, b)
        At, Ut, Vt = map(transpose, (A, U, V))
        for x in product(vectors, repeat=2):
            x = list(x)
            if not squared(x, 0):
                continue
            y = apply(A, x)
            rx = apply(At, y)
            u, v = apply(U, x), apply(V, y)
            assert apply(Ut, u) == x and apply(Vt, v) == y
            assert apply(Vt, u) == y and apply(Ut, v) == rx
            mid = combine(u, v, 1, 2)
            uv_diff = combine(u, v, -1)
            xr_diff = combine(x, rx, -1)
            for c in (F(0), F(1, 100)):
                trials += 1
                X, Y = squared(x, c), squared(y, c)
                assert squared(u, c) == X and squared(v, c) == Y <= X
                midpoint, separation = squared(mid, c), squared(uv_diff, c)
                assert midpoint >= Y and separation >= squared(xr_diff, c)
                penalty = c / (4*(1+c))
                assert midpoint + penalty*separation <= (X+Y)/2
                if x == [(1, 1), (1, -1)] and t2 == F(337, 625):
                    # Curvature alone cannot force full curvature of this norm.
                    assert separation > 0 and squared(xr_diff, c) > 0
                    assert (Y == X) == (c == 0)
                    assert (midpoint == X) == (c == 0)
                    witnesses += 1
                z = x
                for k in range(1, 6):
                    z = apply(At, apply(A, z))
                    assert squared(combine(x, z, -1), c) <= k*k*squared(xr_diff, c)
                    if k < 3:
                        continue
                    # Euclidean distortion at most sqrt(2) gives Delta(s) <= 2s.
                    b0 = 2*t2**k
                    assert b0 < 1 and squared(z, c) <= b0*b0*X
                    assert Y <= (1 - penalty*((1-b0)/k)**2)*X
                    powers += 1
    assert (trials, powers, witnesses) == (480, 1440, 2)
    print(f"{trials} exact vector-valued cases and {powers} power bounds passed.")
    print("The boundary witness saturates in the max norm and becomes strict after perturbation.")


if __name__ == "__main__":
    run()
