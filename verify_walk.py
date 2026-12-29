#!/usr/bin/env python3
"""Exact finite checks of a phase-lifted reversible walk (Python 3.12).

Run: python3.12 -B verify_walk.py
No external packages. Gaussian rationals in C^2 are stored as four
fractions. A scalar matrix entry is (magnitude, exponent of i modulo 4).
All probabilities, factorizations, and squared distances are rational.

This exercises finite examples only. It does not establish a general
Markov-type inequality, the phase approximation, or the curvature theorem.
"""

from fractions import Fraction as Q
from math import isqrt


def check(ok, message):
    if not ok:
        raise AssertionError(message)


def root(x):
    y = Q(isqrt(x.numerator), isqrt(x.denominator))
    check(y * y == x, "example must admit a rational square root")
    return y


ZERO = (Q(0),) * 4
E1, E2 = (1, 0, 0, 0), (0, 0, 1, 0)


def scale(t, x):
    return tuple(t * u for u in x)


def phase(k, x):
    a, b, c, d = x
    return (x, (-b, a, -d, c), (-a, -b, -c, -d), (b, -a, d, -c))[k % 4]


def sub(x, y):
    return tuple(a - b for a, b in zip(x, y, strict=True))


def total(vectors):
    v = list(vectors)
    return tuple(map(sum, zip(*v, strict=True))) if v else ZERO


def square(x, hilbert):
    a, b, c, d = x
    u, v = a*a + b*b, c*c + d*d
    # Second norm is non-Hilbert, with squared length between
    # 3/4 and 1 times the Hilbert squared length.
    return u + v if hilbert else (u + v + max(u, v)) * Q(1, 2)


def apply(A, x):
    return [total(scale(w, phase(k, v)) for (w, k), v in zip(row, x, strict=True))
            for row in A]


def adjoint(A):
    return [[(w, -k) for w, k in col] for col in zip(*A, strict=True)]


def average(P, x):
    return [total(scale(w, v) for w, v in zip(row, x, strict=True) if w)
            for row in P]


def product(A, B):
    cols = list(zip(*B, strict=True))
    return [[sum(a*b for a, b in zip(row, col, strict=True) if a and b)
             for col in cols] for row in A]


def isometry_factors(T, a, beta):
    # Compute U,V from the matrix and weights independently of the walk.
    # Row order: ordinary pairs, input spares, output spares.
    n = len(T)
    U, V = [], []
    for i in range(n):
        for j in range(n):
            u, v = [(Q(0), 0)] * n, [(Q(0), 0)] * n
            w, k = T[i][j]
            u[j] = root(w * a[i] / beta[j]), k
            v[i] = root(w * beta[j] / a[i]), 0
            U.append(u)
            V.append(v)
    for A, B in ((U, V), (V, U)):
        for j in range(n):
            row = [(Q(0), 0)] * n
            row[j] = root(1 - sum(r[j][0]**2 for r in A)), 0
            A.append(row)
            B.append([(Q(0), 0)] * n)
    return U, V


def lifted(x, weights, states):
    return [scale(1 / weights[j], phase(k, x[j])) if j >= 0 else ZERO
            for j, k in states]


def exercise(name, roots, signs, group):
    # Integer roots encode ordinary edge masses rho_ij = roots_ij^2.
    # (N+1)^2/4 - N = (N-1)^2/4 ensures rational spare factors.
    rho = [[Q(u*u) for u in row] for row in roots]
    n = len(rho)
    rs = [sum(row) for row in rho]
    cs = [sum(col) for col in zip(*rho, strict=True)]
    a, beta = [(u+1)/2 for u in rs], [(v+1)/2 for v in cs]
    T = [[(rho[i][j] / (a[i]*beta[j]), signs[i][j]) for j in range(n)]
         for i in range(n)]
    check(sum(w*w for row in T for w, _ in row) < Q(1, 4),
          "Frobenius bound for both scalar and regular norms")
    U, V = isometry_factors(T, a, beta)
    Tstar = adjoint(T)

    input_spare = [v*v - s for v, s in zip(beta, cs, strict=True)]
    output_spare = [u*u - s for u, s in zip(a, rs, strict=True)]
    check(min(input_spare + output_spare) >= 0, "negative spare")
    check(sum(input_spare) > 0 and sum(output_spare) > 0, "need both dummies")
    m = sum(rs) + sum(input_spare) + sum(output_spare)
    states = [(j, k) for j in [*range(n), -1] for k in group]
    # The input and output each have their own dummy vertex, indexed -1.
    g = len(group)
    def mass(I, O):
        j, z = I
        i, w = O
        if j == -1 and i == -1:
            return Q(0)
        if j == -1:
            return output_spare[i] / (m*g*g)
        if i == -1:
            return input_spare[j] / (m*g*g)
        return rho[i][j] / (m*g) if (z-w) % 4 == signs[i][j] else Q(0)

    joint = [[mass(I, O) for O in states] for I in states]
    pi = [sum(row) for row in joint]
    nu = [sum(col) for col in zip(*joint, strict=True)]
    check(sum(pi) == sum(nu) == 1 and min(pi + nu) > 0, "probabilities")
    for h, (j, _) in enumerate(states):
        check(pi[h] == (beta[j]**2 if j >= 0 else sum(output_spare))/(m*g),
              "input marginal")
        check(nu[h] == (a[j]**2 if j >= 0 else sum(input_spare))/(m*g),
              "output marginal")

    ids = range(len(states))
    K = [[joint[u][v]/nu[v] for u in ids] for v in ids]
    Kstar = [[joint[u][v]/pi[u] for v in ids] for u in ids]
    P = product(Kstar, K)
    check(all(sum(row) == 1 and min(row) >= 0 for row in K + Kstar + P),
          "conditional or walk kernel is not stochastic")
    check(all(pi[u]*P[u][v] == pi[v]*P[v][u] for u in ids for v in ids),
          "detailed balance")
    check(all(sum(pi[u]*P[u][v] for u in ids) == pi[v] for v in ids),
          "stationarity")

    # Test the two conditional maps independently on every input slot.
    # In the complex case an unconjugated reverse phase must fail.
    bad_transpose = False
    for j in range(n):
        x = [E1 if l == j else ZERO for l in range(n)]
        check(average(K, lifted(x, beta, states)) == lifted(apply(T, x), a, states),
              "forward phase")
        reverse = average(Kstar, lifted(x, a, states))
        check(reverse == lifted(apply(Tstar, x), beta, states), "reverse phase")
        if reverse != lifted(apply(list(zip(*T)), x), beta, states):
            bad_transpose = True
        check(apply(adjoint(U), apply(U, x)) == x, "U*U")
        check(apply(adjoint(V), apply(V, x)) == x, "V*V")
        check(apply(adjoint(V), apply(U, x)) == apply(T, x), "V*U")
    check(bad_transpose == (g == 4), "transpose versus adjoint negative control")

    powers = [P]
    for _ in range(5):
        powers.append(product(powers[-1], P))
    trials = 0
    for e in (E1, E2):
        x = [scale(Q(3, 5), E1), scale(Q(4, 5), phase(group[1], e))]
        f = lifted(x, beta, states)
        y = apply(T, x)
        o = average(K, f)
        check(o == lifted(y, a, states), "KF_x")
        check(average(P, f) == lifted(apply(Tstar, y), beta, states), "K*KF_x")
        diff = [sub(u, v) for u, v in zip(apply(U, x), apply(V, y), strict=True)]
        for hilbert in (True, False):
            def norm2(v):
                return square(v, hilbert)

            check(sum(map(norm2, x)) == 1, "unit input")
            moment = sum(pi[u]*norm2(f[u]) for u in ids)
            check(m * moment == 1, "stationary second moment")
            # Verify three separate costs, preventing cancellation between
            # errors on the two kinds of dummy edges and the ordinary edges.
            edge = [Q(0)] * 3
            for u, (j, _) in enumerate(states):
                for v, (i, _) in enumerate(states):
                    tag = 1 if i < 0 else (2 if j < 0 else 0)
                    edge[tag] += m * joint[u][v] * norm2(sub(f[u], o[v]))
            cuts = [0, n*n, n*n+n, n*n+2*n]
            factor = [sum(map(norm2, diff[l:h])) for l, h in zip(cuts, cuts[1:])]
            check(edge == factor and min(edge) > 0, "ordinary and spare errors")
            cost = sum(factor)
            dist = [[norm2(sub(f[u], f[v])) for v in ids] for u in ids]
            xk = x
            for k, Pk in enumerate(powers, 1):
                xk = apply(Tstar, apply(T, xk))
                check(average(Pk, f) == lifted(xk, beta, states), "long-step mean")
                dk = sum(pi[u]*Pk[u][v]*dist[u][v] for u in ids for v in ids)
                if k == 1:
                    d1 = dk
                    check(m*d1 <= 4*cost, "one-step estimate")
                    if hilbert:
                        check(m*d1 == 2*cost, "Hilbert variance identity")
                displacement = sum(norm2(sub(v, w)) for v, w in zip(x, xk, strict=True))
                # t=s=1/2, b=3/4 works by comparison with the Hilbert norm.
                check(Q(1,16) <= displacement <= m*dk, "gap and Jensen")
                check(dk <= (1 if hilbert else 2)*k*d1, "finite second-moment test")
                # p=4/3 sanity check, cubed to avoid fractional powers.
                # Here dk <= 2 k d1 and dk <= 4 V give this directly.
                check(dk**3 <= 16*k**3*d1**2*moment, "weighted long-step test")
                trials += 1
    print(f"{name}: {len(states)} states on each side, m={m}, "
          f"{trials} long-step comparisons passed")
    return trials


def main():
    dense = ((1, 2), (3, 2))
    sparse = ((2, 3), (0, 1))
    count = exercise("complex dense", dense, ((0, 1), (3, 2)), (0, 1, 2, 3))
    count += exercise("complex sparse", sparse, ((1, 3), (0, 2)), (0, 1, 2, 3))
    count += exercise("real signed", dense, ((0, 2), (2, 2)), (0, 2))
    print(f"PASS: {count} finite exact long-step comparisons, k=1 through 6.")


if __name__ == "__main__":
    main()

