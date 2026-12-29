#!/usr/bin/env python3
"""Finite tests for the discounted-coordinate curvature example, Python 3.12.

Run with python3.12 -IB verify_cube.py. No external dependencies.
The signed Walsh and sparsity tests use integers. The example ratios use
Decimal and the convexity probes use binary floats. Those numerical checks
are diagnostics, not interval certificates or proofs of infinite families.
"""

from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from math import fsum, isclose
from random import Random


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def cube(n):
    """Integer columns of 2 sqrt(n) T on representatives with last sign +1.

    Each row consists of a coefficient 1 at a and sign e at b.
    The unused nm-m columns of the padded square matrix are implicit.
    """
    m = 1 << (n - 1)
    all_bits = 2 * m - 1
    rows = []
    for j in range(n):
        for a in range(m):
            b = a ^ (1 << j)
            e = 1
            if b >= m:
                b ^= all_bits
                e = -1
            require(0 <= b < m and a != b, "a flip must reach a distinct class")
            rows.append((a, b, e))
    return rows


def sign_at(a, j):
    return 1 - 2 * ((a >> j) & 1)


def exact_witness(n):
    m = 1 << (n - 1)
    rows = cube(n)
    require(len(rows) == n * m, "wrong rectangular dimensions")
    require(sum(e < 0 for _, _, e in rows) == m, "antipode sign count")
    degrees = [0] * m
    for a, b, _ in rows:
        degrees[a] += 1
        degrees[b] += 1
    require(degrees == [2 * n] * m, "absolute column sums")

    # Each parity contains all m distinct restricted Walsh characters:
    # the last bit is determined by the first n-1 bits and the parity.
    # Check every vector under the actual sparse Gram action.
    tops = []
    for signed in (True, False):
        seen = set()
        top = 0
        for mask in range(2 * m):
            if mask.bit_count() % 2 != int(signed):
                continue
            v = tuple(1 - 2 * ((a & mask).bit_count() % 2) for a in range(m))
            require(v not in seen, "duplicate restricted Walsh vector")
            seen.add(v)
            gram = [0] * m
            for a, b, e in rows:
                w = e if signed else 1
                y = v[a] + w * v[b]
                gram[a] += y
                gram[b] += w * y
            eigen = 4 * (n - mask.bit_count())
            require(gram == [eigen * x for x in v], "incorrect Gram eigenpair")
            top = max(top, eigen)
        require(len(seen) == m, "incomplete parity basis")
        tops.append(F(top, 4 * n))
    require(tops == [F(n - 1, n), F(1)], "scalar or regular norm squared")

    # Amplification on the vector of signs, using the computed rows.
    # Multiplication by i on all entries gives the same complex witness.
    support = set()
    for row_number, (a, b, e) in enumerate(rows):
        j = row_number // m
        out = tuple(sign_at(a, k) + e * sign_at(b, k) for k in range(n))
        expected = tuple(0 if k == j else 2 * sign_at(a, k) for k in range(n))
        require(out == expected, "wrong sign or missing coordinate")
        support.add(sum(x != 0 for x in out))
    require(support == {n - 1}, "wrong output support")
    # For rational discounts verify the p-th power ratio directly.
    # There are n output rows per input. The factor sqrt(n) cancels
    # their 1/sqrt(n) scaling when taking the outer Hilbert norm.
    for c in (F(1), F(1, n), F(1, n * n), F(3, 5)):
        def power(values):
            return sum(values) - (1 - c) * min(values)
        observed = power([abs(x) // 2 for x in out]) / power([1] * n)
        require(observed == F(n - 1) / (n - 1 + c), "wrong ratio to power p")
    print(f"exact n={n}: {n*m} rows, {2*m} Gram eigenpairs, "
          f"scalar^2={tops[0]}, regular^2={tops[1]}")


def as_decimal(x):
    return D(x.numerator) / D(x.denominator)


def numerical_rates(q, r):
    with localcontext() as ctx:
        ctx.prec = 65
        p = as_decimal(r / (r - 1))
        beta = as_decimal(q * (r - 1) / r)
        target = (beta * D(2).ln()).exp() / p
        records = []
        for n in (2, 8, 64, 1024, 100000):
            z = D(n)
            c = ((1 - beta) * z.ln()).exp()
            t = (1 - 1/z).sqrt()
            # Evaluate the input and output norms separately. The integer
            # tests above checked the entry pattern used in this formula.
            # Divide both norms by sqrt(number of representatives).
            input_length = ((z - 1 + c).ln() / p).exp()
            one_output = ((z - 1).ln() / p).exp() / z.sqrt()
            output_length = (z * one_output * one_output).sqrt()
            deficit = 1 - output_length / input_length
            multiplier = deficit * (beta * z.ln()).exp()
            require(1 / p - D("1e-27") <= multiplier <= 2, "deficit envelope")
            quotient = deficit / (beta * (1 - t).ln()).exp()
            if n in (8, 1024, 100000):
                records.append(f"{quotient:.8f}")
        require(abs(quotient / target - 1) < D("0.0001"), "wrong asymptotic scale")
        print(f"decimal q={q}, r={r}: deficit/(1-t)^beta at n=8,1024,100000 "
              f"is {', '.join(records)}; limit {target:.8f}")


def exponential_discounts():
    """Numerical illustration with p=2 and a discount exp(-n)."""
    with localcontext() as ctx:
        ctx.prec = 70
        samples = []
        for n in (8, 32, 128, 512):
            c = D(-n).exp()
            y = c / (n - 1 + c)
            # Rationalize 1-sqrt(1-y) to avoid cancellation at large n.
            loss = y / (1 + (1 - y).sqrt())
            require(y / 2 <= loss <= c / (n - 1), "exponential discount bound")
            t = (1 - D(1)/n).sqrt()
            samples.append(f"{loss / (1-t)**4:.4E}")
        print("decimal exp(-n) discount, deficit/(1-t)^4 at n=8,32,128,512: "
              + ", ".join(samples))


def probes(q, r, rng):
    """Probe the convexity estimates, including a large discounted coordinate."""
    q, r = float(q), float(r)
    p = r / (r - 1)
    alpha = q / p - 1
    b = p * (p - 1) * 2 ** ((p - 2) / p) / 2
    constant = min(b, 0.75) * 8 ** (-alpha)
    counts = [0, 0]
    for n in (2, 5, 16, 33):
        c = n ** (-alpha)

        def norm_power(v):
            powers = [abs(a) ** p for a in v]
            return fsum(powers) - (1 - c) * min(powers)

        def unit(v):
            scale = norm_power(v) ** (1 / p)
            return [a / scale for a in v]

        def test(x, y):
            x, y = unit(x), unit(y)
            z = [(u + v) / 2 for u, v in zip(x, y)]
            d = [(u - v) / 2 for u, v in zip(x, y)]
            h = [(abs(u) ** p + abs(v) ** p) / 2 for u, v in zip(x, y)]
            deficits = [u - abs(v) ** p for u, v in zip(h, z)]
            j = min(range(n), key=lambda k: abs(z[k]))
            heavy = h[j] > 8 / n
            counts[int(heavy)] += 1
            loss = 1 - norm_power(z)
            gain = c * deficits[j] + (1 - c) * (h[j] - min(h))
            rest = fsum(deficits[k] for k in range(n) if k != j)
            d_rest = fsum(abs(d[k]) ** p for k in range(n) if k != j) ** (1 / p)
            tol = 5e-12
            require(loss + tol >= gain + rest, "discount comparison failed")
            require(rest + tol >= constant * d_rest ** q, "undiscounted coordinates")
            require(gain + tol >= constant * abs(d[j]) ** q, "discounted coordinate")
            gap = 1 - norm_power(z) ** (1 / p)
            require(gap + tol >= constant * 2 ** (-alpha) / p *
                    norm_power(d) ** (q / p), "convexity bound")
            for h_i, d_i, diff in zip(h, d, deficits):
                if h_i > 0:
                    require(diff + tol >= b * h_i ** ((p - 2) / p) * abs(d_i) ** 2,
                            "scalar convexity bound")
            return gap

        # Flat vectors with one flipped coordinate give the exact cube ratio.
        observed = test([1] * n, [-1] + [1] * (n - 1))
        expected = 1 - ((n - 1) / (n - 1 + c)) ** (1 / p)
        require(isclose(observed, expected, abs_tol=5e-12), "midpoint ratio")
        test([1] + [0] * (n - 1), [-1] + [0] * (n - 1))
        test([1j] + [0.002] * (n - 1), [-1j] + [0.002] * (n - 1))
        for complex_field in (False, True):
            def vector():
                return [rng.gauss(0, 1) + (1j * rng.gauss(0, 1) if complex_field else 0)
                        for _ in range(n)]
            for _ in range(24):
                test(vector(), vector())
    require(all(counts), "both discount regimes must occur")
    return sum(counts)


def main():
    for n in range(2, 9):
        exact_witness(n)
    rng = Random(621786)
    count = 0
    for q, r in ((F(2), F(2)), (F(4), F(2)), (F(2), F(4)),
                 (F(3), F(3)), (F(7, 3), F(7, 2)), (F(8), F(3))):
        numerical_rates(q, r)
        count += probes(q, r, rng)
    exponential_discounts()
    print(f"PASS: {count} real and complex numerical convexity probes.")


if __name__ == "__main__":
    main()
