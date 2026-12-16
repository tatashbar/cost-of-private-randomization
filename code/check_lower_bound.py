#!/usr/bin/env python3
"""Exact check of the lower bound of Theorem 1 of "The Cost of Private Randomization"
for the two-by-two game (eq:game), and of the opening example (Section 8 of the paper).

Row:  T = (1, 0), (0, t);  B = (t, 1), (t, t),  with t = 1/2 - lambda/4.
A player who plays her risky action with probability p, which succeeds with
probability q, has score M1 - lambda*(M2 - M1^2) with M1 = p*q + (1-p)*t and
M2 = p*q + (1-p)*t^2.

1. Identities: the difference of the pure scores is z*(1 + lambda*z) with z = q - 1/2;
   the second derivative of the score in p is 2*lambda*(q - t)^2 (convexity, so the
   best deviation is pure); both regrets equal lambda^3/64 at the center.
2. Certificate: for each of the four sign pairs of (x - 1/2, y - 1/2), five regions
   (two central triangles, two rectangles, one corner square). In each region the
   gain of the player chosen in the proof minus lambda^3/64 (divided by d = u/4 in
   the central triangles) is a polynomial in (lambda, u, v) on [0,1]^3; all its
   coefficients in the tensor Bernstein basis are strictly positive.
3. Opening example: lambda = 1/2, exact fractions.

Exact rational arithmetic (SymPy); no sampling, no floating point, no tolerance.
Run from the folder code: python check_lower_bound.py   (about 10 seconds)
Writes ../results/check_lower_bound.out (the printed output).
"""
import pathlib
from fractions import Fraction as Fr
from itertools import product
from math import comb

import sympy as S

lam, u, v = S.symbols("lambda u v")
half = S.Rational(1, 2)
t = half - lam / 4
U = lam**3 / 64


def score(p, q):
    """Mean-variance score of the risky action played with probability p, success probability q."""
    m1 = p * q + (1 - p) * t
    m2 = p * q + (1 - p) * t**2
    return m1 - lam * (m2 - m1**2)


def gain(p, q, sign):
    """Gain of the best deviation; sign is the sign of q - 1/2 (the best deviation is pure)."""
    return score(int(sign > 0), q) - score(p, q)


def bernstein_min(expr):
    """Smallest tensor Bernstein coefficient of a polynomial in (lambda, u, v); all must be > 0."""
    poly = S.Poly(S.cancel(expr), lam, u, v)
    degrees = poly.degree_list()
    assert min(degrees) >= 0
    coeffs = []
    for i in product(*(range(n + 1) for n in degrees)):
        b = sum(c * S.prod(S.Rational(comb(j, k), comb(n, k)) for j, k, n in zip(i, a, degrees))
                for a, c in poly.terms())
        assert b > 0, (i, b, poly)
        coeffs.append(b)
    return min(coeffs)


def main():
    lines = []
    z, w = S.symbols("z w")
    # 1. identities
    assert S.expand(score(1, half + z) - score(0, half + z) - z * (1 + lam * z)) == 0
    assert S.expand(S.diff(score(w, half + z), w, 2) - 2 * lam * (half + z - t)**2) == 0
    assert S.expand(gain(half, half, 1) - U) == 0
    lines.append("Identities: pure-score difference z(1+lambda z), second derivative 2 lambda (q-t)^2, "
                 "regret lambda^3/64 at the center: checked.")

    # 2. certificate
    tests = []
    for sx, sy in product((-1, 1), repeat=2):
        d = u / 4
        # central triangles: the player facing the larger displacement d
        tests.append(("center, row", sx, sy, bernstein_min((gain(half + sx * v * d, half + sy * d, sy) - U) / d)))
        tests.append(("center, column", sx, sy, bernstein_min((gain(half + sy * v * d, half - sx * d, -sx) - U) / d)))
        # rectangles: only one displacement above 1/4
        tests.append(("y large", sx, sy, bernstein_min(gain(half + sx * v / 4, half + sy * (1 + u) / 4, sy) - U)))
        tests.append(("x large", sx, sy, bernstein_min(gain(half + sy * v / 4, half - sx * (1 + u) / 4, -sx) - U)))
        # corner: both displacements above 1/4
        x, y = half + sx * (1 + u) / 4, half + sy * (1 + v) / 4
        expr = gain(x, y, sy) if sx != sy else gain(y, 1 - x, -sx)
        tests.append(("both large", sx, sy, bernstein_min(expr - U)))
    for name, sx, sy, m in tests:
        lines.append(f"  signs ({sx:+d},{sy:+d})  {name:15s} smallest Bernstein coefficient {m}")
    lines.append(f"PASS: {len(tests)} regions. Smallest Bernstein coefficient: {min(m for *_, m in tests)}.")
    lines.append("Central regions: excess gain divided by d = u/4; the center is the equality case above.")

    # 3. opening example, lambda = 1/2
    L = Fr(1, 2)
    tt = Fr(1, 2) - L / 4
    assert tt == Fr(3, 8)
    law = {Fr(0): Fr(1, 4), tt: Fr(1, 2), Fr(1): Fr(1, 4)}
    m1 = sum(p * a for a, p in law.items())
    m2 = sum(p * a * a for a, p in law.items())
    var = m2 - m1**2
    val = m1 - L * var
    sure = tt
    risky = Fr(1, 2) - L * Fr(1, 4)
    assert (m1, m2, var, val) == (Fr(7, 16), Fr(41, 128), Fr(33, 256), Fr(191, 512))
    assert sure == risky == Fr(192, 512)
    assert max(sure, risky) - val == L**3 / 64 == Fr(1, 512)
    lines.append(f"Opening example (lambda = 1/2): moments {m1}, {m2}; variance {var}; score {val}; "
                 f"pure scores {sure} and {risky}; gain {max(sure, risky) - val}.")

    text = "\n".join(lines) + "\n"
    print(text, end="")
    out = pathlib.Path(__file__).resolve().parent.parent / "results" / "check_lower_bound.out"
    out.parent.mkdir(exist_ok=True)
    out.write_text(text, encoding="utf-8")


if __name__ == "__main__":
    main()
