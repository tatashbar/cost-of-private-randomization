#!/usr/bin/env python3
"""Minimum regret of the fixed game H_{1/2} of "The Cost of Private Randomization"
(Theorems 2 and 3 and Figure 1), under the mean-variance evaluation V_lambda and under
the Gini evaluation W_lambda, for lambda in [0.01, 1].

H_{1/2}:  T = (1, 0), (0, 1);  B = (1/2, 1), (1/2, 0).  x = P(T), y = P(L).
Both evaluations are convex in probabilities, so the best deviation is pure. Column's
payoff is always 0 or 1, and both evaluations of a 0-1 lottery increase with its success
probability for lambda <= 1, so column's best deviation gives success probability max(x, 1-x).

The minimum over profiles of the larger regret r is computed in floating point: a 201 x 201
grid, then a nested golden-section search (outer over x, inner over y, interval width 1e-14)
in a window of two grid steps around each of the eight best grid points. Two checks: the
result is not above the minimum over the grid, and it is not above the regret at
the auxiliary profile (1/2, y*), where row's two pure scores are equal and column's regret
is zero (the first up to 1e-15, the second up to a relative 1e-6). The program reports 64 r / lambda^3 for V_lambda and 16 r / lambda for W_lambda;
Theorems 2 and 3 say that both tend to 1 as lambda tends to 0.
Run from the folder code: python fixed_game_regret.py   (about one minute)
Writes ../results/fixed_game_regret.csv and ../figures/fixed_game_regret.pdf.
"""
import csv
import pathlib

import numpy as np
import matplotlib
matplotlib.use("Agg")
matplotlib.rcParams["pdf.fonttype"] = 42
import matplotlib.pyplot as plt
from scipy.optimize import brentq


def regrets_mv(x, y, lam):
    """Regrets of row and column under V_lambda; row's payoff is 1 w.p. xy, 0 w.p. x(1-y), 1/2 w.p. 1-x."""
    m = x * y + (1 - x) / 2
    m2 = x * y + (1 - x) / 4
    v_mix = m - lam * (m2 - m * m)
    best_row = np.maximum(y - lam * y * (1 - y), 0.5)
    q = y * (1 - x) + (1 - y) * x
    g = lambda r: r - lam * r * (1 - r)
    return best_row - v_mix, g(np.maximum(x, 1 - x)) - g(q)


def regrets_gini(x, y, lam):
    """Regrets under W_lambda = integral of (1-lambda) f + lambda f^2 (f the survival function)."""
    m = x * y + (1 - x) / 2
    f2 = 0.5 * (x * y + 1 - x) ** 2 + 0.5 * (x * y) ** 2
    w_mix = (1 - lam) * m + lam * f2
    best_row = np.maximum((1 - lam) * y + lam * y * y, 0.5)
    q = y * (1 - x) + (1 - y) * x
    g = lambda r: (1 - lam) * r + lam * r * r
    return best_row - w_mix, g(np.maximum(x, 1 - x)) - g(q)


def golden(fun, a, b, tol=1e-14, maxit=300):
    k = (5 ** 0.5 - 1) / 2
    c, d = b - k * (b - a), a + k * (b - a)
    fc, fd = fun(c), fun(d)
    for _ in range(maxit):
        if b - a < tol:
            break
        if fc < fd:
            b, d, fd = d, c, fc
            c = b - k * (b - a)
            fc = fun(c)
        else:
            a, c, fc = c, d, fd
            d = a + k * (b - a)
            fd = fun(d)
    m = (a + b) / 2
    return fun(m), m


def min_regret(regrets, lam, n=201, top=8):
    F = lambda x, y: float(max(regrets(x, y, lam)))
    g = np.linspace(0, 1, n)
    X, Y = np.meshgrid(g, g, indexing="ij")
    R = np.max(np.stack(regrets(X, Y, lam)), axis=0)
    grid_min = float(R.min())
    h = 2.0 / (n - 1)
    best = (np.inf, None, None)
    for k in np.argsort(R, axis=None)[:top]:
        i, j = np.unravel_index(k, R.shape)
        x0, x1 = max(0.0, g[i] - h), min(1.0, g[i] + h)
        y0, y1 = max(0.0, g[j] - h), min(1.0, g[j] + h)
        inner = lambda x: golden(lambda y: F(x, y), y0, y1)[0]
        r, x = golden(inner, x0, x1)
        _, y = golden(lambda y: F(x, y), y0, y1)
        if r < best[0]:
            best = (r, x, y)
    assert best[0] <= grid_min + 1e-15, (lam, best[0], grid_min)
    return best


def main():
    here = pathlib.Path(__file__).resolve().parent.parent
    (here / "results").mkdir(exist_ok=True)
    (here / "figures").mkdir(exist_ok=True)
    lams = np.geomspace(0.01, 1.0, 41)
    rows = []
    for lam in lams:
        rv, xv, yv = min_regret(regrets_mv, lam)
        rg, xg, yg = min_regret(regrets_gini, lam)
        # auxiliary profiles (1/2, y*): row's pure scores tie, column's regret is zero
        ys = brentq(lambda y: y - lam * y * (1 - y) - 0.5, 0.5, 1.0, xtol=1e-15)
        aux_mv = lam / 4 * (ys - 0.5) ** 2
        ys = brentq(lambda y: (1 - lam) * y + lam * y * y - 0.5, 0.5, 1.0, xtol=1e-15)
        aux_g = lam / 4 * (0.5 * (1 - ys) ** 2 + 0.5 * ys ** 2)
        assert rv <= aux_mv * (1 + 1e-6) and rg <= aux_g * (1 + 1e-6), lam
        # upper bounds of Theorems 1 and 3
        assert rv <= lam ** 3 / 64 and rg <= lam / 16 + lam ** 2 / 2, lam
        rows.append((lam, rv, 64 * rv / lam ** 3, xv, yv, rg, 16 * rg / lam, xg, yg))
    with open(here / "results" / "fixed_game_regret.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["lambda", "min_regret_mean_variance", "ratio_to_lambda3_over_64", "x_mv", "y_mv",
                    "min_regret_gini", "ratio_to_lambda_over_16", "x_gini", "y_gini"])
        for r in rows:
            w.writerow([f"{r[0]:.6f}"] + [f"{a:.8g}" for a in r[1:]])
    lam = np.array([r[0] for r in rows])
    plt.figure(figsize=(6.4, 3.6))
    plt.plot(lam, [r[2] for r in rows], color="#00777a", lw=2.2,
             label=r"Mean$-$variance: $64\,r(H_{1/2},V_\lambda)/\lambda^3$")
    plt.plot(lam, [r[6] for r in rows], color="#d2691e", lw=2.2, ls="--",
             label=r"Gini: $16\,r(H_{1/2},W_\lambda)/\lambda$")
    plt.axhline(1, color="0.4", lw=0.8, ls=":")
    plt.xscale("log")
    plt.xlim(0.01, 1)
    plt.xlabel(r"Penalty coefficient $\lambda$")
    plt.ylabel("Normalized minimum regret")
    plt.ylim(bottom=0)
    plt.grid(alpha=.2)
    plt.legend(loc="lower left", fontsize=8)
    plt.tight_layout()
    plt.savefig(here / "figures" / "fixed_game_regret.pdf", metadata={"CreationDate": None})
    for r in rows[::10]:
        print(f"lambda={r[0]:.4f}  64r/lambda^3={r[2]:.6f} at ({r[3]:.6f},{r[4]:.6f})   "
              f"16r/lambda={r[6]:.6f} at ({r[7]:.6f},{r[8]:.6f})")


if __name__ == "__main__":
    main()
