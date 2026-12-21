# The Cost of Private Randomization: Sharp Regret Bounds for Mean-Variance Games

Tohid Atashbar. Version 1.0, 16 December 2026. Not yet peer reviewed.

Archived on Zenodo: https://doi.org/10.5281/zenodo.25262733 (all versions). Version 1.0:
https://doi.org/10.5281/zenodo.25262734

## What this is

A paper (`paper/cost_of_private_randomization.pdf`, with its LaTeX source), the programs behind its exact check and
its figure (`code/`), and their saved outputs (`results/`, `figures/`).

## Summary

When players penalize the variance of their realized payoffs, mixing between equally attractive actions can
itself be costly, and an exact equilibrium in independent mixed strategies may fail to exist. The paper asks how
close independent play can come to equilibrium: in a game, take the smallest, over all profiles, of the largest
gain any player can obtain by changing her own mixture, and ask how large this can be over all finite games with
payoffs in [0,1].

- **Exact cubic law.** If every player evaluates a payoff lottery X by E X - lambda Var X, the worst case over all
  finite games is exactly lambda^3/64 for every 0 <= lambda <= 1. The upper bound holds for every lambda >= 0, at
  every profile that mixes only over actions with the highest score. For each lambda a two-by-two game attains the
  bound, at a unique profile, and the lower bound holds after any change of both players' mixtures.
- **Rigidity.** For 0 < lambda <= 1, any game that attains the bound must contain the payoff 1/2 - lambda/4, so a fixed finite game
  attains it for only finitely many positive lambda; a quantitative version describes games near the bound.
- **Smooth penalties.** For penalties of the form E phi(X) - phi(E X) with phi convex and twice continuously
  differentiable, the worst case is cubic in lambda as lambda tends to zero, with an explicit coefficient that one
  fixed two-by-two game attains in the limit.
- **Gini dispersion.** For a penalty equal to lambda/2 times the Gini mean difference, the worst case is at most
  lambda/16 + lambda^2/2 for 0 <= lambda <= 1 and is linear, with coefficient 1/16 as lambda tends to zero. Both penalties respect
  stochastic dominance for small lambda and have the same maximal distance lambda/4 from expectation, yet the rates
  differ.
- **Uniform perturbations.** Over all evaluations within distance epsilon of expectation that are continuous, keep
  sure payoffs and strictly respect first-order dominance, the worst case is epsilon (if the evaluation never exceeds expectation) or 2 epsilon, for
  0 < epsilon <= 1/144.

Limits. The existence of profiles that mix only over actions with the highest score is known (Crawford 1990;
Brautbar, Kearns and Syed 2010); the bounds on the loss from mixing at such profiles are the subject here. All results
are worst cases over all finite games with payoffs in [0,1]; the constants refer to the stated
evaluations on this payoff scale. Sharpness of the cubic law is proved for lambda <= 1, while the mean-variance
evaluation respects first-order stochastic dominance on all lotteries in [0,1] only up to lambda = 1/2. The
extremal game depends on lambda; fixed games attain the coefficients only in the limit. The Gini bound is not shown
to be sharp at any fixed positive lambda. Sharpness is shown for equal coefficients of the players; for unequal
coefficients only the upper bound is proved. Players draw their actions independently and evaluate the law of the
realized payoff; no mediator is allowed. The paper has a section on its limits, and its last section lists which
statements are proved, which are also checked by exact computation and which are only computed.

## How to run

Python 3.11.0 with NumPy 2.4.2, SciPy 1.17.1, matplotlib 3.11.0 and SymPy 1.14.0 (`requirements.txt`).
From the folder `code/`:

    python check_lower_bound.py
    python fixed_game_regret.py

The first checks the lower bound of Theorem 1 for the extremal game, in exact rational arithmetic, and writes
`results/check_lower_bound.out`; the second computes Figure 1 and writes `results/fixed_game_regret.csv` and
`figures/fixed_game_regret.pdf`. Together they take about one minute. `code/README.md` gives the output files, the
run time and the statement of the paper that each program supports. To rebuild the paper:
`pdflatex cost_of_private_randomization.tex`, three times, in `paper/`; the paper reads its figure from `figures/`,
and the reference list is written out in the source, so no bibliography program is needed.

## How this work was carried out

The modeling work in this paper was carried out by the author with the use of two AI systems, Astra 6.3 (OpenAI)
and Claude Fable 5.2 (Anthropic), under the author's direction and step-by-step guidance; see the section of that
name in the paper. The author has read the statements of the results and followed the overall structure of the
proofs, but has not checked every argument line by line. The line-by-line verification was delegated to a second AI
system, Claude Fable 5.2, which checked the arguments separately and corrected them where needed. The author is
responsible for the content and for any errors.

The views expressed are those of the author and do not necessarily represent the views of the IMF, its Executive
Board, or IMF management.

## Licence

Paper, saved outputs and text: CC BY 4.0. Programs: MIT License. See `LICENSE`.

## How to cite

Atashbar, T. (2026). *The Cost of Private Randomization: Sharp Regret Bounds for Mean-Variance Games.* Version 1.0, 16 December 2026. https://doi.org/10.5281/zenodo.25262733 (all versions); https://github.com/tatashbar/cost-of-private-randomization.

> This repository is part of the **experiments** I run in [my AI Studio](https://github.com/tatashbar/Economic-Modeling-Studio) using different AI models. I choose each problem, propose an approach, and guide the work step by step. I follow the main reasoning and decide whether to accept it, reject it, or suggest an alternative. I generally review the text and code at a high level, looking more closely when needed. So if you ask me about a specific detail later, I'll probably need to revisit it to refresh my memory. Any errors are mine. The results have not yet been peer reviewed.
