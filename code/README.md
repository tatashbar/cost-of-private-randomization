# Programs for "The Cost of Private Randomization"

Python 3.11.0 with NumPy 2.4.2, SciPy 1.17.1, matplotlib 3.11.0 and SymPy 1.14.0. Each program is run from this
folder (`python <name>.py`; isolated mode, `python -I <name>.py`, also works). Assertions must be enabled (do not
use `python -O`): the programs stop if a checked statement fails. All games are constructed from the primitives of
the paper; no data are read. Run times are wall times of one run on a desktop computer.

Sections, theorems and figures are those of the paper (theorems, propositions and lemmas are numbered separately).

| Program | Time | Output | What it gives |
|---|---|---|---|
| `check_lower_bound.py` | 10 s | `results/check_lower_bound.out` (printed output) | exact check, in rational arithmetic with SymPy, of the lower bound of Theorem 1 for the two-by-two game (eq:game): the identities of Step 1 of the proof (difference of the pure scores, convexity in the own probability, equality lambda^3/64 at the center), and a Bernstein certificate over 20 regions covering all profiles and all 0 <= lambda <= 1 (smallest coefficient 1/32); the opening example at lambda = 1/2 (score 191/512, pure scores 192/512, gain 1/512) |
| `fixed_game_regret.py` | 1 min | `results/fixed_game_regret.csv`, `figures/fixed_game_regret.pdf` (Figure 1) | minimum regret of the fixed game H_{1/2} under the mean-variance and the Gini evaluation for 41 values of lambda in [0.01, 1], normalized by lambda^3/64 and lambda/16, with the minimizing profiles (floating point; grid and nested golden-section search, checked against the grid minimum, the auxiliary profile and the upper bounds of Theorems 1 and 3) |

## Notes

- `check_lower_bound.py` uses no floating point, no random numbers and no tolerance. It covers only the extremal
  game of Theorem 1; the upper bound and the other results rest on the proofs in the paper.
- `fixed_game_regret.py` computes in floating point; its values illustrate Theorems 2 and 3 and are not proofs.
