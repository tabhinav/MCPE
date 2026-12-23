# MCPE: Monte Carlo Option Pricing Engine (C++20)

TODO: overview, build instructions, full results table.

## Results

### Convergence (M3)

European call, S0 = 100, K = 100, r = 5%, q = 0, sigma = 20%, T = 1
(Black-Scholes price 10.450584). For each number of paths N, the price was
estimated M = 10,000 times with independent seeds.

![Monte Carlo convergence: RMSE and mean reported SE against N](results/convergence.png)

| Measure | Result | Theory |
|---|---|---|
| Fitted log-log slope of RMSE vs N | -0.4997 | -0.5 |
| Fitted constant C (RMSE = C / sqrt(N)) | 14.69 | 14.72 (s.d. of the discounted payoff) |
| RMSE / mean reported SE, across all N | 0.995 to 1.012 | 1 |

- The error shrinks at the 1/sqrt(N) rate predicted by the central limit theorem.
- The actual error (RMSE against Black-Scholes) matches the standard error the
  pricer reports to within about 1%, from N = 1,000 to N = 1,000,000.

Reproduce (from the project folder, Release build in `~/build/mcp`):

```bash
~/build/mcp/convergence                 # writes results/convergence.csv (about 14 minutes with M = 10,000)
python3 scripts/plot_convergence.py     # writes results/convergence.png and prints the fit
```
