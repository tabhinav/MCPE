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

### Variance reduction (M4)

Same market as above. Each method prices with N = 1,000,000 simulated paths and seed 42
(antithetic and "both" use 500,000 pairs, so the number of paths is the same for every method).
The control variate is the terminal stock price S_T, whose expectation S0 e^{(r-q)T} is known exactly.

| Method | Call SE | Call VRF | Call efficiency | Put SE | Put VRF | Put efficiency |
|---|---|---|---|---|---|---|
| Plain Monte Carlo | 0.014728 | 1.00 | 1 | 0.008668 | 1.00 | 1 |
| Antithetic variates | 0.010405 | 2.00 | ~3 | 0.006628 | 1.71 | ~2.6 |
| Control variate (S_T) | 0.005615 | 6.88 | ~6-7 | 0.005615 | 2.38 | ~2.3 |
| Antithetic + control variate | 0.002754 | 28.60 | ~40 | 0.002754 | 9.91 | ~15 |

- VRF = (SE_plain / SE_method)^2: how many times fewer paths the method needs for the
  same standard error. Efficiency = VRF x (time_plain / time_method): how many times
  less time it needs for the same accuracy. Times are medians of 5 runs; efficiency
  varies by about 10% between runs, the VRFs do not change.
- Every price is within 1.6 standard errors of Black-Scholes.
- Antithetic variates more than double their VRF in efficiency because they draw half
  as many random numbers.
- Combining the two methods gives more than the product of their separate VRFs
  (28.6 against 2.0 x 6.9 = 13.8 for the call): antithetic pairing removes the part
  of the payoff that is odd in the random shock, and what remains is much more
  strongly correlated with the paired control.
- With the control variate, the call and put estimates differ by exactly the
  discounted forward minus discounted strike, so put-call parity holds to rounding
  error and both options have the same standard error.

**Checking the standard errors.** The VRFs above are ratios of reported standard errors,
so they are only as good as each method's standard-error formula. To check those formulas,
each method priced 200 independent runs of 100,000 paths against the Black-Scholes value:

| Method | RMSE / mean reported SE (call) | (put) |
|---|---|---|
| Plain | 1.013 | 1.099 |
| Antithetic | 0.987 | 1.000 |
| Control variate | 1.022 | 1.022 |
| Antithetic + control variate | 1.070 | 1.070 |

With 200 runs each ratio has about 5% sampling noise, so the expected range is 0.90 to 1.10:
every method's reported standard error matches its actual error. VRFs estimated directly
from these realised errors agree with the table above within their sampling noise
(about +/-30% at 200 runs; see `results/variance_reduction_repeated.csv`).

Reproduce (from the project folder):

```bash
~/build/mcp/variance_reduction   # about 9 s; writes results/variance_reduction.csv and results/variance_reduction_repeated.csv
```
