# MCPE design notes and interview talking points

Running notes on decisions made while building MCPE, and how to explain them.
Add to this file at each milestone. Before an interview, read it end to end.

---

## M1: Black-Scholes reference

### Normal CDF: erfc, not erf
- N(x) = 0.5 * erfc(-x / sqrt(2)).
- The alternative, 0.5 * (1 + erf(x / sqrt(2))), loses all relative accuracy in the
  far left tail: for very negative x, erf(...) is close to -1, so 1 + erf(...)
  subtracts two nearly equal numbers (cancellation). erfc computes the small tail
  value directly.
- Lesson from the first version: forgetting the 0.5 gave prices exactly 2x too
  large. Putting N(x) in one named helper means the 0.5 is written once.

### The sigma*sqrt(T) == 0 branch
- sigma*sqrt(T) is the standard deviation of ln(S_T): the total uncertainty over
  the option's life. It is zero only when sigma = 0 or T = 0.
- Then S_T is deterministic and equal to the forward F = S0*exp((r-q)T), so
  C = max(S0*exp(-qT) - K*exp(-rT), 0) and P = max(K*exp(-rT) - S0*exp(-qT), 0).
  At T = 0 this reduces to max(S0 - K, 0) / max(K - S0, 0).
- Writing d1 = [ln(F/K) + 0.5*sigma^2*T] / (sigma*sqrt(T)):
    - F > K: d1 -> +inf, N -> 1. F < K: d1 -> -inf, N -> 0. Both give the right
      limit in floating point by accident, because erfc(+-inf) is exactly 0 or 2.
    - F = K (at the money on the forward): 0/0 = NaN. This is why the branch
      must be explicit.
- Put-call parity still holds inside the branch.

### Comparing floats: when to use a tolerance and when not to
> "I compare floats with a tolerance when checking results, because rounding is
> unavoidable. But in the pricer I branch on sigma*sqrt(T) == 0 exactly, because
> that value only arises from exact zero inputs, and the formula is valid for
> every positive value however small."

- Example: with K = 100*exp(0.05) and sigma = 0, the true price is 0, but the
  code returns about 1.42e-14. That is 2^-46, one step (one ulp) above 100,
  because exp(0.05) and exp(-0.05) are each rounded and the errors do not cancel.
  So EXPECT_EQ(..., 0.0) would wrongly fail; EXPECT_NEAR(..., 0.0, 1e-12) is right.
- A tolerance such as `sigma*sqrt(T) < 1e-12` in the code would be worse: it would
  send small but valid volatilities to the deterministic formula.

### Input validation and class invariants
- Market (S0, r, q, sigma) checks its own fields in the constructor; option_price
  checks only K and T. A Market that exists is always valid (class invariant),
  so the fields are private with getters, otherwise anyone could break it later.
- Check std::isfinite first (rejects NaN and +-inf), then the ranges.
  Every comparison with NaN is false, so `x <= 0.0` alone lets NaN through.
- r and q may be negative (negative rates exist): only finiteness is checked.
- sigma = 0 and T = 0 are valid inputs, not errors.

### C++ design choices
- enum class OptionType instead of bool is_call: avoids the "boolean trap", where
  option_price(m, 100, 1, true) is unreadable at the call site.
- Free function rather than a struct holding state: Black-Scholes is a pure
  function of (market, K, T); nothing needs remembering between calls.
- Constructors that take one argument should be explicit, to prevent silent
  conversions (for example a double turning into a Market).
- Market is a class with private fields and getters: it protects an invariant
  (convention: struct = plain public data, class = has an invariant).
- norm_cdf lives in an anonymous namespace in the .cpp: only that file can see it,
  and the 0.5 and 1/sqrt(2) are written once. 1/sqrt(2) comes from
  std::numbers::sqrt2 (C++20), not the POSIX macro M_SQRT1_2, which MSVC lacks.
- Discount factors exp(-rT), exp(-qT) and sigma*sqrt(T) are computed once, as const
  locals, and shared by both branches.
- [[nodiscard]] on option_price: ignoring a computed price is almost certainly a bug.
  In tests that only check for a throw, cast to (void) to discard it on purpose.
- The header documents the contract (inputs, units, return value, what throws,
  edge cases); implementation details such as the erfc choice stay in the .cpp.

### Testing lessons
- A test with no EXPECT always passes. Compiler warnings about unused variables
  in a test are a sign it asserts nothing.
- Write the failing test first, then the fix: a test you have never seen fail
  proves nothing.
- Expected values must come from somewhere independent of the code (a textbook
  value, or a separate calculation such as Python), and the comment should say
  where. One hand-typed literal was wrong at the 10th decimal place, and the
  test caught it.
- Use loose tolerances (1e-4) only for rounded reference values; use tight ones
  (1e-12) for exact results.
- A static library with a declared but undefined function still builds: the
  linker only looks for it once a program actually calls it.
- Test the Market constructor on its own (EXPECT_THROW(Market(...))), not
  constructor + pricing in one block: otherwise the test passes if either throws
  and cannot show which check did its job.
- Change exactly one input per EXPECT_THROW, so each pass identifies one check.
  NaN is the only invalid value for r and q, so without NaN cases nothing tests them.
- Initialise a result to NaN before EXPECT_NO_THROW(x = f(...)), then check
  isfinite(x): a throw or a NaN result both fail the test.
- SCOPED_TRACE in loops and table-driven tests adds the case (K, sigma, T, label)
  to every failure message inside that scope.
- Include your own header first in each file: a header missing one of its own
  includes then fails to compile right there instead of being hidden.

### Put-call parity and a tolerance that scales
- Check |C - P - (S0*exp(-qT) - K*exp(-rT))| over a grid of K, sigma (including 0)
  and T (including 0), so both code paths are covered.
- Rounding error is relative (about eps = 2.2e-16 of the size of the numbers),
  so a fixed 1e-12 fails for large prices. Tolerance used:
  tol = 64 * eps * max(S0*exp(-qT), K*exp(-rT), C, P).
  64 allows for the ~10-20 rounding steps in exp, erfc and the arithmetic.
- Measured: the largest residual over the grid was 0.93 * eps * scale, i.e. parity
  holds to within about one rounding step, everywhere.
- EXPECT_DOUBLE_EQ (4 ULPs) is wrong for this: it compares two non-zero values,
  not a difference against 0.

### Workflow
- Keep `bt` (build + ctest --output-on-failure) running after every edit; fix
  compiler errors from the top down.
- Build and test before every commit, so every commit in the history is green.
  Commit after each test that turns green.

---

## M2: Monte Carlo pricer

### How Monte Carlo prices an option (the big picture)
```
NormalSource --Z's--> GBMPathGenerator --prices--> Payoff --value--> RunningStats
```
- The RNG does NOT produce stock prices, and paths are NOT different stocks.
  It produces random shocks Z ~ N(0,1): "how lucky the market was", in standard
  deviations.
- The path generator turns a shock into a price for the ONE stock being priced:
  S_T = S0 * exp((r - q - 0.5*sigma^2)*T + sigma*sqrt(T)*Z)
  Example, S0 = 100, r = 5%, sigma = 20%, T = 1:
    Z = 0    -> 100*e^0.03  ~ 103.05  (an "average" year)
    Z = +0.5 -> 100*e^0.13  ~ 113.88
    Z = -1   -> 100*e^-0.17 ~  84.37  (1 s.d. down)
    Z = +2   -> 100*e^0.43  ~ 153.73
- Each path is one possible future of the same stock. Price =
  exp(-rT) * average of payoff over all paths; the law of large numbers makes this
  converge to the true expected value, and the CLT gives the standard error.
- These are risk-neutral scenarios, not forecasts: the drift is r - q, not the
  stock's real expected return, because option prices come from a hedging argument.
- With several time steps (Asian/barrier options), each path uses one Z per step,
  so the price moves through the year; still one stock, its whole route.

### RunningStats (stats.hpp / stats.cpp)
- Welford's update: mean and variance one value at a time, O(1), no stored data.
  Naive formula (sum(x^2) - sum(x)^2/n)/(n-1) subtracts two huge, nearly equal
  numbers when the mean is much larger than the spread.
- Measured on {1e9+4, 1e9+7, 1e9+13, 1e9+16}: Welford gives exactly 30; the naive
  formula gives -170.67, a NEGATIVE variance from four numbers.
- Chan's formula merges two summaries (count, mean, M2) in O(1) without the raw
  data. This is what lets each block of paths keep its own stats in M5.
- Merging is close but NOT bit-identical to one stream (rounding happens in a
  different order). Measured, 100,000 values in 10 merged blocks vs one stream:
  relative difference 1.1e-14 in the mean, 4.8e-15 in the variance.
  So M5 needs a fixed block order to get identical results for any thread count.
- variance() returns NaN for n < 2 (population_variance() for n == 0): the value is
  undefined, and returning 0 would make the pricer report SE = 0 and a zero-width
  confidence interval, which looks like perfect certainty.
- Class declared in the header (short getters inline); bodies in stats.cpp, same
  layout as market and black_scholes.
- Merge with an empty side is a direct copy, so tests check it with exact EXPECT_EQ.

### NormalSource (rng.hpp)
- The single source of randomness in the project: fills a buffer with N(0,1) draws.
- Two layers:
  1. Engine (std::mt19937_64): deterministic raw 64-bit integers from a seed.
     "Random" means statistically random-looking, not unpredictable.
  2. Distribution (std::normal_distribution<double>): turns the integers into
     standard normals (mean 0, s.d. 1).
- Three guarantees:
  1. Reproducible: same seed -> same numbers -> same price. Needed for debugging,
     EXPECT_EQ tests, and reproducing README numbers.
  2. Independent streams from (master_seed, stream_id): each M5 block gets its own
     stream. Overlapping or correlated streams would mean fewer truly independent
     samples than claimed, and a wrong SE with no visible sign. Seed is built by
     mixing both through std::seed_seq, not master_seed + stream_id (with addition,
     (42, stream 1) and (43, stream 0) would be the same stream).
  3. Correct distribution: checked by mean ~ 0, variance ~ 1 over 10^6 draws.
- State rules: engine and distribution both change on every draw. libstdc++'s
  normal_distribution makes normals in pairs and keeps the second for next time, so:
  - each stream has its own distribution object, never shared;
  - consecutive fill() calls continue the sequence (1000 at once == 500 + 500);
  - copying a NormalSource duplicates its state (two "independent" sources giving
    identical numbers), so copying is disabled.
- Deliberately narrow: knows nothing about stocks, paths or options; drift and
  volatility are applied by the path generator. That makes antithetic variates
  (same Z's, signs flipped) and common random numbers (same Z's, different
  parameters) just "pass a different buffer", with no change here.
- Choice: std::normal_distribution rather than my own Box-Muller. Trade-off: the
  C++ standard does not fix its algorithm, so the same seed gives different numbers
  with libstdc++ (g++) and libc++ (clang). Results are reproducible with my
  toolchain, not across compilers. Acceptable here because the project is built
  with one compiler (g++ 13.3).

### master_seed and stream_id: what they mean for the pricer
- Problem: 10^6 simulated futures each need their own random shocks, and
  1. Independence: no two paths may share random numbers, or there are fewer
     distinct scenarios than claimed and the SE claims more accuracy than it has.
  2. Reproducibility: the same configuration must give exactly the same price
     (debugging, exact-equality tests, reproducible README numbers).
  3. In M5: which thread runs which paths changes between runs; the randomness
     must not depend on that.
- The simulation is an experiment divided into numbered batches:
```
master_seed = 42                    <- which experiment (one complete pricing run)
 |-- stream 0  -> paths      1 - 16,384
 |-- stream 1  -> paths 16,385 - 32,768
 |-- ...
 `-- stream 60 -> last batch
```
- master_seed identifies the run: same seed -> same price exactly; a new seed is an
  independent re-run of the whole experiment (used in M3 to measure error over many
  seeds, and in the CI coverage test).
- stream_id identifies a block of paths within the run, numbered by BLOCK, not by
  thread. Whichever thread processes block 7 uses stream 7 and draws the same
  numbers, so the price is identical with 1, 2, 4 or 8 threads.
  (In M2 everything is single-threaded and uses stream 0.)
- Splitting each 64-bit number into two 32-bit halves is packaging: seed_seq only
  accepts 32-bit pieces. Without the split the top half is silently dropped, so two
  different seeds could become the same stream (the HighBitSplit test guards this).
- seed_seq is the mixer: it scrambles all four pieces together, so seeds 42 and 43,
  or streams 7 and 8, give unrelated sequences, and (42, stream 1) differs from
  (43, stream 0), which simple addition would not guarantee.
- Why it matters:
  | If this went wrong...            | ...effect on the pricer                         |
  |----------------------------------|-------------------------------------------------|
  | Streams overlap or repeat        | Fewer independent paths than claimed: SE too    |
  |                                  | small, confidence intervals too narrow          |
  | Streams depend on the thread     | Different prices for 1 vs 8 threads             |
  | Same seed not reproducible       | No exact tests; README cannot be reproduced     |
  So this class underpins two headline claims: correct error bars, and identical
  results regardless of thread count.

### NormalSource copy and move rules (rng.hpp)
- Copying is banned (copy constructor and copy assignment = delete). A copy would
  duplicate the engine's exact state, so the original and the copy would produce the
  same numbers. Two sources that look independent but aren't would mean the "10^6
  paths" contain duplicates, and the standard error would be wrong with no visible
  sign. With copying deleted, `auto b = a;` simply doesn't compile.
- Moving is allowed (move constructor and move assignment = default). A move
  transfers the state; afterwards the original shouldn't be used. Nothing is
  duplicated, so that's safe, and it is needed for std::vector<NormalSource> in M5.
- Note: deleting the copy operations also stops the compiler generating moves, so
  the moves must be declared = default explicitly.
- Tested by MovePreservesState: values 1-1000 before the move and 1001-2000 after it
  match a fresh source drawing 2000 in one go, exactly.

### NormalSource tests (what each one proves)
- Same (seed, stream) -> identical 1000 values, compared exactly (EXPECT_EQ).
- Different master seed / different stream -> different sequences.
- HighBitSplit: seeds 0x00000000FFFFFFFF vs 0xFFFFFFFFFFFFFFFF share the low 32 bits;
  without the 32-bit split they would be the same stream. (A first version used seeds
  differing in the LOW bit, which would pass even without the split: a test must be
  able to fail for the bug it targets.)
- FillContinuesSequence: one fill of 1000 == fills into span.first(500) and
  span.last(500) of one buffer (state carries across calls; fill works on sub-spans).
- Moments: 10^6 draws, |mean| < 0.004, |var - 1| < 0.006 (about 4 SE each:
  SE(mean) = 1/sqrt(N) = 0.001, SE(var) = sqrt(2/N) ~ 0.0014). A typo gave 0.0006
  (~0.4 SE); it passed only by luck with that seed.
- MovePreservesState: values before/after a move match a fresh source drawing 2000.
- Lesson: compare OUTPUTS (filled vectors), not generator objects; there is no
  meaningful operator== for a random number generator.

### GBMPathGenerator (path_generator.hpp / .cpp)
- Exact log-space step, not Euler:
  ln S_{k+1} = ln S_k + (r - q - 0.5*sigma^2)*dt + sigma*sqrt(dt)*Z_k
  This is the exact solution of the GBM SDE over each step, so any number of steps
  (including 1) gives the correct distribution: no discretisation bias. Euler,
  S_{k+1} = S_k*(1 + r*dt + sigma*sqrt(dt)*Z), is only approximate.
- -0.5*sigma^2 is the Ito correction, so that E[S_T] = S0*exp((r - q)T).
  Without it the mean would be S0*exp((r - q + 0.5*sigma^2)T) ~ 107.25, not 105.13.
- Path layout: path.size() == n_steps, path[i] = price at t_(i+1); path.back() = S_T;
  S0 is not stored. Every slot is written.
- Constants (dt, ln S0, drift per step, sigma*sqrt(dt), exp(-rT)) are computed ONCE,
  as const members in the initializer list. A first version recomputed log/pow/sqrt
  inside the loop on every step of every path.
- Validation first, with const members: static helpers validated_maturity(T) and
  validated_num_steps(n) are called in the initializer list for the FIRST-declared
  members; later members are computed from members already known to be valid.
  Members are initialised in DECLARATION order, not initializer-list order
  (that is what -Wreorder warns about).
- If a constructor throws, the object never exists, so values computed from bad input
  in the initializer list go nowhere. Safe here only because the computations are
  floating point (inf/NaN, well defined); integer division by zero would be UB.
- No reference to Market is stored: a const Market& member would dangle if the
  generator outlived a temporary Market.
- generate() is const with no mutable state, so one generator can be shared by
  threads in M5. Buffers are owned by the caller; generate never allocates.
- Size mismatch throws: one comparison per path, negligible next to the exp() calls.
- Bugs caught along the way (and the tests that catch them):
  - drift stored without * dt: with 12 steps and Z = 0, S_T = 100*e^0.36 ~ 143.33
    instead of 103.05 -> ZeroShocksMultiStep.
  - loop that wrote the price BEFORE each shock and stopped one step early: the last
    shock unused, path.back() never written -> ZeroShocksGiveDriftOnly.
  - path[0] = ln S0 (a log price in a slot meant for prices).
- Tests: deterministic (Z = 0, +1, -1, 12 zero steps; literals from Python, e.g.
  100*math.exp(0.23) = 125.86000099294778), invalid T / steps / span sizes, and
  statistical (mean of S_T, mean and variance of ln S_T, ~4 SE) for n = 10 and n = 1.
  The 12-step result is off by ~5e-13 from 12 rounded additions plus log/exp.

### Payoff (payoff.hpp / .cpp)
- Payoff is an abstract interface: virtual ~Payoff() = default and
  virtual double operator()(std::span<const double> path) const = 0.
  The destructor must be virtual: deleting a derived object through a Payoff*
  otherwise is undefined behaviour.
- "Call vs put is a parameter, not a different kind of payoff, so it's an enum;
  different kinds of payoff (European, Asian, barrier) are subclasses."
  EuropeanOption(K, OptionType) reuses the same OptionType as option_price.
- OptionType moved to its own header (option_type.hpp): defining the enum in two
  headers breaks any file that includes both ("redefinition").
- override: the compiler checks the signature matches the base. final: no further
  derivation. explicit constructor.
- Strike is validated (finite, > 0); empty path throws (path.back() on an empty span
  is undefined behaviour).
- operator() uses if/else, so every path returns. An if / else-if with no final
  return is "control reaches end of non-void function": undefined behaviour if an
  enum ever held another value. Treat that warning as an error.
- Why virtual and not templates: one virtual call per path costs a few ns, against
  ~20-50 ns for the random draws and exp on each path; the flexibility is almost free.
- Out-of-class definition must repeat the full signature, including const:
  double EuropeanOption::operator()(std::span<const double> path) const { ... }
  (override and [[nodiscard]] stay on the declaration only.)

### MonteCarloPricer (pricer.hpp / .cpp)
- PricerConfig {num_paths, seed} and MCResult {price, std_error, ci_low, ci_high,
  num_paths, seconds} are plain public structs. The pricer stores its config by value
  (const PricerConfig config_), validated in the constructor (num_paths >= 2: a
  standard error needs at least two samples).
- The generator and payoff are passed to price() as const&, not stored: no dangling
  references, and one pricer can price several options.
- Loop: source.fill(z) -> gen.generate(z, path) -> stats.update(payoff(path)).
  z and path are allocated ONCE before the loop; nothing allocates inside it.
- Discount once at the end: e^{-rT} is the same constant for every path, so
  price = df * mean and SE = df * sqrt(var / N) (scaling every sample by a constant
  scales the standard deviation by the same constant). Saves N multiplications.
- 95% CI = price +/- z95 * SE, z95 = 1.959963984540054 (97.5% normal quantile) as a
  named constant.
- Timing with std::chrono::steady_clock (monotonic; system_clock can jump if the
  clock is adjusted), converted with duration<double>(end - start).count().

### Why tests allow ~4 SE, not 1.96
- A 95% check fails 1 time in 20 on average; with a dozen such checks in the suite,
  one would fail regularly for no real reason. 4 SE fails about 6 times in 100,000.
  With a fixed seed the outcome is deterministic either way, but 4 SE stays robust
  when seeds change.

### M2 results (S0 = K = 100, r = 5%, q = 0, sigma = 20%, T = 1, N = 10^6, seed 42)
| | MC price | SE | 95% CI | Black-Scholes | MC - BS |
|---|---|---|---|---|---|
| Call | 10.468025 | 0.014728 | [10.439159, 10.496890] | 10.450584 | +1.18 SE |
| Put | 5.578159 | 0.008668 | [5.561170, 5.595148] | 5.573526 | +0.53 SE |
- SEs match theory: call payoff s.d. 14.72 -> 0.01472; put 8.65 -> 0.00865.
- 12-step European call: 0.90 SE from Black-Scholes (no discretisation bias).
- CI coverage: 200 seeds x 10^4 paths, the 95% CI contained the BS price
  191/200 = 95.5% of the time. This shows the SE is correct, not just plausible.
- Speed: ~45 ms per 10^6 single-step paths (Release, g++ 13.3, Ryzen 9 7940HS, WSL2).
  Timings vary run to run (44-48 ms); prices are bit-identical. Hence medians in M5.

### Practical lessons from M2
- A program must be rebuilt (bt) after editing; running the old binary shows old output.
- Don't keep an old editor tab open while files are changed elsewhere: saving it
  overwrites the newer version (happened with stats.hpp).
- `git add .` picks up stray changes (two blank lines in path_generator.cpp); add
  specific files, or check `git diff --stat` first.

## M3: Convergence study

Question: does the MC error shrink like 1/sqrt(N), and does the reported SE match the
error actually achieved?

### The three quantities
- SE = std_error in MCResult: the pricer's OWN estimate of its uncertainty, computed
  inside a single run with no knowledge of the true answer:
  SE = e^{-rT} * s / sqrt(N), s = sample s.d. of the N payoffs.
  "My price is probably within about +/- SE of the truth." Standard call: s ~ 14.72,
  so at N = 10,000, SE ~ 0.147.
- RMSE (root mean squared error): the ACTUAL error, measured against the true price
  (possible only because Black-Scholes gives the exact answer). Over M independent
  runs with errors e_i = price_i - BS:
  RMSE = sqrt( (e_1^2 + ... + e_M^2) / M )
  Squaring stops positive and negative errors cancelling; the root returns to price
  units. RMSE estimates the standard deviation of the error, which is exactly what SE
  claims to be, so they are directly comparable. (The mean |error| would be about
  sqrt(2/pi) ~ 0.8 x SE even if everything were perfect.)
- Bias: the average SIGNED error, bias = (e_1 + ... + e_M) / M.
  Random errors go both ways and average out, so bias ~ 0. A bias that does not shrink
  as N grows means a systematic bug (e.g. a missing -0.5*sigma^2: every run
  overshoots, and no number of paths fixes it).
  RMSE^2 = bias^2 + variance, so with zero bias RMSE measures pure randomness.

### Worked example: N = 10,000, M = 5 runs, BS = 10.4506 (illustrative numbers)
| Run (seed) | MC price | SE (from run) | e_i = price - BS | e_i^2  |
|------------|----------|---------------|------------------|--------|
| 1          | 10.520   | 0.148         | +0.069           | 0.0048 |
| 2          | 10.310   | 0.146         | -0.141           | 0.0199 |
| 3          | 10.470   | 0.147         | +0.019           | 0.0004 |
| 4          | 10.690   | 0.149         | +0.239           | 0.0571 |
| 5          | 10.410   | 0.146         | -0.041           | 0.0017 |
- Mean SE = (0.148 + 0.146 + 0.147 + 0.149 + 0.146) / 5 = 0.147 (what the pricer claims)
- RMSE = sqrt(0.0839 / 5) = sqrt(0.0168) = 0.130 (the actual typical error)
- Bias = (+0.069 - 0.141 + 0.019 + 0.239 - 0.041) / 5 = +0.029 (close to 0)
- RMSE 0.130 vs mean SE 0.147: close, so the error bars are honest; with only 5 runs
  they don't match exactly; with M = 100 they agree to within a few percent.
- CSV row for this N: 10000,5,0.130,0.147,0.029,...

### Why not price once at each N
- Runs 3 and 4 above: same N, same pricer, but very different distances from the truth.
- Distance in SE units = (price - BS) / SE (a z-score):
  - Run 3: error = 10.470 - 10.4506 = +0.0194; 0.019 / 0.147 = 0.13 SE
  - Run 4: error = 10.690 - 10.4506 = +0.2394; 0.239 / 0.149 = 1.60 SE
  Same SE (~0.147-0.149), only the seed differs, yet run 4's error is ~12x run 3's.
- Neither is unusual: P(|Z| < 0.13) ~ 10% (this close happens about 1 run in 10);
  P(|Z| > 1.60) ~ 11% (this far about 1 run in 9). Ordinary luck, both ways.
- Plotting single runs could show the error RISING with N:
  | N       | True SE | Single run happened to be... | Plotted error |
  |---------|---------|------------------------------|---------------|
  | 10,000  | 0.147   | lucky (like run 3)           | 0.019         |
  | 100,000 | 0.0466  | unlucky (2 SE off)           | 0.093         |
  Error up 5x while N went up 10x: the opposite of the truth. One run per N measures
  luck. Averaging squared errors over M = 100 runs removes the luck and leaves the
  typical error, which is what falls as 1/sqrt(N).
- Same reason the M2 tests allow 4 SE: P(|Z| > 4) ~ 0.006%, so a run that far off
  points to a bug, not bad luck.

### Where z = (price - BS) / SE comes from
1. Let Y_i = e^{-rT} * payoff on path i. The Y_i are i.i.d. (fresh random numbers per
   path) with mean mu = E[Y_i] = the true price (risk-neutral pricing: price =
   E[discounted payoff]; for a European call under GBM this is exactly BS), and
   standard deviation sigma (~14.72 for the standard call).
2. The MC price is the sample mean P = (Y_1 + ... + Y_N) / N.
   E[P] = mu = BS (unbiased); Var(P) = sigma^2 / N (independence), so sd(P) = sigma/sqrt(N).
3. CLT: for large N, P ~ Normal(BS, sigma^2 / N) approximately.
4. Standardising a normal: if X ~ Normal(m, d^2) then Z = (X - m) / d ~ Normal(0, 1).
   So Z = (P - BS) / (sigma / sqrt(N)) ~ Normal(0, 1).
5. sigma is unknown, so each run uses its own sample s.d. s: SE = s / sqrt(N)
   (e^{-rT} already included because the Y_i are discounted). Hence
   z = (price - BS) / SE.
   Strictly this is Student-t with N - 1 degrees of freedom; for N >= 1,000 it is
   indistinguishable from the normal.
- Meaning: numerator = raw error in price units; denominator = how large such errors
  typically are; z = how many typical errors away the run landed. This puts runs at
  very different N (very different SEs) on one common scale.
- Ties to the rest of the project:
  - The 95% CI is the same formula rearranged: BS lies in [price - 1.96 SE,
    price + 1.96 SE] exactly when |z| <= 1.96, which happens 95% of the time.
  - The coverage test (191/200 = 95.5%) measures how often |z| <= 1.96.
  - The 4-SE test checks |z| < 4 (fails by chance ~6 times in 100,000).
  - In M3, RMSE / mean SE ~ 1 is the same idea averaged over many runs: the z values
    should have spread ~1. If SE were too small, z would spread wider and RMSE > SE.

### Experiment design (convergence app)
- Grid: N = 1,000; 2,000; 5,000; 10,000; 20,000; 50,000; 100,000; 200,000; 500,000;
  1,000,000 (log-spaced). M = 100 runs per N; every run gets its own seed (a counter
  across all N), so points are independent. Cost ~1.9e8 paths ~ 9 s.
- Per N: RMSE, mean SE, bias, total time -> one CSV row
  (num_paths,num_runs,rmse,mean_se,bias,seconds) in results/convergence.csv.
- Expected (SE = 14.72 / sqrt(N)): 0.4655 at 1e3, 0.1472 at 1e4, 0.04655 at 1e5,
  0.01472 at 1e6. With M = 100, each RMSE has ~ +/-7% noise (1/sqrt(2M)); fitted
  log-log slope ~ -0.50 +/- 0.02.
- Done when: slope ~ -0.50, RMSE ~ mean SE at every N, bias ~ 0 (within RMSE/sqrt(M)),
  plot in results/convergence.png, all committed.

### M3 results
Three runs of the same experiment, differing only in M (runs per N):

| M      | Fitted slope | Fitted C (RMSE = C/sqrt(N)) | RMSE / mean SE | Expected ratio noise | Time    |
|--------|--------------|-----------------------------|----------------|----------------------|---------|
| 100    | -0.5007      | -                           | 0.92 - 1.16    | +/- 7%               | ~9 s    |
| 500    | -0.4917      | 13.71                       | 0.96 - 1.06    | +/- 3%               | ~45 s   |
| 10,000 | **-0.4997**  | **14.69**                   | **0.995 - 1.012** | +/- 0.7%          | ~13.5 min |

Final (committed) result, M = 10,000:
- Slope -0.4997 vs theory -0.5: the error falls at the 1/sqrt(N) CLT rate.
- Fitted constant 14.69 vs 14.72 (the s.d. of the discounted call payoff): the payoff's
  standard deviation is recovered from the pricing errors alone, within 0.2%.
- RMSE / mean SE within 0.995 - 1.012 at every N from 1,000 to 1,000,000: the reported
  SE matches the actual error to about 1%. The error bars are honest.
- Bias ~1e-4 at N = 1e6, within RMSE/sqrt(M) ~ 1.5e-4: the estimator is unbiased.
- Selected rows: N = 1e3 RMSE 0.4663 (SE 0.4654); N = 1e4 0.1475 (0.1472);
  N = 1e5 0.0471 (0.0465); N = 1e6 0.01476 (0.01472).

Interpreting the noisier runs:
- Each RMSE comes from M runs, so it carries relative noise ~ 1/sqrt(2M):
  7% at M = 100, 3% at M = 500, 0.7% at M = 10,000.
- At M = 100, N = 2,000 had RMSE/SE = 1.16 (~2.3 s.d. out). With 10 points, one about
  2 s.d. out is normal, and the slope over all points was still -0.5007.
- M = 500's slope of -0.4917 is within its own noise. More runs don't change the
  answer; they shrink the scatter around it.
- Cost grows like N * M: M = 10,000 is 100,000 pricings, ~1.9e10 paths, ~13.5 min.

Reproducibility:
- results/convergence.csv was produced with num_runs = 10000, and the committed
  convergence.cpp has num_runs = 10000. Same seeds (1, 2, 3, ... across all runs, in the
  same order), so rerunning reproduces the CSV exactly. Code and data must agree.

Plot (scripts/plot_convergence.py -> results/convergence.png, also in README.md):
- Log-log axes: a power law RMSE = C * N^b is a straight line with slope b.
- RMSE as markers, mean SE as a line: the markers sit on the line = honest SE.
- Fit by least squares on (log10 N, log10 RMSE) with numpy.polyfit.
- The slope -1/2 reference line, if anchored at the data, sat exactly under it and was
  invisible; drawn at half height ("shifted down"), since only its slope matters.
- y-axis ticks in plain decimals (0.01, 0.02, 0.05, ...) instead of one 10^-1 label.
- Headless (matplotlib Agg backend), so it runs in WSL.

Bug found while building the app:
- e = sum_err + mc_result.price - bs_call added the running total into each run's
  error; sum_err += e then roughly doubled the total every run -> after 100 runs
  ~2^100 ~ 1e30 too large (RMSE ~ 1e27). Fix: e = mc_result.price - bs_call.
  The mean SE column was correct throughout (it never touched sum_err), which is what
  pointed at the error calculation.
- Earlier draft bug: PricerConfig{.num_paths = num_runs} priced every run with 100
  paths (M) instead of N. Clear names (num_paths vs num_runs) make this harder.

Interview lines:
- "I validated the pricer by running it 10,000 times at each of 10 sample sizes: the
  error falls with slope -0.4997 on a log-log plot, and the standard error the pricer
  reports matches the actual error to within about 1% at every size."
- "From the errors alone I recovered the payoff's standard deviation, 14.69 against
  the theoretical 14.72."

## M4: Variance reduction
- Antithetic: compare at an equal number of payoff evaluations; the sample is
  the pair average, not each half.
- Control variate: VRF = 1 / (1 - rho^2); why it helps the ATM call more than the put.

### What a Confidence Interval Is
When you price an option with Monte Carlo, your simulated `price` is only an approximation
based on a finite sample of random paths: if you change the random seed, you get a slightly
different price.

- **Accounting for simulation noise:** By the Central Limit Theorem, across many independent
  runs with different seeds, your sample mean `price` follows a normal distribution centered
  on the true theoretical option price $\mu$, with a spread measured by `std_error` ($\text{SE}$).
- **Meaning of "95% confidence":** A 95% confidence interval means that if you repeated this
  entire simulation 100 times with 100 different seeds, roughly 95 of the resulting intervals
  would contain the true option price.
- **Why variance reduction shrinks it:** Because antithetic variates reduce `std_error`, the
  95% confidence interval becomes narrower, pinpointing the true price more tightly with the
  same number of paths.

### Why Pair Averaging Reduces Variance
In standard Monte Carlo, all $N$ simulated payoffs are independent. If you instead generate
$N/2$ pairs where each pair uses $Z$ and $-Z$, the two payoffs $Y_{+}$ and $Y_{-}$ have the
same expected value ($\mathbb{E}[Y_+] = \mathbb{E}[Y_-] = \mu$) because $-Z$ follows the exact
same $\mathcal{N}(0, I)$ distribution as $Z$.

However, the variance of a pair's average $\bar{Y}_i = \frac{1}{2}(Y_+ + Y_-)$ is:

$$\text{Var}(\bar{Y}_{i})=\frac{1}{4}\left(\text{Var}(Y_{+})+\text{Var}(Y_{-})+2\,\text{Cov}(Y_{+},Y_{-})\right)=\frac{\sigma^{2}+\text{Cov}(Y_{+},Y_{-})}{2}$$

- Because option payoffs are monotonic functions of the underlying asset price (a high $Z$
  pushes $S_{T}$ up; $-Z$ pushes $S_{T}$ down), $Y_{+}$ and $Y_{-}$ move in opposite
  directions, making $\text{Cov}(Y_+, Y_-) < 0$.
- Across $N/2$ independent pairs, the variance of the overall estimator is:

$$\text{Var}(\hat{\mu}_{\text{AV}})=\frac{\text{Var}(\bar{Y}_{i})}{N/2}=\frac{\sigma^{2}+\text{Cov}(Y_{+},Y_{-})}{N}$$

Compared to standard Monte Carlo variance ($\frac{\sigma^{2}}{N}$), the negative covariance
directly subtracts from the numerator, giving you lower error for the same number of total
path evaluations ($N$), while also cutting random number generation (`source.fill(z)`) in half.

Notes:
- The monotonic argument holds for European calls and puts (and other payoffs monotonic in
  $S_T$); for a non-monotonic payoff (e.g. a straddle) the covariance need not be negative.
- Measured (N = 10^6, seed 42): call SE 0.014728 -> 0.010405, VRF 2.003; put SE 0.008668 ->
  0.006628, VRF 1.711; coverage 189/200 for both; time 0.048 -> 0.031 s (call), so the
  efficiency gain (VRF x time ratio) is ~3.1x for the call, ~2.6x for the put.
- Treating $Y_+$ and $Y_-$ as two independent samples would use $\sigma^2/N$ instead of
  $(\sigma^2 + \text{Cov})/N$: with negative covariance the naive SE is too LARGE (about the
  plain SE), the VRF looks like ~1 and coverage rises to ~99.4%. The sample is the pair.

### Control variate on S_T
- Control X = S_T (undiscounted), known mean E[X] = F = S0 e^{(r-q)T} (= gtor.forward()).
- Estimator: price = df * (mean_Y - beta * (mean_X - F)), with beta = Cov(Y, X) / Var(X)
  estimated from the same paths (RunningCovariance). Y = undiscounted payoff.
- Residual variance = Var(Y) - beta * Cov(Y, X) = Var(Y) (1 - rho^2), so
  VRF = 1 / (1 - rho^2). Call VRF 6.88 -> rho ~ 0.925; put VRF 2.38 -> rho ~ -0.76.
- Why it helps the ATM call more than the put: the call payoff rises with S_T over the
  whole upper half of the distribution, close to a straight line in S_T, so S_T explains
  most of its variance. The put pays only in the lower tail, where S_T is bounded below
  by 0 and has little spread, so S_T explains less of it.
- beta is estimated from the same sample, which gives a bias of order 1/N: negligible
  at N = 10^6 (far below the SE), and it is the standard practice.
- sigma = 0 edge case: Var(X) = 0, so beta falls back to 0 (no division by zero);
  the price is then the exact deterministic value (tested: 4.8770575499).
- Exact put-call parity: Y_call - Y_put = X - K for every path, so
  beta_call - beta_put = 1 exactly (measured 1.000000000000), and
  price_call - price_put = df * (mean_X - K - 1 * (mean_X - F)) = df * (F - K) exactly.
  The two estimates differ by a constant, so they have the same error, the same SE
  (0.005615) and the same z (1.570). Tests check parity to 1e-9 (residual ~1e-12).

### Antithetic + control variate ("Both")
- Apply the control variate to the PAIR averages: Ybar = (Y+ + Y-)/2 against
  Xbar = (X+ + X-)/2, with N/2 pairs as the samples.
- Result: SE 0.002754 for both options; VRF 28.6 (call), 9.91 (put); beta 2.505 / 1.505
  (difference still exactly 1); z = 0.57; coverage 190/200 for each.
- More than the product of the separate VRFs: call 28.6 vs 2.0 x 6.88 = 13.8;
  put 9.91 vs 1.71 x 2.38 = 4.1. The methods remove DIFFERENT parts of the variance:
  - Write the payoff as a function of the shock Z. Antithetic averaging cancels the
    part that is odd in Z (the roughly linear part), leaving the even part.
  - The control's pair average Xbar is also the even part of S_T (it behaves like
    cosh(sigma sqrt(T) Z)), and the even parts of payoff and S_T are both convex
    in Z, so they are very strongly correlated: the control variate is much more
    effective on what antithetic leaves than on the raw payoff.
- Why beta grows to ~2.5: after averaging, Xbar has much smaller variance than X (its
  linear part is gone), while the remaining covariance with Ybar shrinks less, so
  beta = Cov / Var gets larger. beta is a regression slope on a different variable;
  it is not comparable with the plain-CV beta.
- I first predicted Both would come in BELOW the product of the separate VRFs; the
  measurement showed the opposite. Measure, don't assume.

### M4 results (S0 = K = 100, r = 5%, q = 0, sigma = 20%, T = 1, N = 10^6, seed 42)
Produced by apps/variance_reduction.cpp -> results/variance_reduction.csv.

| Option | Method | Price | SE | z vs BS | VRF | Efficiency | beta |
|--------|--------|-------|----|---------|-----|------------|------|
| Call | Plain | 10.46802 | 0.014728 | 1.18 | 1.00 | 1 | - |
| Call | Antithetic | 10.46063 | 0.010405 | 0.97 | 2.00 | ~3.0 | - |
| Call | Control variate | 10.45940 | 0.005615 | 1.57 | 6.88 | ~6-7 | 0.6734 |
| Call | Both | 10.45215 | 0.002754 | 0.57 | 28.60 | ~40 | 2.5050 |
| Put | Plain | 5.57816 | 0.008668 | 0.53 | 1.00 | 1 | - |
| Put | Antithetic | 5.58019 | 0.006628 | 1.01 | 1.71 | ~2.6 | - |
| Put | Control variate | 5.58234 | 0.005615 | 1.57 | 2.38 | ~2.3 | -0.3266 |
| Put | Both | 5.57510 | 0.002754 | 0.57 | 9.91 | ~15 | 1.5050 |

- BS: call 10.450584, put 5.573526.
- VRF = (SE_plain / SE)^2 (exact, does not change between runs).
  Efficiency = VRF x time_plain / time: timing is noisy, so it is the median of 5 runs
  and still moves ~10% between runs (call CV 6.06 one run, 6.78 the next). Quote it
  approximately.
- Times: plain and CV ~42-50 ms, antithetic and Both ~27-31 ms (half the normals drawn).
  CV costs a little time (the covariance update), so its efficiency is slightly below
  its VRF; antithetic's is well above.
- Coverage of the 95% CI over 200 seeds (tests): plain 191/194, antithetic 189/189,
  CV 193/193, Both 190/190 (call/put). All in the expected 0.90-0.99 band.

### Repeated-run check: are the SEs honest? (Part B)
Produced by the same app -> results/variance_reduction_repeated.csv.
200 runs x 100,000 paths per method, seeds 1000..1199, the SAME seeds for every method
(common random numbers: methods are compared on the same luck).

| Option | Method | RMSE | mean SE | RMSE / SE | VRF from errors | VRF single run |
|--------|--------|------|---------|-----------|-----------------|----------------|
| Call | Plain | 0.047138 | 0.046539 | 1.013 | 1.00 | 1.00 |
| Call | Antithetic | 0.032460 | 0.032871 | 0.987 | 2.11 | 2.00 |
| Call | Control variate | 0.018125 | 0.017736 | 1.022 | 6.76 | 6.88 |
| Call | Both | 0.009298 | 0.008686 | 1.070 | 25.70 | 28.60 |
| Put | Plain | 0.030071 | 0.027369 | 1.099 | 1.00 | 1.00 |
| Put | Antithetic | 0.020947 | 0.020948 | 1.000 | 2.06 | 1.71 |
| Put | Control variate | 0.018125 | 0.017736 | 1.022 | 2.75 | 2.38 |
| Put | Both | 0.009298 | 0.008686 | 1.070 | 10.46 | 9.91 |

How to read it (the framing):
- Part A's VRF is a ratio of SEs estimated from 10^6 samples, so it is PRECISE (well
  under 1%), but only CORRECT if each method's SE formula is correct.
- Part B measures the actual error against BS, with no formula involved. RMSE / mean SE
  ~ 1 means the reported SE matches the real error: the SE is calibrated. That is what
  makes Part A's VRF trustworthy. Part B checks the formulas; Part A gives the number.
- RMSE from M = 200 runs has ~5% noise (1/sqrt(2M)), so the expected band is 0.90-1.10.
  All rows are inside; put plain (1.099) is at the edge, ~2 s.d., normal for one row
  out of several (other base seeds gave 1.016 and 0.997 for that row).
- CV call/put rows are identical, and so are Both call/put (exact parity): 6
  independent checks, not 8.
- "VRF from errors" = MSE_plain / MSE_method is direct but NOISY: each MSE has ~10%
  noise, the ratio ~14% (1 s.d.), about +/-30% at 2 s.d. All four rows of an option
  also share the same plain MSE, so one lucky plain estimate shifts the whole block
  (here put plain came out ~20% high, so every put VRF is ~15-20% high).
  Other base seeds gave call antithetic 1.52 and 2.45, call Both 23.2 and 34.0.
- Noise depends on M (runs), not N (paths per run): 1000 x 20,000 costs the same time
  and is ~2.2x tighter. Kept 200 x 100,000; the conclusion is the same.
- What a failure would look like: a method consistently near 0.7 or 1.4 across seeds,
  e.g. naive antithetic (treating 10^6 correlated paths as independent) gives ~1.4
  for the call because its SE is too large.
- Do NOT say "VRF confirmed to within X% by repeated runs": Part B confirms calibration,
  not the third digit of the VRF.
- My own earlier estimate of "+/-10-15%" for the VRF scatter quoted 1 s.d. as if it
  were the full range; checking with other seeds showed ~+/-30%.

### Practical lessons from M4
- Count N as paths simulated for every method, so methods are compared at equal work;
  antithetic and Both report num_samples = N/2 pairs.
- The sample for antithetic is the PAIR AVERAGE; the SE uses N/2 pair averages.
- validate_config: antithetic and Both need even N >= 4 (at least 2 pairs, so the
  sample variance exists).
- Compute beta with a ternary on var_x() > 0 so sigma = 0 cannot divide by zero.
- Residual variance clamped at 0 (max(0, var_y - beta * cov)) against rounding.
- Running from the wrong folder makes the relative path results/... fail; the app
  checks the file opens before doing any work, so the error appears immediately.
- assert() is compiled out when NDEBUG is defined (Release builds).

### M4 interview lines
- "With S_T as a control variate and antithetic pairs combined, the standard error at a
  million paths fell from 0.0147 to 0.00275 for an at-the-money call: a variance
  reduction factor of 28.6, and about 40 times less compute for the same accuracy."
- "The combination beats the product of the two separate factors, 28.6 against 13.8,
  because antithetic pairing removes the odd part of the payoff and what is left is
  much more strongly correlated with the paired control."
- "Variance reduction factors are only as good as the SE formulas, so I checked each
  method empirically: over 200 independent runs, the actual error matched the
  reported SE within the 5% sampling noise for all four methods."
- "With S_T as the control, put-call parity holds exactly in the Monte Carlo estimates,
  because the call and put payoffs differ by S_T - K, and beta_call - beta_put = 1."

## M5: Multithreading (to fill in)
- RNG streams keyed by block index, not thread id; reduce in block order, so the
  result is bit-identical for any thread count.
- False sharing; why speed-up flattens beyond 8 physical cores (SMT).

---

## Deferred tasks (do later)
- Rename GBMPathGenerator::steps() to get_steps() everywhere it is used
  (path_generator.hpp, its doc comment, pricer.cpp, tests/test_paths.cpp, and any
  later callers). Reverted to steps() for now so everything stays consistent.
- Rename option_price() to bs_european_price(), so the name says it is the
  Black-Scholes closed form for EUROPEAN options (no early exercise; an American
  pricer would otherwise be ambiguous). Update black_scholes.hpp/.cpp, its doc
  comment, the comment in option_type.hpp, tests/test_black_scholes.cpp,
  tests/test_pricer.cpp, apps/price.cpp,
  apps/convergence.cpp, and NOTES.md mentions.
