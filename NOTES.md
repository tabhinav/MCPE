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

### Still to fill in
- Exact GBM step vs Euler: no discretisation bias for European options.
- Standard error, 95% CI, and why a test should allow about 3-4 SE, not 1.96.
- Why buffers are allocated once outside the path loop.

## M3: Convergence (to fill in)
- Why plot RMSE over many seeds rather than |error| from one run.

## M4: Variance reduction (to fill in)
- Antithetic: compare at an equal number of payoff evaluations; the sample is
  the pair average, not each half.
- Control variate: VRF = 1 / (1 - rho^2); why it helps the ATM call more than the put.

## M5: Multithreading (to fill in)
- RNG streams keyed by block index, not thread id; reduce in block order, so the
  result is bit-identical for any thread count.
- False sharing; why speed-up flattens beyond 8 physical cores (SMT).

---

## Deferred tasks (do later)
- Rename GBMPathGenerator::steps() to get_steps() everywhere it is used
  (path_generator.hpp, its doc comment, pricer.cpp, tests/test_paths.cpp, and any
  later callers). Reverted to steps() for now so everything stays consistent.
