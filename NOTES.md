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

---

## M2: Monte Carlo pricer (to fill in)
- Why std::normal_distribution is not reproducible across standard libraries.
- Exact GBM step vs Euler: no discretisation bias for European options.
- Standard error, 95% CI, and why a test should allow about 3-4 SE, not 1.96.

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
