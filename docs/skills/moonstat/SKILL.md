---
name: moonstat
description: "Compute probability distributions, confidence intervals, hypothesis tests, bootstrap/permutation resampling, OLS/WLS/GLM regressions, and time series forecasts in MoonBit."
---

# moonstat

```moonbit
import {
  "moonbitstack/moonstat",
}
```

## Probability Distributions and Hypothesis Tests

```moonbit
test {
  let t = @moonstat.StudentT::new(5.0)
  assert_true((t.ppf(0.975) - 2.57058183564).abs() < 1.0e-7)

  let xs : Array[Double] = [2.3, 2.7, 3.1, 2.9, 3.4, 2.8, 3.0, 3.2]
  let res = @moonstat.t_test_1samp(xs, popmean=2.5)
  assert_true(res.p_value < 0.01)
}
```

## Generalized Linear Models and Time Series

```moonbit
test {
  let x : Array[Array[Double]] = [[1.0, 0.0], [1.0, 1.0], [1.0, 2.0], [1.0, 3.0], [1.0, 4.0]]
  let y : Array[Double] = [2.0, 3.0, 6.0, 12.0, 20.0]
  let fit = @moonstat.fit_glm(x, y, @moonstat.PoissonFamily::new(), @moonstat.LogLink::new())
  assert_true(fit.converged)

  let ts_vals : Array[Double] = [1.2, 1.9, 2.4, 2.1, 2.8, 3.3, 3.0, 3.7, 4.1, 3.9]
  let acf_vals = @moonstat.acf(ts_vals, nlags=3)
  assert_true((acf_vals[0] - 1.0).abs() < 1.0e-12)
}
```

## Notes

- Zero I/O and identical results across `wasm`, `wasm-gc`, `js`, and `native`.
- Extend distributions, links, and GLM families via `@moonstat.ContinuousDist`, `@moonstat.DiscreteDist`, `@moonstat.Link`, and `@moonstat.Family`.
