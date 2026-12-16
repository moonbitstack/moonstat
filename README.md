# moonstat

Probability distributions, confidence intervals, hypothesis tests, resampling, generalized linear models, and time series analysis for MoonBit (`wasm`, `wasm-gc`, `js`, and `native`).

## Installation

```bash
moon add moonbitstack/moonstat
```

## Subpackages

| Package | Role |
| :---: | :---: |
| `moonbitstack/moonstat` | Root facade re-exporting the core statistical API |
| `moonbitstack/moonstat/spec` | `Refused` errors, `ConfInt`, `TestResult`, open `ContinuousDist`/`DiscreteDist`/`Link`/`Family` traits, and descriptive statistics |
| `moonbitstack/moonstat/dist` | 12 continuous and 6 discrete distributions with `pdf`/`pmf`, `cdf`, `sf`, `ppf`, MLE, and `@moonrand` sampling |
| `moonbitstack/moonstat/infer` | `mean_ci`, `mean_diff_ci`, `proportion_ci` (Wilson / Clopper-Pearson / Wald), `variance_ci`, effect sizes, and power/sample-size |
| `moonbitstack/moonstat/hyp` | Parametric (`t`, `z`, `F`, one-way ANOVA), categorical/GOF (`chi2`, Jarque-Bera, KS), non-parametric (Mann-Whitney, Wilcoxon, Kruskal-Wallis), correlation, and `adjust_pvalues` |
| `moonbitstack/moonstat/resample` | `bootstrap_ci` (`Percentile`, `Basic`, `Bca`), `jackknife`, and `permutation_test` |
| `moonbitstack/moonstat/glm` | `ols`, `wls`, HC0/HC1/HC3 robust SEs, IRLS `fit_glm` (`Gaussian`, `BinomialFamily`, `PoissonFamily`, `GammaFamily`), and `@moondata.DataFrame` adapters |
| `moonbitstack/moonstat/ts` | `acf`, `pacf`, `ljung_box`, `diff`, `decompose`, `ses`, `holt`, `fit_ar`, `fit_arima`, and `adf_test` |

## Quick Start

```moonbit
test {
  let nrm = @moonstat.Normal::new(mu=2.0, sigma=1.5)
  assert_true((nrm.cdf(3.5) - 0.841344746069).abs() < 1.0e-8)

  let a : Array[Double] = [2.3, 2.7, 3.1, 2.9, 3.4, 2.8, 3.0, 3.2]
  let b : Array[Double] = [1.9, 2.2, 2.5, 2.1, 2.4, 2.0, 2.3]
  let res = @moonstat.t_test_ind(a, b)
  assert_true(res.p_value < 0.001)

  let x : Array[Array[Double]] = [[1.0, 1.0], [1.0, 2.0], [1.0, 3.0], [1.0, 4.0], [1.0, 5.0]]
  let y : Array[Double] = [2.1, 3.9, 6.2, 7.8, 10.1]
  let fit = @moonstat.ols(x, y, cov_type=HC0)
  assert_true((fit.params[1] - 1.99).abs() < 1.0e-6)
}
```

## Conformance

`src/laws` is verified by `moon prove src/laws`, and `scripts/verify_formal.py` verifies Wilson CI bounds, Holm/Bonferroni monotonicity, GLM IRLS weights, and distribution identities in Z3 and SymPy.
