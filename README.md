<p align="center">
  <img src="docs/assets/logo.svg" alt="moonstat" width="360">
</p>

<p align="center">
  <a href="https://moonbitstack.github.io/moonstat/"><b>Home</b></a>
  &nbsp;&middot;&nbsp;
  <a href="https://moonbitstack.github.io/moonstat/guide.html"><b>Guide</b></a>
  &nbsp;&middot;&nbsp;
  <a href="https://moonbitstack.github.io/moonstat/api.html"><b>API reference</b></a>
  &nbsp;&middot;&nbsp;
  <a href="https://mooncakes.io/docs/moonbitstack/moonstat"><b>mooncakes</b></a>
</p>

# moonstat

Statistical inference for MoonBit: probability distributions, confidence
intervals, hypothesis tests, resampling, generalized linear models, and
classical time series analysis. One zero-I/O library with identical results on
`wasm`, `wasm-gc`, `js`, and `native`.

## Install

```bash
moon add moonbitstack/moonstat
```

```moonbit
import {
  "moonbitstack/moonstat",
}
```

## Quick start

```moonbit
test {
  let normal = @moonstat.Normal::new(mu=2.0, sigma=1.5)
  assert_true((normal.cdf(3.5) - 0.8413447460685429).abs() < 1.0e-10)

  let a : Array[Double] = [2.3, 2.7, 3.1, 2.9, 3.4, 2.8, 3.0, 3.2]
  let b : Array[Double] = [1.9, 2.2, 2.5, 2.1, 2.4, 2.0, 2.3]
  let test_result = @moonstat.t_test_ind(a, b)
  assert_true(test_result.p_value < 0.01)
  assert_true(test_result.effect is Some(_))

  let ci = @moonstat.mean_ci(a, level=0.95)
  assert_true(ci.lower < ci.estimate && ci.estimate < ci.upper)

  let x : Array[Array[Double]] = [[1.0, 1.0], [1.0, 2.0], [1.0, 3.0], [1.0, 4.0], [1.0, 5.0]]
  let y : Array[Double] = [2.1, 3.9, 6.2, 7.8, 10.1]
  let fit = @moonstat.ols(x, y, cov_type=HC0)
  assert_true((fit.params[1] - 1.99).abs() < 1.0e-6)
}
```

## What is inside

| Package | Role |
| :--- | :--- |
| `moonbitstack/moonstat` | Root facade re-exporting the main statistical API and types |
| `moonbitstack/moonstat/spec` | `Refused` errors, `ConfInt`, `TestResult`, open `ContinuousDist` / `DiscreteDist` / `Family` / `Link` traits, descriptive statistics |
| `moonbitstack/moonstat/dist` | Twelve continuous and six discrete distributions with density or mass, `cdf`, `sf`, `ppf`, MLE, moments, and seeded sampling |
| `moonbitstack/moonstat/infer` | Confidence intervals for means, mean differences, proportions and variances; effect sizes; z-test power and sample size |
| `moonbitstack/moonstat/hyp` | One- and two-sample tests, ANOVA, chi-square tests, normality and goodness-of-fit tests, rank tests, correlation tests, p-value adjustment |
| `moonbitstack/moonstat/resample` | Percentile, basic and BCa bootstrap intervals; jackknife; permutation tests |
| `moonbitstack/moonstat/glm` | OLS and WLS with classical or HC0/HC1/HC3 covariance; IRLS generalized linear models; `DataFrame` adapters |
| `moonbitstack/moonstat/ts` | ACF/PACF, Ljung-Box, differencing, seasonal decomposition, exponential smoothing, AR/ARIMA, ADF test |
| `moonbitstack/moonstat/metrics` | Regression (`mse`, `rmse`, `mae`, `mape`, `huber_loss`, `pinball_loss`, `r2_score`), classification (`confusion_matrix`, `precision`/`recall`/`f1_score`, `roc_auc_binary`/`multiclass`, `pr_auc`, `log_loss`, `brier_score`, `ece`, `mcc`, `cohen_kappa`, `top_k_accuracy`), ranking (`ndcg_at_k`, `map_at_k`, `mrr`, `hits_at_k`), survival (`concordance_index`), and RL/benchmark `iqm_bootstrap_ci` |
| `moonbitstack/moonstat/laws` | Executable specification laws for proof-oriented checking |

## Distributions

Continuous families: `Normal`, `StudentT`, `ChiSquared`, `FDist`, `Beta`, `Gamma`,
`Exponential`, `Uniform`, `LogNormal`, `Weibull`, `Cauchy`, and `Laplace`.

Discrete families: `Bernoulli`, `Binomial`, `Poisson`, `Geometric`, `NegBinomial`,
and `Hypergeometric`.

All continuous families implement `ContinuousDist` with `pdf`, `log_pdf`, `cdf`,
`sf`, `ppf`, `mean`, and `variance`; discrete families implement `DiscreteDist`
with `pmf`, `log_pmf`, `cdf`, `sf`, `ppf`, `mean`, and `variance`. Sampling uses a
user-supplied generator, and `Normal::mle` / `Exponential::mle` fit parameters from
data.

```moonbit
test {
  let t = @moonstat.StudentT::new(8.0)
  assert_true((t.ppf(0.975) - 2.306004135204166).abs() < 1.0e-12)

  let pois = @moonstat.Poisson::new(3.0)
  assert_true((pois.pmf(2) - 0.22404180765538775).abs() < 1.0e-14)
}
```

## Inference and tests

- **Intervals**: `mean_ci`, `mean_z_ci`, `mean_diff_ci`, `variance_ci`,
  `proportion_ci` (`Wilson`, `ClopperPearson`, `Wald`).
- **Effect sizes and planning**: `cohens_d`, `hedges_g`, `glass_delta`,
  `cramers_v`, `eta_squared`, `omega_squared`, `power_z_test`,
  `sample_size_z_test`.
- **Parametric tests**: `t_test_1samp`, `t_test_ind`, `t_test_paired`,
  `z_test_1samp`, `f_test_var`, `anova_oneway`.
- **Categorical and goodness of fit**: `chi2_gof`, `chi2_contingency`,
  `jarque_bera`, `ks_1samp`, `ks_2samp`.
- **Rank and correlation**: `mann_whitney_u`, `wilcoxon_signed_rank`,
  `kruskal_wallis`, `pearson_r`, `spearman_rho`, `kendall_tau`.
- **Multiplicity**: `adjust_pvalues` with `Bonferroni`, `Holm`, or `BhFdr`.

Every test returns a `TestResult` with `test_name`, `stat`, `p_value`, optional
`df`, `ci`, and `effect`. Inputs that violate preconditions raise `Refused` with a
descriptive message.

## Resampling

`bootstrap_ci` accepts any statistic closure and a random generator, with
`Percentile`, `Basic`, or `Bca` intervals. `jackknife` returns the leave-one-out
estimate, bias, standard error, and leave-one-out values. `permutation_test`
compares two samples through a caller-supplied statistic.

```moonbit
test {
  let sample : Array[Double] = [2.1, 2.6, 2.4, 3.1, 3.5, 3.2, 4.0, 4.2]
  let rng = @moonrand.seeded(b"moonstat-readme")
  let boot = @moonstat.bootstrap_ci(
    sample,
    fn(v) raise @moonstat.Refused { @moonstat.mean(v) },
    rng,
    n_resamples=256,
  )
  assert_true(boot.lower < boot.upper)
}
```

## Models and forecasts

`ols` and `wls` return a `LinearFit` with coefficients, standard errors, t
statistics, p-values, fitted values, residuals, R-squared, AIC, and BIC.
`fit_glm` runs IRLS for any `Family` and `Link` pair:

- Families: `Gaussian`, `BinomialFamily`, `PoissonFamily`, `GammaFamily`, `TweedieFamily`
- Links: `IdentityLink`, `LogLink`, `LogitLink`, `ProbitLink`, `InverseLink`, `PowerLink`

Survival analysis provides `kaplan_meier`, `nelson_aalen`, `fit_cox_ph`, and `fit_weibull_aft`. Drift and two-sample survival tests provide `log_rank_test`, `psi`, and `js_divergence`.

```moonbit
test {
  let yt : Array[Double] = [3.0, -0.5, 2.0, 7.0]
  let yp : Array[Double] = [2.5, 0.0, 2.0, 8.0]
  assert_true((@moonstat.mse(yt[:], yp[:]) - 0.375).abs() < 1.0e-12)

  let km = @moonstat.kaplan_meier([1.0, 2.0, 3.0, 4.0][:], [true, false, true, true][:])
  assert_eq(km.median_survival(), Some(3.0))

  let js = @moonstat.js_divergence([0.2, 0.3, 0.5][:], [0.1, 0.4, 0.5][:])
  assert_true(js >= 0.0 && js <= 1.0)
}
```

`ols_df` and `glm_df` consume a `@moondata.DataFrame` column selection directly.
`LinearFit::predict` and `GlmFit::predict` score new design rows, and
`GlmFit::predict` applies the fitted link.

Time series tools provide `acf`, `pacf`, `ljung_box`, `diff`, `decompose`, `ses`,
`holt`, `fit_ar`, `fit_arima`, and `adf_test`. Fitted objects expose `forecast`.

```moonbit
test {
  let series : Array[Double] = [10.0, 12.0, 13.0, 11.0, 14.0, 16.0, 17.0, 15.0, 18.0, 20.0]
  let arima = @moonstat.fit_arima(series, p=1, d=1)
  let step = arima.forecast(2)
  assert_eq(step.length(), 2)
}
```

## Extending the library

The core traits are open: implement `ContinuousDist`, `DiscreteDist`, `Family`,
or `Link` in your own package and pass the value into the routines that accept
the trait. No registry or central table needs editing.

## Specification laws

`moonbitstack/moonstat/laws` contains executable invariants about confidence
intervals, Bonferroni-adjusted alpha, bootstrap sample counts, and degrees of
freedom. They state the contract in a form suitable for formal proof tools.

## Conformance

CI verifies all targets on `ubuntu-26.04`, `macos-26`, and `windows-2025`, and runs a parallel `conformance` job covering `moon prove src/laws` formal invariants.

## License

Apache License 2.0. See [LICENSE](LICENSE).
