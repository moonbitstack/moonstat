///|
fn main {
  // 1. First readout
  let normal = @moonstat.Normal::new(mu=2.0, sigma=1.5)
  let upper = normal.sf(3.5)
  let q975 = normal.ppf(0.975)
  println("P(X > 3.5) = " + upper.to_string())
  println("97.5% quantile = " + q975.to_string())

  // 2. Distributions and descriptive statistics
  let heights : Array[Double] = [
    171.2, 168.4, 175.6, 170.1, 169.8, 173.3, 172.5, 167.9, 174.2, 171.0,
  ]
  println(
    "mean = " +
    @moonstat.mean(heights).to_string() +
    ", sd = " +
    @moonstat.std(heights, ddof=1).to_string() +
    ", median = " +
    @moonstat.median(heights).to_string(),
  )
  println(
    "IQR = " +
    @moonstat.iqr(heights).to_string() +
    ", skewness = " +
    @moonstat.skewness(heights).to_string(),
  )
  let student = @moonstat.StudentT::new(8.0)
  println("t(8) 0.975 quantile = " + student.ppf(0.975).to_string())
  let pois = @moonstat.Poisson::new(3.0)
  println("Poisson(3) P(X = 2) = " + pois.pmf(2).to_string())

  // 3. Confidence intervals and effect sizes
  let a : Array[Double] = [12.1, 13.4, 12.8, 14.0, 13.2, 12.6, 13.9, 13.1]
  let b : Array[Double] = [10.4, 11.2, 10.8, 11.9, 10.6, 11.5, 10.9, 11.1]
  let ci = @moonstat.mean_ci(a, level=0.95)
  let diff = @moonstat.mean_diff_ci(a, b, level=0.95)
  println(
    "mean A = " +
    ci.estimate.to_string() +
    " in [" +
    ci.lower.to_string() +
    ", " +
    ci.upper.to_string() +
    "]",
  )
  println(
    "mean A - B = " +
    diff.estimate.to_string() +
    " in [" +
    diff.lower.to_string() +
    ", " +
    diff.upper.to_string() +
    "]",
  )
  println("Cohen's d = " + @moonstat.cohens_d(a, b).to_string())

  // 4. Hypothesis tests and multiplicity
  let welch = @moonstat.t_test_ind(a, b)
  println(
    welch.test_name +
    ": t = " +
    welch.stat.to_string() +
    ", p = " +
    welch.p_value.to_string(),
  )
  let mw = @moonstat.mann_whitney_u(a, b)
  println(
    mw.test_name +
    ": U = " +
    mw.stat.to_string() +
    ", p = " +
    mw.p_value.to_string(),
  )
  let r = @moonstat.pearson_r(a, b)
  println(
    r.test_name +
    ": r = " +
    r.stat.to_string() +
    ", p = " +
    r.p_value.to_string(),
  )
  let pvals : Array[Double] = [0.001, 0.012, 0.040, 0.210]
  let holm = @moonstat.adjust_pvalues(pvals, method_=Holm)
  println("Holm adjusted p[2] = " + holm[2].to_string())
  let groups : Array[Array[Double]] = [a, b, [12.0, 11.4, 11.8, 12.6]]
  let anova = @moonstat.anova_oneway(groups)
  println(
    anova.test_name +
    ": F = " +
    anova.stat.to_string() +
    ", p = " +
    anova.p_value.to_string(),
  )

  // 5. Resampling
  let rng = @moonrand.seeded(b"guide-bootstrap")
  let boot = @moonstat.bootstrap_ci(
    a,
    fn(v) raise @moonstat.Refused { @moonstat.mean(v) },
    rng,
    n_resamples=2000,
  )
  println(
    "bootstrap mean in [" +
    boot.lower.to_string() +
    ", " +
    boot.upper.to_string() +
    "]",
  )
  let perm = @moonstat.permutation_test(
    a,
    b,
    fn(x, y) raise @moonstat.Refused { @moonstat.mean(x) - @moonstat.mean(y) },
    rng,
    n_resamples=2000,
  )
  println(perm.test_name + ": p = " + perm.p_value.to_string())

  // 6. Linear and generalized linear models
  let dose : Array[Double] = [1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0]
  let response : Array[Double] = [2.4, 3.1, 4.9, 5.8, 7.6, 8.1, 9.9, 11.2]
  let design : Array[Array[Double]] = dose.map(fn(d) { [1.0, d] })
  let fit = @moonstat.ols(design, response, cov_type=HC3)
  println(
    "OLS intercept = " +
    fit.params[0].to_string() +
    ", slope = " +
    fit.params[1].to_string(),
  )
  println(
    "HC3 slope se = " +
    fit.se[1].to_string() +
    ", p = " +
    fit.p_values[1].to_string() +
    ", R2 = " +
    fit.r2.to_string(),
  )
  let counts : Array[Double] = [3.0, 5.0, 4.0, 8.0, 9.0, 12.0, 14.0, 17.0]
  let poisson_glm = @moonstat.fit_glm(
    design,
    counts,
    @moonstat.PoissonFamily::new(),
    @moonstat.LogLink::new(),
  )
  println(
    "Poisson GLM converged = " +
    poisson_glm.converged.to_string() +
    ", iters = " +
    poisson_glm.iters.to_string() +
    ", log-slope = " +
    poisson_glm.params[1].to_string() +
    ", p = " +
    poisson_glm.p_values[1].to_string(),
  )

  // 7. Time series
  let series : Array[Double] = [
    10.0, 12.0, 13.0, 11.0, 14.0, 16.0, 17.0, 15.0, 18.0, 20.0, 21.0, 19.0,
  ]
  let acf_vals = @moonstat.acf(series, nlags=3)
  println("ACF lag 1 = " + acf_vals[1].to_string())
  let lb = @moonstat.ljung_box(series, lags=3)
  println(
    lb.test_name +
    ": stat = " +
    lb.stat.to_string() +
    ", p = " +
    lb.p_value.to_string(),
  )
  let arima = @moonstat.fit_arima(series, p=1, d=1)
  let forecast = arima.forecast(3)
  println(
    "ARIMA(1,1) forecast: " +
    forecast[0].to_string() +
    ", " +
    forecast[1].to_string() +
    ", " +
    forecast[2].to_string(),
  )
}
