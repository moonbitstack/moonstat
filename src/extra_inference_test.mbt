///|
fn near_extra(a : Double, b : Double, tol~ : Double = 1.0e-8) -> Bool {
  (a - b).abs() <= tol * (1.0 + b.abs())
}

///|
test "extra: confidence interval boundary matches one-sample t test" {
  let xs : Array[Double] = [12.1, 13.4, 12.8, 14.0, 13.2, 12.6, 13.9, 13.1]
  let ci = @infer.mean_ci(xs, level=0.95)
  let at_lower = @hyp.t_test_1samp(xs, popmean=ci.lower, level=0.95)
  let at_upper = @hyp.t_test_1samp(xs, popmean=ci.upper, level=0.95)
  assert_true(near_extra(at_lower.p_value, 0.05, tol=1.0e-9))
  assert_true(near_extra(at_upper.p_value, 0.05, tol=1.0e-9))
  let wider = @infer.mean_ci(xs, level=0.99)
  assert_true(wider.lower < ci.lower && ci.upper < wider.upper)
}

///|
test "extra: effect size identities and bounds" {
  let a : Array[Double] = [12.1, 13.4, 12.8, 14.0, 13.2, 12.6, 13.9, 13.1]
  let b : Array[Double] = [10.4, 11.2, 10.8, 11.9, 10.6, 11.5, 10.9, 11.1]
  let d = @infer.cohens_d(a, b)
  let g = @infer.hedges_g(a, b)
  let df = (a.length() + b.length() - 2).to_double()
  let factor = 1.0 - 3.0 / (4.0 * df - 1.0)
  assert_true(near_extra(g, d * factor, tol=1.0e-11))
  let glass = @infer.glass_delta(a, b)
  let direct = (@spec.mean(a) - @spec.mean(b)) / @spec.std(b, ddof=1)
  assert_true(near_extra(glass, direct, tol=1.0e-11))
  let v = @infer.cramers_v(12.0, 60, 2, 3)
  let expected = (12.0 / (60.0 * 1.0)).sqrt()
  assert_true(near_extra(v, expected, tol=1.0e-12))
  let eta = @infer.eta_squared(30.0, 120.0)
  assert_true(near_extra(eta, 0.25, tol=1.0e-12))
  let omega = @infer.omega_squared(30.0, 120.0, 2.0, 10.0)
  assert_true(near_extra(omega, (30.0 - 20.0) / 130.0, tol=1.0e-12))
  let omega_floor = @infer.omega_squared(15.0, 120.0, 2.0, 10.0)
  assert_true(omega_floor == 0.0)
}

///|
test "extra: multiplicity adjustments preserve ordering and bounds" {
  let ps : Array[Double] = [0.001, 0.012, 0.040, 0.210, 0.800]
  let bonf = @hyp.adjust_pvalues(ps, method_=Bonferroni)
  let holm = @hyp.adjust_pvalues(ps, method_=Holm)
  let bh = @hyp.adjust_pvalues(ps, method_=BhFdr)
  for i in 0..<ps.length() {
    assert_true(bonf[i] >= ps[i] - 1.0e-15 && bonf[i] <= 1.0)
    assert_true(holm[i] >= ps[i] - 1.0e-15 && holm[i] <= 1.0)
    assert_true(bh[i] >= ps[i] - 1.0e-15 && bh[i] <= 1.0)
    assert_true(bonf[i] >= holm[i] - 1.0e-15)
    assert_true(holm[i] >= bh[i] - 1.0e-15)
  }
  assert_true(near_extra(bonf[0], 0.005, tol=1.0e-12))
  assert_true(near_extra(holm[1], 0.048, tol=1.0e-12))
  assert_true(near_extra(bh[2], 0.06666666666666667, tol=1.0e-10))
}

///|
test "extra: distribution moments and density duality" {
  let gamma = @dist.Gamma::new(3.0, rate=2.0)
  assert_true(near_extra(gamma.mean().unwrap(), 1.5, tol=1.0e-12))
  assert_true(near_extra(gamma.variance().unwrap(), 0.75, tol=1.0e-12))
  assert_true(
    near_extra(gamma.pdf(1.2), @math.exp(gamma.log_pdf(1.2)), tol=1.0e-12),
  )
  assert_true(near_extra(gamma.cdf(1.2) + gamma.sf(1.2), 1.0, tol=1.0e-12))

  let logn = @dist.LogNormal::new(mu=0.5, sigma=0.4)
  assert_true(
    near_extra(
      logn.mean().unwrap(),
      @math.exp(0.5 + 0.5 * 0.4 * 0.4),
      tol=1.0e-12,
    ),
  )
  let weibull = @dist.Weibull::new(2.0, scale=3.0)
  assert_true(
    near_extra(weibull.mean().unwrap(), 3.0 * 0.886226925452758, tol=1.0e-10),
  )
  let beta = @dist.Beta::new(2.0, 5.0)
  assert_true(near_extra(beta.mean().unwrap(), 2.0 / 7.0, tol=1.0e-12))
  assert_true(near_extra(beta.cdf(0.3) + beta.sf(0.3), 1.0, tol=1.0e-12))

  let pois = @dist.Poisson::new(3.0)
  assert_true(near_extra(@math.exp(pois.log_pmf(2)), pois.pmf(2), tol=1.0e-12))
  assert_true(near_extra(pois.pmf(3) / pois.pmf(2), 3.0 / 3.0, tol=1.0e-12))
  let binom = @dist.Binomial::new(10, 0.3)
  assert_true(near_extra(binom.mean().unwrap(), 3.0, tol=1.0e-12))
  assert_true(near_extra(binom.variance().unwrap(), 2.1, tol=1.0e-12))
}

///|
test "extra: resampling reproducibility and identity jackknife" {
  let xs : Array[Double] = [2.1, 2.5, 2.9, 3.0, 3.3, 2.8, 2.7, 3.1]
  let stat = fn(a : ArrayView[Double]) -> Double raise @spec.Refused {
    @spec.mean(a)
  }
  let r1 = @resample.bootstrap_ci(
    xs,
    stat,
    @moonrand.seeded(b"extra-boot"),
    n_resamples=120,
  )
  let r2 = @resample.bootstrap_ci(
    xs,
    stat,
    @moonrand.seeded(b"extra-boot"),
    n_resamples=120,
  )
  assert_true(r1.lower == r2.lower && r1.upper == r2.upper)
  let jk = @resample.jackknife(xs, stat)
  assert_true(jk.bias.abs() < 2.0e-12)
  assert_true(jk.se > 0.0)
  assert_true(jk.leave_one_out.length() == xs.length())
  let yy : Array[Double] = [1.2, 1.4, 1.5, 1.1, 1.6, 1.3]
  let diff_fn = fn(
    a : ArrayView[Double],
    b : ArrayView[Double],
  ) -> Double raise @spec.Refused {
    @spec.mean(a) - @spec.mean(b)
  }
  let perm = @resample.permutation_test(
    xs,
    yy,
    diff_fn,
    @moonrand.seeded(b"extra-perm"),
    n_resamples=120,
  )
  assert_true(perm.p_value >= 0.0 && perm.p_value <= 1.0)
}

///|
test "extra: GLM equivalence with least squares and prediction" {
  let x : Array[Array[Double]] = [
    [1.0, 1.0],
    [1.0, 2.0],
    [1.0, 3.0],
    [1.0, 4.0],
    [1.0, 5.0],
    [1.0, 6.0],
  ]
  let y : Array[Double] = [2.4, 3.1, 4.9, 5.8, 7.6, 8.1]
  let ols_fit = @glm.ols(x, y)
  let weights = Array::make(y.length(), 1.0)
  let wls_fit = @glm.wls(x, y, weights)
  let glm_fit = @glm.fit_glm(
    x,
    y,
    @glm.Gaussian::new(),
    @glm.IdentityLink::new(),
  )
  assert_true(glm_fit.converged)
  assert_true(near_extra(wls_fit.params[1], ols_fit.params[1], tol=1.0e-11))
  assert_true(near_extra(glm_fit.params[0], ols_fit.params[0], tol=1.0e-9))
  assert_true(near_extra(glm_fit.params[1], ols_fit.params[1], tol=1.0e-9))
  let pred = ols_fit.predict(x)
  for i in 0..<x.length() {
    assert_true(near_extra(pred[i], ols_fit.fitted[i], tol=1.0e-10))
  }
  let glm_pred = glm_fit.predict(x, @glm.IdentityLink::new())
  for i in 0..<x.length() {
    assert_true(near_extra(glm_pred[i], glm_fit.fitted[i], tol=1.0e-9))
  }
  let y_bin : Array[Double] = [0.0, 0.0, 1.0, 0.0, 1.0, 1.0]
  let bin_fit = @glm.fit_glm(
    x,
    y_bin,
    @glm.BinomialFamily::new(),
    @glm.LogitLink::new(),
  )
  assert_true(bin_fit.converged)
  let probs = bin_fit.predict(x, @glm.LogitLink::new())
  for i in 0..<probs.length() {
    assert_true(probs[i] > 0.0 && probs[i] < 1.0)
  }
}

///|
test "extra: time series decomposition and forecast invariants" {
  let series : Array[Double] = [
    10.0, 12.0, 13.0, 11.0, 14.0, 16.0, 17.0, 15.0, 18.0, 20.0, 21.0, 19.0,
  ]
  let dec = @ts.decompose(series, period=4)
  assert_eq(dec.trend.length(), series.length())
  assert_eq(dec.seasonal.length(), series.length())
  assert_eq(dec.resid.length(), series.length())
  for i in 0..<series.length() {
    match (dec.trend[i], dec.resid[i]) {
      (Some(t), Some(r)) =>
        assert_true(near_extra(t + dec.seasonal[i] + r, series[i], tol=1.0e-10))
      _ => ()
    }
  }
  let d = @ts.diff(series, order=2)
  assert_eq(d.length(), series.length() - 2)
  let holt_fit = @ts.holt(series, alpha=0.4, beta=0.2)
  assert_eq(holt_fit.fitted.length(), series.length())
  let future = holt_fit.forecast(3)
  assert_eq(future.length(), 3)
  let arima = @ts.fit_arima(series, p=1, d=1)
  let steps = arima.forecast(2)
  assert_eq(steps.length(), 2)
  assert_true(steps[0].is_finite() && steps[1].is_finite())
  let adf = @ts.adf_test(series)
  assert_true(adf.stat.is_finite() && adf.p_value >= 0.0 && adf.p_value <= 1.0)
  let lb = @ts.ljung_box(series, lags=3)
  assert_true(lb.p_value >= 0.0 && lb.p_value <= 1.0)
}

///|
test "extra: invalid domains raise typed refusals" {
  let bad_level : Result[@spec.ConfInt, @spec.Refused] = Ok(
    @infer.mean_ci([1.0, 2.0, 3.0], level=1.2),
  ) catch {
    e => Err(e)
  }
  assert_true(bad_level is Err(InvalidParam(_)))
  let bad_beta : Result[@dist.Beta, @spec.Refused] = Ok(
    @dist.Beta::new(0.0, 2.0),
  ) catch {
    e => Err(e)
  }
  assert_true(bad_beta is Err(InvalidParam(_)))
  let bad_period : Result[@ts.DecomposeResult, @spec.Refused] = Ok(
    @ts.decompose([1.0, 2.0, 3.0, 4.0], period=1),
  ) catch {
    e => Err(e)
  }
  assert_true(bad_period is Err(InvalidParam(_)))
  let bad_p : Result[Array[Double], @spec.Refused] = Ok(
    @hyp.adjust_pvalues([0.2, 1.5], method_=Holm),
  ) catch {
    e => Err(e)
  }
  assert_true(bad_p is Err(InvalidParam(_)))
}
