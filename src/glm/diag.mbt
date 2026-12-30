///|
/// Likelihood-ratio test comparing nested models with deviances `dev_null >= dev_alt` and `df_diff` extra parameters.
pub fn lr_test(
  dev_null : Double,
  dev_alt : Double,
  df_diff : Int32,
) -> @spec.TestResult raise @spec.Refused {
  if df_diff < 1 {
    raise @spec.InvalidParam("lr_test requires df_diff >= 1")
  }
  let stat = (dev_null - dev_alt).max(0.0)
  let df = df_diff.to_double()
  let p_value = @dist.ChiSquared::new(df).sf(stat)
  {
    test_name: "likelihood_ratio",
    stat,
    p_value,
    df: Some(df),
    ci: None,
    effect: None,
  }
}

///|
/// Variance Inflation Factor (VIF) for each predictor column of design matrix `x` (`n x p`).
pub fn vif(x : Array[Array[Double]]) -> Array[Double] raise @spec.Refused {
  let n = x.length()
  if n < 3 {
    raise @spec.InsufficientData(need=3, got=n)
  }
  let p = x[0].length()
  if p < 2 {
    raise @spec.InvalidParam("vif requires at least 2 predictor columns")
  }
  let out = Array::make(p, 1.0)
  for j = 0; j < p; j = j + 1 {
    let yj = Array::makei(n, fn(i) { x[i][j] })
    let x_other = Array::makei(n, fn(i) {
      let row : Array[Double] = [1.0]
      for k = 0; k < p; k = k + 1 {
        if k != j {
          row.push(x[i][k])
        }
      }
      row
    })
    let fit = ols(x_other, yj[:])
    let r2 = fit.r2.clamp(min=0.0, max=1.0 - 1.0e-12)
    out[j] = 1.0 / (1.0 - r2)
  }
  out
}

///|
fn neg_binom_log_lik(
  y : ArrayView[Double],
  mu : ArrayView[Double],
  alpha : Double,
) -> Double {
  let r = 1.0 / alpha
  let mut ll = 0.0
  for i = 0; i < y.length(); i = i + 1 {
    let yi = y[i]
    let mui = mu[i].max(1.0e-12)
    ll += @special.lgamma(yi + r) -
      @special.lgamma(r) -
      @special.lgamma(yi + 1.0) +
      r * @math.ln(r / (r + mui)) +
      yi * @math.ln(mui / (r + mui))
  }
  ll
}

///|
/// Alternating MLE for Negative Binomial GLM (`log` link) jointly estimating `beta` and dispersion `alpha`.
/// Returns `(fit, alpha)`.
pub fn fit_neg_binomial(
  x : Array[Array[Double]],
  y : ArrayView[Double],
  max_iter~ : Int32 = 20,
  tol~ : Double = 1.0e-6,
) -> (GlmFit, Double) raise @spec.Refused {
  let (_, n, _) = mat_from_rows(x)
  @spec.check_finite_array(y, 2)
  if y.length() != n {
    raise @spec.ShapeMismatch("x and y row counts must match")
  }
  for yi in y {
    if yi < 0.0 {
      raise @spec.InvalidParam("fit_neg_binomial requires y >= 0")
    }
  }
  let mut alpha = 1.0
  let mut fit = fit_glm(x, y, NegBinomialFamily::new(alpha~), LogLink::new())
  let phi = 0.5 * (5.0.sqrt() - 1.0)
  for _ in 0..<max_iter {
    let mu = fit.fitted
    // Golden-section search on log(alpha) in [-9, 4] maximizing exact NB log-likelihood.
    let mut lo = -9.0
    let mut hi = 4.0
    let mut c = hi - phi * (hi - lo)
    let mut d = lo + phi * (hi - lo)
    let mut fc = neg_binom_log_lik(y, mu[:], @math.exp(c))
    let mut fd = neg_binom_log_lik(y, mu[:], @math.exp(d))
    for _gs = 0; _gs < 40; _gs = _gs + 1 {
      if fc < fd {
        lo = c
        c = d
        fc = fd
        d = lo + phi * (hi - lo)
        fd = neg_binom_log_lik(y, mu[:], @math.exp(d))
      } else {
        hi = d
        d = c
        fd = fc
        c = hi - phi * (hi - lo)
        fc = neg_binom_log_lik(y, mu[:], @math.exp(c))
      }
    }
    let next_alpha = @math.exp(0.5 * (lo + hi)).clamp(min=1.0e-4, max=50.0)
    fit = fit_glm(
      x,
      y,
      NegBinomialFamily::new(alpha=next_alpha),
      LogLink::new(),
    )
    if (next_alpha - alpha).abs() < tol * (1.0 + alpha) {
      alpha = next_alpha
      break
    }
    alpha = next_alpha
  }
  (fit, alpha)
}
