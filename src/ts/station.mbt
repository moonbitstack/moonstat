///|
pub fn diff(
  xs : ArrayView[Double],
  order~ : Int32 = 1,
) -> Array[Double] raise @spec.Refused {
  @spec.check_finite_array(xs, order + 1)
  if order < 1 {
    raise @spec.InvalidParam("diff order must be >= 1")
  }
  let mut cur = Array::makei(xs.length(), fn(i) { xs[i] })
  for _ in 0..<order {
    let next = Array::makei(cur.length() - 1, fn(i) { cur[i + 1] - cur[i] })
    cur = next
  }
  cur
}

///|
pub fn acf(
  xs : ArrayView[Double],
  nlags~ : Int32 = 10,
) -> Array[Double] raise @spec.Refused {
  @spec.check_finite_array(xs, 2)
  if nlags < 0 {
    raise @spec.InvalidParam("nlags must be >= 0")
  }
  let n = xs.length()
  let max_lag = if nlags >= n { n - 1 } else { nlags }
  let m = @spec.mean(xs)
  let mut denom = 0.0
  for x in xs {
    let d = x - m
    denom += d * d
  }
  if denom <= 0.0 {
    raise @spec.InvalidParam("zero variance in acf")
  }
  let out = Array::make(max_lag + 1, 0.0)
  out[0] = 1.0
  for k in 1..<=max_lag {
    let mut num = 0.0
    for i in 0..<(n - k) {
      num += (xs[i] - m) * (xs[i + k] - m)
    }
    out[k] = num / denom
  }
  out
}

///|
/// Partial autocorrelation via Durbin-Levinson recursion on sample ACF.
pub fn pacf(
  xs : ArrayView[Double],
  nlags~ : Int32 = 10,
) -> Array[Double] raise @spec.Refused {
  let r = acf(xs, nlags~)
  let k_max = r.length() - 1
  let out = Array::make(k_max + 1, 0.0)
  out[0] = 1.0
  if k_max == 0 {
    return out
  }
  let phi = Array::make(k_max + 1, 0.0)
  let mut prev = Array::make(k_max + 1, 0.0)
  phi[1] = r[1]
  out[1] = r[1]
  let mut v = 1.0 - r[1] * r[1]
  for k in 2..<=k_max {
    prev = Array::makei(k_max + 1, fn(i) { phi[i] })
    let mut num = r[k]
    for j in 1..<k {
      num -= prev[j] * r[k - j]
    }
    let pk = if v.abs() > 1.0e-15 { num / v } else { 0.0 }
    phi[k] = pk
    for j in 1..<k {
      phi[j] = prev[j] - pk * prev[k - j]
    }
    v *= 1.0 - pk * pk
    out[k] = pk
  }
  out
}

///|
pub fn ljung_box(
  xs : ArrayView[Double],
  lags~ : Int32 = 10,
) -> @spec.TestResult raise @spec.Refused {
  if lags < 1 {
    raise @spec.InvalidParam("lags must be >= 1")
  }
  let n = xs.length()
  if lags >= n {
    raise @spec.InsufficientData(need=lags + 1, got=n)
  }
  let r = acf(xs, nlags=lags)
  let nf = n.to_double()
  let mut q = 0.0
  for k in 1..<=lags {
    q += r[k] * r[k] / (nf - k.to_double())
  }
  q *= nf * (nf + 2.0)
  let df = lags.to_double()
  let p_value = @dist.ChiSquared::new(df).sf(q)
  {
    test_name: "ljung_box",
    stat: q,
    p_value,
    df: Some(df),
    ci: None,
    effect: None,
  }
}

///|
/// Simplified Augmented Dickey-Fuller unit root t-statistic (`delta_y_t = a + gamma * y_{t-1} + ...`).
pub fn adf_test(
  xs : ArrayView[Double],
  max_lag~ : Int32 = 1,
) -> @spec.TestResult raise @spec.Refused {
  if max_lag < 0 {
    raise @spec.InvalidParam("max_lag must be >= 0")
  }
  @spec.check_finite_array(xs, max_lag + 6)
  let dy = diff(xs, order=1)
  let rows : Array[Array[Double]] = []
  let target : Array[Double] = []
  for t in max_lag..<dy.length() {
    let row : Array[Double] = [1.0, xs[t]]
    for lag in 1..<=max_lag {
      row.push(dy[t - lag])
    }
    rows.push(row)
    target.push(dy[t])
  }
  let fit = @glm.ols(rows, target)
  let stat = fit.t_stats[1]
  let p_value = @dist.Normal::new().cdf(stat)
  {
    test_name: "adf_test",
    stat,
    p_value,
    df: Some(fit.df_resid.to_double()),
    ci: None,
    effect: None,
  }
}

///|
/// KPSS stationarity test (null hypothesis: level-stationary `"c"` or trend-stationary `"ct"`).
/// Uses the Newey-West Bartlett long-run variance estimator and interpolated Kwiatkowski et al. (1992) p-values.
pub fn kpss_test(
  xs : ArrayView[Double],
  regression~ : String = "c",
  nlags? : Int32,
) -> @spec.TestResult raise @spec.Refused {
  @spec.check_finite_array(xs, 6)
  let n = xs.length()
  let nf = n.to_double()
  let resid : Array[Double] = match regression {
    "c" => {
      let m = @spec.mean(xs)
      Array::makei(n, fn(i) { xs[i] - m })
    }
    "ct" => {
      let rows = Array::makei(n, fn(i) { [1.0, i.to_double()] })
      let y = Array::makei(n, fn(i) { xs[i] })
      @glm.ols(rows, y).residuals
    }
    _ => raise @spec.InvalidParam("regression must be \"c\" or \"ct\"")
  }
  let lags = match nlags {
    Some(l) => if l < 0 { 0 } else if l >= n { n - 1 } else { l }
    None => {
      let auto = (4.0 * @math.pow(nf / 100.0, 0.25)).floor().to_int()
      if auto >= n {
        n - 1
      } else {
        auto
      }
    }
  }
  let mut s_acc = 0.0
  let mut eta_num = 0.0
  let mut gamma0 = 0.0
  for i = 0; i < n; i = i + 1 {
    s_acc += resid[i]
    eta_num += s_acc * s_acc
    gamma0 += resid[i] * resid[i]
  }
  gamma0 /= nf
  let mut s2 = gamma0
  for l = 1; l <= lags; l = l + 1 {
    let w = 1.0 - l.to_double() / (lags + 1).to_double()
    let mut g = 0.0
    for t = l; t < n; t = t + 1 {
      g += resid[t] * resid[t - l]
    }
    s2 += 2.0 * w * (g / nf)
  }
  let stat = if s2 <= 0.0 { 0.0 } else { eta_num / (nf * nf * s2) }
  // Linear interpolation over Kwiatkowski et al. (1992) Table 1 critical values.
  let (c_10, c_05, c_025, c_01) = if regression == "c" {
    (0.347, 0.463, 0.574, 0.739)
  } else {
    (0.119, 0.146, 0.176, 0.216)
  }
  let p_value = if stat >= c_01 {
    0.01
  } else if stat >= c_025 {
    0.01 + 0.015 * (c_01 - stat) / (c_01 - c_025)
  } else if stat >= c_05 {
    0.025 + 0.025 * (c_025 - stat) / (c_025 - c_05)
  } else if stat >= c_10 {
    0.05 + 0.05 * (c_05 - stat) / (c_05 - c_10)
  } else {
    0.1
  }
  { test_name: "kpss_test", stat, p_value, df: None, ci: None, effect: None, }
}

///|
/// Engle-Granger two-step cointegration test between two integrated series `y` and `x`.
/// Regresses `y ~ 1 + x` and runs an ADF unit-root test on the residuals.
pub fn coint_test(
  y : ArrayView[Double],
  x : ArrayView[Double],
  max_lag~ : Int32 = 1,
) -> @spec.TestResult raise @spec.Refused {
  let n = y.length()
  @spec.check_finite_array(y, max_lag + 8)
  @spec.check_finite_array(x, max_lag + 8)
  if x.length() != n {
    raise @spec.ShapeMismatch("y and x must have equal length")
  }
  let rows = Array::makei(n, fn(i) { [1.0, x[i]] })
  let y_arr = Array::makei(n, fn(i) { y[i] })
  let reg = @glm.ols(rows, y_arr)
  let adf = adf_test(reg.residuals[:], max_lag~)
  {
    test_name: "coint_test",
    stat: adf.stat,
    p_value: adf.p_value,
    df: adf.df,
    ci: None,
    effect: Some(reg.params[1]),
  }
}

///|
/// Granger causality F-test evaluating whether lagged values of `x` improve forecasts of `y`
/// beyond lagged values of `y` alone.
pub fn granger_causality(
  y : ArrayView[Double],
  x : ArrayView[Double],
  max_lag~ : Int32 = 2,
) -> @spec.TestResult raise @spec.Refused {
  if max_lag < 1 {
    raise @spec.InvalidParam("granger_causality requires max_lag >= 1")
  }
  let n = y.length()
  @spec.check_finite_array(y, 2 * max_lag + 4)
  @spec.check_finite_array(x, 2 * max_lag + 4)
  if x.length() != n {
    raise @spec.ShapeMismatch("y and x must have equal length")
  }
  let rows_r : Array[Array[Double]] = []
  let rows_u : Array[Array[Double]] = []
  let target : Array[Double] = []
  for t = max_lag; t < n; t = t + 1 {
    let rr : Array[Double] = [1.0]
    let ru : Array[Double] = [1.0]
    for l = 1; l <= max_lag; l = l + 1 {
      rr.push(y[t - l])
      ru.push(y[t - l])
    }
    for l = 1; l <= max_lag; l = l + 1 {
      ru.push(x[t - l])
    }
    rows_r.push(rr)
    rows_u.push(ru)
    target.push(y[t])
  }
  let fit_r = @glm.ols(rows_r, target)
  let fit_u = @glm.ols(rows_u, target)
  let mut rss_r = 0.0
  let mut rss_u = 0.0
  for r in fit_r.residuals {
    rss_r += r * r
  }
  for r in fit_u.residuals {
    rss_u += r * r
  }
  let df1 = max_lag.to_double()
  let df2 = fit_u.df_resid.to_double()
  let f_stat = if rss_u <= 0.0 {
    0.0
  } else {
    (rss_r - rss_u) / df1 / (rss_u / df2)
  }
  let stat = if f_stat < 0.0 { 0.0 } else { f_stat }
  let p_value = @dist.FDist::new(df1, df2).sf(stat)
  {
    test_name: "granger_causality",
    stat,
    p_value,
    df: Some(df1),
    ci: None,
    effect: None,
  }
}
