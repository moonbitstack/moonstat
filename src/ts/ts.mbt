///|
#derive(Eq, @debug.Debug)
pub(all) enum DecomposeKind {
  Additive
  Multiplicative
}

///|
#derive(Eq, @debug.Debug)
pub struct DecomposeResult {
  trend : Array[Double?]
  seasonal : Array[Double]
  resid : Array[Double?]
}

///|
#derive(Eq, @debug.Debug)
pub struct EtsFit {
  level : Double
  trend : Double
  seasonal : Array[Double]
  fitted : Array[Double]
  sse : Double
}

///|
#derive(Eq, @debug.Debug)
pub struct ArFit {
  intercept : Double
  ar : Array[Double]
  fitted : Array[Double]
  residuals : Array[Double]
  sigma2 : Double
  history : Array[Double]
}

///|
#derive(Eq, @debug.Debug)
pub struct ArimaFit {
  d : Int32
  ar_fit : ArFit
  raw_tail : Array[Double]
}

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
/// Classical seasonal decomposition via centered moving average.
pub fn decompose(
  xs : ArrayView[Double],
  period~ : Int32,
  kind~ : DecomposeKind = Additive,
) -> DecomposeResult raise @spec.Refused {
  if period < 2 {
    raise @spec.InvalidParam("period must be >= 2")
  }
  @spec.check_finite_array(xs, 2 * period)
  let n = xs.length()
  let trend : Array[Double?] = Array::make(n, None)
  let half = period / 2
  for i in half..<(n - half) {
    let s = if period % 2 == 1 {
      let mut acc = 0.0
      for j in (i - half)..<=(i + half) {
        acc += xs[j]
      }
      acc / period.to_double()
    } else {
      let mut acc = 0.5 * xs[i - half] + 0.5 * xs[i + half]
      for j in (i - half + 1)..<(i + half) {
        acc += xs[j]
      }
      acc / period.to_double()
    }
    trend[i] = Some(s)
  }
  let sums = Array::make(period, 0.0)
  let counts = Array::make(period, 0)
  for i in 0..<n {
    match trend[i] {
      Some(t) => {
        let p_idx = i % period
        let d = match kind {
          Additive => xs[i] - t
          Multiplicative => {
            if t == 0.0 {
              raise @spec.InvalidParam("zero trend in multiplicative decompose")
            }
            xs[i] / t
          }
        }
        sums[p_idx] += d
        counts[p_idx] += 1
      }
      None => ()
    }
  }
  let avg = Array::makei(period, fn(p) {
    if counts[p] > 0 {
      sums[p] / counts[p].to_double()
    } else {
      0.0
    }
  })
  let mean_s = @spec.mean(avg)
  let norm_s = Array::makei(period, fn(p) {
    match kind {
      Additive => avg[p] - mean_s
      Multiplicative => if mean_s == 0.0 { 1.0 } else { avg[p] / mean_s }
    }
  })
  let seasonal = Array::makei(n, fn(i) { norm_s[i % period] })
  let resid = Array::makei(n, fn(i) {
    match trend[i] {
      Some(t) =>
        Some(
          match kind {
            Additive => xs[i] - t - seasonal[i]
            Multiplicative => xs[i] / (t * seasonal[i])
          },
        )
      None => None
    }
  })
  { trend, seasonal, resid, }
}

///|
pub fn ses(
  xs : ArrayView[Double],
  alpha~ : Double = 0.3,
) -> EtsFit raise @spec.Refused {
  @spec.check_finite_array(xs, 1)
  if alpha <= 0.0 || alpha >= 1.0 {
    raise @spec.InvalidParam("alpha must be in (0, 1)")
  }
  let mut level = xs[0]
  let fitted = Array::make(xs.length(), 0.0)
  let mut sse = 0.0
  for i in 0..<xs.length() {
    fitted[i] = level
    let err = xs[i] - level
    sse += err * err
    level = alpha * xs[i] + (1.0 - alpha) * level
  }
  { level, trend: 0.0, seasonal: [], fitted, sse, }
}

///|
pub fn holt(
  xs : ArrayView[Double],
  alpha~ : Double = 0.3,
  beta~ : Double = 0.1,
) -> EtsFit raise @spec.Refused {
  @spec.check_finite_array(xs, 2)
  if alpha <= 0.0 || alpha >= 1.0 || beta <= 0.0 || beta >= 1.0 {
    raise @spec.InvalidParam("alpha and beta must be in (0, 1)")
  }
  let mut level = xs[0]
  let mut trend = xs[1] - xs[0]
  let fitted = Array::make(xs.length(), 0.0)
  let mut sse = 0.0
  for i in 0..<xs.length() {
    let pred = level + trend
    fitted[i] = pred
    let err = xs[i] - pred
    sse += err * err
    let next_level = alpha * xs[i] + (1.0 - alpha) * (level + trend)
    let next_trend = beta * (next_level - level) + (1.0 - beta) * trend
    level = next_level
    trend = next_trend
  }
  { level, trend, seasonal: [], fitted, sse, }
}

///|
pub fn EtsFit::forecast(
  self : EtsFit,
  steps : Int32,
) -> Array[Double] raise @spec.Refused {
  if steps < 1 {
    raise @spec.InvalidParam("steps must be >= 1")
  }
  let m = self.seasonal.length()
  Array::makei(steps, fn(h) {
    let base = self.level + (h + 1).to_double() * self.trend
    if m == 0 {
      base
    } else {
      base + self.seasonal[h % m]
    }
  })
}

///|
pub fn fit_ar(xs : ArrayView[Double], p : Int32) -> ArFit raise @spec.Refused {
  if p < 1 {
    raise @spec.InvalidParam("AR order p must be >= 1")
  }
  @spec.check_finite_array(xs, p + 3)
  let n = xs.length()
  let rows : Array[Array[Double]] = []
  let y : Array[Double] = []
  for t in p..<n {
    let row : Array[Double] = [1.0]
    for lag in 1..<=p {
      row.push(xs[t - lag])
    }
    rows.push(row)
    y.push(xs[t])
  }
  let fit = @glm.ols(rows, y)
  let ar = Array::makei(p, fn(i) { fit.params[i + 1] })
  let mut rss = 0.0
  for r in fit.residuals {
    rss += r * r
  }
  let sigma2 = rss / fit.df_resid.to_double()
  let tail = Array::makei(p, fn(i) { xs[n - p + i] })
  {
    intercept: fit.params[0],
    ar,
    fitted: fit.fitted,
    residuals: fit.residuals,
    sigma2,
    history: tail,
  }
}

///|
pub fn ArFit::forecast(
  self : ArFit,
  steps : Int32,
) -> Array[Double] raise @spec.Refused {
  if steps < 1 {
    raise @spec.InvalidParam("steps must be >= 1")
  }
  let p = self.ar.length()
  let buf = Array::makei(self.history.length(), fn(i) { self.history[i] })
  let out = Array::make(steps, 0.0)
  for h in 0..<steps {
    let mut yhat = self.intercept
    for lag in 1..<=p {
      yhat += self.ar[lag - 1] * buf[buf.length() - lag]
    }
    buf.push(yhat)
    out[h] = yhat
  }
  out
}

///|
pub fn fit_arima(
  xs : ArrayView[Double],
  p~ : Int32,
  d~ : Int32,
) -> ArimaFit raise @spec.Refused {
  if d < 0 || d > 2 {
    raise @spec.InvalidParam("ARIMA differencing d must be 0, 1, or 2")
  }
  @spec.check_finite_array(xs, d + p + 3)
  let series = if d == 0 {
    Array::makei(xs.length(), fn(i) { xs[i] })
  } else {
    diff(xs, order=d)
  }
  let ar_fit = fit_ar(series, p)
  let tail_len = if d == 0 { 0 } else { d }
  let raw_tail = Array::makei(tail_len, fn(i) { xs[xs.length() - tail_len + i] })
  { d, ar_fit, raw_tail, }
}

///|
pub fn ArimaFit::forecast(
  self : ArimaFit,
  steps : Int32,
) -> Array[Double] raise @spec.Refused {
  let diff_fc = self.ar_fit.forecast(steps)
  if self.d == 0 {
    return diff_fc
  }
  if self.d == 1 {
    let mut cur = self.raw_tail[0]
    let out = Array::make(steps, 0.0)
    for h in 0..<steps {
      cur += diff_fc[h]
      out[h] = cur
    }
    return out
  }
  // d == 2: integrate twice using last two raw levels
  let mut prev = self.raw_tail[1]
  let mut last_diff = self.raw_tail[1] - self.raw_tail[0]
  let out = Array::make(steps, 0.0)
  for h in 0..<steps {
    last_diff += diff_fc[h]
    prev += last_diff
    out[h] = prev
  }
  out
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
/// Triple exponential smoothing (Holt-Winters) with optional damped trend `phi` in `(0, 1]`.
pub fn holt_winters(
  xs : ArrayView[Double],
  period~ : Int32,
  alpha~ : Double = 0.3,
  beta~ : Double = 0.1,
  gamma~ : Double = 0.1,
  phi~ : Double = 1.0,
  kind~ : DecomposeKind = Additive,
) -> EtsFit raise @spec.Refused {
  if period < 2 {
    raise @spec.InvalidParam("holt_winters requires period >= 2")
  }
  @spec.check_finite_array(xs, 2 * period)
  if alpha <= 0.0 ||
    alpha >= 1.0 ||
    beta <= 0.0 ||
    beta >= 1.0 ||
    gamma <= 0.0 ||
    gamma >= 1.0 ||
    phi <= 0.0 ||
    phi > 1.0 {
    raise @spec.InvalidParam(
      "alpha,beta,gamma must be in (0,1) and phi in (0,1]",
    )
  }
  let n = xs.length()
  let m = period
  let mut level = 0.0
  for i = 0; i < m; i = i + 1 {
    level += xs[i]
  }
  level /= m.to_double()
  let mut next_mean = 0.0
  for i = m; i < 2 * m; i = i + 1 {
    next_mean += xs[i]
  }
  next_mean /= m.to_double()
  let mut trend = (next_mean - level) / m.to_double()
  let seasonal = Array::makei(m, fn(i) {
    match kind {
      Additive => xs[i] - level
      Multiplicative => if level == 0.0 { 1.0 } else { xs[i] / level }
    }
  })
  let fitted = Array::make(n, 0.0)
  let mut sse = 0.0
  for t = 0; t < n; t = t + 1 {
    let si = t % m
    let pred = match kind {
      Additive => level + phi * trend + seasonal[si]
      Multiplicative => (level + phi * trend) * seasonal[si]
    }
    fitted[t] = pred
    let err = xs[t] - pred
    sse += err * err
    let old_level = level
    let old_s = seasonal[si]
    match kind {
      Additive => {
        level = alpha * (xs[t] - old_s) +
          (1.0 - alpha) * (old_level + phi * trend)
        trend = beta * (level - old_level) + (1.0 - beta) * phi * trend
        seasonal[si] = gamma * (xs[t] - level) + (1.0 - gamma) * old_s
      }
      Multiplicative => {
        let deseason = if old_s == 0.0 { xs[t] } else { xs[t] / old_s }
        level = alpha * deseason + (1.0 - alpha) * (old_level + phi * trend)
        trend = beta * (level - old_level) + (1.0 - beta) * phi * trend
        seasonal[si] = if level == 0.0 {
          old_s
        } else {
          gamma * (xs[t] / level) + (1.0 - gamma) * old_s
        }
      }
    }
  }
  let rotated = Array::makei(m, fn(h) { seasonal[(n + h) % m] })
  { level, trend, seasonal: rotated, fitted, sse, }
}

///|
/// Generate `steps`-ahead seasonal forecasts from a fitted Holt-Winters `EtsFit`.
pub fn EtsFit::forecast_seasonal(
  self : EtsFit,
  steps : Int32,
  period~ : Int32,
  phi~ : Double = 1.0,
  kind~ : DecomposeKind = Additive,
) -> Array[Double] raise @spec.Refused {
  if steps < 1 || period < 2 || phi <= 0.0 || phi > 1.0 {
    raise @spec.InvalidParam("steps>=1, period>=2, phi in (0,1] required")
  }
  if self.seasonal.length() < period {
    raise @spec.ShapeMismatch("EtsFit seasonal length smaller than period")
  }
  let mut damp_sum = 0.0
  let mut phi_pow = phi
  Array::makei(steps, fn(h) {
    damp_sum += phi_pow
    phi_pow *= phi
    let base = self.level + damp_sum * self.trend
    let s = self.seasonal[h % period]
    match kind {
      Additive => base + s
      Multiplicative => base * s
    }
  })
}

///|
/// Fitted seasonal ARIMA with optional exogenous regressors (`SARIMAX(p,d,q)(P,D,Q,s)`).
#derive(Eq, @debug.Debug)
pub struct SarimaxFit {
  p : Int32
  d : Int32
  q : Int32
  sp : Int32
  sd : Int32
  sq : Int32
  s : Int32
  intercept : Double
  ar : Array[Double]
  ma : Array[Double]
  sar : Array[Double]
  sma : Array[Double]
  exog_coef : Array[Double]
  residuals : Array[Double]
  sigma2 : Double
  history_diff : Array[Double]
  raw_history : Array[Double]
  aic : Double
  bic : Double
}

///|
fn seasonal_diff(xs : ArrayView[Double], s : Int32) -> Array[Double] {
  Array::makei(xs.length() - s, fn(i) { xs[i + s] - xs[i] })
}

///|
/// Fit a `SARIMAX(p,d,q)(sp,sd,sq,s)` model via two-stage Hannan-Rissanen conditional least squares.
pub fn fit_sarimax(
  xs : ArrayView[Double],
  p~ : Int32,
  d~ : Int32,
  q~ : Int32,
  sp~ : Int32 = 0,
  sd~ : Int32 = 0,
  sq~ : Int32 = 0,
  s~ : Int32 = 1,
  exog? : Array[Array[Double]],
) -> SarimaxFit raise @spec.Refused {
  if p < 0 || d < 0 || q < 0 || sp < 0 || sd < 0 || sq < 0 || s < 1 {
    raise @spec.InvalidParam("SARIMAX orders must be non-negative and s >= 1")
  }
  if d > 2 || sd > 1 {
    raise @spec.InvalidParam("SARIMAX supports d in 0..=2 and sd in 0..=1")
  }
  @spec.check_finite_array(xs, d + sd * s + 6)
  let raw_len = xs.length()
  let n_exog = match exog {
    None => 0
    Some(mat) => {
      if mat.length() != raw_len {
        raise @spec.ShapeMismatch("exog row count must match series length")
      }
      if mat.is_empty() {
        0
      } else {
        mat[0].length()
      }
    }
  }
  let mut series = Array::makei(raw_len, fn(i) { xs[i] })
  let mut offset = 0
  for _ in 0..<d {
    series = diff(series[:], order=1)
    offset += 1
  }
  for _ in 0..<sd {
    if series.length() <= s + 2 {
      raise @spec.InsufficientData(need=s + 3, got=series.length())
    }
    series = seasonal_diff(series[:], s)
    offset += s
  }
  let m = series.length()
  let max_ar_lag = {
    let a = p
    let b = sp * s
    if a > b {
      a
    } else {
      b
    }
  }
  let max_ma_lag = {
    let a = q
    let b = sq * s
    if a > b {
      a
    } else {
      b
    }
  }
  let init_start = {
    let a = max_ar_lag
    let b = max_ma_lag
    let mx = if a > b { a } else { b }
    if mx == 0 {
      1
    } else {
      mx
    }
  }
  if m <= init_start + p + q + sp + sq + n_exog + 2 {
    raise @spec.InsufficientData(
      need=init_start + p + q + sp + sq + n_exog + 3,
      got=m,
    )
  }
  // Stage 1: obtain residual proxies via AR(max(init_start, 2)) regression.
  let stage1_p = if max_ma_lag > 0 {
    let cand = if max_ar_lag >= 2 { max_ar_lag } else { 2 }
    if cand + 3 < m {
      cand
    } else {
      1
    }
  } else {
    0
  }
  let eps_hat = Array::make(m, 0.0)
  if stage1_p > 0 {
    let r1 : Array[Array[Double]] = []
    let y1 : Array[Double] = []
    for t = stage1_p; t < m; t = t + 1 {
      let row : Array[Double] = [1.0]
      for lag = 1; lag <= stage1_p; lag = lag + 1 {
        row.push(series[t - lag])
      }
      r1.push(row)
      y1.push(series[t])
    }
    let f1 = @glm.ols(r1, y1)
    for t = stage1_p; t < m; t = t + 1 {
      eps_hat[t] = f1.residuals[t - stage1_p]
    }
  }
  // Stage 2: joint OLS over intercept, AR, seasonal AR, MA, seasonal MA, and exogenous regressors.
  let rows : Array[Array[Double]] = []
  let target : Array[Double] = []
  for t = init_start; t < m; t = t + 1 {
    let row : Array[Double] = [1.0]
    for i = 1; i <= p; i = i + 1 {
      row.push(series[t - i])
    }
    for i = 1; i <= sp; i = i + 1 {
      row.push(series[t - i * s])
    }
    for i = 1; i <= q; i = i + 1 {
      row.push(eps_hat[t - i])
    }
    for i = 1; i <= sq; i = i + 1 {
      row.push(eps_hat[t - i * s])
    }
    match exog {
      Some(mat) =>
        for j = 0; j < n_exog; j = j + 1 {
          row.push(mat[t + offset][j])
        }
      None => ()
    }
    rows.push(row)
    target.push(series[t])
  }
  let fit = @glm.ols(rows, target)
  let mut idx = 0
  let intercept = fit.params[idx]
  idx += 1
  let ar = Array::makei(p, fn(i) { fit.params[idx + i] })
  idx += p
  let sar = Array::makei(sp, fn(i) { fit.params[idx + i] })
  idx += sp
  let ma = Array::makei(q, fn(i) { fit.params[idx + i] })
  idx += q
  let sma = Array::makei(sq, fn(i) { fit.params[idx + i] })
  idx += sq
  let exog_coef = Array::makei(n_exog, fn(i) { fit.params[idx + i] })
  let mut rss = 0.0
  for r in fit.residuals {
    rss += r * r
  }
  let sigma2 = rss / fit.df_resid.to_double()
  let residuals = Array::make(m, 0.0)
  for t = init_start; t < m; t = t + 1 {
    residuals[t] = fit.residuals[t - init_start]
  }
  {
    p,
    d,
    q,
    sp,
    sd,
    sq,
    s,
    intercept,
    ar,
    ma,
    sar,
    sma,
    exog_coef,
    residuals,
    sigma2,
    history_diff: series,
    raw_history: Array::makei(raw_len, fn(i) { xs[i] }),
    aic: fit.aic,
    bic: fit.bic,
  }
}

///|
/// Forecast `steps` periods ahead, returning `(point_forecast, lower, upper)` at confidence `level`.
pub fn SarimaxFit::forecast(
  self : SarimaxFit,
  steps : Int32,
  exog_future? : Array[Array[Double]],
  level~ : Double = 0.95,
) -> (Array[Double], Array[Double], Array[Double]) raise @spec.Refused {
  if steps < 1 {
    raise @spec.InvalidParam("steps must be >= 1")
  }
  @spec.check_level(level)
  match exog_future {
    Some(mat) =>
      if mat.length() != steps {
        raise @spec.ShapeMismatch("exog_future row count must match steps")
      }
    None =>
      if !self.exog_coef.is_empty() {
        raise @spec.ShapeMismatch("exog_future required for exogenous SARIMAX")
      }
  }
  let buf = self.history_diff.copy()
  let ebuf = self.residuals.copy()
  let diff_fc = Array::make(steps, 0.0)
  for h = 0; h < steps; h = h + 1 {
    let mut y = self.intercept
    for i = 0; i < self.p; i = i + 1 {
      let idx = buf.length() - 1 - i
      if idx >= 0 {
        y += self.ar[i] * buf[idx]
      }
    }
    for i = 0; i < self.sp; i = i + 1 {
      let idx = buf.length() - (i + 1) * self.s
      if idx >= 0 {
        y += self.sar[i] * buf[idx]
      }
    }
    for i = 0; i < self.q; i = i + 1 {
      let idx = ebuf.length() - 1 - i
      if idx >= 0 {
        y += self.ma[i] * ebuf[idx]
      }
    }
    for i = 0; i < self.sq; i = i + 1 {
      let idx = ebuf.length() - (i + 1) * self.s
      if idx >= 0 {
        y += self.sma[i] * ebuf[idx]
      }
    }
    match exog_future {
      Some(mat) =>
        for j = 0; j < self.exog_coef.length(); j = j + 1 {
          y += self.exog_coef[j] * mat[h][j]
        }
      None => ()
    }
    buf.push(y)
    ebuf.push(0.0)
    diff_fc[h] = y
  }
  // Invert seasonal then regular differencing.
  let mut cur = diff_fc
  if self.sd == 1 {
    let full = self.raw_history.copy()
    let mut reg_buf = full
    for _ in 0..<self.d {
      reg_buf = diff(reg_buf[:], order=1)
    }
    let out = Array::make(steps, 0.0)
    for h = 0; h < steps; h = h + 1 {
      let val = cur[h] + reg_buf[reg_buf.length() - self.s]
      reg_buf.push(val)
      out[h] = val
    }
    cur = out
  }
  if self.d == 1 {
    let mut last = self.raw_history[self.raw_history.length() - 1]
    let out = Array::make(steps, 0.0)
    for h = 0; h < steps; h = h + 1 {
      last += cur[h]
      out[h] = last
    }
    cur = out
  } else if self.d == 2 {
    let rl = self.raw_history.length()
    let mut prev = self.raw_history[rl - 1]
    let mut last_diff = self.raw_history[rl - 1] - self.raw_history[rl - 2]
    let out = Array::make(steps, 0.0)
    for h = 0; h < steps; h = h + 1 {
      last_diff += cur[h]
      prev += last_diff
      out[h] = prev
    }
    cur = out
  }
  let z = @dist.Normal::new().ppf(1.0 - 0.5 * (1.0 - level))
  let sigma = self.sigma2.sqrt()
  let lower = Array::make(steps, 0.0)
  let upper = Array::make(steps, 0.0)
  for h = 0; h < steps; h = h + 1 {
    let margin = z * sigma * (h + 1).to_double().sqrt()
    lower[h] = cur[h] - margin
    upper[h] = cur[h] + margin
  }
  (cur, lower, upper)
}
