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
