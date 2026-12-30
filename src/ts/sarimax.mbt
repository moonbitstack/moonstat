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
