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
/// Selected model and information criterion score returned by `auto_arima`.
#derive(Eq, @debug.Debug)
pub struct AutoArimaResult {
  best_p : Int32
  best_d : Int32
  best_q : Int32
  ic_value : Double
  fit : SarimaxFit
}

///|
/// Automatic ARIMA order selection over `(p, d, q)` minimizing AICc, AIC, or BIC.
pub fn auto_arima(
  xs : ArrayView[Double],
  max_p~ : Int32 = 3,
  max_d~ : Int32 = 2,
  max_q~ : Int32 = 3,
  ic~ : String = "aicc",
) -> AutoArimaResult raise @spec.Refused {
  @spec.check_finite_array(xs, 10)
  if max_p < 0 || max_d < 0 || max_d > 2 || max_q < 0 {
    raise @spec.InvalidParam("invalid auto_arima max orders")
  }
  let mut best : AutoArimaResult? = None
  for d = 0; d <= max_d; d = d + 1 {
    for p = 0; p <= max_p; p = p + 1 {
      for q = 0; q <= max_q; q = q + 1 {
        if p == 0 && q == 0 {
          continue
        }
        try {
          let fit = fit_sarimax(xs, p~, d~, q~)
          let k = (p + q + 1).to_double()
          let n = fit.residuals.length().to_double()
          let score = match ic {
            "bic" => fit.bic
            "aic" => fit.aic
            "aicc" =>
              if n - k - 1.0 > 0.0 {
                fit.aic + 2.0 * k * (k + 1.0) / (n - k - 1.0)
              } else {
                fit.aic
              }
            _ =>
              raise @spec.InvalidParam(
                "ic must be \"aicc\", \"aic\", or \"bic\"",
              )
          }
          match best {
            None =>
              best = Some({
                best_p: p,
                best_d: d,
                best_q: q,
                ic_value: score,
                fit,
              })
            Some(cur) =>
              if score < cur.ic_value {
                best = Some({
                  best_p: p,
                  best_d: d,
                  best_q: q,
                  ic_value: score,
                  fit,
                })
              }
          }
        } catch {
          @spec.InvalidParam(msg) =>
            if ic != "aicc" && ic != "aic" && ic != "bic" {
              raise @spec.InvalidParam(msg)
            }
          _ => continue
        }
      }
    }
  }
  match best {
    Some(r) => r
    None => raise @spec.InsufficientData(need=12, got=xs.length())
  }
}
