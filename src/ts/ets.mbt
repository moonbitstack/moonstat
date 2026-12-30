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
