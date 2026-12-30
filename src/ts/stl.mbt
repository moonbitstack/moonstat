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
/// Result of Cleveland LOESS Seasonal-Trend decomposition (`stl_decompose`).
#derive(Eq, @debug.Debug)
pub(all) struct StlResult {
  trend : Array[Double]
  seasonal : Array[Double]
  resid : Array[Double]
  weights : Array[Double]
}

///|
/// Result of Multi-Seasonal-Trend decomposition (`mstl`).
#derive(Eq, @debug.Debug)
pub(all) struct MstlResult {
  trend : Array[Double]
  seasonals : Array[Array[Double]]
  resid : Array[Double]
}

///|
fn tricube(u : Double) -> Double {
  if u >= 1.0 {
    0.0
  } else {
    let t = 1.0 - u * u * u
    t * t * t
  }
}

///|
fn loess_smooth(
  ys : ArrayView[Double],
  robust_w : ArrayView[Double],
  span : Int32,
) -> Array[Double] {
  let n = ys.length()
  let q = @cmp.minimum(n, @cmp.maximum(2, span))
  Array::makei(n, fn(i) {
    let half = q / 2
    let mut lo = i - half
    let mut hi = lo + q - 1
    if lo < 0 {
      lo = 0
      hi = @cmp.minimum(n - 1, q - 1)
    }
    if hi >= n {
      hi = n - 1
      lo = @cmp.maximum(0, n - q)
    }
    let d_max = @cmp.maximum((i - lo).abs(), (hi - i).abs())
      .to_double()
      .max(1.0)
    let mut sw = 0.0
    let mut swx = 0.0
    let mut swy = 0.0
    let mut swxx = 0.0
    let mut swxy = 0.0
    for j = lo; j <= hi; j = j + 1 {
      let x = (j - i).to_double()
      let w = tricube((x.abs() / d_max).clamp(min=0.0, max=1.0)) * robust_w[j]
      sw += w
      swx += w * x
      swy += w * ys[j]
      swxx += w * x * x
      swxy += w * x * ys[j]
    }
    let denom = sw * swxx - swx * swx
    if denom.abs() <= 1.0e-15 {
      if sw <= 1.0e-15 {
        ys[i]
      } else {
        swy / sw
      }
    } else {
      (swxx * swy - swx * swxy) / denom
    }
  })
}

///|
/// Cleveland LOESS iterative Seasonal-Trend Decomposition (`STL`) with optional robust outer weights.
pub fn stl_decompose(
  ys : ArrayView[Double],
  period : Int32,
  robust~ : Bool = true,
  seasonal_window~ : Int32 = 7,
  trend_window~ : Int32 = 0,
  inner_iters~ : Int32 = 2,
  outer_iters~ : Int32 = 5,
) -> StlResult raise @spec.Refused {
  @spec.check_finite_array(ys, period * 2)
  if period < 2 {
    raise @spec.InvalidParam("STL period must be >= 2")
  }
  let n = ys.length()
  let tw = if trend_window >= 3 {
    trend_window
  } else {
    let raw = (1.5 *
      period.to_double() /
      (1.0 - 1.5 / seasonal_window.to_double()))
      .ceil()
      .to_int()
    if raw % 2 == 0 {
      raw + 1
    } else {
      raw
    }
  }
  let trend = Array::make(n, 0.0)
  let seasonal = Array::make(n, 0.0)
  let weights = Array::make(n, 1.0)
  let n_outer = if robust { @cmp.maximum(1, outer_iters) } else { 1 }
  for _ in 0..<n_outer {
    for _ in 0..<inner_iters {
      let detrended = Array::makei(n, fn(i) { ys[i] - trend[i] })
      // Smooth each seasonal subseries independently.
      for phase = 0; phase < period; phase = phase + 1 {
        let sub_vals : Array[Double] = []
        let sub_w : Array[Double] = []
        let mut idx = phase
        while idx < n {
          sub_vals.push(detrended[idx])
          sub_w.push(weights[idx])
          idx += period
        }
        let smoothed = loess_smooth(sub_vals[:], sub_w[:], seasonal_window)
        let mut k = 0
        idx = phase
        while idx < n {
          seasonal[idx] = smoothed[k]
          k += 1
          idx += period
        }
      }
      // Remove seasonal mean per period via moving average low-pass.
      let s_mean = loess_smooth(seasonal[:], Array::make(n, 1.0)[:], period)
      for i = 0; i < n; i = i + 1 {
        seasonal[i] -= s_mean[i]
      }
      let deseason = Array::makei(n, fn(i) { ys[i] - seasonal[i] })
      let next_trend = loess_smooth(deseason[:], weights[:], tw)
      for i = 0; i < n; i = i + 1 {
        trend[i] = next_trend[i]
      }
    }
    if robust {
      let abs_r = Array::makei(n, fn(i) {
        (ys[i] - trend[i] - seasonal[i]).abs()
      })
      let mad = @spec.median(abs_r[:])
      let h = 6.0 * mad
      if h > 1.0e-15 {
        for i = 0; i < n; i = i + 1 {
          let u = (abs_r[i] / h).clamp(min=0.0, max=1.0)
          let b = 1.0 - u * u
          weights[i] = b * b
        }
      }
    }
  }
  let resid = Array::makei(n, fn(i) { ys[i] - trend[i] - seasonal[i] })
  { trend, seasonal, resid, weights, }
}

///|
/// Multi-seasonal STL decomposition iteratively extracting each seasonal component.
pub fn mstl(
  ys : ArrayView[Double],
  periods : ArrayView[Int32],
  robust~ : Bool = true,
) -> MstlResult raise @spec.Refused {
  if periods.length() == 0 {
    raise @spec.InvalidParam("mstl requires at least one seasonal period")
  }
  let n = ys.length()
  let mut rem = ys.to_owned()
  let seasonals : Array[Array[Double]] = []
  let mut trend = Array::make(n, 0.0)
  for p in periods {
    let res = stl_decompose(rem[:], p, robust~)
    seasonals.push(res.seasonal)
    trend = res.trend
    rem = Array::makei(n, fn(i) { rem[i] - res.seasonal[i] })
  }
  let resid = Array::makei(n, fn(i) {
    let mut s = 0.0
    for comp in seasonals {
      s += comp[i]
    }
    ys[i] - trend[i] - s
  })
  { trend, seasonals, resid, }
}
