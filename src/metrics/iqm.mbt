///|
/// Interquartile mean summary paired with its stratified bootstrap confidence interval.
#derive(Eq, @debug.Debug)
pub(all) struct IqmResult {
  iqm : Double
  ci : @spec.ConfInt
}

///|
/// Interquartile mean (25%-trimmed mean) over finite scores.
pub fn iqm(scores : ArrayView[Double]) -> Double raise @spec.Refused {
  @spec.check_finite_array(scores, 1)
  let s = @spec.sorted_copy(scores)
  let n = s.length()
  if n < 4 {
    return @spec.mean(s[:])
  }
  let trim = n / 4
  let lo = trim
  let hi = n - trim
  let mut acc = 0.0
  for i = lo; i < hi; i = i + 1 {
    acc += s[i]
  }
  acc / (hi - lo).to_double()
}

///|
/// Stratified bootstrap confidence interval for `iqm` across `[tasks][runs]` benchmark matrices.
pub fn iqm_bootstrap_ci(
  scores_matrix : Array[Array[Double]],
  level~ : Double = 0.95,
  n_boot~ : Int32 = 1000,
  seed~ : UInt64 = 0UL,
) -> IqmResult raise @spec.Refused {
  @spec.check_level(level)
  if n_boot < 20 {
    raise @spec.InvalidParam("iqm_bootstrap_ci requires n_boot >= 20")
  }
  let n_tasks = scores_matrix.length()
  if n_tasks == 0 {
    raise @spec.InsufficientData(need=1, got=0)
  }
  let flat_orig : Array[Double] = []
  for row in scores_matrix {
    @spec.check_finite_array(row[:], 1)
    for v in row {
      flat_orig.push(v)
    }
  }
  let est = iqm(flat_orig[:])
  let boots : Array[Double] = Array(capacity=n_boot)
  let base_key = @key.Key::new(seed)
  let draw_buf : Array[Double] = Array(capacity=flat_orig.length())
  for b = 0; b < n_boot; b = b + 1 {
    draw_buf.clear()
    let bkey = base_key.fold_in(b.to_uint64())
    for t = 0; t < n_tasks; t = t + 1 {
      let row = scores_matrix[t]
      let rlen = row.length()
      let tkey = bkey.fold_in(t.to_uint64())
      for i = 0; i < rlen; i = i + 1 {
        let idx = (tkey.hash_at(i.to_uint64()) % rlen.to_uint64()).to_int()
        draw_buf.push(row[idx])
      }
    }
    boots.push(iqm(draw_buf[:]))
  }
  let alpha = 1.0 - level
  let lower = @spec.quantile(boots[:], 0.5 * alpha)
  let upper = @spec.quantile(boots[:], 1.0 - 0.5 * alpha)
  { iqm: est, ci: { lower, upper, level, estimate: est, }, }
}

///|
/// Mann-Whitney U probability of improvement `P(X > Y) + 0.5 * P(X == Y)`.
pub fn probability_of_improvement(
  x : ArrayView[Double],
  y : ArrayView[Double],
) -> Double raise @spec.Refused {
  @spec.check_finite_array(x, 1)
  @spec.check_finite_array(y, 1)
  let mut wins = 0.0
  for xi in x {
    for yj in y {
      if xi > yj {
        wins += 1.0
      } else if xi == yj {
        wins += 0.5
      }
    }
  }
  wins / (x.length() * y.length()).to_double()
}

///|
/// Task-averaged probability of improvement across `[tasks][runs]` score matrices (`rliable`).
pub fn probability_of_improvement_tasks(
  scores_x : Array[Array[Double]],
  scores_y : Array[Array[Double]],
) -> Double raise @spec.Refused {
  let m = scores_x.length()
  if m == 0 || scores_y.length() != m {
    raise @spec.ShapeMismatch(
      "scores_x and scores_y must have equal non-zero task count",
    )
  }
  let mut acc = 0.0
  for t = 0; t < m; t = t + 1 {
    acc += probability_of_improvement(scores_x[t][:], scores_y[t][:])
  }
  acc / m.to_double()
}

///|
/// `rliable` optimality gap: mean shortfall `max(0, gamma - score)` below threshold `gamma`.
pub fn optimality_gap(
  scores : ArrayView[Double],
  gamma~ : Double = 1.0,
) -> Double raise @spec.Refused {
  @spec.check_finite_array(scores, 1)
  if gamma.is_nan() || gamma.is_inf() {
    raise @spec.InvalidParam("optimality_gap gamma must be finite")
  }
  let mut acc = 0.0
  for s in scores {
    if s < gamma {
      acc += gamma - s
    }
  }
  acc / scores.length().to_double()
}

///|
/// Diebold-Mariano test comparing two forecast error series `e1` and `e2` at horizon `h`.
pub fn diebold_mariano(
  e1 : ArrayView[Double],
  e2 : ArrayView[Double],
  h~ : Int32 = 1,
  power~ : Int32 = 2,
) -> @spec.TestResult raise @spec.Refused {
  let n = e1.length()
  @spec.check_finite_array(e1, 2)
  @spec.check_finite_array(e2, 2)
  if e2.length() != n {
    raise @spec.ShapeMismatch("e1 and e2 must have equal length")
  }
  if h < 1 || power < 1 {
    raise @spec.InvalidParam("diebold_mariano requires h >= 1 and power >= 1")
  }
  let d = Array::makei(n, fn(i) {
    @math.pow(e1[i].abs(), power.to_double()) -
    @math.pow(e2[i].abs(), power.to_double())
  })
  let d_bar = @spec.mean(d[:])
  let nf = n.to_double()
  let mut gamma0 = 0.0
  for v in d {
    let dv = v - d_bar
    gamma0 += dv * dv
  }
  gamma0 /= nf
  let mut var_d = gamma0
  let max_lag = if h - 1 < n - 1 { h - 1 } else { n - 1 }
  for lag = 1; lag <= max_lag; lag = lag + 1 {
    let mut g = 0.0
    for t = lag; t < n; t = t + 1 {
      g += (d[t] - d_bar) * (d[t - lag] - d_bar)
    }
    var_d += 2.0 * (g / nf)
  }
  let stat = if var_d <= 0.0 { 0.0 } else { d_bar / (var_d / nf).sqrt() }
  let norm = @dist.Normal::new()
  let c = norm.cdf(stat)
  let p_value = 2.0 * @cmp.minimum(c, 1.0 - c)
  {
    test_name: "diebold_mariano",
    stat,
    p_value,
    df: None,
    ci: None,
    effect: Some(d_bar),
  }
}
