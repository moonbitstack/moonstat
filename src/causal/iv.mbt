///|
/// Result of Two-Stage Least Squares (`2SLS`) instrumental variables estimation.
#derive(Eq, @debug.Debug)
pub(all) struct IvResult {
  params : Array[Double]
  se : Array[Double]
  z_stats : Array[Double]
  p_values : Array[Double]
  first_stage_f : Double
  weak_instrument : Bool
}

///|
/// Two-Stage Least Squares (`2SLS`) with endogenous variable `d`, instrument(s) `z`, and exogenous `x`.
pub fn iv_2sls(
  y : ArrayView[Double],
  d : ArrayView[Double],
  z : Array[Array[Double]],
  x : Array[Array[Double]],
) -> IvResult raise @spec.Refused {
  let n = y.length()
  if n < 8 || d.length() != n || z.length() != n || x.length() != n {
    raise @spec.ShapeMismatch("y, d, z, and x must have equal length >= 8")
  }
  let kz = z[0].length()
  let kx = x[0].length()
  if kz < 1 {
    raise @spec.InvalidParam("iv_2sls requires at least 1 instrument column")
  }
  // Stage 1: regress d on [1, x, z].
  let x1 = Array::makei(n, fn(i) {
    let row : Array[Double] = [1.0]
    for v in x[i] {
      row.push(v)
    }
    for v in z[i] {
      row.push(v)
    }
    row
  })
  let fs = @glm.ols(x1, d)
  let d_hat = fs.fitted
  // Restricted stage 1: regress d on [1, x] to compute excluded-instrument F statistic.
  let x1r = Array::makei(n, fn(i) {
    let row : Array[Double] = [1.0]
    for v in x[i] {
      row.push(v)
    }
    row
  })
  let fs_r = @glm.ols(x1r, d)
  let mut rss_u = 0.0
  let mut rss_r = 0.0
  for i = 0; i < n; i = i + 1 {
    rss_u += fs.residuals[i] * fs.residuals[i]
    rss_r += fs_r.residuals[i] * fs_r.residuals[i]
  }
  let df_den = @cmp.maximum(1, n - (1 + kx + kz)).to_double()
  let first_stage_f = if rss_u <= 1.0e-15 {
    0.0
  } else {
    (rss_r - rss_u) / kz.to_double() / (rss_u / df_den)
  }
  // Stage 2: regress y on [1, x, d_hat].
  let x2 = Array::makei(n, fn(i) {
    let row : Array[Double] = [1.0]
    for v in x[i] {
      row.push(v)
    }
    row.push(d_hat[i])
    row
  })
  let s2 = @glm.ols(x2, y)
  // Adjust SE using actual d residuals rather than d_hat residuals.
  let mut rss_iv = 0.0
  for i = 0; i < n; i = i + 1 {
    let mut hat = s2.params[0]
    for j = 0; j < kx; j = j + 1 {
      hat += s2.params[1 + j] * x[i][j]
    }
    hat += s2.params[1 + kx] * d[i]
    let e = y[i] - hat
    rss_iv += e * e
  }
  let p = s2.params.length()
  let sigma_iv = (rss_iv / @cmp.maximum(1, n - p).to_double()).sqrt()
  let mut rss_s2 = 0.0
  for r in s2.residuals {
    rss_s2 += r * r
  }
  let sigma_s2 = (rss_s2 / @cmp.maximum(1, n - p).to_double())
    .sqrt()
    .max(1.0e-12)
  let scale = sigma_iv / sigma_s2
  let norm = @dist.Normal::new()
  let se = Array::makei(p, fn(j) { s2.se[j] * scale })
  let z_stats = Array::makei(p, fn(j) {
    if se[j] <= 0.0 {
      0.0
    } else {
      s2.params[j] / se[j]
    }
  })
  let p_values = Array::makei(p, fn(j) { 2.0 * norm.sf(z_stats[j].abs()) })
  {
    params: s2.params,
    se,
    z_stats,
    p_values,
    first_stage_f,
    weak_instrument: first_stage_f < 10.0,
  }
}

///|
/// Sharp local-linear Regression Discontinuity Design (RDD) estimator around `cutoff` with bandwidth `h`.
pub fn rdd_local_poly(
  y : ArrayView[Double],
  running : ArrayView[Double],
  cutoff : Double,
  bandwidth : Double,
  level~ : Double = 0.95,
) -> CausalEffect raise @spec.Refused {
  let n = y.length()
  if n < 6 || running.length() != n {
    raise @spec.ShapeMismatch("y and running must have equal length >= 6")
  }
  if bandwidth <= 0.0 {
    raise @spec.InvalidParam("bandwidth must be > 0")
  }
  let x_loc : Array[Array[Double]] = []
  let y_loc : Array[Double] = []
  let w_loc : Array[Double] = []
  for i = 0; i < n; i = i + 1 {
    let dist = (running[i] - cutoff) / bandwidth
    if dist.abs() <= 1.0 {
      let xc = running[i] - cutoff
      let tr = if running[i] >= cutoff { 1.0 } else { 0.0 }
      x_loc.push([1.0, tr, xc, tr * xc])
      y_loc.push(y[i])
      // Triangular kernel weight
      w_loc.push((1.0 - dist.abs()).max(1.0e-6))
    }
  }
  if y_loc.length() < 6 {
    raise @spec.InsufficientData(need=6, got=y_loc.length())
  }
  let fit = @glm.wls(x_loc, y_loc[:], w_loc[:], cov_type=@glm.CovType::HC1)
  make_effect("rdd_local_poly", fit.params[1], fit.se[1], level)
}

///|
/// Wu-Hausman endogeneity test comparing OLS against 2SLS via control-function residual `v_hat`.
pub fn wu_hausman_test(
  y : ArrayView[Double],
  d : ArrayView[Double],
  z : Array[Array[Double]],
  x : Array[Array[Double]],
) -> @spec.TestResult raise @spec.Refused {
  let n = y.length()
  if n < 8 || d.length() != n || z.length() != n || x.length() != n {
    raise @spec.ShapeMismatch("y, d, z, and x must have equal length >= 8")
  }
  let kz = z[0].length()
  let kx = x[0].length()
  if kz < 1 {
    raise @spec.InvalidParam(
      "wu_hausman_test requires at least 1 instrument column",
    )
  }
  let x1 = Array::makei(n, fn(i) {
    let row : Array[Double] = [1.0]
    for v in x[i] {
      row.push(v)
    }
    for v in z[i] {
      row.push(v)
    }
    row
  })
  let fs = @glm.ols(x1, d)
  let x_aug = Array::makei(n, fn(i) {
    let row : Array[Double] = [1.0]
    for v in x[i] {
      row.push(v)
    }
    row.push(d[i])
    row.push(fs.residuals[i])
    row
  })
  let fit = @glm.ols(x_aug, y)
  let idx = 2 + kx
  let t_stat = fit.t_stats[idx]
  let f_stat = t_stat * t_stat
  let df2 = fit.df_resid.to_double()
  let p_val = @dist.FDist::new(1.0, df2).sf(f_stat)
  {
    test_name: "wu_hausman",
    stat: f_stat,
    p_value: p_val,
    df: Some(1.0),
    ci: None,
    effect: Some(fit.params[idx]),
  }
}
