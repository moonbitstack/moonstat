///|
fn finish_sandwich_fit(
  x : Array[Array[Double]],
  y : ArrayView[Double],
  weights : ArrayView[Double],
  params : Array[Double],
  bread : Array[Double],
  meat : Array[Double],
) -> LinearFit {
  let n = x.length()
  let k = params.length()
  let fitted = Array::make(n, 0.0)
  let residuals = Array::make(n, 0.0)
  let mut rss = 0.0
  for i = 0; i < n; i = i + 1 {
    let mut yh = 0.0
    for j = 0; j < k; j = j + 1 {
      yh += x[i][j] * params[j]
    }
    fitted[i] = yh
    let r = y[i] - yh
    residuals[i] = r
    rss += r * r
  }
  ignore(weights)
  let df_resid = n - k
  let se = Array::make(k, 0.0)
  for j = 0; j < k; j = j + 1 {
    let mut var_j = 0.0
    for a = 0; a < k; a = a + 1 {
      for b = 0; b < k; b = b + 1 {
        var_j += bread[j * k + a] * meat[a * k + b] * bread[b * k + j]
      }
    }
    se[j] = @cmp.maximum(0.0, var_j).sqrt()
  }
  let t_dist = @dist.StudentT::new(df_resid.to_double()) catch {
    _ =>
      return {
        params,
        se,
        t_stats: Array::make(k, 0.0),
        p_values: Array::make(k, 1.0),
        fitted,
        residuals,
        r2: 0.0,
        r2_adj: 0.0,
        aic: 0.0,
        bic: 0.0,
        df_resid,
      }
  }
  let t_stats = Array::make(k, 0.0)
  let p_values = Array::make(k, 0.0)
  for j = 0; j < k; j = j + 1 {
    let ts = if se[j] > 0.0 { params[j] / se[j] } else { 0.0 }
    t_stats[j] = ts
    let c = t_dist.cdf(ts)
    p_values[j] = 2.0 * @cmp.minimum(c, 1.0 - c)
  }
  let mut my = 0.0
  for v in y {
    my += v
  }
  my /= n.to_double()
  let mut tss = 0.0
  for v in y {
    let d = v - my
    tss += d * d
  }
  let r2 = if tss > 0.0 { 1.0 - rss / tss } else { 1.0 }
  let nf = n.to_double()
  let kf = k.to_double()
  let r2_adj = 1.0 - (1.0 - r2) * ((nf - 1.0) / df_resid.to_double())
  let ll = -0.5 *
    nf *
    (@math.ln(2.0 * @math.PI * @cmp.maximum(1.0e-30, rss) / nf) + 1.0)
  let aic = 2.0 * kf - 2.0 * ll
  let bic = kf * @math.ln(nf) - 2.0 * ll
  {
    params,
    se,
    t_stats,
    p_values,
    fitted,
    residuals,
    r2,
    r2_adj,
    aic,
    bic,
    df_resid,
  }
}

///|
/// Weighted least squares with Newey-West HAC (heteroskedasticity and autocorrelation consistent) standard errors.
pub fn wls_hac(
  x : Array[Array[Double]],
  y : ArrayView[Double],
  weights : ArrayView[Double],
  max_lags? : Int32,
) -> LinearFit raise @spec.Refused {
  let (_, n, k) = mat_from_rows(x)
  @spec.check_finite_array(y, 1)
  @spec.check_finite_array(weights, 1)
  if y.length() != n || weights.length() != n {
    raise @spec.ShapeMismatch("x, y, and weights must have matching row count")
  }
  if n <= k {
    raise @spec.InsufficientData(need=k + 1, got=n)
  }
  let (params, bread) = solve_weighted_normal(x, weights, y)
  let scores = Array::makei(n, fn(i) {
    let mut yh = 0.0
    for j = 0; j < k; j = j + 1 {
      yh += x[i][j] * params[j]
    }
    let wr = weights[i] * (y[i] - yh)
    Array::makei(k, fn(j) { x[i][j] * wr })
  })
  let lmax = match max_lags {
    Some(l) => if l < 0 { 0 } else if l >= n { n - 1 } else { l }
    None => {
      let auto = (4.0 * @math.pow(n.to_double() / 100.0, 2.0 / 9.0))
        .floor()
        .to_int()
      if auto >= n {
        n - 1
      } else {
        auto
      }
    }
  }
  let meat = Array::make(k * k, 0.0)
  for i = 0; i < n; i = i + 1 {
    for a = 0; a < k; a = a + 1 {
      for b = 0; b < k; b = b + 1 {
        meat[a * k + b] += scores[i][a] * scores[i][b]
      }
    }
  }
  for l = 1; l <= lmax; l = l + 1 {
    let w = 1.0 - l.to_double() / (lmax + 1).to_double()
    for t = l; t < n; t = t + 1 {
      for a = 0; a < k; a = a + 1 {
        for b = 0; b < k; b = b + 1 {
          meat[a * k + b] += w *
            (scores[t][a] * scores[t - l][b] + scores[t - l][a] * scores[t][b])
        }
      }
    }
  }
  finish_sandwich_fit(x, y, weights, params, bread, meat)
}

///|
/// Ordinary least squares with Newey-West HAC standard errors.
pub fn ols_hac(
  x : Array[Array[Double]],
  y : ArrayView[Double],
  max_lags? : Int32,
) -> LinearFit raise @spec.Refused {
  let weights = Array::make(y.length(), 1.0)
  wls_hac(x, y, weights[:], max_lags?)
}

///|
/// Weighted least squares with cluster-robust sandwich standard errors (`G / (G - 1) * (n - 1) / (n - k)` correction).
pub fn wls_clustered(
  x : Array[Array[Double]],
  y : ArrayView[Double],
  weights : ArrayView[Double],
  clusters : ArrayView[Int32],
) -> LinearFit raise @spec.Refused {
  let (_, n, k) = mat_from_rows(x)
  @spec.check_finite_array(y, 1)
  @spec.check_finite_array(weights, 1)
  if y.length() != n || weights.length() != n || clusters.length() != n {
    raise @spec.ShapeMismatch(
      "x, y, weights, and clusters must have matching row count",
    )
  }
  if n <= k {
    raise @spec.InsufficientData(need=k + 1, got=n)
  }
  let (params, bread) = solve_weighted_normal(x, weights, y)
  let group_scores : Map[Int32, Array[Double]] = Map([])
  for i = 0; i < n; i = i + 1 {
    let mut yh = 0.0
    for j = 0; j < k; j = j + 1 {
      yh += x[i][j] * params[j]
    }
    let wr = weights[i] * (y[i] - yh)
    let gid = clusters[i]
    let acc = match group_scores.get(gid) {
      Some(s) => s
      None => {
        let s = Array::make(k, 0.0)
        group_scores[gid] = s
        s
      }
    }
    for j = 0; j < k; j = j + 1 {
      acc[j] += x[i][j] * wr
    }
  }
  let g_count = group_scores.length()
  if g_count < 2 {
    raise @spec.InvalidParam("clustered SE requires at least 2 clusters")
  }
  let scale = g_count.to_double() /
    (g_count - 1).to_double() *
    ((n - 1).to_double() / (n - k).to_double())
  let meat = Array::make(k * k, 0.0)
  for _, s in group_scores {
    for a = 0; a < k; a = a + 1 {
      for b = 0; b < k; b = b + 1 {
        meat[a * k + b] += scale * s[a] * s[b]
      }
    }
  }
  finish_sandwich_fit(x, y, weights, params, bread, meat)
}

///|
/// Ordinary least squares with cluster-robust sandwich standard errors.
pub fn ols_clustered(
  x : Array[Array[Double]],
  y : ArrayView[Double],
  clusters : ArrayView[Int32],
) -> LinearFit raise @spec.Refused {
  let weights = Array::make(y.length(), 1.0)
  wls_clustered(x, y, weights[:], clusters)
}

///|
/// Cameron-Gelbach-Miller two-way cluster-robust OLS (`V = V_1 + V_2 - V_12`).
pub fn ols_clustered_2way(
  x : Array[Array[Double]],
  y : ArrayView[Double],
  clusters_a : ArrayView[Int32],
  clusters_b : ArrayView[Int32],
) -> LinearFit raise @spec.Refused {
  let n = y.length()
  if clusters_a.length() != n || clusters_b.length() != n {
    raise @spec.ShapeMismatch("cluster arrays must match response length")
  }
  let fit_a = ols_clustered(x, y, clusters_a)
  let fit_b = ols_clustered(x, y, clusters_b)
  // Pair unique (a, b) pairs into integer intersection cluster IDs.
  let pair_map : Map[Int64, Int32] = Map([])
  let clusters_ab = Array::make(n, 0)
  for i = 0; i < n; i = i + 1 {
    let key = (clusters_a[i].to_int64() << 32) |
      (clusters_b[i].to_int64() & 0xffffffffL)
    match pair_map.get(key) {
      Some(id) => clusters_ab[i] = id
      None => {
        let id = pair_map.length()
        pair_map[key] = id
        clusters_ab[i] = id
      }
    }
  }
  let fit_ab = ols_clustered(x, y, clusters_ab[:])
  let p = fit_a.params.length()
  let se = Array::makei(p, fn(j) {
    let v = fit_a.se[j] * fit_a.se[j] +
      fit_b.se[j] * fit_b.se[j] -
      fit_ab.se[j] * fit_ab.se[j]
    (if v < 0.0 { 0.0 } else { v }).sqrt()
  })
  let tdist = @dist.StudentT::new(fit_a.df_resid.to_double())
  let t_stats = Array::makei(p, fn(j) {
    if se[j] <= 0.0 {
      0.0
    } else {
      fit_a.params[j] / se[j]
    }
  })
  let p_values = Array::makei(p, fn(j) { 2.0 * tdist.sf(t_stats[j].abs()) })
  { ..fit_a, se, t_stats, p_values, }
}
