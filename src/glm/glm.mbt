///|
#derive(Eq, @debug.Debug)
pub struct LinearFit {
  params : Array[Double]
  se : Array[Double]
  t_stats : Array[Double]
  p_values : Array[Double]
  fitted : Array[Double]
  residuals : Array[Double]
  r2 : Double
  r2_adj : Double
  aic : Double
  bic : Double
  df_resid : Int32
}

///|
#derive(Eq, @debug.Debug)
pub struct GlmFit {
  params : Array[Double]
  se : Array[Double]
  z_stats : Array[Double]
  p_values : Array[Double]
  fitted : Array[Double]
  deviance : Double
  aic : Double
  converged : Bool
  iters : Int32
}

///|
fn mat_from_rows(
  rows : Array[Array[Double]],
) -> (@moonvec.NDArray, Int32, Int32) raise @spec.Refused {
  let n = rows.length()
  if n == 0 {
    raise @spec.InsufficientData(need=1, got=0)
  }
  let k = rows[0].length()
  if k == 0 {
    raise @spec.InvalidParam("design matrix must have >= 1 column")
  }
  let flat : Array[Double] = []
  for r in rows {
    if r.length() != k {
      raise @spec.ShapeMismatch("design matrix rows must have equal length")
    }
    for v in r {
      if v.is_nan() || v.is_inf() {
        raise @spec.InvalidParam("non-finite value in design matrix")
      }
      flat.push(v)
    }
  }
  let arr = @moonvec.array(flat) catch {
    _ => raise @spec.InvalidParam("vec array error")
  }
  let mat = @moonvec.reshape(arr, [n, k]) catch {
    _ => raise @spec.ShapeMismatch("reshape failed")
  }
  (mat, n, k)
}

///|
fn solve_weighted_normal(
  x_rows : Array[Array[Double]],
  weights : ArrayView[Double],
  rhs_vals : ArrayView[Double],
) -> (Array[Double], Array[Double]) raise @spec.Refused {
  let n = x_rows.length()
  let k = x_rows[0].length()
  let xtwx = Array::make(k * k, 0.0)
  let xtwz = Array::make(k, 0.0)
  for i in 0..<n {
    let w = weights[i]
    let row = x_rows[i]
    let z = rhs_vals[i]
    for a in 0..<k {
      xtwz[a] += w * row[a] * z
      for b in 0..<k {
        xtwx[a * k + b] += w * row[a] * row[b]
      }
    }
  }
  let a_arr = @moonvec.array(xtwx) catch {
    _ => raise @spec.SingularMatrix("array failed")
  }
  let a_mat = @moonvec.reshape(a_arr, [k, k]) catch {
    _ => raise @spec.SingularMatrix("reshape failed")
  }
  let b_vec = @moonvec.array(xtwz) catch {
    _ => raise @spec.SingularMatrix("rhs failed")
  }
  let sol = @linalg.solve(a_mat, b_vec) catch {
    _ => raise @spec.SingularMatrix("singular normal equations")
  }
  let inv_mat = @linalg.inv(a_mat) catch {
    _ => raise @spec.SingularMatrix("singular XtWX inverse")
  }
  let beta = sol.to_doubles() catch {
    _ => raise @spec.SingularMatrix("to_doubles failed")
  }
  let inv_flat = inv_mat.to_doubles() catch {
    _ => raise @spec.SingularMatrix("inv to_doubles failed")
  }
  (beta, inv_flat)
}

///|
pub fn wls(
  x : Array[Array[Double]],
  y : ArrayView[Double],
  weights : ArrayView[Double],
  cov_type~ : CovType = NonRobust,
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
  for w in weights {
    if w <= 0.0 {
      raise @spec.InvalidParam("weights must be > 0")
    }
  }
  let (params, bread) = solve_weighted_normal(x, weights, y)
  let fitted = Array::make(n, 0.0)
  let residuals = Array::make(n, 0.0)
  let mut rss = 0.0
  let mut w_rss = 0.0
  for i in 0..<n {
    let mut yh = 0.0
    for j in 0..<k {
      yh += x[i][j] * params[j]
    }
    fitted[i] = yh
    let r = y[i] - yh
    residuals[i] = r
    rss += r * r
    w_rss += weights[i] * r * r
  }
  let df_resid = n - k
  let s2 = w_rss / df_resid.to_double()
  let se = Array::make(k, 0.0)
  match cov_type {
    NonRobust =>
      for j in 0..<k {
        se[j] = (s2 * bread[j * k + j]).sqrt()
      }
    HC0 | HC1 | HC3 => {
      let meat = Array::make(k * k, 0.0)
      let scale = match cov_type {
        HC1 => n.to_double() / df_resid.to_double()
        _ => 1.0
      }
      for i in 0..<n {
        let mut h_i = 0.0
        if cov_type is HC3 {
          for a in 0..<k {
            for b in 0..<k {
              h_i += x[i][a] * bread[a * k + b] * x[i][b] * weights[i]
            }
          }
        }
        let adj = if cov_type is HC3 {
          let denom = @cmp.maximum(1.0e-8, 1.0 - h_i)
          residuals[i] / denom
        } else {
          residuals[i]
        }
        let wi = weights[i] * weights[i] * adj * adj * scale
        for a in 0..<k {
          for b in 0..<k {
            meat[a * k + b] += wi * x[i][a] * x[i][b]
          }
        }
      }
      // diag(bread * meat * bread)
      for j in 0..<k {
        let mut var_j = 0.0
        for a in 0..<k {
          for b in 0..<k {
            var_j += bread[j * k + a] * meat[a * k + b] * bread[b * k + j]
          }
        }
        se[j] = var_j.sqrt()
      }
    }
  }
  let t_dist = @dist.StudentT::new(df_resid.to_double())
  let t_stats = Array::make(k, 0.0)
  let p_values = Array::make(k, 0.0)
  for j in 0..<k {
    let ts = if se[j] > 0.0 { params[j] / se[j] } else { 0.0 }
    t_stats[j] = ts
    let c = t_dist.cdf(ts)
    p_values[j] = 2.0 * @cmp.minimum(c, 1.0 - c)
  }
  let my = @spec.mean(y)
  let mut tss = 0.0
  for v in y {
    let d = v - my
    tss += d * d
  }
  let r2 = if tss > 0.0 { 1.0 - rss / tss } else { 1.0 }
  let nf = n.to_double()
  let kf = k.to_double()
  let r2_adj = 1.0 - (1.0 - r2) * ((nf - 1.0) / df_resid.to_double())
  let ll = -0.5 * nf * (@math.ln(2.0 * @math.PI * rss / nf) + 1.0)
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
pub fn ols(
  x : Array[Array[Double]],
  y : ArrayView[Double],
  cov_type~ : CovType = NonRobust,
) -> LinearFit raise @spec.Refused {
  let weights = Array::make(y.length(), 1.0)
  wls(x, y, weights, cov_type~)
}

///|
pub fn LinearFit::predict(
  self : LinearFit,
  x : Array[Array[Double]],
) -> Array[Double] raise @spec.Refused {
  let k = self.params.length()
  let out : Array[Double] = []
  for row in x {
    if row.length() != k {
      raise @spec.ShapeMismatch("feature row width mismatch")
    }
    let mut s = 0.0
    for j in 0..<k {
      s += row[j] * self.params[j]
    }
    out.push(s)
  }
  out
}

///|
pub fn fit_glm(
  x : Array[Array[Double]],
  y : ArrayView[Double],
  family : &@spec.Family,
  link : &@spec.Link,
  max_iter~ : Int32 = 50,
  tol~ : Double = 1.0e-10,
) -> GlmFit raise @spec.Refused {
  let (_, n, k) = mat_from_rows(x)
  @spec.check_finite_array(y, 1)
  if y.length() != n {
    raise @spec.ShapeMismatch("x and y row counts must match")
  }
  if n <= k {
    raise @spec.InsufficientData(need=k + 1, got=n)
  }
  let mu = family.init_mu(y)
  let eta = Array::make(n, 0.0)
  for i in 0..<n {
    eta[i] = link.link(mu[i])
  }
  let mut params = Array::make(k, 0.0)
  let mut inv_mat = Array::make(k * k, 0.0)
  let mut converged = false
  let mut iters = 0
  let w = Array::make(n, 1.0)
  let z = Array::make(n, 0.0)
  for step in 1..<=max_iter {
    iters = step
    for i in 0..<n {
      let v_mu = family.variance(mu[i])
      let g_prime = link.deriv(mu[i])
      w[i] = 1.0 / (v_mu * g_prime * g_prime)
      z[i] = eta[i] + (y[i] - mu[i]) * g_prime
    }
    let (next_beta, next_inv) = solve_weighted_normal(x, w, z)
    let mut max_diff = 0.0
    for j in 0..<k {
      let d = (next_beta[j] - params[j]).abs()
      if d > max_diff {
        max_diff = d
      }
    }
    params = next_beta
    inv_mat = next_inv
    for i in 0..<n {
      let mut e = 0.0
      for j in 0..<k {
        e += x[i][j] * params[j]
      }
      eta[i] = e
      mu[i] = link.inv_link(e)
    }
    if max_diff < tol {
      converged = true
      break
    }
  }
  let mut deviance = 0.0
  for i in 0..<n {
    deviance += family.deviance_res(y[i], mu[i])
  }
  let se = Array::make(k, 0.0)
  let z_stats = Array::make(k, 0.0)
  let p_values = Array::make(k, 0.0)
  let norm = @dist.Normal::new()
  for j in 0..<k {
    se[j] = inv_mat[j * k + j].sqrt()
    let zs = if se[j] > 0.0 { params[j] / se[j] } else { 0.0 }
    z_stats[j] = zs
    let c = norm.cdf(zs)
    p_values[j] = 2.0 * @cmp.minimum(c, 1.0 - c)
  }
  let aic = deviance + 2.0 * k.to_double()
  {
    params,
    se,
    z_stats,
    p_values,
    fitted: mu,
    deviance,
    aic,
    converged,
    iters,
  }
}

///|
pub fn GlmFit::predict(
  self : GlmFit,
  x : Array[Array[Double]],
  link : &@spec.Link,
) -> Array[Double] raise @spec.Refused {
  let k = self.params.length()
  let out : Array[Double] = []
  for row in x {
    if row.length() != k {
      raise @spec.ShapeMismatch("feature row width mismatch")
    }
    let mut eta = 0.0
    for j in 0..<k {
      eta += row[j] * self.params[j]
    }
    out.push(link.inv_link(eta))
  }
  out
}
