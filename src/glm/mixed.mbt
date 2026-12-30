///|
/// Fitted linear mixed-effects model (`y = X * beta + Z * u_g + eps`).
#derive(Eq, @debug.Debug)
pub struct LmmFit {
  fixed_effects : Array[Double]
  fixed_se : Array[Double]
  z_stats : Array[Double]
  p_values : Array[Double]
  random_cov : Array[Array[Double]]
  resid_var : Double
  random_effects : Map[Int32, Array[Double]]
  log_lik : Double
  aic : Double
  bic : Double
  reml : Bool
  converged : Bool
  iters : Int32
}

///|
fn invert_sym_mat(
  mat : Array[Array[Double]],
) -> Array[Array[Double]] raise @spec.Refused {
  let n = mat.length()
  let flat = Array::make(n * n, 0.0)
  for i = 0; i < n; i = i + 1 {
    for j = 0; j < n; j = j + 1 {
      flat[i * n + j] = mat[i][j]
    }
  }
  let arr = @moonvec.array(flat) catch {
    _ => raise @spec.SingularMatrix("array failed")
  }
  let m = @moonvec.reshape(arr, [n, n]) catch {
    _ => raise @spec.SingularMatrix("reshape failed")
  }
  let inv = @linalg.inv(m) catch {
    _ => raise @spec.SingularMatrix("singular covariance block")
  }
  let vals = inv.to_doubles() catch {
    _ => raise @spec.SingularMatrix("to_doubles failed")
  }
  Array::makei(n, fn(i) { Array::makei(n, fn(j) { vals[i * n + j] }) })
}

///|
fn log_det_spd(mat : Array[Array[Double]]) -> Double {
  let n = mat.length()
  let l = Array::makei(n, fn(_) { Array::make(n, 0.0) })
  let mut ld = 0.0
  for i = 0; i < n; i = i + 1 {
    for j = 0; j <= i; j = j + 1 {
      let mut s = mat[i][j]
      for k = 0; k < j; k = k + 1 {
        s -= l[i][k] * l[j][k]
      }
      if i == j {
        if s <= 1.0e-18 {
          return -1.0e30
        }
        let d = s.sqrt()
        l[i][j] = d
        ld += 2.0 * @math.ln(d)
      } else {
        l[i][j] = s / l[j][j]
      }
    }
  }
  ld
}

///|
/// Fit a linear mixed-effects model `y = X beta + Z u_g + eps` using EM-based REML/ML estimation.
/// When `z` is omitted, defaults to a random intercept (`[1.0]` per row).
pub fn fit_lmm(
  x : Array[Array[Double]],
  y : ArrayView[Double],
  groups~ : ArrayView[Int32],
  z? : Array[Array[Double]],
  reml~ : Bool = true,
  max_iter~ : Int32 = 200,
  tol~ : Double = 1.0e-8,
) -> LmmFit raise @spec.Refused {
  let (_, n, p) = mat_from_rows(x)
  @spec.check_finite_array(y, 1)
  if y.length() != n || groups.length() != n {
    raise @spec.ShapeMismatch("x, y, and groups row counts must match")
  }
  let z_mat = match z {
    Some(zm) => {
      if zm.length() != n {
        raise @spec.ShapeMismatch("z row count must match x")
      }
      zm
    }
    None => Array::makei(n, fn(_) { [1.0] })
  }
  let q = z_mat[0].length()
  if q == 0 {
    raise @spec.InvalidParam("z must have at least 1 column")
  }
  // Group row indices.
  let g_rows : Map[Int32, Array[Int32]] = Map([])
  let g_order : Array[Int32] = []
  for i = 0; i < n; i = i + 1 {
    let g = groups[i]
    match g_rows.get(g) {
      Some(arr) => arr.push(i)
      None => {
        g_rows[g] = [i]
        g_order.push(g)
      }
    }
  }
  let m_groups = g_order.length()
  if m_groups < 2 {
    raise @spec.InvalidParam("fit_lmm requires at least 2 groups")
  }
  // Initialize from OLS residual variance.
  let init = ols(x, y)
  let mut sigma2 = 0.0
  for r in init.residuals {
    sigma2 += r * r
  }
  sigma2 = @cmp.maximum(1.0e-6, sigma2 / init.df_resid.to_double())
  let mut beta = init.params.copy()
  let mut d_mat = Array::makei(q, fn(i) {
    Array::makei(q, fn(j) { if i == j { 0.5 * sigma2 } else { 0.0 } })
  })
  let mut u_map : Map[Int32, Array[Double]] = Map([])
  let mut converged = false
  let mut iters = 0
  let mut cov_beta = Array::makei(p, fn(_) { Array::make(p, 0.0) })
  let mut ll = 0.0

  for it = 1; it <= max_iter; it = it + 1 {
    iters = it
    let d_inv = invert_sym_mat(d_mat)
    let xtx_v = Array::makei(p, fn(_) { Array::make(p, 0.0) })
    let xty_v = Array::make(p, 0.0)
    let next_u : Map[Int32, Array[Double]] = Map([])
    let d_acc = Array::makei(q, fn(_) { Array::make(q, 0.0) })
    let mut rss_exp = 0.0
    let mut log_det_v = 0.0
    let mut quad_v = 0.0

    for g in g_order {
      let idxs = g_rows[g]
      let ng = idxs.length()
      // Build Z_g^T Z_g / sigma2 + D^{-1}
      let h = Array::makei(q, fn(a) { Array::makei(q, fn(b) { d_inv[a][b] }) })
      let ztx = Array::makei(q, fn(_) { Array::make(p, 0.0) })
      let zty = Array::make(q, 0.0)
      let xtx_g = Array::makei(p, fn(_) { Array::make(p, 0.0) })
      let xty_g = Array::make(p, 0.0)
      let inv_s2 = 1.0 / sigma2
      for ri in idxs {
        let xr = x[ri]
        let zr = z_mat[ri]
        let yi = y[ri]
        for a = 0; a < q; a = a + 1 {
          zty[a] += zr[a] * yi * inv_s2
          for b = 0; b < q; b = b + 1 {
            h[a][b] += zr[a] * zr[b] * inv_s2
          }
          for j = 0; j < p; j = j + 1 {
            ztx[a][j] += zr[a] * xr[j] * inv_s2
          }
        }
        for a = 0; a < p; a = a + 1 {
          xty_g[a] += xr[a] * yi * inv_s2
          for b = 0; b < p; b = b + 1 {
            xtx_g[a][b] += xr[a] * xr[b] * inv_s2
          }
        }
      }
      let h_inv = invert_sym_mat(h)
      // Woodbury identity: X_g^T V_g^{-1} X_g = X_g^T X_g / s2 - (Z^T X)^T H^{-1} (Z^T X)
      for a = 0; a < p; a = a + 1 {
        let mut sub_y = 0.0
        for c = 0; c < q; c = c + 1 {
          for e = 0; e < q; e = e + 1 {
            sub_y += ztx[c][a] * h_inv[c][e] * zty[e]
          }
        }
        xty_v[a] += xty_g[a] - sub_y
        for b = 0; b < p; b = b + 1 {
          let mut sub_x = 0.0
          for c = 0; c < q; c = c + 1 {
            for e = 0; e < q; e = e + 1 {
              sub_x += ztx[c][a] * h_inv[c][e] * ztx[e][b]
            }
          }
          xtx_v[a][b] += xtx_g[a][b] - sub_x
        }
      }
      // BLUP u_g = H^{-1} Z_g^T (y_g - X_g beta) / sigma2
      let rhs = Array::make(q, 0.0)
      for a = 0; a < q; a = a + 1 {
        let mut xb = 0.0
        for j = 0; j < p; j = j + 1 {
          xb += ztx[a][j] * beta[j]
        }
        rhs[a] = zty[a] - xb
      }
      let ug = Array::makei(q, fn(a) {
        let mut s = 0.0
        for b = 0; b < q; b = b + 1 {
          s += h_inv[a][b] * rhs[b]
        }
        s
      })
      next_u[g] = ug
      // EM expectations for D and sigma2
      for a = 0; a < q; a = a + 1 {
        for b = 0; b < q; b = b + 1 {
          d_acc[a][b] += ug[a] * ug[b] + h_inv[a][b]
        }
      }
      for ri in idxs {
        let mut pred = 0.0
        for j = 0; j < p; j = j + 1 {
          pred += x[ri][j] * beta[j]
        }
        for a = 0; a < q; a = a + 1 {
          pred += z_mat[ri][a] * ug[a]
        }
        let res = y[ri] - pred
        rss_exp += res * res
        let mut tr_term = 0.0
        for a = 0; a < q; a = a + 1 {
          for b = 0; b < q; b = b + 1 {
            tr_term += z_mat[ri][a] * h_inv[a][b] * z_mat[ri][b]
          }
        }
        rss_exp += tr_term
      }
      // log|V_g| = n_g log(s2) + log|D| + log|H|
      log_det_v += ng.to_double() * @math.ln(sigma2) +
        log_det_spd(d_mat) +
        log_det_spd(h)
      // (y - X beta)^T V^{-1} (y - X beta)
      let mut rg_s2 = 0.0
      for ri in idxs {
        let mut xb = 0.0
        for j = 0; j < p; j = j + 1 {
          xb += x[ri][j] * beta[j]
        }
        let r = y[ri] - xb
        rg_s2 += r * r * inv_s2
      }
      let mut ztr_h_ztr = 0.0
      for a = 0; a < q; a = a + 1 {
        ztr_h_ztr += rhs[a] * ug[a]
      }
      quad_v += rg_s2 - ztr_h_ztr
    }

    cov_beta = invert_sym_mat(xtx_v)
    let next_beta = Array::makei(p, fn(a) {
      let mut s = 0.0
      for b = 0; b < p; b = b + 1 {
        s += cov_beta[a][b] * xty_v[b]
      }
      s
    })
    let next_d = Array::makei(q, fn(a) {
      Array::makei(q, fn(b) {
        let raw = d_acc[a][b] / m_groups.to_double()
        if a == b {
          @cmp.maximum(1.0e-8, raw)
        } else {
          raw
        }
      })
    })
    let denom_s2 = if reml {
      @cmp.maximum(1.0, (n - p).to_double())
    } else {
      n.to_double()
    }
    let next_sigma2 = @cmp.maximum(1.0e-8, rss_exp / denom_s2)

    let mut delta = (next_sigma2 - sigma2).abs() / (1.0 + sigma2)
    for j = 0; j < p; j = j + 1 {
      let dj = (next_beta[j] - beta[j]).abs() / (1.0 + beta[j].abs())
      if dj > delta {
        delta = dj
      }
    }
    for a = 0; a < q; a = a + 1 {
      for b = 0; b < q; b = b + 1 {
        let dd = (next_d[a][b] - d_mat[a][b]).abs() / (1.0 + d_mat[a][b].abs())
        if dd > delta {
          delta = dd
        }
      }
    }
    beta = next_beta
    d_mat = next_d
    sigma2 = next_sigma2
    u_map = next_u
    ll = -0.5 * (n.to_double() * @math.ln(2.0 * @math.PI) + log_det_v + quad_v)
    if reml {
      ll -= 0.5 * log_det_spd(xtx_v)
      ll += 0.5 * p.to_double() * @math.ln(2.0 * @math.PI)
    }
    if delta < tol {
      converged = true
      break
    }
  }
  let norm = @dist.Normal::new()
  let fixed_se = Array::makei(p, fn(j) {
    @cmp.maximum(0.0, cov_beta[j][j]).sqrt()
  })
  let z_stats = Array::makei(p, fn(j) {
    if fixed_se[j] > 0.0 {
      beta[j] / fixed_se[j]
    } else {
      0.0
    }
  })
  let p_values = Array::makei(p, fn(j) {
    let c = norm.cdf(z_stats[j])
    2.0 * @cmp.minimum(c, 1.0 - c)
  })
  let k_params = (p + q * (q + 1) / 2 + 1).to_double()
  let aic = 2.0 * k_params - 2.0 * ll
  let bic = k_params * @math.ln(n.to_double()) - 2.0 * ll
  {
    fixed_effects: beta,
    fixed_se,
    z_stats,
    p_values,
    random_cov: d_mat,
    resid_var: sigma2,
    random_effects: u_map,
    log_lik: ll,
    aic,
    bic,
    reml,
    converged,
    iters,
  }
}
