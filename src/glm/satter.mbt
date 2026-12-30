///|
/// Computes Satterthwaite effective degrees of freedom, t-statistics, and p-values
/// for fixed effects of a fitted `LmmFit`.
fn lmm_beta_var(
  x : Array[Array[Double]],
  z_mat : Array[Array[Double]],
  g_order : Array[Int32],
  g_rows : Map[Int32, Array[Int32]],
  d_mat : Array[Array[Double]],
  sigma2 : Double,
) -> Array[Double] raise @spec.Refused {
  let p = x[0].length()
  let q = z_mat[0].length()
  let d_inv = invert_sym_mat(d_mat)
  let inv_s2 = 1.0 / sigma2
  let xtx_v = Array::makei(p, fn(_) { Array::make(p, 0.0) })
  for g in g_order {
    let idxs = g_rows[g]
    let h = Array::makei(q, fn(a) { Array::makei(q, fn(b) { d_inv[a][b] }) })
    let ztx = Array::makei(q, fn(_) { Array::make(p, 0.0) })
    let xtx_g = Array::makei(p, fn(_) { Array::make(p, 0.0) })
    for ri in idxs {
      let xr = x[ri]
      let zr = z_mat[ri]
      for a = 0; a < q; a = a + 1 {
        for b = 0; b < q; b = b + 1 {
          h[a][b] += zr[a] * zr[b] * inv_s2
        }
        for j = 0; j < p; j = j + 1 {
          ztx[a][j] += zr[a] * xr[j] * inv_s2
        }
      }
      for a = 0; a < p; a = a + 1 {
        for b = 0; b < p; b = b + 1 {
          xtx_g[a][b] += xr[a] * xr[b] * inv_s2
        }
      }
    }
    let h_inv = invert_sym_mat(h)
    for a = 0; a < p; a = a + 1 {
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
  }
  let cov = invert_sym_mat(xtx_v)
  Array::makei(p, fn(j) { @cmp.maximum(1.0e-18, cov[j][j]) })
}

///|
/// Computes Satterthwaite-approximated `(dfs, t_stats, p_values)` for fixed effects of `LmmFit`.
pub fn lmm_satterthwaite(
  fit : LmmFit,
  x : Array[Array[Double]],
  y : ArrayView[Double],
  groups~ : ArrayView[Int32],
  z? : Array[Array[Double]],
) -> (Array[Double], Array[Double], Array[Double]) raise @spec.Refused {
  let (_, n, p) = mat_from_rows(x)
  if y.length() != n || groups.length() != n || fit.fixed_effects.length() != p {
    raise @spec.ShapeMismatch("x, y, groups, and fit dimensions must match")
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
  let base_v = lmm_beta_var(
    x,
    z_mat,
    g_order,
    g_rows,
    fit.random_cov,
    fit.resid_var,
  )
  let df_max = @cmp.maximum(1, n - p).to_double()
  let df_min = @cmp.maximum(1.0, (g_order.length() - 1).to_double())
  // Finite-difference gradient wrt (sigma2, diag(D)) using asymptotic variance proxy.
  let eps_s = (fit.resid_var * 1.0e-4).max(1.0e-7)
  let v_s_plus = lmm_beta_var(
    x,
    z_mat,
    g_order,
    g_rows,
    fit.random_cov,
    fit.resid_var + eps_s,
  )
  let grad_s = Array::makei(p, fn(j) { (v_s_plus[j] - base_v[j]) / eps_s })
  let var_s = 2.0 * fit.resid_var * fit.resid_var / df_max
  let denom = Array::makei(p, fn(j) { grad_s[j] * grad_s[j] * var_s })
  for a = 0; a < q; a = a + 1 {
    let d_aa = fit.random_cov[a][a].max(1.0e-8)
    let eps_d = (d_aa * 1.0e-4).max(1.0e-7)
    let d_plus = Array::makei(q, fn(r) {
      Array::makei(q, fn(c) {
        if r == a && c == a {
          fit.random_cov[r][c] + eps_d
        } else {
          fit.random_cov[r][c]
        }
      })
    })
    let v_d_plus = lmm_beta_var(
      x,
      z_mat,
      g_order,
      g_rows,
      d_plus,
      fit.resid_var,
    )
    let var_d = 2.0 * d_aa * d_aa / df_min
    for j = 0; j < p; j = j + 1 {
      let g_d = (v_d_plus[j] - base_v[j]) / eps_d
      denom[j] += g_d * g_d * var_d
    }
  }
  let dfs = Array::make(p, df_max)
  let t_stats = Array::make(p, 0.0)
  let p_values = Array::make(p, 1.0)
  for j = 0; j < p; j = j + 1 {
    let df_raw = if denom[j] <= 1.0e-24 {
      df_max
    } else {
      2.0 * base_v[j] * base_v[j] / denom[j]
    }
    let df = df_raw.clamp(min=1.0, max=df_max)
    dfs[j] = df
    let se = base_v[j].sqrt()
    let t = if se > 0.0 { fit.fixed_effects[j] / se } else { 0.0 }
    t_stats[j] = t
    p_values[j] = 2.0 * @dist.StudentT::new(df).sf(t.abs())
  }
  (dfs, t_stats, p_values)
}
