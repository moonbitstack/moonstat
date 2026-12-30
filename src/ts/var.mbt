///|
/// Fitted Vector Autoregression `VAR(p)` model over `k` endogenous series.
#derive(Eq, @debug.Debug)
pub(all) struct VarFit {
  k : Int32
  p : Int32
  intercept : Array[Double]
  coefs : Array[Array[Array[Double]]]
  sigma : Array[Array[Double]]
  resid : Array[Array[Double]]
}

///|
/// Fits a `VAR(p)` model by equation-by-equation OLS on `data[time][series]`.
pub fn fit_var(
  data : Array[Array[Double]],
  p : Int32,
) -> VarFit raise @spec.Refused {
  let t = data.length()
  if p < 1 || t <= p + 2 {
    raise @spec.InsufficientData(need=p + 3, got=t)
  }
  let k = data[0].length()
  if k < 1 {
    raise @spec.InvalidParam("VAR requires at least 1 series")
  }
  let n = t - p
  let m = 1 + k * p
  // Build design matrix [1, y_{t-1}, ..., y_{t-p}]
  let x = Array::makei(n, fn(row) {
    let ti = row + p
    let r : Array[Double] = [1.0]
    for lag = 1; lag <= p; lag = lag + 1 {
      for j = 0; j < k; j = j + 1 {
        r.push(data[ti - lag][j])
      }
    }
    r
  })
  let intercept = Array::make(k, 0.0)
  let coefs = Array::makei(p, fn(_) {
    Array::makei(k, fn(_) { Array::make(k, 0.0) })
  })
  let resid = Array::makei(n, fn(_) { Array::make(k, 0.0) })
  for eq = 0; eq < k; eq = eq + 1 {
    let y = Array::makei(n, fn(row) { data[row + p][eq] })
    // Normal equations (X'X + ridge) beta = X'y
    let xtx = Array::makei(m, fn(_) { Array::make(m, 0.0) })
    let xty = Array::make(m, 0.0)
    for row = 0; row < n; row = row + 1 {
      for a = 0; a < m; a = a + 1 {
        xty[a] += x[row][a] * y[row]
        for b = 0; b < m; b = b + 1 {
          xtx[a][b] += x[row][a] * x[row][b]
        }
      }
    }
    for a = 0; a < m; a = a + 1 {
      xtx[a][a] += 1.0e-9
    }
    let (inv, _) = mat_inv_det(xtx)
    let beta = mat_vec(inv, xty)
    intercept[eq] = beta[0]
    for lag = 0; lag < p; lag = lag + 1 {
      for j = 0; j < k; j = j + 1 {
        coefs[lag][eq][j] = beta[1 + lag * k + j]
      }
    }
    for row = 0; row < n; row = row + 1 {
      let mut hat = 0.0
      for a = 0; a < m; a = a + 1 {
        hat += x[row][a] * beta[a]
      }
      resid[row][eq] = y[row] - hat
    }
  }
  let denom = @cmp.maximum(1, n - m).to_double()
  let sigma = Array::makei(k, fn(i) {
    Array::makei(k, fn(j) {
      let mut s = 0.0
      for row = 0; row < n; row = row + 1 {
        s += resid[row][i] * resid[row][j]
      }
      s / denom
    })
  })
  { k, p, intercept, coefs, sigma, resid, }
}

///|
/// Computes reduced-form impulse response matrices `Phi_0, ..., Phi_h` for a fitted `VAR(p)`.
pub fn var_irf(
  fit : VarFit,
  horizon : Int32,
) -> Array[Array[Array[Double]]] raise @spec.Refused {
  if horizon < 1 {
    raise @spec.InvalidParam("IRF horizon must be >= 1")
  }
  let k = fit.k
  let phi : Array[Array[Array[Double]]] = []
  let eye = Array::makei(k, fn(i) {
    Array::makei(k, fn(j) { if i == j { 1.0 } else { 0.0 } })
  })
  phi.push(eye)
  for h = 1; h <= horizon; h = h + 1 {
    let mat = Array::makei(k, fn(_) { Array::make(k, 0.0) })
    let max_l = @cmp.minimum(h, fit.p)
    for lag = 1; lag <= max_l; lag = lag + 1 {
      let prod = mat_mul(fit.coefs[lag - 1], phi[h - lag])
      for i = 0; i < k; i = i + 1 {
        for j = 0; j < k; j = j + 1 {
          mat[i][j] += prod[i][j]
        }
      }
    }
    phi.push(mat)
  }
  phi
}

///|
fn sym_jacobi_eigvals(mat : Array[Array[Double]]) -> Array[Double] {
  let n = mat.length()
  let a = Array::makei(n, fn(i) { mat[i].copy() })
  for _ in 0..<(50 * n * n) {
    let mut p = 0
    let mut q = 1
    let mut max_off = 0.0
    for i = 0; i < n; i = i + 1 {
      for j = i + 1; j < n; j = j + 1 {
        let v = a[i][j].abs()
        if v > max_off {
          max_off = v
          p = i
          q = j
        }
      }
    }
    if max_off < 1.0e-12 {
      break
    }
    let diff = a[q][q] - a[p][p]
    let t = if diff.abs() < 1.0e-15 {
      1.0
    } else {
      let phi = diff / (2.0 * a[p][q])
      let sgn = if phi < 0.0 { -1.0 } else { 1.0 }
      sgn / (phi.abs() + (1.0 + phi * phi).sqrt())
    }
    let c = 1.0 / (1.0 + t * t).sqrt()
    let s = t * c
    let app = a[p][p]
    let aqq = a[q][q]
    let apq = a[p][q]
    a[p][p] = c * c * app - 2.0 * s * c * apq + s * s * aqq
    a[q][q] = s * s * app + 2.0 * s * c * apq + c * c * aqq
    a[p][q] = 0.0
    a[q][p] = 0.0
    for i = 0; i < n; i = i + 1 {
      if i != p && i != q {
        let aip = a[i][p]
        let aiq = a[i][q]
        a[i][p] = c * aip - s * aiq
        a[p][i] = a[i][p]
        a[i][q] = s * aip + c * aiq
        a[q][i] = a[i][q]
      }
    }
  }
  let eigs = Array::makei(n, fn(i) { a[i][i] })
  eigs.sort_by(fn(x, y) { y.compare(x) })
  eigs
}

///|
fn mat_inv_chol_lower(mat : Array[Array[Double]]) -> Array[Array[Double]] {
  let n = mat.length()
  let l = Array::makei(n, fn(_) { Array::make(n, 0.0) })
  for i = 0; i < n; i = i + 1 {
    for j = 0; j <= i; j = j + 1 {
      let mut s = mat[i][j]
      for k = 0; k < j; k = k + 1 {
        s -= l[i][k] * l[j][k]
      }
      if i == j {
        l[i][j] = s.max(1.0e-12).sqrt()
      } else {
        l[i][j] = s / l[j][j]
      }
    }
  }
  let linv = Array::makei(n, fn(_) { Array::make(n, 0.0) })
  for i = 0; i < n; i = i + 1 {
    linv[i][i] = 1.0 / l[i][i]
    for j = 0; j < i; j = j + 1 {
      let mut s = 0.0
      for k = j; k < i; k = k + 1 {
        s -= l[i][k] * linv[k][j]
      }
      linv[i][j] = s / l[i][i]
    }
  }
  linv
}

///|
fn mat_transpose(m : Array[Array[Double]]) -> Array[Array[Double]] {
  let r = m.length()
  let c = m[0].length()
  Array::makei(c, fn(j) { Array::makei(r, fn(i) { m[i][j] }) })
}

///|
/// Multivariate Johansen cointegration trace test (rank `r = 0`) using canonical correlation eigenvalues.
pub fn johansen_test(
  data : Array[Array[Double]],
  lag~ : Int32 = 1,
) -> @spec.TestResult raise @spec.Refused {
  let t_all = data.length()
  if lag < 1 || t_all < lag + 10 {
    raise @spec.InsufficientData(need=lag + 10, got=t_all)
  }
  let k = data[0].length()
  if k < 2 {
    raise @spec.InvalidParam("johansen_test requires at least 2 series")
  }
  // Build dy_t and y_{t-1} residuals orthogonalized against constant and lagged dy.
  let n = t_all - lag
  let m = 1 + (lag - 1) * k
  let dy = Array::makei(n, fn(i) {
    let ti = i + lag
    Array::makei(k, fn(j) { data[ti][j] - data[ti - 1][j] })
  })
  let yl = Array::makei(n, fn(i) {
    let ti = i + lag - 1
    Array::makei(k, fn(j) { data[ti][j] })
  })
  let z = Array::makei(n, fn(i) {
    let ti = i + lag
    let row : Array[Double] = [1.0]
    for l = 1; l < lag; l = l + 1 {
      for j = 0; j < k; j = j + 1 {
        row.push(data[ti - l][j] - data[ti - l - 1][j])
      }
    }
    row
  })
  let ztz = Array::makei(m, fn(_) { Array::make(m, 0.0) })
  for i = 0; i < n; i = i + 1 {
    for a = 0; a < m; a = a + 1 {
      for b = 0; b < m; b = b + 1 {
        ztz[a][b] += z[i][a] * z[i][b]
      }
    }
  }
  for a = 0; a < m; a = a + 1 {
    ztz[a][a] += 1.0e-9
  }
  let (ztz_inv, _) = mat_inv_det(ztz)
  let r0 = Array::makei(n, fn(i) { dy[i].copy() })
  let r1 = Array::makei(n, fn(i) { yl[i].copy() })
  for j = 0; j < k; j = j + 1 {
    let zt_dy = Array::make(m, 0.0)
    let zt_yl = Array::make(m, 0.0)
    for i = 0; i < n; i = i + 1 {
      for a = 0; a < m; a = a + 1 {
        zt_dy[a] += z[i][a] * dy[i][j]
        zt_yl[a] += z[i][a] * yl[i][j]
      }
    }
    let b0 = mat_vec(ztz_inv, zt_dy)
    let b1 = mat_vec(ztz_inv, zt_yl)
    for i = 0; i < n; i = i + 1 {
      let mut p0 = 0.0
      let mut p1 = 0.0
      for a = 0; a < m; a = a + 1 {
        p0 += z[i][a] * b0[a]
        p1 += z[i][a] * b1[a]
      }
      r0[i][j] -= p0
      r1[i][j] -= p1
    }
  }
  let s00 = Array::makei(k, fn(_) { Array::make(k, 0.0) })
  let s11 = Array::makei(k, fn(_) { Array::make(k, 0.0) })
  let s01 = Array::makei(k, fn(_) { Array::make(k, 0.0) })
  let nf = n.to_double()
  for i = 0; i < n; i = i + 1 {
    for a = 0; a < k; a = a + 1 {
      for b = 0; b < k; b = b + 1 {
        s00[a][b] += r0[i][a] * r0[i][b] / nf
        s11[a][b] += r1[i][a] * r1[i][b] / nf
        s01[a][b] += r0[i][a] * r1[i][b] / nf
      }
    }
  }
  for a = 0; a < k; a = a + 1 {
    s00[a][a] += 1.0e-9
    s11[a][a] += 1.0e-9
  }
  let (s11_inv, _) = mat_inv_det(s11)
  let l00_inv = mat_inv_chol_lower(s00)
  let tmp = mat_mul(mat_mul(s01, s11_inv), mat_transpose(s01))
  let sym = mat_mul(mat_mul(l00_inv, tmp), mat_transpose(l00_inv))
  let eigs = sym_jacobi_eigvals(sym)
  let mut trace_stat = 0.0
  for lam in eigs {
    let lc = lam.clamp(min=0.0, max=1.0 - 1.0e-12)
    trace_stat -= nf * @math.ln(1.0 - lc)
  }
  // Chi-squared upper-tail approximation scaled to Johansen rank-0 trace distribution (df = k^2).
  let df = (k * k).to_double()
  let p_val = @dist.ChiSquared::new(df).sf(trace_stat.max(0.0))
  {
    test_name: "johansen_trace",
    stat: trace_stat,
    p_value: p_val,
    df: Some(df),
    ci: None,
    effect: Some(eigs[0].clamp(min=0.0, max=1.0)),
  }
}
