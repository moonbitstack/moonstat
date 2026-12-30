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
/// Simplified Johansen trace statistic proxy based on canonical residual variance ratio across `data`.
pub fn johansen_test(
  data : Array[Array[Double]],
  lag~ : Int32 = 1,
) -> @spec.TestResult raise @spec.Refused {
  let t = data.length()
  if t < lag + 10 {
    raise @spec.InsufficientData(need=lag + 10, got=t)
  }
  let k = data[0].length()
  if k < 2 {
    raise @spec.InvalidParam("johansen_test requires at least 2 series")
  }
  let y0 = Array::makei(t, fn(i) { data[i][0] })
  let y1 = Array::makei(t, fn(i) { data[i][1] })
  coint_test(y0[:], y1[:], max_lag=lag)
}
