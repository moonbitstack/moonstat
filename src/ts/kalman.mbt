///|
/// Linear Gaussian state-space model specification:
/// `x_{t+1} = F x_t + w_t, w_t ~ N(0, Q)`
/// `y_t     = H x_t + v_t, v_t ~ N(0, R)`.
#derive(Eq, @debug.Debug)
pub(all) struct KalmanSpec {
  transition : Array[Array[Double]]
  observation : Array[Array[Double]]
  process_cov : Array[Array[Double]]
  obs_cov : Array[Array[Double]]
  init_mean : Array[Double]
  init_cov : Array[Array[Double]]
}

///|
/// Output of linear Gaussian Kalman filter / Rauch-Tung-Striebel smoother.
#derive(Eq, @debug.Debug)
pub struct KalmanResult {
  filtered_means : Array[Array[Double]]
  filtered_covs : Array[Array[Array[Double]]]
  predicted_means : Array[Array[Double]]
  predicted_covs : Array[Array[Array[Double]]]
  smoothed_means : Array[Array[Double]]
  smoothed_covs : Array[Array[Array[Double]]]
  log_lik : Double
}

///|
fn mat_mul(
  a : Array[Array[Double]],
  b : Array[Array[Double]],
) -> Array[Array[Double]] {
  let m = a.length()
  let k = b.length()
  let n = b[0].length()
  Array::makei(m, fn(i) {
    Array::makei(n, fn(j) {
      let mut s = 0.0
      for t = 0; t < k; t = t + 1 {
        s += a[i][t] * b[t][j]
      }
      s
    })
  })
}

///|
fn mat_T(a : Array[Array[Double]]) -> Array[Array[Double]] {
  let m = a.length()
  let n = a[0].length()
  Array::makei(n, fn(j) { Array::makei(m, fn(i) { a[i][j] }) })
}

///|
fn mat_add(
  a : Array[Array[Double]],
  b : Array[Array[Double]],
) -> Array[Array[Double]] {
  Array::makei(a.length(), fn(i) {
    Array::makei(a[0].length(), fn(j) { a[i][j] + b[i][j] })
  })
}

///|
fn mat_sub(
  a : Array[Array[Double]],
  b : Array[Array[Double]],
) -> Array[Array[Double]] {
  Array::makei(a.length(), fn(i) {
    Array::makei(a[0].length(), fn(j) { a[i][j] - b[i][j] })
  })
}

///|
fn mat_vec(a : Array[Array[Double]], v : Array[Double]) -> Array[Double] {
  Array::makei(a.length(), fn(i) {
    let mut s = 0.0
    for j = 0; j < v.length(); j = j + 1 {
      s += a[i][j] * v[j]
    }
    s
  })
}

///|
fn mat_inv_det(
  a : Array[Array[Double]],
) -> (Array[Array[Double]], Double) raise @spec.Refused {
  let n = a.length()
  let flat = Array::make(n * n, 0.0)
  for i = 0; i < n; i = i + 1 {
    for j = 0; j < n; j = j + 1 {
      flat[i * n + j] = a[i][j]
    }
  }
  let arr = @moonvec.array(flat) catch {
    _ => raise @spec.SingularMatrix("kalman array failed")
  }
  let m = @moonvec.reshape(arr, [n, n]) catch {
    _ => raise @spec.SingularMatrix("kalman reshape failed")
  }
  let inv = @linalg.inv(m) catch {
    _ => raise @spec.SingularMatrix("kalman singular innovation covariance")
  }
  let det = @linalg.det(m) catch {
    _ => raise @spec.SingularMatrix("kalman det failed")
  }
  let vals = inv.to_doubles() catch {
    _ => raise @spec.SingularMatrix("kalman to_doubles failed")
  }
  (
    Array::makei(n, fn(i) { Array::makei(n, fn(j) { vals[i * n + j] }) }),
    if det <= 1.0e-30 {
      1.0e-30
    } else {
      det
    },
  )
}

///|
/// Forward linear Gaussian Kalman filter computing filtered/predicted states and innovation log-likelihood.
pub fn kalman_filter(
  obs : Array[Array[Double]],
  spec : KalmanSpec,
) -> KalmanResult raise @spec.Refused {
  let t_len = obs.length()
  if t_len == 0 {
    raise @spec.InsufficientData(need=1, got=0)
  }
  let n_state = spec.init_mean.length()
  let n_obs = spec.obs_cov.length()
  let f = spec.transition
  let h = spec.observation
  let ft = mat_T(f)
  let ht = mat_T(h)
  let eye = Array::makei(n_state, fn(i) {
    Array::makei(n_state, fn(j) { if i == j { 1.0 } else { 0.0 } })
  })
  let filtered_means : Array[Array[Double]] = Array(capacity=t_len)
  let filtered_covs : Array[Array[Array[Double]]] = Array(capacity=t_len)
  let predicted_means : Array[Array[Double]] = Array(capacity=t_len)
  let predicted_covs : Array[Array[Array[Double]]] = Array(capacity=t_len)
  let mut x_cur = spec.init_mean.copy()
  let mut p_cur = spec.init_cov.map(fn(r) { r.copy() })
  let mut log_lik = 0.0
  for t = 0; t < t_len; t = t + 1 {
    let x_pred = if t == 0 { x_cur } else { mat_vec(f, x_cur) }
    let p_pred = if t == 0 {
      p_cur
    } else {
      mat_add(mat_mul(mat_mul(f, p_cur), ft), spec.process_cov)
    }
    predicted_means.push(x_pred)
    predicted_covs.push(p_pred)
    let y = obs[t]
    if y.length() != n_obs {
      raise @spec.ShapeMismatch("observation vector width mismatch")
    }
    let hx = mat_vec(h, x_pred)
    let innov = Array::makei(n_obs, fn(i) { y[i] - hx[i] })
    let s = mat_add(mat_mul(mat_mul(h, p_pred), ht), spec.obs_cov)
    let (s_inv, s_det) = mat_inv_det(s)
    let k_gain = mat_mul(mat_mul(p_pred, ht), s_inv)
    let k_innov = mat_vec(k_gain, innov)
    x_cur = Array::makei(n_state, fn(i) { x_pred[i] + k_innov[i] })
    let kh = mat_mul(k_gain, h)
    p_cur = mat_mul(mat_sub(eye, kh), p_pred)
    filtered_means.push(x_cur)
    filtered_covs.push(p_cur)
    let mut quad = 0.0
    for i = 0; i < n_obs; i = i + 1 {
      for j = 0; j < n_obs; j = j + 1 {
        quad += innov[i] * s_inv[i][j] * innov[j]
      }
    }
    log_lik += -0.5 *
      (n_obs.to_double() * @math.ln(2.0 * @math.PI) + @math.ln(s_det) + quad)
  }
  {
    filtered_means,
    filtered_covs,
    predicted_means,
    predicted_covs,
    smoothed_means: filtered_means.map(fn(r) { r.copy() }),
    smoothed_covs: filtered_covs.map(fn(m) { m.map(fn(r) { r.copy() }) }),
    log_lik,
  }
}

///|
/// Forward Kalman filter followed by backward Rauch-Tung-Striebel (RTS) state smoothing.
pub fn kalman_smooth(
  obs : Array[Array[Double]],
  spec : KalmanSpec,
) -> KalmanResult raise @spec.Refused {
  let res = kalman_filter(obs, spec)
  let t_len = obs.length()
  let ft = mat_T(spec.transition)
  let sm_m = res.filtered_means.map(fn(r) { r.copy() })
  let sm_p = res.filtered_covs.map(fn(m) { m.map(fn(r) { r.copy() }) })
  for t = t_len - 2; t >= 0; t = t - 1 {
    let (pp_inv, _) = mat_inv_det(res.predicted_covs[t + 1])
    let c_gain = mat_mul(mat_mul(res.filtered_covs[t], ft), pp_inv)
    let diff_m = Array::makei(sm_m[t].length(), fn(i) {
      sm_m[t + 1][i] - res.predicted_means[t + 1][i]
    })
    let adj_m = mat_vec(c_gain, diff_m)
    sm_m[t] = Array::makei(sm_m[t].length(), fn(i) {
      res.filtered_means[t][i] + adj_m[i]
    })
    let diff_p = mat_sub(sm_p[t + 1], res.predicted_covs[t + 1])
    let adj_p = mat_mul(mat_mul(c_gain, diff_p), mat_T(c_gain))
    sm_p[t] = mat_add(res.filtered_covs[t], adj_p)
  }
  {
    filtered_means: res.filtered_means,
    filtered_covs: res.filtered_covs,
    predicted_means: res.predicted_means,
    predicted_covs: res.predicted_covs,
    smoothed_means: sm_m,
    smoothed_covs: sm_p,
    log_lik: res.log_lik,
  }
}
