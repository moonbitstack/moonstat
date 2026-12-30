///|
/// Fitted Weibull Accelerated Failure Time (AFT) regression model via censored MLE.
#derive(Eq, @debug.Debug)
pub struct WeibullAftFit {
  params : Array[Double]
  scale : Double
  log_lik : Double
  converged : Bool
  iters : Int32
}

///|
fn weibull_eval(
  x : Array[Array[Double]],
  log_t : Array[Double],
  events : ArrayView[Bool],
  gamma : Array[Double],
  lam : Double,
) -> (Double, Array[Double], Array[Double]) {
  let n = x.length()
  let k = gamma.length()
  let dim = k + 1
  let mut ll = 0.0
  let grad = Array::make(dim, 0.0)
  let info = Array::make(dim * dim, 0.0)
  let ln_lam = @math.ln(lam)
  let inv_lam = 1.0 / lam
  let inv_lam2 = inv_lam * inv_lam
  for i = 0; i < n; i = i + 1 {
    let mut xg = 0.0
    for j = 0; j < k; j = j + 1 {
      xg += x[i][j] * gamma[j]
    }
    let z = lam * log_t[i] - xg
    let ez = @math.exp(@cmp.minimum(40.0, z))
    let ev = if events[i] { 1.0 } else { 0.0 }
    ll += ev * (ln_lam + z) - ez
    let d_gamma = ez - ev
    for a = 0; a < k; a = a + 1 {
      grad[a] += d_gamma * x[i][a]
      for b = 0; b < k; b = b + 1 {
        info[a * dim + b] += ez * x[i][a] * x[i][b]
      }
      let cross = -ez * x[i][a] * log_t[i]
      info[a * dim + k] += cross
      info[k * dim + a] += cross
    }
    grad[k] += ev * inv_lam + (ev - ez) * log_t[i]
    info[k * dim + k] += ev * inv_lam2 + ez * log_t[i] * log_t[i]
  }
  (ll, grad, info)
}

///|
/// Fit a right-censored Weibull AFT model using the globally concave `(gamma, lambda)` parameterization.
pub fn fit_weibull_aft(
  x : Array[Array[Double]],
  times : ArrayView[Double],
  events : ArrayView[Bool],
  max_iter~ : Int32 = 100,
  tol~ : Double = 1.0e-7,
) -> WeibullAftFit raise @spec.Refused {
  let (_, n, k) = mat_from_rows(x)
  @spec.check_finite_array(times, 2)
  if times.length() != n || events.length() != n {
    raise @spec.ShapeMismatch("x, times, and events row counts must match")
  }
  let log_t : Array[Double] = Array(capacity=n)
  let mut ev_count = 0
  for i = 0; i < n; i = i + 1 {
    if times[i] <= 0.0 {
      raise @spec.InvalidParam(
        "fit_weibull_aft requires strictly positive times",
      )
    }
    log_t.push(@math.ln(times[i]))
    if events[i] {
      ev_count = ev_count + 1
    }
  }
  if ev_count == 0 {
    raise @spec.InvalidParam(
      "fit_weibull_aft requires at least one observed event",
    )
  }
  let mut gamma = Array::make(k, 0.0)
  let mut lam = 1.0
  let mut converged = false
  let mut iters = 0
  let mut last_ll = 0.0
  let dim = k + 1
  for iter = 1; iter <= max_iter; iter = iter + 1 {
    iters = iter
    let (ll, grad, info) = weibull_eval(x, log_t, events, gamma, lam)
    last_ll = ll
    for j = 0; j < dim; j = j + 1 {
      info[j * dim + j] += 1.0e-10
    }
    let (step, _) = solve_spd_and_inv(info, grad, dim)
    let mut max_step = 0.0
    for j = 0; j < dim; j = j + 1 {
      let a = step[j].abs()
      if a > max_step {
        max_step = a
      }
    }
    let mut alpha = 1.0
    while lam + alpha * step[k] <= 1.0e-6 && alpha > 1.0e-8 {
      alpha = alpha * 0.5
    }
    let mut accepted = false
    for _ls = 0; _ls < 25; _ls = _ls + 1 {
      let cand_lam = lam + alpha * step[k]
      if cand_lam <= 1.0e-6 {
        alpha = alpha * 0.5
        continue
      }
      let cand_gamma = Array::makei(k, fn(j) { gamma[j] + alpha * step[j] })
      let (cand_ll, _, _) = weibull_eval(x, log_t, events, cand_gamma, cand_lam)
      if cand_ll >= ll - 1.0e-12 && !cand_ll.is_nan() && !cand_ll.is_inf() {
        gamma = cand_gamma
        lam = cand_lam
        last_ll = cand_ll
        accepted = true
        break
      }
      alpha = alpha * 0.5
    }
    if !accepted || max_step * alpha < tol {
      converged = max_step * alpha < tol
      break
    }
  }
  let scale = 1.0 / lam
  let params = Array::makei(k, fn(j) { gamma[j] * scale })
  { params, scale, log_lik: last_ll, converged, iters, }
}

///|
/// Right-censored log-normal Accelerated Failure Time (AFT) regression fit.
#derive(Eq, @debug.Debug)
pub(all) struct LogNormalAftFit {
  params : Array[Double]
  sigma : Double
  se : Array[Double]
  p_values : Array[Double]
  log_likelihood : Double
  converged : Bool
}

///|
/// Fits a log-normal AFT model via Newton-Raphson / IRLS on `log(duration)`.
pub fn fit_lognormal_aft(
  x : Array[Array[Double]],
  durations : ArrayView[Double],
  events : ArrayView[Int32],
  max_iter~ : Int32 = 100,
  tol~ : Double = 1.0e-7,
) -> LogNormalAftFit raise @spec.Refused {
  let n = durations.length()
  if n == 0 || x.length() != n || events.length() != n {
    raise @spec.ShapeMismatch(
      "x, durations, and events must have equal non-zero length",
    )
  }
  let log_t : Array[Double] = []
  for i = 0; i < n; i = i + 1 {
    if durations[i] <= 0.0 {
      raise @spec.InvalidParam("durations must be strictly positive")
    }
    log_t.push(@math.ln(durations[i]))
  }
  let mut fit = ols(x, log_t[:])
  let p = fit.params.length()
  let mut sigma = @spec.std(fit.residuals[:], ddof=p).max(1.0e-4)
  let norm = @dist.Normal::new()
  let mut converged = false
  let mut ll = @double.neg_infinity
  for _ in 0..<max_iter {
    let y_star = Array::make(n, 0.0)
    let mut new_ll = 0.0
    for i = 0; i < n; i = i + 1 {
      let eta = fit.fitted[i]
      let z = (log_t[i] - eta) / sigma
      if events[i] != 0 {
        y_star[i] = log_t[i]
        new_ll += norm.log_pdf(z) - @math.ln(sigma)
      } else {
        let sf = norm.sf(z).max(1.0e-15)
        let mills = norm.pdf(z) / sf
        y_star[i] = eta + sigma * mills
        new_ll += @math.ln(sf)
      }
    }
    let next_fit = ols(x, y_star[:])
    let mut ss = 0.0
    for i = 0; i < n; i = i + 1 {
      let r = y_star[i] - next_fit.fitted[i]
      ss += r * r
    }
    let next_sigma = (ss / n.to_double()).sqrt().max(1.0e-4)
    let delta = (new_ll - ll).abs()
    fit = next_fit
    sigma = next_sigma
    ll = new_ll
    if delta < tol {
      converged = true
      break
    }
  }
  {
    params: fit.params,
    sigma,
    se: fit.se,
    p_values: fit.p_values,
    log_likelihood: ll,
    converged,
  }
}
