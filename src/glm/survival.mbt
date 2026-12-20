///|
/// Non-parametric Kaplan-Meier survival curve estimate with Greenwood standard errors.
#derive(Eq, @debug.Debug)
pub struct KaplanMeierFit {
  times : Array[Double]
  survival : Array[Double]
  se : Array[Double]
  n_at_risk : Array[Int32]
  n_events : Array[Int32]
}

///|
/// Estimate the Kaplan-Meier product-limit survival curve for right-censored observations.
pub fn kaplan_meier(
  times : ArrayView[Double],
  events : ArrayView[Bool],
) -> KaplanMeierFit raise @spec.Refused {
  let n = times.length()
  @spec.check_finite_array(times, 1)
  if events.length() != n {
    raise @spec.ShapeMismatch("times and events lengths must match")
  }
  let event_times : Array[Double] = []
  for i = 0; i < n; i = i + 1 {
    if times[i] < 0.0 {
      raise @spec.InvalidParam("survival times must be non-negative")
    }
    if events[i] {
      event_times.push(times[i])
    }
  }
  event_times.sort()
  let uniq : Array[Double] = []
  for t in event_times {
    if uniq.is_empty() || uniq[uniq.length() - 1] != t {
      uniq.push(t)
    }
  }
  let out_t : Array[Double] = []
  let out_s : Array[Double] = []
  let out_se : Array[Double] = []
  let out_r : Array[Int32] = []
  let out_d : Array[Int32] = []
  let mut surv = 1.0
  let mut greenwood_sum = 0.0
  for ut in uniq {
    let mut at_risk = 0
    let mut d = 0
    for i = 0; i < n; i = i + 1 {
      if times[i] >= ut {
        at_risk = at_risk + 1
        if times[i] == ut && events[i] {
          d = d + 1
        }
      }
    }
    let rf = at_risk.to_double()
    let df = d.to_double()
    surv = surv * (1.0 - df / rf)
    if at_risk > d {
      greenwood_sum += df / (rf * (rf - df))
    }
    out_t.push(ut)
    out_s.push(surv)
    out_se.push(surv * greenwood_sum.sqrt())
    out_r.push(at_risk)
    out_d.push(d)
  }
  {
    times: out_t,
    survival: out_s,
    se: out_se,
    n_at_risk: out_r,
    n_events: out_d,
  }
}

///|
/// Evaluate the right-continuous Kaplan-Meier step survival probability at time `t`.
pub fn KaplanMeierFit::survival_at(self : KaplanMeierFit, t : Double) -> Double {
  let mut s = 1.0
  for i = 0; i < self.times.length(); i = i + 1 {
    if self.times[i] <= t {
      s = self.survival[i]
    } else {
      break
    }
  }
  s
}

///|
/// Return the median survival time (earliest time with `S(t) <= 0.5`), or `None` if unreached.
pub fn KaplanMeierFit::median_survival(self : KaplanMeierFit) -> Double? {
  for i = 0; i < self.times.length(); i = i + 1 {
    if self.survival[i] <= 0.5 {
      return Some(self.times[i])
    }
  }
  None
}

///|
/// Non-parametric Nelson-Aalen cumulative hazard estimate with Aalen standard errors.
#derive(Eq, @debug.Debug)
pub struct NelsonAalenFit {
  times : Array[Double]
  cum_hazard : Array[Double]
  se : Array[Double]
}

///|
/// Estimate the Nelson-Aalen cumulative hazard function for right-censored observations.
pub fn nelson_aalen(
  times : ArrayView[Double],
  events : ArrayView[Bool],
) -> NelsonAalenFit raise @spec.Refused {
  let km = kaplan_meier(times, events)
  let out_h : Array[Double] = Array(capacity=km.times.length())
  let out_se : Array[Double] = Array(capacity=km.times.length())
  let mut h = 0.0
  let mut var_h = 0.0
  for i = 0; i < km.times.length(); i = i + 1 {
    let d = km.n_events[i].to_double()
    let r = km.n_at_risk[i].to_double()
    h += d / r
    var_h += d / (r * r)
    out_h.push(h)
    out_se.push(var_h.sqrt())
  }
  { times: km.times, cum_hazard: out_h, se: out_se, }
}

///|
/// Fitted Cox proportional hazards regression model estimated via Breslow partial likelihood.
#derive(Eq, @debug.Debug)
pub struct CoxPhFit {
  params : Array[Double]
  se : Array[Double]
  z_stats : Array[Double]
  p_values : Array[Double]
  log_lik : Double
  concordance : Double
  converged : Bool
  iters : Int32
}

///|
fn solve_spd_and_inv(
  info : Array[Double],
  rhs : Array[Double],
  k : Int32,
) -> (Array[Double], Array[Double]) raise @spec.Refused {
  let a_arr = @moonvec.array(info) catch {
    _ => raise @spec.SingularMatrix("cannot pack information matrix")
  }
  let a_mat = @moonvec.reshape(a_arr, [k, k]) catch {
    _ => raise @spec.SingularMatrix("cannot reshape information matrix")
  }
  let b_vec = @moonvec.array(rhs) catch {
    _ => raise @spec.SingularMatrix("cannot pack gradient vector")
  }
  let sol = @linalg.solve(a_mat, b_vec) catch {
    _ => raise @spec.SingularMatrix("singular survival information matrix")
  }
  let inv_m = @linalg.inv(a_mat) catch {
    _ => raise @spec.SingularMatrix("cannot invert survival information matrix")
  }
  let step = sol.to_doubles() catch {
    _ => raise @spec.SingularMatrix("solve to_doubles failed")
  }
  let inv_flat = inv_m.to_doubles() catch {
    _ => raise @spec.SingularMatrix("inv to_doubles failed")
  }
  (step, inv_flat)
}

///|
fn cox_eval(
  x : Array[Array[Double]],
  times : ArrayView[Double],
  events : ArrayView[Bool],
  uniq_t : Array[Double],
  beta : Array[Double],
) -> (Double, Array[Double], Array[Double]) {
  let n = x.length()
  let k = beta.length()
  let eta = Array::make(n, 0.0)
  let mut max_eta = -1.0e300
  for i = 0; i < n; i = i + 1 {
    let mut e = 0.0
    for j = 0; j < k; j = j + 1 {
      e += x[i][j] * beta[j]
    }
    eta[i] = e
    if e > max_eta {
      max_eta = e
    }
  }
  let risk = Array::makei(n, fn(i) { @math.exp(eta[i] - max_eta) })
  let mut ll = 0.0
  let grad = Array::make(k, 0.0)
  let info = Array::make(k * k, 0.0)
  for ut in uniq_t {
    let mut d = 0.0
    let mut s0 = 0.0
    let s1 = Array::make(k, 0.0)
    let s2 = Array::make(k * k, 0.0)
    for i = 0; i < n; i = i + 1 {
      if times[i] >= ut {
        let ri = risk[i]
        s0 += ri
        let row = x[i]
        for a = 0; a < k; a = a + 1 {
          s1[a] += ri * row[a]
          for b = 0; b < k; b = b + 1 {
            s2[a * k + b] += ri * row[a] * row[b]
          }
        }
        if times[i] == ut && events[i] {
          d += 1.0
          ll += eta[i] - max_eta
          for a = 0; a < k; a = a + 1 {
            grad[a] += row[a]
          }
        }
      }
    }
    if d > 0.0 && s0 > 0.0 {
      ll -= d * @math.ln(s0)
      for a = 0; a < k; a = a + 1 {
        let mean_a = s1[a] / s0
        grad[a] -= d * mean_a
        for b = 0; b < k; b = b + 1 {
          let mean_b = s1[b] / s0
          info[a * k + b] += d * (s2[a * k + b] / s0 - mean_a * mean_b)
        }
      }
    }
  }
  (ll, grad, info)
}

///|
fn survival_concordance(
  times : ArrayView[Double],
  events : ArrayView[Bool],
  risks : ArrayView[Double],
) -> Double {
  let n = times.length()
  let mut conc = 0.0
  let mut comp = 0.0
  for i = 0; i < n; i = i + 1 {
    for j = i + 1; j < n; j = j + 1 {
      if times[i] < times[j] && events[i] {
        comp += 1.0
        if risks[i] > risks[j] {
          conc += 1.0
        } else if risks[i] == risks[j] {
          conc += 0.5
        }
      } else if times[j] < times[i] && events[j] {
        comp += 1.0
        if risks[j] > risks[i] {
          conc += 1.0
        } else if risks[i] == risks[j] {
          conc += 0.5
        }
      } else if times[i] == times[j] && events[i] && events[j] {
        comp += 1.0
        if risks[i] == risks[j] {
          conc += 1.0
        } else {
          conc += 0.5
        }
      }
    }
  }
  if comp > 0.0 {
    conc / comp
  } else {
    0.5
  }
}

///|
/// Fit a Cox proportional hazards model by Newton-Raphson with backtracking line search.
pub fn fit_cox_ph(
  x : Array[Array[Double]],
  times : ArrayView[Double],
  events : ArrayView[Bool],
  max_iter~ : Int32 = 50,
  tol~ : Double = 1.0e-8,
) -> CoxPhFit raise @spec.Refused {
  let (_, n, k) = mat_from_rows(x)
  @spec.check_finite_array(times, 2)
  if times.length() != n || events.length() != n {
    raise @spec.ShapeMismatch("x, times, and events row counts must match")
  }
  let ev_t : Array[Double] = []
  for i = 0; i < n; i = i + 1 {
    if events[i] {
      ev_t.push(times[i])
    }
  }
  if ev_t.is_empty() {
    raise @spec.InvalidParam("fit_cox_ph requires at least one observed event")
  }
  ev_t.sort()
  let uniq_t : Array[Double] = []
  for t in ev_t {
    if uniq_t.is_empty() || uniq_t[uniq_t.length() - 1] != t {
      uniq_t.push(t)
    }
  }
  let mut beta = Array::make(k, 0.0)
  let mut converged = false
  let mut iters = 0
  let mut last_ll = 0.0
  let mut last_inv = Array::make(k * k, 0.0)
  for iter = 1; iter <= max_iter; iter = iter + 1 {
    iters = iter
    let (ll, grad, info) = cox_eval(x, times, events, uniq_t, beta)
    last_ll = ll
    for j = 0; j < k; j = j + 1 {
      info[j * k + j] += 1.0e-10
    }
    let (step, inv_m) = solve_spd_and_inv(info, grad, k)
    last_inv = inv_m
    let mut max_step = 0.0
    for j = 0; j < k; j = j + 1 {
      let a = step[j].abs()
      if a > max_step {
        max_step = a
      }
    }
    let mut alpha = 1.0
    let mut accepted = false
    for _ls = 0; _ls < 20; _ls = _ls + 1 {
      let cand = Array::makei(k, fn(j) { beta[j] + alpha * step[j] })
      let (cand_ll, _, _) = cox_eval(x, times, events, uniq_t, cand)
      if cand_ll >= ll - 1.0e-12 && !cand_ll.is_nan() && !cand_ll.is_inf() {
        beta = cand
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
  let se = Array::make(k, 0.0)
  let z_stats = Array::make(k, 0.0)
  let p_values = Array::make(k, 0.0)
  let norm = @dist.Normal::new()
  for j = 0; j < k; j = j + 1 {
    se[j] = @cmp.maximum(0.0, last_inv[j * k + j]).sqrt()
    let zs = if se[j] > 0.0 { beta[j] / se[j] } else { 0.0 }
    z_stats[j] = zs
    let c = norm.cdf(zs)
    p_values[j] = 2.0 * @cmp.minimum(c, 1.0 - c)
  }
  let risks = Array::makei(n, fn(i) {
    let mut e = 0.0
    for j = 0; j < k; j = j + 1 {
      e += x[i][j] * beta[j]
    }
    @math.exp(e)
  })
  {
    params: beta,
    se,
    z_stats,
    p_values,
    log_lik: last_ll,
    concordance: survival_concordance(times, events, risks[:]),
    converged,
    iters,
  }
}

///|
/// Predict relative hazard scores `exp(X * beta)` for new covariate rows.
pub fn CoxPhFit::predict_risk(
  self : CoxPhFit,
  x : Array[Array[Double]],
) -> Array[Double] raise @spec.Refused {
  let k = self.params.length()
  let out : Array[Double] = Array(capacity=x.length())
  for row in x {
    if row.length() != k {
      raise @spec.ShapeMismatch("feature row width mismatch")
    }
    let mut e = 0.0
    for j = 0; j < k; j = j + 1 {
      e += row[j] * self.params[j]
    }
    out.push(@math.exp(e))
  }
  out
}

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
