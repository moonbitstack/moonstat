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
