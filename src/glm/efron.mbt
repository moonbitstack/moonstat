///|
/// Tie-handling approximation for Cox partial likelihood.
#derive(Eq, @debug.Debug)
pub(all) enum TieMethod {
  Breslow
  Efron
}

///|
fn cox_efron_eval(
  x : Array[Array[Double]],
  durations : ArrayView[Double],
  events : ArrayView[Int32],
  beta : ArrayView[Double],
) -> (Double, Array[Double], Array[Array[Double]]) {
  let n = durations.length()
  let p = beta.length()
  let idx = Array::makei(n, fn(i) { i })
  idx.sort_by(fn(a, b) { durations[b].compare(durations[a]) })
  let exp_eta = Array::makei(n, fn(i) {
    let mut eta = 0.0
    for j = 0; j < p; j = j + 1 {
      eta += x[i][j] * beta[j]
    }
    @math.exp(eta.clamp(min=-30.0, max=30.0))
  })
  let mut ll = 0.0
  let grad = Array::make(p, 0.0)
  let info = Array::makei(p, fn(_) { Array::make(p, 0.0) })
  let mut s0 = 0.0
  let s1 = Array::make(p, 0.0)
  let s2 = Array::makei(p, fn(_) { Array::make(p, 0.0) })
  let mut i = 0
  while i < n {
    let t = durations[idx[i]]
    let mut d0 = 0.0
    let d1 = Array::make(p, 0.0)
    let d2 = Array::makei(p, fn(_) { Array::make(p, 0.0) })
    let mut m = 0
    while i < n && durations[idx[i]] == t {
      let r = idx[i]
      let w = exp_eta[r]
      s0 += w
      for j = 0; j < p; j = j + 1 {
        let wj = w * x[r][j]
        s1[j] += wj
        for k = 0; k < p; k = k + 1 {
          s2[j][k] += wj * x[r][k]
        }
      }
      if events[r] != 0 {
        m += 1
        d0 += w
        let mut eta = 0.0
        for j = 0; j < p; j = j + 1 {
          eta += x[r][j] * beta[j]
          grad[j] += x[r][j]
          let wj = w * x[r][j]
          d1[j] += wj
          for k = 0; k < p; k = k + 1 {
            d2[j][k] += wj * x[r][k]
          }
        }
        ll += eta
      }
      i += 1
    }
    if m > 0 {
      for l = 0; l < m; l = l + 1 {
        let frac = l.to_double() / m.to_double()
        let denom = (s0 - frac * d0).max(1.0e-15)
        ll -= @math.ln(denom)
        for j = 0; j < p; j = j + 1 {
          let num1 = s1[j] - frac * d1[j]
          let mean_j = num1 / denom
          grad[j] -= mean_j
          for k = 0; k < p; k = k + 1 {
            let num2 = s2[j][k] - frac * d2[j][k]
            info[j][k] += num2 / denom - mean_j * (s1[k] - frac * d1[k]) / denom
          }
        }
      }
    }
  }
  (ll, grad, info)
}

///|
/// Fits Cox proportional hazards regression with Efron tie approximation.
pub fn fit_cox_efron(
  x : Array[Array[Double]],
  durations : ArrayView[Double],
  events : ArrayView[Int32],
  max_iter~ : Int32 = 50,
  tol~ : Double = 1.0e-8,
) -> CoxPhFit raise @spec.Refused {
  let n = durations.length()
  if n == 0 || x.length() != n || events.length() != n {
    raise @spec.ShapeMismatch(
      "x, durations, and events must have equal non-zero length",
    )
  }
  let p = x[0].length()
  let beta = Array::make(p, 0.0)
  let (null_ll, _, _) = cox_efron_eval(x, durations, events, beta[:])
  let mut ll = null_ll
  let mut converged = false
  let mut iters = 0
  let mut inv_info = Array::make(p * p, 0.0)
  for iter = 0; iter < max_iter; iter = iter + 1 {
    iters = iter + 1
    let (cur_ll, grad, info) = cox_efron_eval(x, durations, events, beta[:])
    ll = cur_ll
    let info_flat = Array::makei(p * p, fn(idx) { info[idx / p][idx % p] })
    let (step, inv) = solve_spd_and_inv(info_flat, grad, p)
    inv_info = inv
    let mut max_step = 0.0
    for j = 0; j < p; j = j + 1 {
      beta[j] += step[j]
      if step[j].abs() > max_step {
        max_step = step[j].abs()
      }
    }
    if max_step < tol {
      converged = true
      break
    }
  }
  let norm = @dist.Normal::new()
  let se = Array::makei(p, fn(j) { inv_info[j * p + j].max(0.0).sqrt() })
  let z_stats = Array::makei(p, fn(j) {
    if se[j] <= 0.0 {
      0.0
    } else {
      beta[j] / se[j]
    }
  })
  let p_values = Array::makei(p, fn(j) { 2.0 * norm.sf(z_stats[j].abs()) })
  let scores = Array::makei(n, fn(i) {
    let mut s = 0.0
    for j = 0; j < p; j = j + 1 {
      s += x[i][j] * beta[j]
    }
    s
  })
  let ev_bool = Array::makei(n, fn(i) { events[i] != 0 })
  {
    params: beta,
    se,
    z_stats,
    p_values,
    log_lik: ll,
    concordance: survival_concordance(durations, ev_bool[:], scores[:]),
    converged,
    iters,
  }
}

///|
/// Tests proportional hazards assumption via scaled Schoenfeld residual correlation with rank(time).
pub fn check_ph_assumption(
  fit : CoxPhFit,
  x : Array[Array[Double]],
  durations : ArrayView[Double],
  events : ArrayView[Int32],
) -> Array[@spec.TestResult] raise @spec.Refused {
  let n = durations.length()
  let p = fit.params.length()
  let idx = Array::makei(n, fn(i) { i })
  idx.sort_by(fn(a, b) { durations[b].compare(durations[a]) })
  let ev_times : Array[Double] = []
  let resid_cols = Array::makei(p, fn(_) { [] })
  let mut s0 = 0.0
  let s1 = Array::make(p, 0.0)
  for i = 0; i < n; i = i + 1 {
    let r = idx[i]
    let mut eta = 0.0
    for j = 0; j < p; j = j + 1 {
      eta += x[r][j] * fit.params[j]
    }
    let w = @math.exp(eta.clamp(min=-30.0, max=30.0))
    s0 += w
    for j = 0; j < p; j = j + 1 {
      s1[j] += w * x[r][j]
    }
    if events[r] != 0 {
      ev_times.push(durations[r])
      for j = 0; j < p; j = j + 1 {
        resid_cols[j].push(x[r][j] - s1[j] / s0)
      }
    }
  }
  let m = ev_times.length()
  if m < 4 {
    raise @spec.InsufficientData(need=4, got=m)
  }
  let t_ranks = @spec.ranks(ev_times[:])
  let results : Array[@spec.TestResult] = []
  for j = 0; j < p; j = j + 1 {
    let r = @spec.correlation(t_ranks[:], resid_cols[j][:])
    let chi2 = (m - 2).to_double() * r * r
    let p_val = @dist.ChiSquared::new(1.0).sf(chi2)
    results.push({
      test_name: "schoenfeld_ph",
      stat: chi2,
      p_value: p_val,
      df: Some(1.0),
      ci: None,
      effect: Some(r),
    })
  }
  results
}

///|
/// Stratified Cox proportional hazards regression summing partial log-likelihoods across `strata`.
pub fn fit_cox_stratified(
  x : Array[Array[Double]],
  durations : ArrayView[Double],
  events : ArrayView[Int32],
  strata : ArrayView[Int32],
  ties~ : TieMethod = Efron,
  max_iter~ : Int32 = 50,
  tol~ : Double = 1.0e-8,
) -> CoxPhFit raise @spec.Refused {
  let n = durations.length()
  if n == 0 || x.length() != n || events.length() != n || strata.length() != n {
    raise @spec.ShapeMismatch(
      "x, durations, events, and strata must have equal non-zero length",
    )
  }
  let p = x[0].length()
  let groups : Map[Int32, Array[Int32]] = Map([])
  let order : Array[Int32] = []
  for i = 0; i < n; i = i + 1 {
    let s = strata[i]
    match groups.get(s) {
      Some(arr) => arr.push(i)
      None => {
        groups[s] = [i]
        order.push(s)
      }
    }
  }
  let beta = Array::make(p, 0.0)
  let eval_all = fn(
    b : Array[Double],
  ) -> (Double, Array[Double], Array[Array[Double]]) {
    let mut ll = 0.0
    let grad = Array::make(p, 0.0)
    let info = Array::makei(p, fn(_) { Array::make(p, 0.0) })
    for s in order {
      let idxs = groups[s]
      let sub_x = Array::makei(idxs.length(), fn(k) { x[idxs[k]] })
      let sub_t = Array::makei(idxs.length(), fn(k) { durations[idxs[k]] })
      let sub_e = Array::makei(idxs.length(), fn(k) { events[idxs[k]] })
      let (sll, sg, si) = match ties {
        Efron => cox_efron_eval(sub_x, sub_t[:], sub_e[:], b[:])
        Breslow => {
          let sub_ev_b = Array::makei(sub_e.length(), fn(k) { sub_e[k] != 0 })
          let ev_t : Array[Double] = []
          for k = 0; k < sub_e.length(); k = k + 1 {
            if sub_ev_b[k] {
              ev_t.push(sub_t[k])
            }
          }
          ev_t.sort()
          let uniq_t : Array[Double] = []
          for tv in ev_t {
            if uniq_t.is_empty() || uniq_t[uniq_t.length() - 1] != tv {
              uniq_t.push(tv)
            }
          }
          let (bll, bg, bi_flat) = cox_eval(
            sub_x,
            sub_t[:],
            sub_ev_b[:],
            uniq_t,
            b,
          )
          let bi = Array::makei(p, fn(r) {
            Array::makei(p, fn(c) { bi_flat[r * p + c] })
          })
          (bll, bg, bi)
        }
      }
      ll += sll
      for j = 0; j < p; j = j + 1 {
        grad[j] += sg[j]
        for k = 0; k < p; k = k + 1 {
          info[j][k] += si[j][k]
        }
      }
    }
    (ll, grad, info)
  }
  let mut ll = 0.0
  let mut converged = false
  let mut iters = 0
  let mut inv_info = Array::make(p * p, 0.0)
  for iter = 0; iter < max_iter; iter = iter + 1 {
    iters = iter + 1
    let (cur_ll, grad, info) = eval_all(beta)
    ll = cur_ll
    let info_flat = Array::makei(p * p, fn(idx) {
      let r = idx / p
      let c = idx % p
      if r == c {
        info[r][c] + 1.0e-10
      } else {
        info[r][c]
      }
    })
    let (step, inv) = solve_spd_and_inv(info_flat, grad, p)
    inv_info = inv
    let mut max_step = 0.0
    for j = 0; j < p; j = j + 1 {
      beta[j] += step[j]
      if step[j].abs() > max_step {
        max_step = step[j].abs()
      }
    }
    if max_step < tol {
      converged = true
      break
    }
  }
  let norm = @dist.Normal::new()
  let se = Array::makei(p, fn(j) { inv_info[j * p + j].max(0.0).sqrt() })
  let z_stats = Array::makei(p, fn(j) {
    if se[j] <= 0.0 {
      0.0
    } else {
      beta[j] / se[j]
    }
  })
  let p_values = Array::makei(p, fn(j) { 2.0 * norm.sf(z_stats[j].abs()) })
  let scores = Array::makei(n, fn(i) {
    let mut s = 0.0
    for j = 0; j < p; j = j + 1 {
      s += x[i][j] * beta[j]
    }
    s
  })
  let ev_bool = Array::makei(n, fn(i) { events[i] != 0 })
  {
    params: beta,
    se,
    z_stats,
    p_values,
    log_lik: ll,
    concordance: survival_concordance(durations, ev_bool[:], scores[:]),
    converged,
    iters,
  }
}
