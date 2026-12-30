///|
/// Open log-posterior contract decoupled from any automatic-differentiation backend.
pub(open) trait LogPosterior {
  fn dim(Self) -> Int32
  fn log_prob_grad(Self, ArrayView[Double]) -> (Double, Array[Double]) raise @spec.Refused
}

///|
/// Configuration for Hoffman-Gelman No-U-Turn Sampler (`nuts_sample`).
#derive(Eq, @debug.Debug)
pub(all) struct NutsConfig {
  num_samples : Int32
  num_warmup : Int32
  num_chains : Int32
  step_size : Double
  max_tree_depth : Int32
  target_accept : Double
}

///|
/// Default `NutsConfig` preset (`target_accept=0.8`, `max_tree_depth=10`).
pub fn NutsConfig::default() -> NutsConfig {
  {
    num_samples: 500,
    num_warmup: 500,
    num_chains: 4,
    step_size: 0.1,
    max_tree_depth: 10,
    target_accept: 0.8,
  }
}

///|
/// Result of multi-chain `nuts_sample` with chains `[chain][draw][dim]`.
#derive(Eq, @debug.Debug)
pub(all) struct NutsResult {
  chains : Array[Array[Array[Double]]]
  energies : Array[Array[Double]]
  step_sizes : Array[Double]
  divergences : Int32
  accept_rate : Double
}

///|
fn dot(a : ArrayView[Double], b : ArrayView[Double]) -> Double {
  let mut s = 0.0
  for i = 0; i < a.length(); i = i + 1 {
    s += a[i] * b[i]
  }
  s
}

///|
fn[P : LogPosterior] leapfrog(
  model : P,
  q : ArrayView[Double],
  p : ArrayView[Double],
  grad : ArrayView[Double],
  eps : Double,
  inv_mass : ArrayView[Double],
) -> (Array[Double], Array[Double], Double, Array[Double]) raise @spec.Refused {
  let d = q.length()
  let p_half = Array::makei(d, fn(i) { p[i] + 0.5 * eps * grad[i] })
  let q_new = Array::makei(d, fn(i) { q[i] + eps * inv_mass[i] * p_half[i] })
  let (lp_new, grad_new) = model.log_prob_grad(q_new[:])
  let p_new = Array::makei(d, fn(i) { p_half[i] + 0.5 * eps * grad_new[i] })
  (q_new, p_new, lp_new, grad_new)
}

///|
fn kinetic(p : ArrayView[Double], inv_mass : ArrayView[Double]) -> Double {
  let mut s = 0.0
  for i = 0; i < p.length(); i = i + 1 {
    s += 0.5 * inv_mass[i] * p[i] * p[i]
  }
  s
}

///|
fn is_uturn(
  q_minus : ArrayView[Double],
  q_plus : ArrayView[Double],
  p_minus : ArrayView[Double],
  p_plus : ArrayView[Double],
) -> Bool {
  let mut d_plus = 0.0
  let mut d_minus = 0.0
  for i = 0; i < q_plus.length(); i = i + 1 {
    let dq = q_plus[i] - q_minus[i]
    d_plus += dq * p_plus[i]
    d_minus += dq * p_minus[i]
  }
  d_plus < 0.0 || d_minus < 0.0
}

///|
fn[P : LogPosterior, R : @contract.Rng] build_tree(
  model : P,
  rng : R,
  q : Array[Double],
  p : Array[Double],
  grad : Array[Double],
  log_h0 : Double,
  v : Int32,
  depth : Int32,
  eps : Double,
  inv_mass : ArrayView[Double],
) -> (
  Array[Double],
  Array[Double],
  Array[Double],
  Array[Double],
  Array[Double],
  Array[Double],
  Array[Double],
  Double,
  Array[Double],
  Int32,
  Bool,
  Double,
  Int32,
) raise @spec.Refused {
  if depth == 0 {
    let (qn, pn, lpn, gn) = leapfrog(
      model,
      q[:],
      p[:],
      grad[:],
      v.to_double() * eps,
      inv_mass,
    )
    let hn = lpn - kinetic(pn[:], inv_mass)
    let dh = hn - log_h0
    let div = dh.is_nan() || dh < -1000.0
    let alpha = if div { 0.0 } else { @math.exp(dh).min(1.0) }
    let n_prime = if div { 0 } else { 1 }
    let lp_out = if lpn.is_nan() { @double.neg_infinity } else { lpn }
    return (qn, pn, gn, qn, pn, gn, qn, lp_out, gn, n_prime, !div, alpha, 1)
  }
  let (qm, pm, gm, qp, pp, gp, q1, lp1, g1, n1, s1, a1, na1) = build_tree(
    model,
    rng,
    q,
    p,
    grad,
    log_h0,
    v,
    depth - 1,
    eps,
    inv_mass,
  )
  let mut q_minus = qm
  let mut p_minus = pm
  let mut g_minus = gm
  let mut q_plus = qp
  let mut p_plus = pp
  let mut g_plus = gp
  let mut q_prop = q1
  let mut lp_prop = lp1
  let mut g_prop = g1
  let mut n_tot = n1
  let mut stop = s1
  let mut a_sum = a1
  let mut na_sum = na1
  if stop {
    let (qm2, pm2, gm2, qp2, pp2, gp2, q2, lp2, g2, n2, s2, a2, na2) = if v ==
      -1 {
      build_tree(
        model,
        rng,
        q_minus,
        p_minus,
        g_minus,
        log_h0,
        v,
        depth - 1,
        eps,
        inv_mass,
      )
    } else {
      build_tree(
        model,
        rng,
        q_plus,
        p_plus,
        g_plus,
        log_h0,
        v,
        depth - 1,
        eps,
        inv_mass,
      )
    }
    if v == -1 {
      q_minus = qm2
      p_minus = pm2
      g_minus = gm2
    } else {
      q_plus = qp2
      p_plus = pp2
      g_plus = gp2
    }
    let total_n = n_tot + n2
    if total_n > 0 {
      let u = @moonrand.uniform(rng, 0.0, 1.0)
      if u < n2.to_double() / total_n.to_double() {
        q_prop = q2
        lp_prop = lp2
        g_prop = g2
      }
    }
    n_tot = total_n
    stop = s2 && !is_uturn(q_minus[:], q_plus[:], p_minus[:], p_plus[:])
    a_sum += a2
    na_sum += na2
  }
  (
    q_minus, p_minus, g_minus, q_plus, p_plus, g_plus, q_prop, lp_prop, g_prop, n_tot,
    stop, a_sum, na_sum,
  )
}

///|
/// Samples from a `LogPosterior` with multi-chain NUTS, dual-averaging step-size adaptation, and diagonal mass warmup.
pub fn[P : LogPosterior, R : @contract.Rng] nuts_sample(
  model : P,
  init : ArrayView[Double],
  rng : R,
  config~ : NutsConfig = NutsConfig::default(),
) -> NutsResult raise @spec.Refused {
  let d = model.dim()
  if d < 1 || init.length() != d {
    raise @spec.ShapeMismatch("init length must match model dimension")
  }
  if config.num_samples < 1 || config.num_chains < 1 {
    raise @spec.InvalidParam("num_samples and num_chains must be >= 1")
  }
  let chains : Array[Array[Array[Double]]] = []
  let energies : Array[Array[Double]] = []
  let step_sizes : Array[Double] = []
  let mut total_div = 0
  let mut total_acc = 0.0
  let mut total_steps = 0
  let total_iters = config.num_warmup + config.num_samples
  for c = 0; c < config.num_chains; c = c + 1 {
    let mut q = init.to_owned()
    if c > 0 {
      for i = 0; i < d; i = i + 1 {
        q[i] += @moonrand.normalvariate(rng, mu=0.0, sigma=0.05)
      }
    }
    let (lp0, grad0) = model.log_prob_grad(q[:])
    let mut lp = lp0
    let mut grad = grad0
    let inv_mass = Array::make(d, 1.0)
    let mut eps = config.step_size.max(1.0e-5)
    let mu_da = @math.ln(10.0 * eps)
    let mut log_eps_bar = 0.0
    let mut h_bar = 0.0
    let gamma_da = 0.05
    let t0_da = 10.0
    let kappa_da = 0.75
    let chain_draws : Array[Array[Double]] = []
    let chain_energy : Array[Double] = []
    let w_mean = Array::make(d, 0.0)
    let w_m2 = Array::make(d, 0.0)
    let mut w_count = 0
    for it = 0; it < total_iters; it = it + 1 {
      let p = Array::makei(d, fn(i) {
        @moonrand.normalvariate(rng, mu=0.0, sigma=1.0 / inv_mass[i].sqrt())
      })
      let h0 = lp - kinetic(p[:], inv_mass[:])
      let mut q_minus = q.copy()
      let mut p_minus = p.copy()
      let mut g_minus = grad.copy()
      let mut q_plus = q.copy()
      let mut p_plus = p.copy()
      let mut g_plus = grad.copy()
      let mut n_tot = 1
      let mut keep_going = true
      let mut depth = 0
      let mut a_sum = 0.0
      let mut na_sum = 0
      let mut diverged = false
      while keep_going && depth < config.max_tree_depth {
        let v = if @moonrand.uniform(rng, 0.0, 1.0) < 0.5 { -1 } else { 1 }
        let (qm2, pm2, gm2, qp2, pp2, gp2, q2, lp2, g2, n2, s2, a2, na2) = if v ==
          -1 {
          build_tree(
            model,
            rng,
            q_minus,
            p_minus,
            g_minus,
            h0,
            v,
            depth,
            eps,
            inv_mass[:],
          )
        } else {
          build_tree(
            model,
            rng,
            q_plus,
            p_plus,
            g_plus,
            h0,
            v,
            depth,
            eps,
            inv_mass[:],
          )
        }
        if v == -1 {
          q_minus = qm2
          p_minus = pm2
          g_minus = gm2
        } else {
          q_plus = qp2
          p_plus = pp2
          g_plus = gp2
        }
        if s2 {
          let prob = n2.to_double() / n_tot.to_double()
          if @moonrand.uniform(rng, 0.0, 1.0) < prob.min(1.0) {
            q = q2
            lp = lp2
            grad = g2
          }
        } else {
          diverged = true
        }
        n_tot += n2
        a_sum += a2
        na_sum += na2
        keep_going = s2 &&
          !is_uturn(q_minus[:], q_plus[:], p_minus[:], p_plus[:])
        depth += 1
      }
      let accept_m = if na_sum > 0 { a_sum / na_sum.to_double() } else { 0.0 }
      if it < config.num_warmup {
        let m = (it + 1).to_double()
        let eta_da = 1.0 / (m + t0_da)
        h_bar = (1.0 - eta_da) * h_bar +
          eta_da * (config.target_accept - accept_m)
        let log_eps = mu_da - m.sqrt() / gamma_da * h_bar
        eps = @math.exp(log_eps.clamp(min=-12.0, max=2.0))
        let w = @math.pow(m, -kappa_da)
        log_eps_bar = w * log_eps + (1.0 - w) * log_eps_bar
        if it >= config.num_warmup / 4 {
          w_count += 1
          let cf = w_count.to_double()
          for i = 0; i < d; i = i + 1 {
            let delta = q[i] - w_mean[i]
            w_mean[i] += delta / cf
            w_m2[i] += delta * (q[i] - w_mean[i])
          }
          if it == config.num_warmup / 2 && w_count > 10 {
            for i = 0; i < d; i = i + 1 {
              inv_mass[i] = (w_m2[i] / (w_count - 1).to_double()).clamp(
                min=1.0e-4,
                max=1.0e4,
              )
            }
          }
        }
        if it == config.num_warmup - 1 {
          eps = @math.exp(log_eps_bar.clamp(min=-12.0, max=2.0))
        }
      } else {
        chain_draws.push(q.copy())
        chain_energy.push(-lp + kinetic(p[:], inv_mass[:]))
        if diverged {
          total_div += 1
        }
        total_acc += accept_m
        total_steps += 1
      }
    }
    chains.push(chain_draws)
    energies.push(chain_energy)
    step_sizes.push(eps)
  }
  let _ = dot
  {
    chains,
    energies,
    step_sizes,
    divergences: total_div,
    accept_rate: if total_steps > 0 {
      total_acc / total_steps.to_double()
    } else {
      0.0
    },
  }
}
