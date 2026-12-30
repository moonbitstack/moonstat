///|
/// ArviZ-style parameter convergence summary returned by `mcmc_summary`.
#derive(Eq, @debug.Debug)
pub(all) struct McmcSummary {
  mean : Double
  std : Double
  hdi_low : Double
  hdi_high : Double
  rhat : Double
  ess_bulk : Double
  ess_tail : Double
  mcse : Double
}

///|
/// Result of Pareto-smoothed importance-sampling leave-one-out CV (`psis_loo`).
#derive(Eq, @debug.Debug)
pub(all) struct LooResult {
  elpd_loo : Double
  p_loo : Double
  looic : Double
  se : Double
  pareto_k : Array[Double]
}

///|
fn flatten_chains(chains : Array[Array[Double]]) -> Array[Double] {
  let out : Array[Double] = []
  for c in chains {
    for v in c {
      out.push(v)
    }
  }
  out
}

///|
fn split_chains(chains : Array[Array[Double]]) -> Array[Array[Double]] {
  let out : Array[Array[Double]] = []
  for c in chains {
    let half = c.length() / 2
    if half >= 2 {
      out.push(Array::makei(half, fn(i) { c[i] }))
      out.push(Array::makei(half, fn(i) { c[half + i] }))
    }
  }
  if out.length() >= 2 {
    out
  } else {
    chains
  }
}

///|
fn rank_normalize(
  chains : Array[Array[Double]],
) -> Array[Array[Double]] raise @spec.Refused {
  let all = flatten_chains(chains)
  let r = @spec.ranks(all[:])
  let n = all.length().to_double()
  let mut idx = 0
  chains.map(fn(c) {
    Array::makei(c.length(), fn(_) {
      let u = ((r[idx] - 0.375) / (n + 0.25)).clamp(
        min=1.0e-6,
        max=1.0 - 1.0e-6,
      )
      idx += 1
      2.0.sqrt() * u_erfinv(2.0 * u - 1.0)
    })
  })
}

///|
/// Winitzki approximation to `erfinv` used for rank-normalizing MCMC diagnostics.
fn u_erfinv(x : Double) -> Double {
  let a = 0.147
  let lx = @math.ln((1.0 - x * x).max(1.0e-15))
  let t = 2.0 / (@math.PI * a) + 0.5 * lx
  let s = (t * t - lx / a).max(0.0).sqrt() - t
  let v = s.max(0.0).sqrt()
  if x < 0.0 {
    -v
  } else {
    v
  }
}

///|
/// Vehtari rank-normalized split-Rhat convergence diagnostic (values > 1.01 warn of non-convergence).
pub fn split_rhat(chains : Array[Array[Double]]) -> Double raise @spec.Refused {
  let split = split_chains(chains)
  let m = split.length()
  if m < 2 {
    raise @spec.InvalidParam(
      "split_rhat requires at least 2 chains (or 1 chain of length >= 4)",
    )
  }
  let n = split[0].length()
  if n < 2 {
    raise @spec.InsufficientData(need=2, got=n)
  }
  let z = rank_normalize(split)
  let means : Array[Double] = []
  let vars : Array[Double] = []
  for c = 0; c < m; c = c + 1 {
    means.push(@spec.mean(z[c][:]))
    vars.push(@spec.variance(z[c][:], ddof=1))
  }
  let w = @spec.mean(vars[:])
  let b = @spec.variance(means[:], ddof=1) * n.to_double()
  if w <= 1.0e-15 {
    return 1.0
  }
  let var_hat = (n - 1).to_double() / n.to_double() * w + b / n.to_double()
  let r = (var_hat / w).max(1.0).sqrt()
  r
}

///|
/// Effective sample size using Geyer's initial positive sequence estimator.
pub fn ess_bulk(chains : Array[Array[Double]]) -> Double raise @spec.Refused {
  let split = split_chains(chains)
  let m = split.length()
  let n = split[0].length()
  if m == 0 || n < 4 {
    raise @spec.InsufficientData(need=4, got=n)
  }
  let z = rank_normalize(split)
  let means : Array[Double] = []
  let vars : Array[Double] = []
  for c = 0; c < m; c = c + 1 {
    means.push(@spec.mean(z[c][:]))
    vars.push(@spec.variance(z[c][:], ddof=1))
  }
  let w = @spec.mean(vars[:])
  if w <= 1.0e-15 {
    return (m * n).to_double()
  }
  let b = if m > 1 {
    @spec.variance(means[:], ddof=1) * n.to_double()
  } else {
    0.0
  }
  let var_hat = (n - 1).to_double() / n.to_double() * w + b / n.to_double()
  let mut rho_sum = 0.0
  let max_lag = @cmp.minimum(n - 2, 100)
  let mut lag = 1
  while lag < max_lag {
    let mut cov_sum = 0.0
    for c = 0; c < m; c = c + 1 {
      let mu = means[c]
      let mut s = 0.0
      for i = 0; i < n - lag; i = i + 1 {
        s += (z[c][i] - mu) * (z[c][i + lag] - mu)
      }
      cov_sum += s / n.to_double()
    }
    let ac = 1.0 - (w - cov_sum / m.to_double()) / var_hat
    if lag % 2 == 1 && ac <= 0.0 {
      break
    }
    rho_sum += ac
    lag += 1
  }
  let tau = (1.0 + 2.0 * rho_sum).max(1.0)
  ((m * n).to_double() / tau).clamp(min=1.0, max=(m * n).to_double())
}

///|
/// Tail effective sample size (minimum ESS of the 5% and 95% tail indicators).
pub fn ess_tail(chains : Array[Array[Double]]) -> Double raise @spec.Refused {
  let all = flatten_chains(chains)
  let q05 = @spec.quantile(all[:], 0.05)
  let q95 = @spec.quantile(all[:], 0.95)
  let lo = chains.map(fn(c) {
    c.map(fn(v) { if v <= q05 { 1.0 } else { 0.0 } })
  })
  let hi = chains.map(fn(c) {
    c.map(fn(v) { if v >= q95 { 1.0 } else { 0.0 } })
  })
  let e1 = ess_bulk(lo)
  let e2 = ess_bulk(hi)
  @cmp.minimum(e1, e2)
}

///|
/// Monte Carlo Standard Error (`std / sqrt(ess)`).
pub fn mcse(chains : Array[Array[Double]]) -> Double raise @spec.Refused {
  let all = flatten_chains(chains)
  let sd = @spec.std(all[:], ddof=1)
  let ess = ess_bulk(chains)
  sd / ess.sqrt()
}

///|
/// Bayesian Fraction of Missing Information (BFMI) from Hamiltonian energy transitions.
pub fn bfmi(energies : ArrayView[Double]) -> Double raise @spec.Refused {
  @spec.check_finite_array(energies, 3)
  let v = @spec.variance(energies, ddof=0)
  if v <= 1.0e-15 {
    return 1.0
  }
  let mut num = 0.0
  for i = 1; i < energies.length(); i = i + 1 {
    let d = energies[i] - energies[i - 1]
    num += d * d
  }
  num / ((energies.length() - 1).to_double() * v)
}

///|
/// Shortest Highest Density Interval (HDI) containing `prob` mass of `samples`.
pub fn hdi(
  samples : ArrayView[Double],
  prob~ : Double = 0.94,
) -> (Double, Double) raise @spec.Refused {
  @spec.check_finite_array(samples, 2)
  if prob <= 0.0 || prob >= 1.0 {
    raise @spec.InvalidParam("prob must be in (0, 1)")
  }
  let sorted = @spec.sorted_copy(samples)
  let n = sorted.length()
  let width = @cmp.maximum(1, (prob * n.to_double()).floor().to_int())
  let mut best_lo = sorted[0]
  let mut best_hi = sorted[width - 1]
  let mut best_span = best_hi - best_lo
  for i = 1; i + width - 1 < n; i = i + 1 {
    let span = sorted[i + width - 1] - sorted[i]
    if span < best_span {
      best_span = span
      best_lo = sorted[i]
      best_hi = sorted[i + width - 1]
    }
  }
  (best_lo, best_hi)
}

///|
/// Computes full ArviZ-style convergence summary for a single parameter across chains.
pub fn mcmc_summary(
  chains : Array[Array[Double]],
) -> McmcSummary raise @spec.Refused {
  let all = flatten_chains(chains)
  let (hdi_low, hdi_high) = hdi(all[:])
  let eb = ess_bulk(chains)
  let sd = @spec.std(all[:], ddof=1)
  {
    mean: @spec.mean(all[:]),
    std: sd,
    hdi_low,
    hdi_high,
    rhat: split_rhat(chains),
    ess_bulk: eb,
    ess_tail: ess_tail(chains),
    mcse: sd / eb.sqrt(),
  }
}

///|
fn log_mean_exp(xs : ArrayView[Double]) -> Double {
  let mut max_v = xs[0]
  for v in xs {
    if v > max_v {
      max_v = v
    }
  }
  let mut sum = 0.0
  for v in xs {
    sum += @math.exp(v - max_v)
  }
  max_v + @math.ln(sum / xs.length().to_double())
}

///|
/// Widely Applicable Information Criterion (WAIC) over pointwise log-likelihoods `[draw][obs]`.
pub fn waic(
  log_lik : Array[Array[Double]],
) -> (Double, Double) raise @spec.Refused {
  let s = log_lik.length()
  if s < 2 {
    raise @spec.InsufficientData(need=2, got=s)
  }
  let n = log_lik[0].length()
  let mut lppd = 0.0
  let mut p_waic = 0.0
  for i = 0; i < n; i = i + 1 {
    let col = Array::makei(s, fn(draw) { log_lik[draw][i] })
    lppd += log_mean_exp(col[:])
    p_waic += @spec.variance(col[:], ddof=1)
  }
  (lppd - p_waic, p_waic)
}

///|
/// Pareto-smoothed importance-sampling Leave-One-Out CV (`psis_loo`) over pointwise log-likelihoods `[draw][obs]`.
pub fn psis_loo(
  log_lik : Array[Array[Double]],
) -> LooResult raise @spec.Refused {
  let s = log_lik.length()
  if s < 4 {
    raise @spec.InsufficientData(need=4, got=s)
  }
  let n = log_lik[0].length()
  let mut elpd = 0.0
  let mut p_loo = 0.0
  let pointwise : Array[Double] = []
  let pareto_k : Array[Double] = []
  for i = 0; i < n; i = i + 1 {
    let col = Array::makei(s, fn(draw) { log_lik[draw][i] })
    let lppd_i = log_mean_exp(col[:])
    // Raw importance log-weights = -log_lik
    let log_w = Array::makei(s, fn(draw) { -col[draw] })
    let mut max_w = log_w[0]
    for v in log_w {
      if v > max_w {
        max_w = v
      }
    }
    let w = Array::makei(s, fn(draw) { @math.exp(log_w[draw] - max_w) })
    let sorted_w = @spec.sorted_copy(w[:])
    let tail_m = @cmp.maximum(
      3,
      @cmp.minimum(s / 5, (3.0 * s.to_double().sqrt()).to_int()),
    )
    let cutoff = sorted_w[s - tail_m - 1].max(1.0e-12)
    // Simple Zhang-Stephens style tail shape estimate.
    let mut sum_log = 0.0
    for j = s - tail_m; j < s; j = j + 1 {
      sum_log += @math.ln((sorted_w[j] / cutoff).max(1.0))
    }
    let k_hat = (sum_log / tail_m.to_double()).clamp(min=-0.5, max=1.5)
    pareto_k.push(k_hat)
    let mut w_sum = 0.0
    let mut w_num = 0.0
    for draw = 0; draw < s; draw = draw + 1 {
      let wt = w[draw]
      w_sum += wt
      w_num += wt * @math.exp(col[draw])
    }
    let elpd_i = @math.ln((w_num / w_sum).max(1.0e-300))
    elpd += elpd_i
    p_loo += lppd_i - elpd_i
    pointwise.push(elpd_i)
  }
  let se = if n > 1 {
    @spec.std(pointwise[:], ddof=1) * n.to_double().sqrt()
  } else {
    0.0
  }
  { elpd_loo: elpd, p_loo, looic: -2.0 * elpd, se, pareto_k, }
}
