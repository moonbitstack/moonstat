///|
struct StdNormal2D {}

///|
impl @bayes.LogPosterior for StdNormal2D with fn dim(_self) {
  2
}

///|
impl @bayes.LogPosterior for StdNormal2D with fn log_prob_grad(_self, q) {
  let lp = -0.5 * (q[0] * q[0] + q[1] * q[1])
  (lp, [-q[0], -q[1]])
}

///|
test "nuts_sample recovers standard normal and passes split_rhat" {
  let model = StdNormal2D::{ }
  let rng = @xoshiro.Xoshiro256ss::from_seed(
    b"\x01\x02\x03\x04\x05\x06\x07\x08\x09\x0a\x0b\x0c\x0d\x0e\x0f\x10\x11\x12\x13\x14\x15\x16\x17\x18\x19\x1a\x1b\x1c\x1d\x1e\x1f\x20",
  )
  let cfg : @bayes.NutsConfig = {
    num_samples: 120,
    num_warmup: 80,
    num_chains: 2,
    step_size: 0.3,
    max_tree_depth: 6,
    target_accept: 0.8,
  }
  let res = @bayes.nuts_sample(model, [0.5, -0.5], rng, config=cfg)
  assert_eq(res.chains.length(), 2)
  assert_eq(res.chains[0].length(), 120)
  let c0 = res.chains.map(fn(ch) { ch.map(fn(d) { d[0] }) })
  let summ = @bayes.mcmc_summary(c0)
  assert_true(summ.rhat >= 1.0 && summ.rhat < 1.25)
  assert_true(summ.mean.abs() < 0.8)
  assert_true(summ.hdi_low < summ.hdi_high)
  assert_true(@bayes.bfmi(res.energies[0][:]) > 0.0)
}

///|
test "advi_fit recovers posterior mean and std" {
  let model = StdNormal2D::{ }
  let rng = @xoshiro.Xoshiro256ss::from_seed(
    b"\x10\x11\x12\x13\x14\x15\x16\x17\x18\x19\x1a\x1b\x1c\x1d\x1e\x1f\x20\x21\x22\x23\x24\x25\x26\x27\x28\x29\x2a\x2b\x2c\x2d\x2e\x2f",
  )
  let res = @bayes.advi_fit(
    model,
    [1.5, -1.5],
    rng,
    iters=300,
    n_mc=6,
    step_size=0.1,
  )
  assert_true(res.mean[0].abs() < 0.5)
  assert_true(res.mean[1].abs() < 0.5)
  assert_true((res.std[0] - 1.0).abs() < 0.5)
  assert_true(res.elbo_history.length() > 10)
}

///|
struct CorrNormal2D {}

///|
impl @bayes.LogPosterior for CorrNormal2D with fn dim(_self) {
  2
}

///|
impl @bayes.LogPosterior for CorrNormal2D with fn log_prob_grad(_self, q) {
  // Precision matrix [[2, -1], [-1, 2]] -> corr = 0.5, marginal var = 2/3.
  let g0 = -(2.0 * q[0] - q[1])
  let g1 = -(-q[0] + 2.0 * q[1])
  let lp = -0.5 * (2.0 * q[0] * q[0] - 2.0 * q[0] * q[1] + 2.0 * q[1] * q[1])
  (lp, [g0, g1])
}

///|
test "advi_fit full-rank handles correlated posterior" {
  let model = CorrNormal2D::{ }
  let rng = @xoshiro.Xoshiro256ss::from_seed(
    b"\x21\x22\x23\x24\x25\x26\x27\x28\x29\x2a\x2b\x2c\x2d\x2e\x2f\x30\x31\x32\x33\x34\x35\x36\x37\x38\x39\x3a\x3b\x3c\x3d\x3e\x3f\x40",
  )
  let res = @bayes.advi_fit(
    model,
    [1.0, -1.0],
    rng,
    kind=@bayes.FullRank,
    iters=350,
    n_mc=6,
    step_size=0.08,
  )
  assert_eq(res.kind, @bayes.FullRank)
  assert_true(res.mean[0].abs() < 0.5)
  assert_true(res.mean[1].abs() < 0.5)
  let expected_sd = (2.0 / 3.0).sqrt()
  assert_true((res.std[0] - expected_sd).abs() < 0.45)
}

///|
test "split_rhat detects non-converged bimodal chains and psis_loo runs" {
  let bad = [
    Array::make(40, -10.0).mapi(fn(i, v) { v + 0.01 * i.to_double() }),
    Array::make(40, 10.0).mapi(fn(i, v) { v + 0.01 * i.to_double() }),
  ]
  assert_true(@bayes.split_rhat(bad) > 1.2)
  let ll = Array::makei(40, fn(s) {
    Array::makei(5, fn(i) { -0.5 - 0.05 * (s % 5 - i).abs().to_double() })
  })
  let (w, pw) = @bayes.waic(ll)
  let loo = @bayes.psis_loo(ll)
  assert_true(w.is_finite() && pw >= 0.0)
  assert_true(loo.elpd_loo.is_finite())
  assert_eq(loo.pareto_k.length(), 5)
}
