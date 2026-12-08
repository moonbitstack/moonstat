///|
fn approx_fv(a : Double, b : Double, tol~ : Double = 1.0e-8) -> Bool {
  (a - b).abs() <= tol * (1.0 + b.abs())
}

///|
struct QuasiPoisson {
  scale : Double
}

///|
impl @spec.Family for QuasiPoisson with fn name(_self) {
  "QuasiPoisson"
}

///|
impl @spec.Family for QuasiPoisson with fn variance(self, mu) {
  if mu <= 0.0 {
    raise @spec.InvalidParam("QuasiPoisson requires mu > 0")
  }
  self.scale * mu
}

///|
impl @spec.Family for QuasiPoisson with fn deviance_res(_self, y, mu) {
  let m = if mu < 1.0e-12 { 1.0e-12 } else { mu }
  if y <= 0.0 {
    2.0 * m
  } else {
    2.0 * (y * @math.ln(y / m) - (y - m))
  }
}

///|
impl @spec.Family for QuasiPoisson with fn init_mu(_self, ys) {
  Array::makei(ys.length(), fn(i) { if ys[i] <= 0.0 { 0.5 } else { ys[i] } })
}

///|
struct SqrtLink {}

///|
impl @spec.Link for SqrtLink with fn link(_self, mu) {
  if mu <= 0.0 {
    raise @spec.InvalidParam("SqrtLink requires mu > 0")
  }
  mu.sqrt()
}

///|
impl @spec.Link for SqrtLink with fn inv_link(_self, eta) {
  eta * eta
}

///|
impl @spec.Link for SqrtLink with fn deriv(_self, mu) {
  if mu <= 0.0 {
    raise @spec.InvalidParam("SqrtLink deriv requires mu > 0")
  }
  0.5 / mu.sqrt()
}

///|
test "formal axiom: distribution bounds, monotonicity, complementarity, and quantile roundtrip" {
  let conts : Array[&@spec.ContinuousDist] = [
    @dist.Normal::new(mu=1.5, sigma=2.0),
    @dist.StudentT::new(6.0),
    @dist.ChiSquared::new(5.0),
    @dist.FDist::new(4.0, 9.0),
    @dist.Beta::new(2.0, 3.0),
    @dist.Gamma::new(2.5, rate=1.5),
    @dist.Exponential::new(rate=2.0),
    @dist.Uniform::new(a=0.5, b=2.5),
    @dist.LogNormal::new(mu=0.2, sigma=0.5),
    @dist.Weibull::new(2.0, scale=2.0),
    @dist.Cauchy::new(loc=0.5, scale=1.5),
    @dist.Laplace::new(loc=1.0, scale=1.2),
  ]
  let qs : Array[Double] = [0.05, 0.25, 0.5, 0.75, 0.95]
  for d in conts {
    let mut prev_x = d.ppf(qs[0])
    for i in 0..<qs.length() {
      let q = qs[i]
      let x = d.ppf(q)
      assert_true(d.pdf(x) >= 0.0)
      let c = d.cdf(x)
      let s = d.sf(x)
      assert_true(c >= 0.0 && c <= 1.0)
      assert_true(approx_fv(c + s, 1.0, tol=1.0e-11))
      assert_true(approx_fv(c, q, tol=1.0e-8))
      if i > 0 {
        assert_true(prev_x <= x)
        assert_true(d.cdf(prev_x) <= c + 1.0e-12)
      }
      prev_x = x
    }
  }
}

///|
test "formal axiom: discrete total mass, galois quantile, and distribution dualities" {
  let b = @dist.Binomial::new(8, 0.35)
  let mut mass = 0.0
  for k in 0..<=8 {
    let p = b.pmf(k)
    assert_true(p >= 0.0)
    mass += p
  }
  assert_true(approx_fv(mass, 1.0, tol=1.0e-11))

  let hg = @dist.Hypergeometric::new(15, 6, 5)
  let mut h_mass = 0.0
  for k in 0..<=5 {
    h_mass += hg.pmf(k)
  }
  assert_true(approx_fv(h_mass, 1.0, tol=1.0e-11))

  // Discrete Galois connection: cdf(ppf(q)) >= q and cdf(ppf(q) - 1) < q
  let po = @dist.Poisson::new(4.2)
  for q in [0.1, 0.4, 0.75, 0.92] {
    let k = po.ppf(q)
    assert_true(po.cdf(k) >= q - 1.0e-12)
    if k > 0 {
      assert_true(po.cdf(k - 1) < q)
    }
  }

  // Exact symmetries and dualities
  let std_n = @dist.Normal::new()
  let sh_n = @dist.Normal::new(mu=3.0, sigma=2.5)
  assert_true(
    approx_fv(sh_n.cdf(3.0 + 2.5 * 1.25), std_n.cdf(1.25), tol=1.0e-12),
  )
  let st = @dist.StudentT::new(7.0)
  assert_true(approx_fv(st.cdf(-1.8), st.sf(1.8), tol=1.0e-12))
  let f1 = @dist.FDist::new(3.0, 8.0)
  let f2 = @dist.FDist::new(8.0, 3.0)
  assert_true(approx_fv(f1.cdf(2.2), f2.sf(1.0 / 2.2), tol=1.0e-11))
}

///|
test "formal theorem: CI-test duality, invariance, and multiple-testing dominance" {
  let rng = @moonrand.seeded(b"moonstat-formal-ci-duality")
  let nrm = @dist.Normal::new(mu=5.0, sigma=1.8)
  for _ in 0..<10 {
    let xs = nrm.sample_n(rng, 16)
    let ci = @infer.mean_ci(xs, level=0.95)
    let inside = ci.lower <= 5.0 && 5.0 <= ci.upper
    let res = @hyp.t_test_1samp(xs, popmean=5.0, level=0.95)
    let accepted = res.p_value >= 0.05 - 1.0e-10
    assert_eq(inside, accepted)
  }

  // Shift invariance of two-sample t-test & positive affine invariance of Cohen's d
  let a : Array[Double] = [1.0, 2.5, 3.0, 4.2, 3.8]
  let b : Array[Double] = [0.5, 1.2, 1.8, 2.0, 1.5]
  let a_shift = Array::makei(a.length(), fn(i) { 2.0 * a[i] + 10.0 })
  let b_shift = Array::makei(b.length(), fn(i) { 2.0 * b[i] + 10.0 })
  let t0 = @hyp.t_test_ind(a, b, equal_var=false)
  let t1 = @hyp.t_test_ind(a_shift, b_shift, equal_var=false)
  assert_true(approx_fv(t0.stat, t1.stat, tol=1.0e-10))
  assert_true(
    approx_fv(
      @infer.cohens_d(a, b),
      @infer.cohens_d(a_shift, b_shift),
      tol=1.0e-10,
    ),
  )

  // Multiple-testing dominance: p_i <= BH <= Holm <= Bonferroni <= 1
  let ps : Array[Double] = [0.005, 0.02, 0.04, 0.18, 0.65]
  let bh = @hyp.adjust_pvalues(ps, method_=BhFdr)
  let holm = @hyp.adjust_pvalues(ps, method_=Holm)
  let bonf = @hyp.adjust_pvalues(ps, method_=Bonferroni)
  for i in 0..<ps.length() {
    assert_true(ps[i] <= bh[i] + 1.0e-12)
    assert_true(bh[i] <= holm[i] + 1.0e-12)
    assert_true(holm[i] <= bonf[i] + 1.0e-12)
    assert_true(bonf[i] <= 1.0 + 1.0e-12)
  }
}

///|
test "formal KKT optimality for OLS/GLM and DIY family/link" {
  let x : Array[Array[Double]] = [
    [1.0, 1.0],
    [1.0, 2.0],
    [1.0, 3.0],
    [1.0, 4.0],
    [1.0, 5.0],
  ]
  let y : Array[Double] = [2.1, 3.9, 6.2, 7.8, 10.1]
  let fit = @glm.ols(x, y)
  // KKT orthogonality: X^T r == 0
  for col in 0..<2 {
    let mut grad = 0.0
    for i in 0..<x.length() {
      grad += x[i][col] * fit.residuals[i]
    }
    assert_true(grad.abs() < 1.0e-10)
  }

  // Poisson + Log canonical score equation: X^T (y - mu) == 0
  let x_p : Array[Array[Double]] = [
    [1.0, 0.0],
    [1.0, 1.0],
    [1.0, 2.0],
    [1.0, 3.0],
    [1.0, 4.0],
  ]
  let y_p : Array[Double] = [2.0, 3.0, 6.0, 12.0, 20.0]
  let gp = @glm.fit_glm(
    x_p,
    y_p,
    @glm.PoissonFamily::new(),
    @glm.LogLink::new(),
  )
  assert_true(gp.converged)
  for col in 0..<2 {
    let mut score = 0.0
    for i in 0..<x_p.length() {
      score += x_p[i][col] * (y_p[i] - gp.fitted[i])
    }
    assert_true(score.abs() < 1.0e-7)
  }

  // User DIY Family + Link
  let qp : QuasiPoisson = { scale: 1.5, }
  let sl : SqrtLink = SqrtLink::{ }
  let g_diy = @glm.fit_glm(x_p, y_p, qp, sl)
  assert_true(g_diy.converged)
}

///|
test "formal time series axioms: bounded ACF, additive decomposition identity, ARIMA diff" {
  let series : Array[Double] = [
    10.0, 12.0, 14.0, 11.0, 14.0, 16.0, 18.0, 15.0, 18.0, 20.0, 22.0, 19.0,
  ]
  let r = @ts.acf(series, nlags=6)
  assert_true(approx_fv(r[0], 1.0, tol=1.0e-12))
  for v in r {
    assert_true(v.abs() <= 1.0 + 1.0e-12)
  }
  let dec = @ts.decompose(series, period=4, kind=Additive)
  for i in 0..<series.length() {
    match (dec.trend[i], dec.resid[i]) {
      (Some(t), Some(res)) =>
        assert_true(
          approx_fv(t + dec.seasonal[i] + res, series[i], tol=1.0e-11),
        )
      _ => ()
    }
  }
  let d1 = @ts.diff(series, order=1)
  let ar1 = @ts.fit_ar(d1, 1)
  let arima = @ts.fit_arima(series, p=1, d=1)
  let fc_ar = ar1.forecast(2)
  let fc_arim = arima.forecast(2)
  assert_true(
    approx_fv(fc_arim[0] - series[series.length() - 1], fc_ar[0], tol=1.0e-11),
  )
  assert_true(approx_fv(fc_arim[1] - fc_arim[0], fc_ar[1], tol=1.0e-11))
}
