///|
test "new continuous distributions satisfy cdf(ppf(q)) round-trip" {
  let qs = [0.05, 0.25, 0.5, 0.75, 0.95]
  let tn = @dist.TruncNormal::new(mu=0.0, sigma=1.0, low=-1.0, high=2.0)
  let hn = @dist.HalfNormal::new(sigma=1.5)
  let sn = @dist.SkewNormal::new(loc=0.0, scale=1.0, alpha=2.0)
  let hc = @dist.HalfCauchy::new(scale=2.0)
  let ig = @dist.InvGamma::new(3.0, beta=2.0)
  let igs = @dist.InvGaussian::new(2.0, lam=3.0)
  let ry = @dist.Rayleigh::new(sigma=1.2)
  let lg = @dist.Logistic::new(loc=1.0, scale=0.5)
  let gb = @dist.Gumbel::new(loc=0.0, scale=1.0)
  let pa = @dist.Pareto::new(3.0, scale=1.0)
  let gev = @dist.GenExtreme::new(0.2, loc=0.0, scale=1.0)
  let vm = @dist.VonMises::new(1.5, loc=0.0)
  for q in qs {
    assert_true((tn.cdf(tn.ppf(q)) - q).abs() < 1.0e-6)
    assert_true((hn.cdf(hn.ppf(q)) - q).abs() < 1.0e-6)
    assert_true((sn.cdf(sn.ppf(q)) - q).abs() < 1.0e-4)
    assert_true((hc.cdf(hc.ppf(q)) - q).abs() < 1.0e-6)
    assert_true((ig.cdf(ig.ppf(q)) - q).abs() < 1.0e-4)
    assert_true((igs.cdf(igs.ppf(q)) - q).abs() < 1.0e-4)
    assert_true((ry.cdf(ry.ppf(q)) - q).abs() < 1.0e-6)
    assert_true((lg.cdf(lg.ppf(q)) - q).abs() < 1.0e-6)
    assert_true((gb.cdf(gb.ppf(q)) - q).abs() < 1.0e-6)
    assert_true((pa.cdf(pa.ppf(q)) - q).abs() < 1.0e-6)
    assert_true((gev.cdf(gev.ppf(q)) - q).abs() < 1.0e-6)
    assert_true((vm.cdf(vm.ppf(q)) - q).abs() < 1.0e-4)
  }
  // Extreme tail round-trip stability on analytical continuous distributions.
  for q in [1.0e-10, 1.0e-12, 1.0 - 1.0e-10, 1.0 - 1.0e-12] {
    assert_true((hn.cdf(hn.ppf(q)) - q).abs() < 1.0e-9)
    assert_true((hc.cdf(hc.ppf(q)) - q).abs() < 1.0e-9)
    assert_true((ry.cdf(ry.ppf(q)) - q).abs() < 1.0e-9)
    assert_true((lg.cdf(lg.ppf(q)) - q).abs() < 1.0e-9)
    assert_true((gb.cdf(gb.ppf(q)) - q).abs() < 1.0e-9)
    assert_true((pa.cdf(pa.ppf(q)) - q).abs() < 1.0e-9)
    assert_true((gev.cdf(gev.ppf(q)) - q).abs() < 1.0e-9)
  }
}

///|
test "new discrete and multivariate distributions satisfy invariants" {
  let bb = @dist.BetaBinomial::new(5, 2.0, 3.0)
  let mut sum_bb = 0.0
  for k = 0; k <= 5; k = k + 1 {
    sum_bb += bb.pmf(k)
  }
  assert_true((sum_bb - 1.0).abs() < 1.0e-9)

  let zip = @dist.ZeroPoisson::new(0.3, 2.0)
  assert_true(zip.cdf(zip.ppf(0.7)) >= 0.7)

  let zf = @dist.Zipf::new(2.5)
  assert_true(zf.pmf(1) > zf.pmf(2) && zf.pmf(2) > zf.pmf(3))

  let cat = @dist.CategoricalDist::new([1.0, 2.0, 1.0])
  assert_eq(cat.pmf(1), 0.5)
  assert_eq(cat.ppf(0.6), 1)

  let mvt = @dist.MvStudentT::new(5.0, [0.0, 0.0], [[1.0, 0.0], [0.0, 1.0]])
  let t1 = @dist.StudentT::new(5.0)
  assert_true(
    (mvt.log_pdf([0.5, 0.0]) - (t1.log_pdf(0.5) + t1.log_pdf(0.0))).abs() < 0.25,
  )

  let iw = @dist.InvWishart::new(5.0, [[1.0, 0.0], [0.0, 1.0]])
  assert_true(iw.log_pdf([[1.0, 0.0], [0.0, 1.0]]).is_finite())
  assert_true(iw.mean() is Some(_))

  let lkj = @dist.LkjCholesky::new(3, eta=1.0)
  assert_eq(
    lkj.log_pdf_diag([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]),
    0.0,
  )
}
