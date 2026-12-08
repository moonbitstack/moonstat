///|
fn approx(a : Double, b : Double, tol~ : Double = 1.0e-8) -> Bool {
  (a - b).abs() <= tol * (1.0 + b.abs())
}

///|
test "moonmath special conventions match scipy" {
  assert_true(approx(@special.incbeta(2.0, 3.0, 0.4), 0.5248))
  assert_true(approx(@special.gammainc(3.0, 2.0), 0.323323583817))
  assert_true(approx(2.0 * @special.erfinv(0.5), 0.953872552409))
}

///|
test "continuous distributions match scipy vectors" {
  let norm = @dist.Normal::new(mu=2.0, sigma=1.5)
  assert_true(approx(norm.pdf(3.5), 0.161313816346))
  assert_true(approx(norm.log_pdf(3.5), -1.82440364131))
  assert_true(approx(norm.cdf(3.5), 0.841344746069))
  assert_true(approx(norm.sf(3.5), 0.158655253931))
  assert_true(approx(norm.ppf(0.9), 3.92232734832))

  let t = @dist.StudentT::new(5.0)
  assert_true(approx(t.pdf(1.5), 0.124517344646))
  assert_true(approx(t.cdf(1.5), 0.903048159879))
  assert_true(approx(t.ppf(0.975), 2.57058183564))

  let c2 = @dist.ChiSquared::new(4.0)
  assert_true(approx(c2.pdf(5.0), 0.10260624828))
  assert_true(approx(c2.cdf(5.0), 0.712702504816))
  assert_true(approx(c2.ppf(0.95), 9.48772903678))

  let f = @dist.FDist::new(3.0, 10.0)
  assert_true(approx(f.pdf(2.5), 0.0925481716905))
  assert_true(approx(f.cdf(2.5), 0.880960437342))
  assert_true(approx(f.ppf(0.95), 3.70826481905))

  let b = @dist.Beta::new(2.0, 5.0)
  assert_true(approx(b.pdf(0.3), 2.1609))
  assert_true(approx(b.cdf(0.3), 0.579825))
  assert_true(approx(b.ppf(0.75), 0.389479485201))

  let g = @dist.Gamma::new(3.0, rate=2.0)
  assert_true(approx(g.pdf(1.2), 0.522535410947))
  assert_true(approx(g.cdf(1.2), 0.430291253342))
  assert_true(approx(g.ppf(0.8), 2.13951493006))

  let ex = @dist.Exponential::new(rate=1.5)
  assert_true(approx(ex.pdf(0.8), 0.451791317868))
  assert_true(approx(ex.cdf(0.8), 0.698805788088))
  assert_true(approx(ex.ppf(0.9), 1.53505672866))

  let un = @dist.Uniform::new(a=-1.0, b=3.0)
  assert_true(approx(un.pdf(1.5), 0.25))
  assert_true(approx(un.cdf(1.5), 0.625))
  assert_true(approx(un.ppf(0.25), 0.0))

  let ln = @dist.LogNormal::new(mu=0.5, sigma=0.4)
  assert_true(approx(ln.pdf(2.0), 0.443802466358))
  assert_true(approx(ln.cdf(2.0), 0.685405250589))
  assert_true(approx(ln.ppf(0.85), 2.49571024442))

  let wb = @dist.Weibull::new(2.0, scale=3.0)
  assert_true(approx(wb.pdf(2.5), 0.277417660333))
  assert_true(approx(wb.cdf(2.5), 0.500648211401))
  assert_true(approx(wb.ppf(0.6), 2.87169228624))

  let ca = @dist.Cauchy::new(loc=1.0, scale=2.0)
  assert_true(approx(ca.pdf(2.5), 0.101859163579))
  assert_true(approx(ca.cdf(2.5), 0.704832764699))
  assert_true(approx(ca.ppf(0.75), 3.0))

  let la = @dist.Laplace::new(loc=1.0, scale=2.0)
  assert_true(approx(la.pdf(2.5), 0.118091638185))
  assert_true(approx(la.cdf(2.5), 0.763816723629))
  assert_true(approx(la.ppf(0.8), 2.83258146375))
}

///|
test "discrete distributions match scipy vectors" {
  let bn = @dist.Binomial::new(10, 0.3)
  assert_true(approx(bn.pmf(4), 0.200120949))
  assert_true(approx(bn.cdf(4), 0.8497316674))
  assert_eq(bn.ppf(0.8), 4)

  let po = @dist.Poisson::new(3.5)
  assert_true(approx(po.pmf(4), 0.188812285409))
  assert_true(approx(po.cdf(4), 0.72544495331))
  assert_eq(po.ppf(0.85), 5)

  let gm = @dist.Geometric::new(0.25)
  assert_true(approx(gm.pmf(3), 0.140625))
  assert_true(approx(gm.cdf(3), 0.578125))
  assert_eq(gm.ppf(0.7), 5)

  let nb = @dist.NegBinomial::new(4.0, 0.4)
  assert_true(approx(nb.pmf(5), 0.111476736))
  assert_true(approx(nb.cdf(5), 0.517390336))
  assert_eq(nb.ppf(0.75), 8)

  let hg = @dist.Hypergeometric::new(20, 7, 12)
  assert_true(approx(hg.pmf(4), 0.357585139319))
  assert_true(approx(hg.cdf(4), 0.608359133127))
  assert_eq(hg.ppf(0.8), 5)
}

///|
test "distribution domain validation and rng sampling" {
  let r1 : Result[@dist.Normal, @spec.Refused] = Ok(
    @dist.Normal::new(sigma=-1.0),
  ) catch {
    e => Err(e)
  }
  assert_true(r1 is Err(InvalidParam(_)))
  let r2 : Result[@dist.Binomial, @spec.Refused] = Ok(
    @dist.Binomial::new(5, 1.2),
  ) catch {
    e => Err(e)
  }
  assert_true(r2 is Err(InvalidParam(_)))
  let rng = @moonrand.seeded(b"moonstat-seed-0001")
  let n = @dist.Normal::new(mu=1.0, sigma=2.0)
  let samples = n.sample_n(rng, 8)
  assert_eq(samples.length(), 8)
}
