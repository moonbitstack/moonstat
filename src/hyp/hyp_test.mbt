///|
fn approx(a : Double, b : Double, tol~ : Double = 1.0e-6) -> Bool {
  (a - b).abs() <= tol * (1.0 + b.abs())
}

///|
struct CustomTriangular {
  hi : Double
}

///|
impl @spec.ContinuousDist for CustomTriangular with fn pdf(self, x) {
  if x < 0.0 || x > self.hi {
    0.0
  } else {
    2.0 * x / (self.hi * self.hi)
  }
}

///|
impl @spec.ContinuousDist for CustomTriangular with fn log_pdf(self, x) {
  if x <= 0.0 || x > self.hi {
    @double.neg_infinity
  } else {
    @math.ln(2.0 * x / (self.hi * self.hi))
  }
}

///|
impl @spec.ContinuousDist for CustomTriangular with fn cdf(self, x) {
  if x <= 0.0 {
    0.0
  } else if x >= self.hi {
    1.0
  } else {
    x * x / (self.hi * self.hi)
  }
}

///|
impl @spec.ContinuousDist for CustomTriangular with fn sf(self, x) {
  if x <= 0.0 {
    1.0
  } else if x >= self.hi {
    0.0
  } else {
    1.0 - x * x / (self.hi * self.hi)
  }
}

///|
impl @spec.ContinuousDist for CustomTriangular with fn ppf(self, q) {
  if q < 0.0 || q > 1.0 {
    raise @spec.InvalidParam("q out of bounds")
  }
  self.hi * q.sqrt()
}

///|
impl @spec.ContinuousDist for CustomTriangular with fn mean(self) {
  Some(2.0 * self.hi / 3.0)
}

///|
impl @spec.ContinuousDist for CustomTriangular with fn variance(self) {
  Some(self.hi * self.hi / 18.0)
}

///|
test "parametric tests match scipy vectors" {
  let x : Array[Double] = [2.3, 2.7, 3.1, 2.9, 3.4, 2.8, 3.0, 3.2]
  let y : Array[Double] = [1.9, 2.2, 2.5, 2.1, 2.4, 2.0, 2.3]
  let p1 : Array[Double] = [10.0, 12.0, 9.0, 11.0, 13.0]
  let p2 : Array[Double] = [11.0, 13.0, 10.0, 12.0, 15.0]
  let g3 : Array[Double] = [4.0, 4.2, 3.9, 4.5, 4.1]

  let r1 = @hyp.t_test_1samp(x, popmean=2.5)
  assert_true(approx(r1.stat, 3.56696936351))
  assert_true(approx(r1.p_value, 0.00913386492499))

  let rw = @hyp.t_test_ind(x, y, equal_var=false)
  assert_true(approx(rw.stat, 5.01936336194))
  assert_true(approx(rw.p_value, 0.000297600531915))

  let rs = @hyp.t_test_ind(x, y, equal_var=true)
  assert_true(approx(rs.stat, 4.87140047991))
  assert_true(approx(rs.p_value, 0.000305263754961))

  let rp = @hyp.t_test_paired(p1, p2)
  assert_true(approx(rp.stat, -6.0))
  assert_true(approx(rp.p_value, 0.00388253704696))

  let aov = @hyp.anova_oneway([x, y, g3])
  assert_true(approx(aov.stat, 72.7189199689))
  assert_true(approx(aov.p_value, 4.65558846221e-09))
}

///|
test "categorical, nonparametric, correlation, and p-adjust match scipy" {
  let x : Array[Double] = [2.3, 2.7, 3.1, 2.9, 3.4, 2.8, 3.0, 3.2]
  let y : Array[Double] = [1.9, 2.2, 2.5, 2.1, 2.4, 2.0, 2.3]
  let p1 : Array[Double] = [10.0, 12.0, 9.0, 11.0, 13.0]
  let p2 : Array[Double] = [11.0, 13.0, 10.0, 12.0, 15.0]
  let g3 : Array[Double] = [4.0, 4.2, 3.9, 4.5, 4.1]

  let c2g = @hyp.chi2_gof([16.0, 18.0, 16.0, 14.0, 12.0, 12.0])
  assert_true(approx(c2g.stat, 2.0))
  assert_true(approx(c2g.p_value, 0.849145036085))

  let c2c = @hyp.chi2_contingency(
    [[10.0, 20.0], [20.0, 40.0], [15.0, 15.0]],
    correction=false,
  )
  assert_true(approx(c2c.stat, 2.66666666667))
  assert_true(approx(c2c.p_value, 0.263597138116))

  let jb = @hyp.jarque_bera(x)
  assert_true(approx(jb.stat, 0.355910537435))
  assert_true(approx(jb.p_value, 0.836979861834))

  let nrm = @dist.Normal::new(mu=2.9, sigma=0.35)
  let ks1 = @hyp.ks_1samp(x, nrm)
  assert_true(approx(ks1.stat, 0.158854583099))
  assert_true(ks1.p_value > 0.85)

  let ks2 = @hyp.ks_2samp(x, y)
  assert_true(approx(ks2.stat, 0.875))
  assert_true(ks2.p_value < 0.01)

  let mwu = @hyp.mann_whitney_u(x, y)
  assert_true(approx(mwu.stat, 53.5))
  assert_true(approx(mwu.p_value, 0.00378224102164, tol=1.0e-3))

  let wil = @hyp.wilcoxon_signed_rank(p1, ys=p2)
  assert_true(approx(wil.stat, 0.0))
  assert_true(approx(wil.p_value, 0.0625))

  let kw = @hyp.kruskal_wallis([x, y, g3])
  assert_true(approx(kw.stat, 15.7024951629))
  assert_true(approx(kw.p_value, 0.000389266024127))

  let pr = @hyp.pearson_r(p1, p2)
  assert_true(approx(pr.stat, 0.986393923832))
  assert_true(approx(pr.p_value, 0.0019012746602))

  let sr = @hyp.spearman_rho(p1, p2)
  assert_true(approx(sr.stat, 1.0))
  assert_true(sr.p_value < 1.0e-12)

  let kt = @hyp.kendall_tau(p1, p2)
  assert_true(approx(kt.stat, 1.0))
  assert_true(approx(kt.p_value, 0.0166666666667))

  let adj = @hyp.adjust_pvalues([0.01, 0.04, 0.03, 0.20], method_=BhFdr)
  assert_true(approx(adj[0], 0.04))
  assert_true(approx(adj[1], 0.0533333333333))
  assert_true(approx(adj[2], 0.0533333333333))
  assert_true(approx(adj[3], 0.2))

  // User DIY distribution via open trait ContinuousDist
  let tri : CustomTriangular = { hi: 4.0, }
  let ks_diy = @hyp.ks_1samp(x, tri)
  assert_true(ks_diy.stat > 0.0 && ks_diy.stat <= 1.0)
}
