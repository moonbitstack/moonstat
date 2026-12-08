///|
fn check_q(q : Double) -> Unit raise @spec.Refused {
  if q.is_nan() || q < 0.0 || q > 1.0 {
    raise @spec.InvalidParam("quantile q must be in [0, 1]")
  }
}

///|
fn invert_cdf(
  cdf_fn : (Double) -> Double,
  q : Double,
  lo_init : Double,
  hi_init : Double,
  expand_lo : Bool,
  expand_hi : Bool,
) -> Double raise @spec.Refused {
  check_q(q)
  if q == 0.0 {
    return lo_init
  }
  if q == 1.0 {
    return hi_init
  }
  let mut lo = lo_init
  let mut hi = hi_init
  if expand_lo {
    for _ in 0..<80 {
      if cdf_fn(lo) <= q {
        break
      }
      lo = lo * 2.0 - 1.0
    }
  }
  if expand_hi {
    for _ in 0..<80 {
      if cdf_fn(hi) >= q {
        break
      }
      hi = if hi <= 0.0 { 1.0 } else { hi * 2.0 }
    }
  }
  for _ in 0..<100 {
    let mid = 0.5 * (lo + hi)
    if hi - lo <= 1.0e-13 * (1.0 + mid.abs()) {
      return mid
    }
    if cdf_fn(mid) < q {
      lo = mid
    } else {
      hi = mid
    }
  }
  0.5 * (lo + hi)
}

///|
#derive(Eq, @debug.Debug)
pub struct Normal {
  mu : Double
  sigma : Double
}

///|
pub fn Normal::new(
  mu~ : Double = 0.0,
  sigma~ : Double = 1.0,
) -> Normal raise @spec.Refused {
  if mu.is_nan() ||
    mu.is_inf() ||
    sigma.is_nan() ||
    sigma.is_inf() ||
    sigma <= 0.0 {
    raise @spec.InvalidParam("Normal requires finite mu and sigma > 0")
  }
  { mu, sigma, }
}

///|
pub fn Normal::mle(xs : ArrayView[Double]) -> Normal raise @spec.Refused {
  let m = @spec.mean(xs)
  let s = @spec.std(xs, ddof=0)
  Normal::new(mu=m, sigma=s)
}

///|
pub fn[R : @contract.Rng] Normal::sample(self : Normal, rng : R) -> Double {
  @moonrand.normalvariate(rng, mu=self.mu, sigma=self.sigma)
}

///|
pub fn[R : @contract.Rng] Normal::sample_n(
  self : Normal,
  rng : R,
  n : Int32,
) -> Array[Double] raise @spec.Refused {
  if n < 0 {
    raise @spec.InvalidParam("sample count must be >= 0")
  }
  Array::makei(n, fn(_) { self.sample(rng) })
}

///|
pub fn Normal::log_pdf(self : Normal, x : Double) -> Double {
  let z = (x - self.mu) / self.sigma
  -0.5 * z * z - @math.ln(self.sigma) - 0.5 * @math.ln(2.0 * @math.PI)
}

///|
pub fn Normal::pdf(self : Normal, x : Double) -> Double {
  @math.exp(self.log_pdf(x))
}

///|
pub fn Normal::cdf(self : Normal, x : Double) -> Double {
  let z = (x - self.mu) / (self.sigma * 2.0.sqrt())
  0.5 * (1.0 + @special.erf(z))
}

///|
pub fn Normal::sf(self : Normal, x : Double) -> Double {
  let z = (x - self.mu) / (self.sigma * 2.0.sqrt())
  0.5 * @special.erfc(z)
}

///|
pub fn Normal::ppf(self : Normal, q : Double) -> Double raise @spec.Refused {
  check_q(q)
  if q == 0.0 {
    return @double.neg_infinity
  }
  if q == 1.0 {
    return @double.infinity
  }
  let z = 2.0.sqrt() * @special.erfinv(2.0 * q - 1.0)
  self.mu + self.sigma * z
}

///|
pub fn Normal::mean(self : Normal) -> Double? {
  Some(self.mu)
}

///|
pub fn Normal::variance(self : Normal) -> Double? {
  Some(self.sigma * self.sigma)
}

///|
pub impl @spec.ContinuousDist for Normal with fn log_pdf(self, x) {
  self.log_pdf(x)
}

///|
pub impl @spec.ContinuousDist for Normal with fn pdf(self, x) {
  self.pdf(x)
}

///|
pub impl @spec.ContinuousDist for Normal with fn cdf(self, x) {
  self.cdf(x)
}

///|
pub impl @spec.ContinuousDist for Normal with fn sf(self, x) {
  self.sf(x)
}

///|
pub impl @spec.ContinuousDist for Normal with fn ppf(self, q) {
  self.ppf(q)
}

///|
pub impl @spec.ContinuousDist for Normal with fn mean(self) {
  self.mean()
}

///|
pub impl @spec.ContinuousDist for Normal with fn variance(self) {
  self.variance()
}

///|
#derive(Eq, @debug.Debug)
pub struct StudentT {
  df : Double
}

///|
pub fn StudentT::new(df : Double) -> StudentT raise @spec.Refused {
  if df.is_nan() || df.is_inf() || df <= 0.0 {
    raise @spec.InvalidParam("StudentT requires df > 0")
  }
  { df, }
}

///|
pub fn[R : @contract.Rng] StudentT::sample(self : StudentT, rng : R) -> Double {
  @moonrand.student_t(rng, self.df)
}

///|
pub fn StudentT::log_pdf(self : StudentT, x : Double) -> Double {
  let v = self.df
  @special.lgamma(0.5 * (v + 1.0)) -
  @special.lgamma(0.5 * v) -
  0.5 * @math.ln(v * @math.PI) -
  0.5 * (v + 1.0) * @math.ln(1.0 + x * x / v)
}

///|
pub fn StudentT::pdf(self : StudentT, x : Double) -> Double {
  @math.exp(self.log_pdf(x))
}

///|
pub fn StudentT::cdf(self : StudentT, x : Double) -> Double {
  if x == 0.0 {
    return 0.5
  }
  let v = self.df
  let t2 = x * x
  let ib = @special.incbeta(0.5 * v, 0.5, v / (v + t2))
  if x > 0.0 {
    1.0 - 0.5 * ib
  } else {
    0.5 * ib
  }
}

///|
pub fn StudentT::sf(self : StudentT, x : Double) -> Double {
  1.0 - self.cdf(x)
}

///|
pub fn StudentT::ppf(self : StudentT, q : Double) -> Double raise @spec.Refused {
  check_q(q)
  if q == 0.0 {
    return @double.neg_infinity
  }
  if q == 1.0 {
    return @double.infinity
  }
  if q == 0.5 {
    return 0.0
  }
  invert_cdf(fn(x) { self.cdf(x) }, q, -4.0, 4.0, true, true)
}

///|
pub fn StudentT::mean(self : StudentT) -> Double? {
  if self.df > 1.0 {
    Some(0.0)
  } else {
    None
  }
}

///|
pub fn StudentT::variance(self : StudentT) -> Double? {
  if self.df > 2.0 {
    Some(self.df / (self.df - 2.0))
  } else {
    None
  }
}

///|
pub impl @spec.ContinuousDist for StudentT with fn log_pdf(self, x) {
  self.log_pdf(x)
}

///|
pub impl @spec.ContinuousDist for StudentT with fn pdf(self, x) {
  self.pdf(x)
}

///|
pub impl @spec.ContinuousDist for StudentT with fn cdf(self, x) {
  self.cdf(x)
}

///|
pub impl @spec.ContinuousDist for StudentT with fn sf(self, x) {
  self.sf(x)
}

///|
pub impl @spec.ContinuousDist for StudentT with fn ppf(self, q) {
  self.ppf(q)
}

///|
pub impl @spec.ContinuousDist for StudentT with fn mean(self) {
  self.mean()
}

///|
pub impl @spec.ContinuousDist for StudentT with fn variance(self) {
  self.variance()
}

///|
#derive(Eq, @debug.Debug)
pub struct ChiSquared {
  df : Double
}

///|
pub fn ChiSquared::new(df : Double) -> ChiSquared raise @spec.Refused {
  if df.is_nan() || df.is_inf() || df <= 0.0 {
    raise @spec.InvalidParam("ChiSquared requires df > 0")
  }
  { df, }
}

///|
pub fn[R : @contract.Rng] ChiSquared::sample(
  self : ChiSquared,
  rng : R,
) -> Double {
  @moonrand.chi_squared(rng, self.df)
}

///|
pub fn ChiSquared::log_pdf(self : ChiSquared, x : Double) -> Double {
  if x <= 0.0 {
    return @double.neg_infinity
  }
  let k = 0.5 * self.df
  (k - 1.0) * @math.ln(x) - 0.5 * x - k * @math.ln(2.0) - @special.lgamma(k)
}

///|
pub fn ChiSquared::pdf(self : ChiSquared, x : Double) -> Double {
  if x <= 0.0 {
    0.0
  } else {
    @math.exp(self.log_pdf(x))
  }
}

///|
pub fn ChiSquared::cdf(self : ChiSquared, x : Double) -> Double {
  if x <= 0.0 {
    0.0
  } else {
    @special.gammainc(0.5 * self.df, 0.5 * x)
  }
}

///|
pub fn ChiSquared::sf(self : ChiSquared, x : Double) -> Double {
  if x <= 0.0 {
    1.0
  } else {
    @special.gammaincc(0.5 * self.df, 0.5 * x)
  }
}

///|
pub fn ChiSquared::ppf(
  self : ChiSquared,
  q : Double,
) -> Double raise @spec.Refused {
  check_q(q)
  if q == 0.0 {
    return 0.0
  }
  if q == 1.0 {
    return @double.infinity
  }
  invert_cdf(fn(x) { self.cdf(x) }, q, 0.0, self.df + 8.0, false, true)
}

///|
pub fn ChiSquared::mean(self : ChiSquared) -> Double? {
  Some(self.df)
}

///|
pub fn ChiSquared::variance(self : ChiSquared) -> Double? {
  Some(2.0 * self.df)
}

///|
pub impl @spec.ContinuousDist for ChiSquared with fn log_pdf(self, x) {
  self.log_pdf(x)
}

///|
pub impl @spec.ContinuousDist for ChiSquared with fn pdf(self, x) {
  self.pdf(x)
}

///|
pub impl @spec.ContinuousDist for ChiSquared with fn cdf(self, x) {
  self.cdf(x)
}

///|
pub impl @spec.ContinuousDist for ChiSquared with fn sf(self, x) {
  self.sf(x)
}

///|
pub impl @spec.ContinuousDist for ChiSquared with fn ppf(self, q) {
  self.ppf(q)
}

///|
pub impl @spec.ContinuousDist for ChiSquared with fn mean(self) {
  self.mean()
}

///|
pub impl @spec.ContinuousDist for ChiSquared with fn variance(self) {
  self.variance()
}

///|
#derive(Eq, @debug.Debug)
pub struct FDist {
  dfn : Double
  dfd : Double
}

///|
pub fn FDist::new(dfn : Double, dfd : Double) -> FDist raise @spec.Refused {
  if dfn.is_nan() ||
    dfn.is_inf() ||
    dfn <= 0.0 ||
    dfd.is_nan() ||
    dfd.is_inf() ||
    dfd <= 0.0 {
    raise @spec.InvalidParam("FDist requires dfn > 0 and dfd > 0")
  }
  { dfn, dfd, }
}

///|
pub fn[R : @contract.Rng] FDist::sample(self : FDist, rng : R) -> Double {
  @moonrand.fisher_f(rng, self.dfn, self.dfd)
}

///|
pub fn FDist::log_pdf(self : FDist, x : Double) -> Double {
  if x <= 0.0 {
    return @double.neg_infinity
  }
  let d1 = self.dfn
  let d2 = self.dfd
  0.5 * d1 * @math.ln(d1) +
  0.5 * d2 * @math.ln(d2) +
  (0.5 * d1 - 1.0) * @math.ln(x) -
  0.5 * (d1 + d2) * @math.ln(d1 * x + d2) -
  @special.lbeta(0.5 * d1, 0.5 * d2)
}

///|
pub fn FDist::pdf(self : FDist, x : Double) -> Double {
  if x <= 0.0 {
    0.0
  } else {
    @math.exp(self.log_pdf(x))
  }
}

///|
pub fn FDist::cdf(self : FDist, x : Double) -> Double {
  if x <= 0.0 {
    return 0.0
  }
  let u = self.dfn * x / (self.dfn * x + self.dfd)
  @special.incbeta(0.5 * self.dfn, 0.5 * self.dfd, u)
}

///|
pub fn FDist::sf(self : FDist, x : Double) -> Double {
  1.0 - self.cdf(x)
}

///|
pub fn FDist::ppf(self : FDist, q : Double) -> Double raise @spec.Refused {
  check_q(q)
  if q == 0.0 {
    return 0.0
  }
  if q == 1.0 {
    return @double.infinity
  }
  invert_cdf(fn(x) { self.cdf(x) }, q, 0.0, 4.0, false, true)
}

///|
pub fn FDist::mean(self : FDist) -> Double? {
  if self.dfd > 2.0 {
    Some(self.dfd / (self.dfd - 2.0))
  } else {
    None
  }
}

///|
pub fn FDist::variance(self : FDist) -> Double? {
  if self.dfd > 4.0 {
    let d1 = self.dfn
    let d2 = self.dfd
    Some(
      2.0 *
      d2 *
      d2 *
      (d1 + d2 - 2.0) /
      (d1 * (d2 - 2.0) * (d2 - 2.0) * (d2 - 4.0)),
    )
  } else {
    None
  }
}

///|
pub impl @spec.ContinuousDist for FDist with fn log_pdf(self, x) {
  self.log_pdf(x)
}

///|
pub impl @spec.ContinuousDist for FDist with fn pdf(self, x) {
  self.pdf(x)
}

///|
pub impl @spec.ContinuousDist for FDist with fn cdf(self, x) {
  self.cdf(x)
}

///|
pub impl @spec.ContinuousDist for FDist with fn sf(self, x) {
  self.sf(x)
}

///|
pub impl @spec.ContinuousDist for FDist with fn ppf(self, q) {
  self.ppf(q)
}

///|
pub impl @spec.ContinuousDist for FDist with fn mean(self) {
  self.mean()
}

///|
pub impl @spec.ContinuousDist for FDist with fn variance(self) {
  self.variance()
}

///|
#derive(Eq, @debug.Debug)
pub struct Beta {
  alpha : Double
  beta : Double
}

///|
pub fn Beta::new(alpha : Double, beta : Double) -> Beta raise @spec.Refused {
  if alpha.is_nan() ||
    alpha.is_inf() ||
    alpha <= 0.0 ||
    beta.is_nan() ||
    beta.is_inf() ||
    beta <= 0.0 {
    raise @spec.InvalidParam("Beta requires alpha > 0 and beta > 0")
  }
  { alpha, beta, }
}

///|
pub fn[R : @contract.Rng] Beta::sample(self : Beta, rng : R) -> Double {
  @moonrand.betavariate(rng, self.alpha, self.beta)
}

///|
pub fn Beta::log_pdf(self : Beta, x : Double) -> Double {
  if x <= 0.0 || x >= 1.0 {
    return @double.neg_infinity
  }
  (self.alpha - 1.0) * @math.ln(x) +
  (self.beta - 1.0) * @math.ln(1.0 - x) -
  @special.lbeta(self.alpha, self.beta)
}

///|
pub fn Beta::pdf(self : Beta, x : Double) -> Double {
  if x <= 0.0 || x >= 1.0 {
    0.0
  } else {
    @math.exp(self.log_pdf(x))
  }
}

///|
pub fn Beta::cdf(self : Beta, x : Double) -> Double {
  if x <= 0.0 {
    0.0
  } else if x >= 1.0 {
    1.0
  } else {
    @special.incbeta(self.alpha, self.beta, x)
  }
}

///|
pub fn Beta::sf(self : Beta, x : Double) -> Double {
  1.0 - self.cdf(x)
}

///|
pub fn Beta::ppf(self : Beta, q : Double) -> Double raise @spec.Refused {
  invert_cdf(fn(x) { self.cdf(x) }, q, 0.0, 1.0, false, false)
}

///|
pub fn Beta::mean(self : Beta) -> Double? {
  Some(self.alpha / (self.alpha + self.beta))
}

///|
pub fn Beta::variance(self : Beta) -> Double? {
  let s = self.alpha + self.beta
  Some(self.alpha * self.beta / (s * s * (s + 1.0)))
}

///|
pub impl @spec.ContinuousDist for Beta with fn log_pdf(self, x) {
  self.log_pdf(x)
}

///|
pub impl @spec.ContinuousDist for Beta with fn pdf(self, x) {
  self.pdf(x)
}

///|
pub impl @spec.ContinuousDist for Beta with fn cdf(self, x) {
  self.cdf(x)
}

///|
pub impl @spec.ContinuousDist for Beta with fn sf(self, x) {
  self.sf(x)
}

///|
pub impl @spec.ContinuousDist for Beta with fn ppf(self, q) {
  self.ppf(q)
}

///|
pub impl @spec.ContinuousDist for Beta with fn mean(self) {
  self.mean()
}

///|
pub impl @spec.ContinuousDist for Beta with fn variance(self) {
  self.variance()
}

///|
#derive(Eq, @debug.Debug)
pub struct Gamma {
  shape : Double
  rate : Double
}

///|
pub fn Gamma::new(
  shape : Double,
  rate~ : Double = 1.0,
) -> Gamma raise @spec.Refused {
  if shape.is_nan() ||
    shape.is_inf() ||
    shape <= 0.0 ||
    rate.is_nan() ||
    rate.is_inf() ||
    rate <= 0.0 {
    raise @spec.InvalidParam("Gamma requires shape > 0 and rate > 0")
  }
  { shape, rate, }
}

///|
pub fn[R : @contract.Rng] Gamma::sample(self : Gamma, rng : R) -> Double {
  @moonrand.gammavariate(rng, self.shape, 1.0 / self.rate)
}

///|
pub fn Gamma::log_pdf(self : Gamma, x : Double) -> Double {
  if x <= 0.0 {
    return @double.neg_infinity
  }
  self.shape * @math.ln(self.rate) +
  (self.shape - 1.0) * @math.ln(x) -
  self.rate * x -
  @special.lgamma(self.shape)
}

///|
pub fn Gamma::pdf(self : Gamma, x : Double) -> Double {
  if x <= 0.0 {
    0.0
  } else {
    @math.exp(self.log_pdf(x))
  }
}

///|
pub fn Gamma::cdf(self : Gamma, x : Double) -> Double {
  if x <= 0.0 {
    0.0
  } else {
    @special.gammainc(self.shape, self.rate * x)
  }
}

///|
pub fn Gamma::sf(self : Gamma, x : Double) -> Double {
  if x <= 0.0 {
    1.0
  } else {
    @special.gammaincc(self.shape, self.rate * x)
  }
}

///|
pub fn Gamma::ppf(self : Gamma, q : Double) -> Double raise @spec.Refused {
  check_q(q)
  if q == 0.0 {
    return 0.0
  }
  if q == 1.0 {
    return @double.infinity
  }
  invert_cdf(
    fn(x) { self.cdf(x) },
    q,
    0.0,
    (self.shape + 4.0) / self.rate,
    false,
    true,
  )
}

///|
pub fn Gamma::mean(self : Gamma) -> Double? {
  Some(self.shape / self.rate)
}

///|
pub fn Gamma::variance(self : Gamma) -> Double? {
  Some(self.shape / (self.rate * self.rate))
}

///|
pub impl @spec.ContinuousDist for Gamma with fn log_pdf(self, x) {
  self.log_pdf(x)
}

///|
pub impl @spec.ContinuousDist for Gamma with fn pdf(self, x) {
  self.pdf(x)
}

///|
pub impl @spec.ContinuousDist for Gamma with fn cdf(self, x) {
  self.cdf(x)
}

///|
pub impl @spec.ContinuousDist for Gamma with fn sf(self, x) {
  self.sf(x)
}

///|
pub impl @spec.ContinuousDist for Gamma with fn ppf(self, q) {
  self.ppf(q)
}

///|
pub impl @spec.ContinuousDist for Gamma with fn mean(self) {
  self.mean()
}

///|
pub impl @spec.ContinuousDist for Gamma with fn variance(self) {
  self.variance()
}

///|
#derive(Eq, @debug.Debug)
pub struct Exponential {
  rate : Double
}

///|
pub fn Exponential::new(
  rate~ : Double = 1.0,
) -> Exponential raise @spec.Refused {
  if rate.is_nan() || rate.is_inf() || rate <= 0.0 {
    raise @spec.InvalidParam("Exponential requires rate > 0")
  }
  { rate, }
}

///|
pub fn Exponential::mle(
  xs : ArrayView[Double],
) -> Exponential raise @spec.Refused {
  let m = @spec.mean(xs)
  for x in xs {
    if x < 0.0 {
      raise @spec.InvalidParam("Exponential MLE requires non-negative values")
    }
  }
  Exponential::new(rate=1.0 / m)
}

///|
pub fn[R : @contract.Rng] Exponential::sample(
  self : Exponential,
  rng : R,
) -> Double {
  @moonrand.expovariate(rng, self.rate)
}

///|
pub fn Exponential::log_pdf(self : Exponential, x : Double) -> Double {
  if x < 0.0 {
    @double.neg_infinity
  } else {
    @math.ln(self.rate) - self.rate * x
  }
}

///|
pub fn Exponential::pdf(self : Exponential, x : Double) -> Double {
  if x < 0.0 {
    0.0
  } else {
    self.rate * @math.exp(-self.rate * x)
  }
}

///|
pub fn Exponential::cdf(self : Exponential, x : Double) -> Double {
  if x <= 0.0 {
    0.0
  } else {
    1.0 - @math.exp(-self.rate * x)
  }
}

///|
pub fn Exponential::sf(self : Exponential, x : Double) -> Double {
  if x <= 0.0 {
    1.0
  } else {
    @math.exp(-self.rate * x)
  }
}

///|
pub fn Exponential::ppf(
  self : Exponential,
  q : Double,
) -> Double raise @spec.Refused {
  check_q(q)
  if q == 0.0 {
    0.0
  } else if q == 1.0 {
    @double.infinity
  } else {
    -@math.ln(1.0 - q) / self.rate
  }
}

///|
pub fn Exponential::mean(self : Exponential) -> Double? {
  Some(1.0 / self.rate)
}

///|
pub fn Exponential::variance(self : Exponential) -> Double? {
  Some(1.0 / (self.rate * self.rate))
}

///|
pub impl @spec.ContinuousDist for Exponential with fn log_pdf(self, x) {
  self.log_pdf(x)
}

///|
pub impl @spec.ContinuousDist for Exponential with fn pdf(self, x) {
  self.pdf(x)
}

///|
pub impl @spec.ContinuousDist for Exponential with fn cdf(self, x) {
  self.cdf(x)
}

///|
pub impl @spec.ContinuousDist for Exponential with fn sf(self, x) {
  self.sf(x)
}

///|
pub impl @spec.ContinuousDist for Exponential with fn ppf(self, q) {
  self.ppf(q)
}

///|
pub impl @spec.ContinuousDist for Exponential with fn mean(self) {
  self.mean()
}

///|
pub impl @spec.ContinuousDist for Exponential with fn variance(self) {
  self.variance()
}

///|
#derive(Eq, @debug.Debug)
pub struct Uniform {
  a : Double
  b : Double
}

///|
pub fn Uniform::new(
  a~ : Double = 0.0,
  b~ : Double = 1.0,
) -> Uniform raise @spec.Refused {
  if a.is_nan() || a.is_inf() || b.is_nan() || b.is_inf() || b <= a {
    raise @spec.InvalidParam("Uniform requires finite a < b")
  }
  { a, b, }
}

///|
pub fn[R : @contract.Rng] Uniform::sample(self : Uniform, rng : R) -> Double {
  @moonrand.uniform(rng, self.a, self.b)
}

///|
pub fn Uniform::log_pdf(self : Uniform, x : Double) -> Double {
  if x < self.a || x > self.b {
    @double.neg_infinity
  } else {
    -@math.ln(self.b - self.a)
  }
}

///|
pub fn Uniform::pdf(self : Uniform, x : Double) -> Double {
  if x < self.a || x > self.b {
    0.0
  } else {
    1.0 / (self.b - self.a)
  }
}

///|
pub fn Uniform::cdf(self : Uniform, x : Double) -> Double {
  if x <= self.a {
    0.0
  } else if x >= self.b {
    1.0
  } else {
    (x - self.a) / (self.b - self.a)
  }
}

///|
pub fn Uniform::sf(self : Uniform, x : Double) -> Double {
  1.0 - self.cdf(x)
}

///|
pub fn Uniform::ppf(self : Uniform, q : Double) -> Double raise @spec.Refused {
  check_q(q)
  self.a + q * (self.b - self.a)
}

///|
pub fn Uniform::mean(self : Uniform) -> Double? {
  Some(0.5 * (self.a + self.b))
}

///|
pub fn Uniform::variance(self : Uniform) -> Double? {
  let w = self.b - self.a
  Some(w * w / 12.0)
}

///|
pub impl @spec.ContinuousDist for Uniform with fn log_pdf(self, x) {
  self.log_pdf(x)
}

///|
pub impl @spec.ContinuousDist for Uniform with fn pdf(self, x) {
  self.pdf(x)
}

///|
pub impl @spec.ContinuousDist for Uniform with fn cdf(self, x) {
  self.cdf(x)
}

///|
pub impl @spec.ContinuousDist for Uniform with fn sf(self, x) {
  self.sf(x)
}

///|
pub impl @spec.ContinuousDist for Uniform with fn ppf(self, q) {
  self.ppf(q)
}

///|
pub impl @spec.ContinuousDist for Uniform with fn mean(self) {
  self.mean()
}

///|
pub impl @spec.ContinuousDist for Uniform with fn variance(self) {
  self.variance()
}

///|
#derive(Eq, @debug.Debug)
pub struct LogNormal {
  mu : Double
  sigma : Double
}

///|
pub fn LogNormal::new(
  mu~ : Double = 0.0,
  sigma~ : Double = 1.0,
) -> LogNormal raise @spec.Refused {
  if mu.is_nan() ||
    mu.is_inf() ||
    sigma.is_nan() ||
    sigma.is_inf() ||
    sigma <= 0.0 {
    raise @spec.InvalidParam("LogNormal requires finite mu and sigma > 0")
  }
  { mu, sigma, }
}

///|
pub fn[R : @contract.Rng] LogNormal::sample(
  self : LogNormal,
  rng : R,
) -> Double {
  @moonrand.lognormvariate(rng, mu=self.mu, sigma=self.sigma)
}

///|
pub fn LogNormal::log_pdf(self : LogNormal, x : Double) -> Double {
  if x <= 0.0 {
    return @double.neg_infinity
  }
  let lnx = @math.ln(x)
  let z = (lnx - self.mu) / self.sigma
  -lnx - 0.5 * z * z - @math.ln(self.sigma) - 0.5 * @math.ln(2.0 * @math.PI)
}

///|
pub fn LogNormal::pdf(self : LogNormal, x : Double) -> Double {
  if x <= 0.0 {
    0.0
  } else {
    @math.exp(self.log_pdf(x))
  }
}

///|
pub fn LogNormal::cdf(self : LogNormal, x : Double) -> Double {
  if x <= 0.0 {
    0.0
  } else {
    let z = (@math.ln(x) - self.mu) / (self.sigma * 2.0.sqrt())
    0.5 * (1.0 + @special.erf(z))
  }
}

///|
pub fn LogNormal::sf(self : LogNormal, x : Double) -> Double {
  1.0 - self.cdf(x)
}

///|
pub fn LogNormal::ppf(
  self : LogNormal,
  q : Double,
) -> Double raise @spec.Refused {
  check_q(q)
  if q == 0.0 {
    return 0.0
  }
  if q == 1.0 {
    return @double.infinity
  }
  let z = 2.0.sqrt() * @special.erfinv(2.0 * q - 1.0)
  @math.exp(self.mu + self.sigma * z)
}

///|
pub fn LogNormal::mean(self : LogNormal) -> Double? {
  Some(@math.exp(self.mu + 0.5 * self.sigma * self.sigma))
}

///|
pub fn LogNormal::variance(self : LogNormal) -> Double? {
  let s2 = self.sigma * self.sigma
  Some((@math.exp(s2) - 1.0) * @math.exp(2.0 * self.mu + s2))
}

///|
pub impl @spec.ContinuousDist for LogNormal with fn log_pdf(self, x) {
  self.log_pdf(x)
}

///|
pub impl @spec.ContinuousDist for LogNormal with fn pdf(self, x) {
  self.pdf(x)
}

///|
pub impl @spec.ContinuousDist for LogNormal with fn cdf(self, x) {
  self.cdf(x)
}

///|
pub impl @spec.ContinuousDist for LogNormal with fn sf(self, x) {
  self.sf(x)
}

///|
pub impl @spec.ContinuousDist for LogNormal with fn ppf(self, q) {
  self.ppf(q)
}

///|
pub impl @spec.ContinuousDist for LogNormal with fn mean(self) {
  self.mean()
}

///|
pub impl @spec.ContinuousDist for LogNormal with fn variance(self) {
  self.variance()
}

///|
#derive(Eq, @debug.Debug)
pub struct Weibull {
  k : Double
  scale : Double
}

///|
pub fn Weibull::new(
  k : Double,
  scale~ : Double = 1.0,
) -> Weibull raise @spec.Refused {
  if k.is_nan() ||
    k.is_inf() ||
    k <= 0.0 ||
    scale.is_nan() ||
    scale.is_inf() ||
    scale <= 0.0 {
    raise @spec.InvalidParam("Weibull requires k > 0 and scale > 0")
  }
  { k, scale, }
}

///|
pub fn[R : @contract.Rng] Weibull::sample(self : Weibull, rng : R) -> Double {
  @moonrand.weibullvariate(rng, self.scale, self.k)
}

///|
pub fn Weibull::log_pdf(self : Weibull, x : Double) -> Double {
  if x <= 0.0 {
    return @double.neg_infinity
  }
  let u = x / self.scale
  @math.ln(self.k / self.scale) +
  (self.k - 1.0) * @math.ln(u) -
  @math.pow(u, self.k)
}

///|
pub fn Weibull::pdf(self : Weibull, x : Double) -> Double {
  if x <= 0.0 {
    0.0
  } else {
    @math.exp(self.log_pdf(x))
  }
}

///|
pub fn Weibull::cdf(self : Weibull, x : Double) -> Double {
  if x <= 0.0 {
    0.0
  } else {
    1.0 - @math.exp(-@math.pow(x / self.scale, self.k))
  }
}

///|
pub fn Weibull::sf(self : Weibull, x : Double) -> Double {
  if x <= 0.0 {
    1.0
  } else {
    @math.exp(-@math.pow(x / self.scale, self.k))
  }
}

///|
pub fn Weibull::ppf(self : Weibull, q : Double) -> Double raise @spec.Refused {
  check_q(q)
  if q == 0.0 {
    0.0
  } else if q == 1.0 {
    @double.infinity
  } else {
    self.scale * @math.pow(-@math.ln(1.0 - q), 1.0 / self.k)
  }
}

///|
pub fn Weibull::mean(self : Weibull) -> Double? {
  Some(self.scale * @special.gamma(1.0 + 1.0 / self.k))
}

///|
pub fn Weibull::variance(self : Weibull) -> Double? {
  let g1 = @special.gamma(1.0 + 1.0 / self.k)
  let g2 = @special.gamma(1.0 + 2.0 / self.k)
  Some(self.scale * self.scale * (g2 - g1 * g1))
}

///|
pub impl @spec.ContinuousDist for Weibull with fn log_pdf(self, x) {
  self.log_pdf(x)
}

///|
pub impl @spec.ContinuousDist for Weibull with fn pdf(self, x) {
  self.pdf(x)
}

///|
pub impl @spec.ContinuousDist for Weibull with fn cdf(self, x) {
  self.cdf(x)
}

///|
pub impl @spec.ContinuousDist for Weibull with fn sf(self, x) {
  self.sf(x)
}

///|
pub impl @spec.ContinuousDist for Weibull with fn ppf(self, q) {
  self.ppf(q)
}

///|
pub impl @spec.ContinuousDist for Weibull with fn mean(self) {
  self.mean()
}

///|
pub impl @spec.ContinuousDist for Weibull with fn variance(self) {
  self.variance()
}

///|
#derive(Eq, @debug.Debug)
pub struct Cauchy {
  loc : Double
  scale : Double
}

///|
pub fn Cauchy::new(
  loc~ : Double = 0.0,
  scale~ : Double = 1.0,
) -> Cauchy raise @spec.Refused {
  if loc.is_nan() ||
    loc.is_inf() ||
    scale.is_nan() ||
    scale.is_inf() ||
    scale <= 0.0 {
    raise @spec.InvalidParam("Cauchy requires finite loc and scale > 0")
  }
  { loc, scale, }
}

///|
pub fn[R : @contract.Rng] Cauchy::sample(self : Cauchy, rng : R) -> Double {
  @moonrand.cauchy(rng, loc=self.loc, scale=self.scale)
}

///|
pub fn Cauchy::log_pdf(self : Cauchy, x : Double) -> Double {
  let z = (x - self.loc) / self.scale
  -@math.ln(@math.PI * self.scale * (1.0 + z * z))
}

///|
pub fn Cauchy::pdf(self : Cauchy, x : Double) -> Double {
  @math.exp(self.log_pdf(x))
}

///|
pub fn Cauchy::cdf(self : Cauchy, x : Double) -> Double {
  0.5 + @math.atan((x - self.loc) / self.scale) / @math.PI
}

///|
pub fn Cauchy::sf(self : Cauchy, x : Double) -> Double {
  1.0 - self.cdf(x)
}

///|
pub fn Cauchy::ppf(self : Cauchy, q : Double) -> Double raise @spec.Refused {
  check_q(q)
  if q == 0.0 {
    return @double.neg_infinity
  }
  if q == 1.0 {
    return @double.infinity
  }
  self.loc + self.scale * @math.tan(@math.PI * (q - 0.5))
}

///|
pub fn Cauchy::mean(_self : Cauchy) -> Double? {
  None
}

///|
pub fn Cauchy::variance(_self : Cauchy) -> Double? {
  None
}

///|
pub impl @spec.ContinuousDist for Cauchy with fn log_pdf(self, x) {
  self.log_pdf(x)
}

///|
pub impl @spec.ContinuousDist for Cauchy with fn pdf(self, x) {
  self.pdf(x)
}

///|
pub impl @spec.ContinuousDist for Cauchy with fn cdf(self, x) {
  self.cdf(x)
}

///|
pub impl @spec.ContinuousDist for Cauchy with fn sf(self, x) {
  self.sf(x)
}

///|
pub impl @spec.ContinuousDist for Cauchy with fn ppf(self, q) {
  self.ppf(q)
}

///|
pub impl @spec.ContinuousDist for Cauchy with fn mean(self) {
  self.mean()
}

///|
pub impl @spec.ContinuousDist for Cauchy with fn variance(self) {
  self.variance()
}

///|
#derive(Eq, @debug.Debug)
pub struct Laplace {
  loc : Double
  scale : Double
}

///|
pub fn Laplace::new(
  loc~ : Double = 0.0,
  scale~ : Double = 1.0,
) -> Laplace raise @spec.Refused {
  if loc.is_nan() ||
    loc.is_inf() ||
    scale.is_nan() ||
    scale.is_inf() ||
    scale <= 0.0 {
    raise @spec.InvalidParam("Laplace requires finite loc and scale > 0")
  }
  { loc, scale, }
}

///|
pub fn[R : @contract.Rng] Laplace::sample(self : Laplace, rng : R) -> Double {
  @moonrand.laplace(rng, loc=self.loc, scale=self.scale)
}

///|
pub fn Laplace::log_pdf(self : Laplace, x : Double) -> Double {
  -@math.ln(2.0 * self.scale) - (x - self.loc).abs() / self.scale
}

///|
pub fn Laplace::pdf(self : Laplace, x : Double) -> Double {
  @math.exp(self.log_pdf(x))
}

///|
pub fn Laplace::cdf(self : Laplace, x : Double) -> Double {
  let z = (x - self.loc) / self.scale
  if z < 0.0 {
    0.5 * @math.exp(z)
  } else {
    1.0 - 0.5 * @math.exp(-z)
  }
}

///|
pub fn Laplace::sf(self : Laplace, x : Double) -> Double {
  1.0 - self.cdf(x)
}

///|
pub fn Laplace::ppf(self : Laplace, q : Double) -> Double raise @spec.Refused {
  check_q(q)
  if q == 0.0 {
    return @double.neg_infinity
  }
  if q == 1.0 {
    return @double.infinity
  }
  if q < 0.5 {
    self.loc + self.scale * @math.ln(2.0 * q)
  } else {
    self.loc - self.scale * @math.ln(2.0 * (1.0 - q))
  }
}

///|
pub fn Laplace::mean(self : Laplace) -> Double? {
  Some(self.loc)
}

///|
pub fn Laplace::variance(self : Laplace) -> Double? {
  Some(2.0 * self.scale * self.scale)
}

///|
pub impl @spec.ContinuousDist for Laplace with fn log_pdf(self, x) {
  self.log_pdf(x)
}

///|
pub impl @spec.ContinuousDist for Laplace with fn pdf(self, x) {
  self.pdf(x)
}

///|
pub impl @spec.ContinuousDist for Laplace with fn cdf(self, x) {
  self.cdf(x)
}

///|
pub impl @spec.ContinuousDist for Laplace with fn sf(self, x) {
  self.sf(x)
}

///|
pub impl @spec.ContinuousDist for Laplace with fn ppf(self, q) {
  self.ppf(q)
}

///|
pub impl @spec.ContinuousDist for Laplace with fn mean(self) {
  self.mean()
}

///|
pub impl @spec.ContinuousDist for Laplace with fn variance(self) {
  self.variance()
}
