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
