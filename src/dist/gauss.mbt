///|
/// Truncated normal distribution on `[low, high]` with underlying location `mu` and scale `sigma > 0`.
#derive(Eq, @debug.Debug)
pub struct TruncNormal {
  mu : Double
  sigma : Double
  low : Double
  high : Double
  cdf_low : Double
  cdf_high : Double
  log_z : Double
}

///|
/// Constructs a `TruncNormal` distribution with `sigma > 0` and `low < high`.
pub fn TruncNormal::new(
  mu~ : Double = 0.0,
  sigma~ : Double = 1.0,
  low~ : Double = -1.0e9,
  high~ : Double = 1.0e9,
) -> TruncNormal raise @spec.Refused {
  if sigma <= 0.0 || sigma.is_nan() || sigma.is_inf() {
    raise @spec.InvalidParam("sigma must be finite and positive")
  }
  if low >= high || low.is_nan() || high.is_nan() {
    raise @spec.InvalidParam("low must be strictly less than high")
  }
  let base = Normal::new(mu~, sigma~)
  let cdf_low = base.cdf(low)
  let cdf_high = base.cdf(high)
  let z = cdf_high - cdf_low
  if z <= 0.0 {
    raise @spec.InvalidParam("truncation interval has zero probability mass")
  }
  { mu, sigma, low, high, cdf_low, cdf_high, log_z: @math.ln(z), }
}

///|
pub fn TruncNormal::log_pdf(self : TruncNormal, x : Double) -> Double {
  if x < self.low || x > self.high {
    @double.neg_infinity
  } else {
    let z = (x - self.mu) / self.sigma
    -0.5 * z * z - @math.ln(self.sigma * (2.0 * @math.PI).sqrt()) - self.log_z
  }
}

///|
pub fn TruncNormal::pdf(self : TruncNormal, x : Double) -> Double {
  @math.exp(self.log_pdf(x))
}

///|
pub fn TruncNormal::cdf(self : TruncNormal, x : Double) -> Double {
  if x <= self.low {
    0.0
  } else if x >= self.high {
    1.0
  } else {
    let base_cdf = 0.5 *
      (1.0 + @special.erf((x - self.mu) / (self.sigma * 2.0.sqrt())))
    ((base_cdf - self.cdf_low) / (self.cdf_high - self.cdf_low)).clamp(
      min=0.0,
      max=1.0,
    )
  }
}

///|
pub fn TruncNormal::sf(self : TruncNormal, x : Double) -> Double {
  1.0 - self.cdf(x)
}

///|
pub fn TruncNormal::ppf(
  self : TruncNormal,
  q : Double,
) -> Double raise @spec.Refused {
  check_q(q)
  if q == 0.0 {
    return self.low
  }
  if q == 1.0 {
    return self.high
  }
  let p = self.cdf_low + q * (self.cdf_high - self.cdf_low)
  let x = self.mu + self.sigma * ndtri(p)
  x.clamp(min=self.low, max=self.high)
}

///|
pub fn TruncNormal::mean(self : TruncNormal) -> Double? {
  let a = (self.low - self.mu) / self.sigma
  let b = (self.high - self.mu) / self.sigma
  let std_n = Normal::new() catch { _ => return None }
  let z = self.cdf_high - self.cdf_low
  Some(self.mu + self.sigma * (std_n.pdf(a) - std_n.pdf(b)) / z)
}

///|
pub fn TruncNormal::variance(self : TruncNormal) -> Double? {
  let a = (self.low - self.mu) / self.sigma
  let b = (self.high - self.mu) / self.sigma
  let std_n = Normal::new() catch { _ => return None }
  let z = self.cdf_high - self.cdf_low
  let fa = if a.is_inf() { 0.0 } else { a * std_n.pdf(a) }
  let fb = if b.is_inf() { 0.0 } else { b * std_n.pdf(b) }
  let d = (std_n.pdf(a) - std_n.pdf(b)) / z
  let v = self.sigma * self.sigma * (1.0 + (fa - fb) / z - d * d)
  Some(if v < 0.0 { 0.0 } else { v })
}

///|
pub fn[R : @contract.Rng] TruncNormal::sample(
  self : TruncNormal,
  rng : R,
) -> Double {
  let u = rng_unit(rng)
  let p = self.cdf_low + u * (self.cdf_high - self.cdf_low)
  (self.mu + self.sigma * ndtri(p.clamp(min=1.0e-15, max=1.0 - 1.0e-15))).clamp(
    min=self.low,
    max=self.high,
  )
}

///|
pub impl @spec.ContinuousDist for TruncNormal with fn pdf(self, x) {
  self.pdf(x)
}

///|
pub impl @spec.ContinuousDist for TruncNormal with fn log_pdf(self, x) {
  self.log_pdf(x)
}

///|
pub impl @spec.ContinuousDist for TruncNormal with fn cdf(self, x) {
  self.cdf(x)
}

///|
pub impl @spec.ContinuousDist for TruncNormal with fn sf(self, x) {
  self.sf(x)
}

///|
pub impl @spec.ContinuousDist for TruncNormal with fn ppf(self, q) {
  self.ppf(q)
}

///|
pub impl @spec.ContinuousDist for TruncNormal with fn mean(self) {
  self.mean()
}

///|
pub impl @spec.ContinuousDist for TruncNormal with fn variance(self) {
  self.variance()
}

///|
/// Half-normal distribution on `[0, +inf)` with scale `sigma > 0`.
#derive(Eq, @debug.Debug)
pub struct HalfNormal {
  sigma : Double
}

///|
/// Constructs a `HalfNormal` distribution with `sigma > 0`.
pub fn HalfNormal::new(sigma~ : Double = 1.0) -> HalfNormal raise @spec.Refused {
  if sigma <= 0.0 || sigma.is_nan() || sigma.is_inf() {
    raise @spec.InvalidParam("sigma must be finite and positive")
  }
  { sigma, }
}

///|
pub fn HalfNormal::log_pdf(self : HalfNormal, x : Double) -> Double {
  if x < 0.0 {
    @double.neg_infinity
  } else {
    0.5 * @math.ln(2.0 / @math.PI) -
    @math.ln(self.sigma) -
    0.5 * x * x / (self.sigma * self.sigma)
  }
}

///|
pub fn HalfNormal::pdf(self : HalfNormal, x : Double) -> Double {
  @math.exp(self.log_pdf(x))
}

///|
pub fn HalfNormal::cdf(self : HalfNormal, x : Double) -> Double {
  if x <= 0.0 {
    0.0
  } else {
    @special.erf(x / (self.sigma * 2.0.sqrt()))
  }
}

///|
pub fn HalfNormal::sf(self : HalfNormal, x : Double) -> Double {
  if x <= 0.0 {
    1.0
  } else {
    @special.erfc(x / (self.sigma * 2.0.sqrt()))
  }
}

///|
pub fn HalfNormal::ppf(
  self : HalfNormal,
  q : Double,
) -> Double raise @spec.Refused {
  check_q(q)
  if q == 0.0 {
    0.0
  } else if q == 1.0 {
    @double.infinity
  } else {
    self.sigma * ndtri(0.5 * (1.0 + q))
  }
}

///|
pub fn HalfNormal::mean(self : HalfNormal) -> Double? {
  Some(self.sigma * (2.0 / @math.PI).sqrt())
}

///|
pub fn HalfNormal::variance(self : HalfNormal) -> Double? {
  Some(self.sigma * self.sigma * (1.0 - 2.0 / @math.PI))
}

///|
pub fn[R : @contract.Rng] HalfNormal::sample(
  self : HalfNormal,
  rng : R,
) -> Double {
  @moonrand.normalvariate(rng, mu=0.0, sigma=self.sigma).abs()
}

///|
pub impl @spec.ContinuousDist for HalfNormal with fn pdf(self, x) {
  self.pdf(x)
}

///|
pub impl @spec.ContinuousDist for HalfNormal with fn log_pdf(self, x) {
  self.log_pdf(x)
}

///|
pub impl @spec.ContinuousDist for HalfNormal with fn cdf(self, x) {
  self.cdf(x)
}

///|
pub impl @spec.ContinuousDist for HalfNormal with fn sf(self, x) {
  self.sf(x)
}

///|
pub impl @spec.ContinuousDist for HalfNormal with fn ppf(self, q) {
  self.ppf(q)
}

///|
pub impl @spec.ContinuousDist for HalfNormal with fn mean(self) {
  self.mean()
}

///|
pub impl @spec.ContinuousDist for HalfNormal with fn variance(self) {
  self.variance()
}
