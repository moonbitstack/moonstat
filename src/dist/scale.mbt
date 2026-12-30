///|
/// Rayleigh distribution on `[0, +inf)` with scale `sigma > 0`.
#derive(Eq, @debug.Debug)
pub struct Rayleigh {
  sigma : Double
}

///|
/// Constructs a `Rayleigh` distribution with `sigma > 0`.
pub fn Rayleigh::new(sigma~ : Double = 1.0) -> Rayleigh raise @spec.Refused {
  if sigma <= 0.0 || sigma.is_nan() || sigma.is_inf() {
    raise @spec.InvalidParam("sigma must be finite and positive")
  }
  { sigma, }
}

///|
pub fn Rayleigh::log_pdf(self : Rayleigh, x : Double) -> Double {
  if x < 0.0 {
    @double.neg_infinity
  } else {
    let s2 = self.sigma * self.sigma
    @math.ln(x) - @math.ln(s2) - 0.5 * x * x / s2
  }
}

///|
pub fn Rayleigh::pdf(self : Rayleigh, x : Double) -> Double {
  if x < 0.0 {
    0.0
  } else {
    let s2 = self.sigma * self.sigma
    x / s2 * @math.exp(-0.5 * x * x / s2)
  }
}

///|
pub fn Rayleigh::cdf(self : Rayleigh, x : Double) -> Double {
  if x <= 0.0 {
    0.0
  } else {
    -@math.expm1(-0.5 * x * x / (self.sigma * self.sigma))
  }
}

///|
pub fn Rayleigh::sf(self : Rayleigh, x : Double) -> Double {
  if x <= 0.0 {
    1.0
  } else {
    @math.exp(-0.5 * x * x / (self.sigma * self.sigma))
  }
}

///|
pub fn Rayleigh::ppf(self : Rayleigh, q : Double) -> Double raise @spec.Refused {
  check_q(q)
  if q == 0.0 {
    0.0
  } else if q == 1.0 {
    @double.infinity
  } else {
    self.sigma * (-2.0 * ln1p(-q)).sqrt()
  }
}

///|
pub fn Rayleigh::mean(self : Rayleigh) -> Double? {
  Some(self.sigma * (0.5 * @math.PI).sqrt())
}

///|
pub fn Rayleigh::variance(self : Rayleigh) -> Double? {
  Some(self.sigma * self.sigma * (2.0 - 0.5 * @math.PI))
}

///|
pub fn[R : @contract.Rng] Rayleigh::sample(self : Rayleigh, rng : R) -> Double {
  let u = rng_unit(rng).clamp(min=1.0e-15, max=1.0 - 1.0e-15)
  self.sigma * (-2.0 * @math.ln(u)).sqrt()
}

///|
pub impl @spec.ContinuousDist for Rayleigh with fn pdf(self, x) {
  self.pdf(x)
}

///|
pub impl @spec.ContinuousDist for Rayleigh with fn log_pdf(self, x) {
  self.log_pdf(x)
}

///|
pub impl @spec.ContinuousDist for Rayleigh with fn cdf(self, x) {
  self.cdf(x)
}

///|
pub impl @spec.ContinuousDist for Rayleigh with fn sf(self, x) {
  self.sf(x)
}

///|
pub impl @spec.ContinuousDist for Rayleigh with fn ppf(self, q) {
  self.ppf(q)
}

///|
pub impl @spec.ContinuousDist for Rayleigh with fn mean(self) {
  self.mean()
}

///|
pub impl @spec.ContinuousDist for Rayleigh with fn variance(self) {
  self.variance()
}

///|
/// Logistic distribution with location `loc` and scale `scale > 0`.
#derive(Eq, @debug.Debug)
pub struct Logistic {
  loc : Double
  scale : Double
}

///|
/// Constructs a `Logistic` distribution with `scale > 0`.
pub fn Logistic::new(
  loc~ : Double = 0.0,
  scale~ : Double = 1.0,
) -> Logistic raise @spec.Refused {
  if scale <= 0.0 || scale.is_nan() || scale.is_inf() {
    raise @spec.InvalidParam("scale must be finite and positive")
  }
  if loc.is_nan() || loc.is_inf() {
    raise @spec.InvalidParam("loc must be finite")
  }
  { loc, scale, }
}

///|
pub fn Logistic::log_pdf(self : Logistic, x : Double) -> Double {
  let z = (x - self.loc) / self.scale
  let abs_z = z.abs()
  -abs_z - @math.ln(self.scale) - 2.0 * ln1p(@math.exp(-abs_z))
}

///|
pub fn Logistic::pdf(self : Logistic, x : Double) -> Double {
  @math.exp(self.log_pdf(x))
}

///|
pub fn Logistic::cdf(self : Logistic, x : Double) -> Double {
  let z = (x - self.loc) / self.scale
  if z >= 0.0 {
    1.0 / (1.0 + @math.exp(-z))
  } else {
    let e = @math.exp(z)
    e / (1.0 + e)
  }
}

///|
pub fn Logistic::sf(self : Logistic, x : Double) -> Double {
  let z = (x - self.loc) / self.scale
  if z >= 0.0 {
    let e = @math.exp(-z)
    e / (1.0 + e)
  } else {
    1.0 / (1.0 + @math.exp(z))
  }
}

///|
pub fn Logistic::ppf(self : Logistic, q : Double) -> Double raise @spec.Refused {
  check_q(q)
  if q == 0.0 {
    @double.neg_infinity
  } else if q == 1.0 {
    @double.infinity
  } else {
    self.loc + self.scale * @math.ln(q / (1.0 - q))
  }
}

///|
pub fn Logistic::mean(self : Logistic) -> Double? {
  Some(self.loc)
}

///|
pub fn Logistic::variance(self : Logistic) -> Double? {
  Some(self.scale * self.scale * @math.PI * @math.PI / 3.0)
}

///|
pub fn[R : @contract.Rng] Logistic::sample(self : Logistic, rng : R) -> Double {
  let u = rng_unit(rng).clamp(min=1.0e-15, max=1.0 - 1.0e-15)
  self.loc + self.scale * @math.ln(u / (1.0 - u))
}

///|
pub impl @spec.ContinuousDist for Logistic with fn pdf(self, x) {
  self.pdf(x)
}

///|
pub impl @spec.ContinuousDist for Logistic with fn log_pdf(self, x) {
  self.log_pdf(x)
}

///|
pub impl @spec.ContinuousDist for Logistic with fn cdf(self, x) {
  self.cdf(x)
}

///|
pub impl @spec.ContinuousDist for Logistic with fn sf(self, x) {
  self.sf(x)
}

///|
pub impl @spec.ContinuousDist for Logistic with fn ppf(self, q) {
  self.ppf(q)
}

///|
pub impl @spec.ContinuousDist for Logistic with fn mean(self) {
  self.mean()
}

///|
pub impl @spec.ContinuousDist for Logistic with fn variance(self) {
  self.variance()
}
