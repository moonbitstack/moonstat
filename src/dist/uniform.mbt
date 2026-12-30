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
