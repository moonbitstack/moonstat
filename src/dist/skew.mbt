///|
/// Azzalini skew-normal distribution with location `loc`, scale `scale > 0`, and shape `alpha`.
#derive(Eq, @debug.Debug)
pub struct SkewNormal {
  loc : Double
  scale : Double
  alpha : Double
}

///|
/// Constructs a `SkewNormal` distribution with `scale > 0`.
pub fn SkewNormal::new(
  loc~ : Double = 0.0,
  scale~ : Double = 1.0,
  alpha~ : Double = 0.0,
) -> SkewNormal raise @spec.Refused {
  if scale <= 0.0 || scale.is_nan() || scale.is_inf() {
    raise @spec.InvalidParam("scale must be finite and positive")
  }
  if loc.is_nan() || loc.is_inf() || alpha.is_nan() || alpha.is_inf() {
    raise @spec.InvalidParam("loc and alpha must be finite")
  }
  { loc, scale, alpha, }
}

///|
pub fn SkewNormal::log_pdf(self : SkewNormal, x : Double) -> Double {
  let z = (x - self.loc) / self.scale
  let log_phi = -0.5 * z * z - 0.5 * @math.ln(2.0 * @math.PI)
  let cap_phi = 0.5 * (1.0 + @special.erf(self.alpha * z / 2.0.sqrt()))
  if cap_phi <= 0.0 {
    @double.neg_infinity
  } else {
    @math.ln(2.0 / self.scale) + log_phi + @math.ln(cap_phi)
  }
}

///|
pub fn SkewNormal::pdf(self : SkewNormal, x : Double) -> Double {
  @math.exp(self.log_pdf(x))
}

///|
/// Evaluates the CDF by adaptive composite Simpson integration of the skew-normal density.
pub fn SkewNormal::cdf(self : SkewNormal, x : Double) -> Double {
  if x.is_nan() {
    return @double.not_a_number
  }
  let z = (x - self.loc) / self.scale
  if self.alpha == 0.0 {
    return 0.5 * (1.0 + @special.erf(z / 2.0.sqrt()))
  }
  if z <= -12.0 {
    return 0.0
  }
  if z >= 12.0 {
    return 1.0
  }
  let a = -12.0
  let n = 256
  let h = (z - a) / n.to_double()
  let mut sum = 0.0
  for i = 0; i <= n; i = i + 1 {
    let t = a + i.to_double() * h
    let w = if i == 0 || i == n { 1.0 } else if i % 2 == 1 { 4.0 } else { 2.0 }
    let phi = @math.exp(-0.5 * t * t) / (2.0 * @math.PI).sqrt()
    let cap = 0.5 * (1.0 + @special.erf(self.alpha * t / 2.0.sqrt()))
    sum += w * 2.0 * phi * cap
  }
  (sum * h / 3.0).clamp(min=0.0, max=1.0)
}

///|
pub fn SkewNormal::sf(self : SkewNormal, x : Double) -> Double {
  1.0 - self.cdf(x)
}

///|
pub fn SkewNormal::ppf(
  self : SkewNormal,
  q : Double,
) -> Double raise @spec.Refused {
  invert_cdf(
    fn(x) { self.cdf(x) },
    q,
    self.loc - 4.0 * self.scale,
    self.loc + 4.0 * self.scale,
    true,
    true,
  )
}

///|
pub fn SkewNormal::mean(self : SkewNormal) -> Double? {
  let delta = self.alpha / (1.0 + self.alpha * self.alpha).sqrt()
  Some(self.loc + self.scale * delta * (2.0 / @math.PI).sqrt())
}

///|
pub fn SkewNormal::variance(self : SkewNormal) -> Double? {
  let delta = self.alpha / (1.0 + self.alpha * self.alpha).sqrt()
  Some(self.scale * self.scale * (1.0 - 2.0 * delta * delta / @math.PI))
}

///|
pub fn[R : @contract.Rng] SkewNormal::sample(
  self : SkewNormal,
  rng : R,
) -> Double {
  let delta = self.alpha / (1.0 + self.alpha * self.alpha).sqrt()
  let u0 = @moonrand.normalvariate(rng, mu=0.0, sigma=1.0)
  let v = @moonrand.normalvariate(rng, mu=0.0, sigma=1.0)
  let u1 = delta * u0 + (1.0 - delta * delta).sqrt() * v
  let z = if u0 >= 0.0 { u1 } else { -u1 }
  self.loc + self.scale * z
}

///|
pub impl @spec.ContinuousDist for SkewNormal with fn pdf(self, x) {
  self.pdf(x)
}

///|
pub impl @spec.ContinuousDist for SkewNormal with fn log_pdf(self, x) {
  self.log_pdf(x)
}

///|
pub impl @spec.ContinuousDist for SkewNormal with fn cdf(self, x) {
  self.cdf(x)
}

///|
pub impl @spec.ContinuousDist for SkewNormal with fn sf(self, x) {
  self.sf(x)
}

///|
pub impl @spec.ContinuousDist for SkewNormal with fn ppf(self, q) {
  self.ppf(q)
}

///|
pub impl @spec.ContinuousDist for SkewNormal with fn mean(self) {
  self.mean()
}

///|
pub impl @spec.ContinuousDist for SkewNormal with fn variance(self) {
  self.variance()
}
