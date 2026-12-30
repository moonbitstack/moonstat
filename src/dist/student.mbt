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
/// Half-Cauchy distribution on `[0, +inf)` with scale `scale > 0`.
#derive(Eq, @debug.Debug)
pub struct HalfCauchy {
  scale : Double
}

///|
/// Constructs a `HalfCauchy` distribution with `scale > 0`.
pub fn HalfCauchy::new(scale~ : Double = 1.0) -> HalfCauchy raise @spec.Refused {
  if scale <= 0.0 || scale.is_nan() || scale.is_inf() {
    raise @spec.InvalidParam("scale must be finite and positive")
  }
  { scale, }
}

///|
pub fn HalfCauchy::log_pdf(self : HalfCauchy, x : Double) -> Double {
  if x < 0.0 {
    @double.neg_infinity
  } else {
    let z = x / self.scale
    @math.ln(2.0 / (@math.PI * self.scale)) - ln1p(z * z)
  }
}

///|
pub fn HalfCauchy::pdf(self : HalfCauchy, x : Double) -> Double {
  @math.exp(self.log_pdf(x))
}

///|
pub fn HalfCauchy::cdf(self : HalfCauchy, x : Double) -> Double {
  if x <= 0.0 {
    0.0
  } else {
    2.0 / @math.PI * @math.atan(x / self.scale)
  }
}

///|
pub fn HalfCauchy::sf(self : HalfCauchy, x : Double) -> Double {
  1.0 - self.cdf(x)
}

///|
pub fn HalfCauchy::ppf(
  self : HalfCauchy,
  q : Double,
) -> Double raise @spec.Refused {
  check_q(q)
  if q == 0.0 {
    0.0
  } else if q == 1.0 {
    @double.infinity
  } else {
    self.scale * @math.tan(0.5 * @math.PI * q)
  }
}

///|
pub fn HalfCauchy::mean(_self : HalfCauchy) -> Double? {
  None
}

///|
pub fn HalfCauchy::variance(_self : HalfCauchy) -> Double? {
  None
}

///|
pub fn[R : @contract.Rng] HalfCauchy::sample(
  self : HalfCauchy,
  rng : R,
) -> Double {
  let u = rng_unit(rng).clamp(min=1.0e-15, max=1.0 - 1.0e-15)
  self.scale * @math.tan(0.5 * @math.PI * u)
}

///|
pub impl @spec.ContinuousDist for HalfCauchy with fn pdf(self, x) {
  self.pdf(x)
}

///|
pub impl @spec.ContinuousDist for HalfCauchy with fn log_pdf(self, x) {
  self.log_pdf(x)
}

///|
pub impl @spec.ContinuousDist for HalfCauchy with fn cdf(self, x) {
  self.cdf(x)
}

///|
pub impl @spec.ContinuousDist for HalfCauchy with fn sf(self, x) {
  self.sf(x)
}

///|
pub impl @spec.ContinuousDist for HalfCauchy with fn ppf(self, q) {
  self.ppf(q)
}

///|
pub impl @spec.ContinuousDist for HalfCauchy with fn mean(self) {
  self.mean()
}

///|
pub impl @spec.ContinuousDist for HalfCauchy with fn variance(self) {
  self.variance()
}
