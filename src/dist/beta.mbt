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
