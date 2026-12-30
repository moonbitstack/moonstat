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
