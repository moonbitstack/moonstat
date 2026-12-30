///|
/// Inverse-gamma distribution with shape `alpha > 0` and scale `beta > 0`.
#derive(Eq, @debug.Debug)
pub struct InvGamma {
  alpha : Double
  beta : Double
}

///|
/// Constructs an `InvGamma` distribution with `alpha > 0` and `beta > 0`.
pub fn InvGamma::new(
  alpha : Double,
  beta~ : Double = 1.0,
) -> InvGamma raise @spec.Refused {
  if alpha <= 0.0 || alpha.is_nan() || alpha.is_inf() {
    raise @spec.InvalidParam("alpha must be finite and positive")
  }
  if beta <= 0.0 || beta.is_nan() || beta.is_inf() {
    raise @spec.InvalidParam("beta must be finite and positive")
  }
  { alpha, beta, }
}

///|
pub fn InvGamma::log_pdf(self : InvGamma, x : Double) -> Double {
  if x <= 0.0 {
    @double.neg_infinity
  } else {
    self.alpha * @math.ln(self.beta) -
    @special.lgamma(self.alpha) -
    (self.alpha + 1.0) * @math.ln(x) -
    self.beta / x
  }
}

///|
pub fn InvGamma::pdf(self : InvGamma, x : Double) -> Double {
  @math.exp(self.log_pdf(x))
}

///|
pub fn InvGamma::cdf(self : InvGamma, x : Double) -> Double {
  if x <= 0.0 {
    0.0
  } else {
    @special.gammaincc(self.alpha, self.beta / x)
  }
}

///|
pub fn InvGamma::sf(self : InvGamma, x : Double) -> Double {
  if x <= 0.0 {
    1.0
  } else {
    @special.gammainc(self.alpha, self.beta / x)
  }
}

///|
pub fn InvGamma::ppf(self : InvGamma, q : Double) -> Double raise @spec.Refused {
  check_q(q)
  if q == 0.0 {
    0.0
  } else if q == 1.0 {
    @double.infinity
  } else {
    invert_cdf(
      fn(x) { self.cdf(x) },
      q,
      self.beta / (self.alpha + 10.0),
      self.beta / 0.1,
      true,
      true,
    )
  }
}

///|
pub fn InvGamma::mean(self : InvGamma) -> Double? {
  if self.alpha > 1.0 {
    Some(self.beta / (self.alpha - 1.0))
  } else {
    None
  }
}

///|
pub fn InvGamma::variance(self : InvGamma) -> Double? {
  if self.alpha > 2.0 {
    let d = self.alpha - 1.0
    Some(self.beta * self.beta / (d * d * (self.alpha - 2.0)))
  } else {
    None
  }
}

///|
pub fn[R : @contract.Rng] InvGamma::sample(self : InvGamma, rng : R) -> Double {
  1.0 / @moonrand.gammavariate(rng, self.alpha, 1.0 / self.beta)
}

///|
pub impl @spec.ContinuousDist for InvGamma with fn pdf(self, x) {
  self.pdf(x)
}

///|
pub impl @spec.ContinuousDist for InvGamma with fn log_pdf(self, x) {
  self.log_pdf(x)
}

///|
pub impl @spec.ContinuousDist for InvGamma with fn cdf(self, x) {
  self.cdf(x)
}

///|
pub impl @spec.ContinuousDist for InvGamma with fn sf(self, x) {
  self.sf(x)
}

///|
pub impl @spec.ContinuousDist for InvGamma with fn ppf(self, q) {
  self.ppf(q)
}

///|
pub impl @spec.ContinuousDist for InvGamma with fn mean(self) {
  self.mean()
}

///|
pub impl @spec.ContinuousDist for InvGamma with fn variance(self) {
  self.variance()
}

///|
/// Inverse-Gaussian (Wald) distribution with mean `mu > 0` and shape `lam > 0`.
#derive(Eq, @debug.Debug)
pub struct InvGaussian {
  mu : Double
  lam : Double
}

///|
/// Constructs an `InvGaussian` distribution with `mu > 0` and `lam > 0`.
pub fn InvGaussian::new(
  mu : Double,
  lam~ : Double = 1.0,
) -> InvGaussian raise @spec.Refused {
  if mu <= 0.0 || mu.is_nan() || mu.is_inf() {
    raise @spec.InvalidParam("mu must be finite and positive")
  }
  if lam <= 0.0 || lam.is_nan() || lam.is_inf() {
    raise @spec.InvalidParam("lam must be finite and positive")
  }
  { mu, lam, }
}

///|
pub fn InvGaussian::log_pdf(self : InvGaussian, x : Double) -> Double {
  if x <= 0.0 {
    @double.neg_infinity
  } else {
    let diff = x - self.mu
    0.5 * (@math.ln(self.lam) - @math.ln(2.0 * @math.PI) - 3.0 * @math.ln(x)) -
    self.lam * diff * diff / (2.0 * self.mu * self.mu * x)
  }
}

///|
pub fn InvGaussian::pdf(self : InvGaussian, x : Double) -> Double {
  @math.exp(self.log_pdf(x))
}

///|
pub fn InvGaussian::cdf(self : InvGaussian, x : Double) -> Double {
  if x <= 0.0 {
    0.0
  } else {
    let s = (self.lam / x).sqrt()
    let t1 = s * (x / self.mu - 1.0)
    let t2 = -s * (x / self.mu + 1.0)
    let phi1 = 0.5 * (1.0 + @special.erf(t1 / 2.0.sqrt()))
    let log_phi2 = @math.ln(0.5 * @special.erfc(-t2 / 2.0.sqrt()))
    let e = 2.0 * self.lam / self.mu
    let term2 = if log_phi2.is_neg_inf() {
      0.0
    } else {
      @math.exp(e + log_phi2)
    }
    (phi1 + term2).clamp(min=0.0, max=1.0)
  }
}

///|
pub fn InvGaussian::sf(self : InvGaussian, x : Double) -> Double {
  1.0 - self.cdf(x)
}

///|
pub fn InvGaussian::ppf(
  self : InvGaussian,
  q : Double,
) -> Double raise @spec.Refused {
  check_q(q)
  if q == 0.0 {
    0.0
  } else if q == 1.0 {
    @double.infinity
  } else {
    invert_cdf(
      fn(x) { self.cdf(x) },
      q,
      self.mu * 0.1,
      self.mu * 4.0,
      true,
      true,
    )
  }
}

///|
pub fn InvGaussian::mean(self : InvGaussian) -> Double? {
  Some(self.mu)
}

///|
pub fn InvGaussian::variance(self : InvGaussian) -> Double? {
  Some(self.mu * self.mu * self.mu / self.lam)
}

///|
/// Samples via the Michael-Schucany-Haas exact transformation.
pub fn[R : @contract.Rng] InvGaussian::sample(
  self : InvGaussian,
  rng : R,
) -> Double {
  let nu = @moonrand.normalvariate(rng, mu=0.0, sigma=1.0)
  let y = nu * nu
  let mu = self.mu
  let lam = self.lam
  let x = mu +
    mu * mu * y / (2.0 * lam) -
    mu / (2.0 * lam) * (4.0 * mu * lam * y + mu * mu * y * y).sqrt()
  if rng_unit(rng) <= mu / (mu + x) {
    x
  } else {
    mu * mu / x
  }
}

///|
pub impl @spec.ContinuousDist for InvGaussian with fn pdf(self, x) {
  self.pdf(x)
}

///|
pub impl @spec.ContinuousDist for InvGaussian with fn log_pdf(self, x) {
  self.log_pdf(x)
}

///|
pub impl @spec.ContinuousDist for InvGaussian with fn cdf(self, x) {
  self.cdf(x)
}

///|
pub impl @spec.ContinuousDist for InvGaussian with fn sf(self, x) {
  self.sf(x)
}

///|
pub impl @spec.ContinuousDist for InvGaussian with fn ppf(self, q) {
  self.ppf(q)
}

///|
pub impl @spec.ContinuousDist for InvGaussian with fn mean(self) {
  self.mean()
}

///|
pub impl @spec.ContinuousDist for InvGaussian with fn variance(self) {
  self.variance()
}
