///|
/// Gumbel (Type-I extreme value) distribution with location `loc` and scale `scale > 0`.
#derive(Eq, @debug.Debug)
pub struct Gumbel {
  loc : Double
  scale : Double
}

///|
/// Constructs a `Gumbel` distribution with `scale > 0`.
pub fn Gumbel::new(
  loc~ : Double = 0.0,
  scale~ : Double = 1.0,
) -> Gumbel raise @spec.Refused {
  if scale <= 0.0 || scale.is_nan() || scale.is_inf() {
    raise @spec.InvalidParam("scale must be finite and positive")
  }
  if loc.is_nan() || loc.is_inf() {
    raise @spec.InvalidParam("loc must be finite")
  }
  { loc, scale, }
}

///|
pub fn Gumbel::log_pdf(self : Gumbel, x : Double) -> Double {
  let z = (x - self.loc) / self.scale
  -(z + @math.exp(-z)) - @math.ln(self.scale)
}

///|
pub fn Gumbel::pdf(self : Gumbel, x : Double) -> Double {
  @math.exp(self.log_pdf(x))
}

///|
pub fn Gumbel::cdf(self : Gumbel, x : Double) -> Double {
  let z = (x - self.loc) / self.scale
  @math.exp(-@math.exp(-z))
}

///|
pub fn Gumbel::sf(self : Gumbel, x : Double) -> Double {
  let z = (x - self.loc) / self.scale
  -@math.expm1(-@math.exp(-z))
}

///|
pub fn Gumbel::ppf(self : Gumbel, q : Double) -> Double raise @spec.Refused {
  check_q(q)
  if q == 0.0 {
    @double.neg_infinity
  } else if q == 1.0 {
    @double.infinity
  } else {
    self.loc - self.scale * @math.ln(-@math.ln(q))
  }
}

///|
pub fn Gumbel::mean(self : Gumbel) -> Double? {
  Some(self.loc + self.scale * 0.5772156649015329)
}

///|
pub fn Gumbel::variance(self : Gumbel) -> Double? {
  Some(self.scale * self.scale * @math.PI * @math.PI / 6.0)
}

///|
pub fn[R : @contract.Rng] Gumbel::sample(self : Gumbel, rng : R) -> Double {
  let u = rng_unit(rng).clamp(min=1.0e-15, max=1.0 - 1.0e-15)
  self.loc - self.scale * @math.ln(-@math.ln(u))
}

///|
pub impl @spec.ContinuousDist for Gumbel with fn pdf(self, x) {
  self.pdf(x)
}

///|
pub impl @spec.ContinuousDist for Gumbel with fn log_pdf(self, x) {
  self.log_pdf(x)
}

///|
pub impl @spec.ContinuousDist for Gumbel with fn cdf(self, x) {
  self.cdf(x)
}

///|
pub impl @spec.ContinuousDist for Gumbel with fn sf(self, x) {
  self.sf(x)
}

///|
pub impl @spec.ContinuousDist for Gumbel with fn ppf(self, q) {
  self.ppf(q)
}

///|
pub impl @spec.ContinuousDist for Gumbel with fn mean(self) {
  self.mean()
}

///|
pub impl @spec.ContinuousDist for Gumbel with fn variance(self) {
  self.variance()
}

///|
/// Pareto (Type-I) power-law distribution on `[scale, +inf)` with shape `alpha > 0`.
#derive(Eq, @debug.Debug)
pub struct Pareto {
  alpha : Double
  scale : Double
}

///|
/// Constructs a `Pareto` distribution with `alpha > 0` and `scale > 0`.
pub fn Pareto::new(
  alpha : Double,
  scale~ : Double = 1.0,
) -> Pareto raise @spec.Refused {
  if alpha <= 0.0 || alpha.is_nan() || alpha.is_inf() {
    raise @spec.InvalidParam("alpha must be finite and positive")
  }
  if scale <= 0.0 || scale.is_nan() || scale.is_inf() {
    raise @spec.InvalidParam("scale must be finite and positive")
  }
  { alpha, scale, }
}

///|
pub fn Pareto::log_pdf(self : Pareto, x : Double) -> Double {
  if x < self.scale {
    @double.neg_infinity
  } else {
    @math.ln(self.alpha) +
    self.alpha * @math.ln(self.scale) -
    (self.alpha + 1.0) * @math.ln(x)
  }
}

///|
pub fn Pareto::pdf(self : Pareto, x : Double) -> Double {
  @math.exp(self.log_pdf(x))
}

///|
pub fn Pareto::cdf(self : Pareto, x : Double) -> Double {
  if x <= self.scale {
    0.0
  } else {
    1.0 - @math.pow(self.scale / x, self.alpha)
  }
}

///|
pub fn Pareto::sf(self : Pareto, x : Double) -> Double {
  if x <= self.scale {
    1.0
  } else {
    @math.pow(self.scale / x, self.alpha)
  }
}

///|
pub fn Pareto::ppf(self : Pareto, q : Double) -> Double raise @spec.Refused {
  check_q(q)
  if q == 0.0 {
    self.scale
  } else if q == 1.0 {
    @double.infinity
  } else {
    self.scale / @math.pow(1.0 - q, 1.0 / self.alpha)
  }
}

///|
pub fn Pareto::mean(self : Pareto) -> Double? {
  if self.alpha > 1.0 {
    Some(self.alpha * self.scale / (self.alpha - 1.0))
  } else {
    None
  }
}

///|
pub fn Pareto::variance(self : Pareto) -> Double? {
  if self.alpha > 2.0 {
    let am1 = self.alpha - 1.0
    Some(
      self.scale * self.scale * self.alpha / (am1 * am1 * (self.alpha - 2.0)),
    )
  } else {
    None
  }
}

///|
pub impl @spec.ContinuousDist for Pareto with fn pdf(self, x) {
  self.pdf(x)
}

///|
pub impl @spec.ContinuousDist for Pareto with fn log_pdf(self, x) {
  self.log_pdf(x)
}

///|
pub impl @spec.ContinuousDist for Pareto with fn cdf(self, x) {
  self.cdf(x)
}

///|
pub impl @spec.ContinuousDist for Pareto with fn sf(self, x) {
  self.sf(x)
}

///|
pub impl @spec.ContinuousDist for Pareto with fn ppf(self, q) {
  self.ppf(q)
}

///|
pub impl @spec.ContinuousDist for Pareto with fn mean(self) {
  self.mean()
}

///|
pub impl @spec.ContinuousDist for Pareto with fn variance(self) {
  self.variance()
}

///|
/// Generalized Extreme Value (GEV) distribution with shape `xi`, location `loc`, and scale `scale > 0`.
#derive(Eq, @debug.Debug)
pub struct GenExtreme {
  xi : Double
  loc : Double
  scale : Double
}

///|
/// Constructs a `GenExtreme` distribution with `scale > 0`.
pub fn GenExtreme::new(
  xi : Double,
  loc~ : Double = 0.0,
  scale~ : Double = 1.0,
) -> GenExtreme raise @spec.Refused {
  if scale <= 0.0 || scale.is_nan() || scale.is_inf() {
    raise @spec.InvalidParam("scale must be finite and positive")
  }
  if xi.is_nan() || xi.is_inf() || loc.is_nan() || loc.is_inf() {
    raise @spec.InvalidParam("xi and loc must be finite")
  }
  { xi, loc, scale, }
}

///|
pub fn GenExtreme::log_pdf(self : GenExtreme, x : Double) -> Double {
  let z = (x - self.loc) / self.scale
  if self.xi.abs() < 1.0e-12 {
    -(z + @math.exp(-z)) - @math.ln(self.scale)
  } else {
    let t = 1.0 + self.xi * z
    if t <= 0.0 {
      @double.neg_infinity
    } else {
      let inv_xi = 1.0 / self.xi
      -@math.ln(self.scale) -
      (inv_xi + 1.0) * @math.ln(t) -
      @math.pow(t, -inv_xi)
    }
  }
}

///|
pub fn GenExtreme::pdf(self : GenExtreme, x : Double) -> Double {
  @math.exp(self.log_pdf(x))
}

///|
pub fn GenExtreme::cdf(self : GenExtreme, x : Double) -> Double {
  let z = (x - self.loc) / self.scale
  if self.xi.abs() < 1.0e-12 {
    @math.exp(-@math.exp(-z))
  } else {
    let t = 1.0 + self.xi * z
    if t <= 0.0 {
      if self.xi > 0.0 {
        0.0
      } else {
        1.0
      }
    } else {
      @math.exp(-@math.pow(t, -1.0 / self.xi))
    }
  }
}

///|
pub fn GenExtreme::sf(self : GenExtreme, x : Double) -> Double {
  1.0 - self.cdf(x)
}

///|
pub fn GenExtreme::ppf(
  self : GenExtreme,
  q : Double,
) -> Double raise @spec.Refused {
  check_q(q)
  if q == 0.0 {
    return if self.xi > 0.0 {
      self.loc - self.scale / self.xi
    } else {
      @double.neg_infinity
    }
  }
  if q == 1.0 {
    return if self.xi < 0.0 {
      self.loc - self.scale / self.xi
    } else {
      @double.infinity
    }
  }
  let y = -@math.ln(q)
  if self.xi.abs() < 1.0e-12 {
    self.loc - self.scale * @math.ln(y)
  } else {
    self.loc + self.scale / self.xi * (@math.pow(y, -self.xi) - 1.0)
  }
}

///|
pub fn GenExtreme::mean(self : GenExtreme) -> Double? {
  if self.xi >= 1.0 {
    None
  } else if self.xi.abs() < 1.0e-12 {
    Some(self.loc + self.scale * 0.5772156649015329)
  } else {
    Some(
      self.loc + self.scale * (@special.gamma(1.0 - self.xi) - 1.0) / self.xi,
    )
  }
}

///|
pub fn GenExtreme::variance(self : GenExtreme) -> Double? {
  if self.xi >= 0.5 {
    None
  } else if self.xi.abs() < 1.0e-12 {
    Some(self.scale * self.scale * @math.PI * @math.PI / 6.0)
  } else {
    let g1 = @special.gamma(1.0 - self.xi)
    let g2 = @special.gamma(1.0 - 2.0 * self.xi)
    Some(self.scale * self.scale * (g2 - g1 * g1) / (self.xi * self.xi))
  }
}

///|
pub impl @spec.ContinuousDist for GenExtreme with fn pdf(self, x) {
  self.pdf(x)
}

///|
pub impl @spec.ContinuousDist for GenExtreme with fn log_pdf(self, x) {
  self.log_pdf(x)
}

///|
pub impl @spec.ContinuousDist for GenExtreme with fn cdf(self, x) {
  self.cdf(x)
}

///|
pub impl @spec.ContinuousDist for GenExtreme with fn sf(self, x) {
  self.sf(x)
}

///|
pub impl @spec.ContinuousDist for GenExtreme with fn ppf(self, q) {
  self.ppf(q)
}

///|
pub impl @spec.ContinuousDist for GenExtreme with fn mean(self) {
  self.mean()
}

///|
pub impl @spec.ContinuousDist for GenExtreme with fn variance(self) {
  self.variance()
}
