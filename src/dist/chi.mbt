///|
#derive(Eq, @debug.Debug)
pub struct ChiSquared {
  df : Double
}

///|
pub fn ChiSquared::new(df : Double) -> ChiSquared raise @spec.Refused {
  if df.is_nan() || df.is_inf() || df <= 0.0 {
    raise @spec.InvalidParam("ChiSquared requires df > 0")
  }
  { df, }
}

///|
pub fn[R : @contract.Rng] ChiSquared::sample(
  self : ChiSquared,
  rng : R,
) -> Double {
  @moonrand.chi_squared(rng, self.df)
}

///|
pub fn ChiSquared::log_pdf(self : ChiSquared, x : Double) -> Double {
  if x <= 0.0 {
    return @double.neg_infinity
  }
  let k = 0.5 * self.df
  (k - 1.0) * @math.ln(x) - 0.5 * x - k * @math.ln(2.0) - @special.lgamma(k)
}

///|
pub fn ChiSquared::pdf(self : ChiSquared, x : Double) -> Double {
  if x <= 0.0 {
    0.0
  } else {
    @math.exp(self.log_pdf(x))
  }
}

///|
pub fn ChiSquared::cdf(self : ChiSquared, x : Double) -> Double {
  if x <= 0.0 {
    0.0
  } else {
    @special.gammainc(0.5 * self.df, 0.5 * x)
  }
}

///|
pub fn ChiSquared::sf(self : ChiSquared, x : Double) -> Double {
  if x <= 0.0 {
    1.0
  } else {
    @special.gammaincc(0.5 * self.df, 0.5 * x)
  }
}

///|
pub fn ChiSquared::ppf(
  self : ChiSquared,
  q : Double,
) -> Double raise @spec.Refused {
  check_q(q)
  if q == 0.0 {
    return 0.0
  }
  if q == 1.0 {
    return @double.infinity
  }
  invert_cdf(fn(x) { self.cdf(x) }, q, 0.0, self.df + 8.0, false, true)
}

///|
pub fn ChiSquared::mean(self : ChiSquared) -> Double? {
  Some(self.df)
}

///|
pub fn ChiSquared::variance(self : ChiSquared) -> Double? {
  Some(2.0 * self.df)
}

///|
pub impl @spec.ContinuousDist for ChiSquared with fn log_pdf(self, x) {
  self.log_pdf(x)
}

///|
pub impl @spec.ContinuousDist for ChiSquared with fn pdf(self, x) {
  self.pdf(x)
}

///|
pub impl @spec.ContinuousDist for ChiSquared with fn cdf(self, x) {
  self.cdf(x)
}

///|
pub impl @spec.ContinuousDist for ChiSquared with fn sf(self, x) {
  self.sf(x)
}

///|
pub impl @spec.ContinuousDist for ChiSquared with fn ppf(self, q) {
  self.ppf(q)
}

///|
pub impl @spec.ContinuousDist for ChiSquared with fn mean(self) {
  self.mean()
}

///|
pub impl @spec.ContinuousDist for ChiSquared with fn variance(self) {
  self.variance()
}

///|
#derive(Eq, @debug.Debug)
pub struct FDist {
  dfn : Double
  dfd : Double
}

///|
pub fn FDist::new(dfn : Double, dfd : Double) -> FDist raise @spec.Refused {
  if dfn.is_nan() ||
    dfn.is_inf() ||
    dfn <= 0.0 ||
    dfd.is_nan() ||
    dfd.is_inf() ||
    dfd <= 0.0 {
    raise @spec.InvalidParam("FDist requires dfn > 0 and dfd > 0")
  }
  { dfn, dfd, }
}

///|
pub fn[R : @contract.Rng] FDist::sample(self : FDist, rng : R) -> Double {
  @moonrand.fisher_f(rng, self.dfn, self.dfd)
}

///|
pub fn FDist::log_pdf(self : FDist, x : Double) -> Double {
  if x <= 0.0 {
    return @double.neg_infinity
  }
  let d1 = self.dfn
  let d2 = self.dfd
  0.5 * d1 * @math.ln(d1) +
  0.5 * d2 * @math.ln(d2) +
  (0.5 * d1 - 1.0) * @math.ln(x) -
  0.5 * (d1 + d2) * @math.ln(d1 * x + d2) -
  @special.lbeta(0.5 * d1, 0.5 * d2)
}

///|
pub fn FDist::pdf(self : FDist, x : Double) -> Double {
  if x <= 0.0 {
    0.0
  } else {
    @math.exp(self.log_pdf(x))
  }
}

///|
pub fn FDist::cdf(self : FDist, x : Double) -> Double {
  if x <= 0.0 {
    return 0.0
  }
  let u = self.dfn * x / (self.dfn * x + self.dfd)
  @special.incbeta(0.5 * self.dfn, 0.5 * self.dfd, u)
}

///|
pub fn FDist::sf(self : FDist, x : Double) -> Double {
  1.0 - self.cdf(x)
}

///|
pub fn FDist::ppf(self : FDist, q : Double) -> Double raise @spec.Refused {
  check_q(q)
  if q == 0.0 {
    return 0.0
  }
  if q == 1.0 {
    return @double.infinity
  }
  invert_cdf(fn(x) { self.cdf(x) }, q, 0.0, 4.0, false, true)
}

///|
pub fn FDist::mean(self : FDist) -> Double? {
  if self.dfd > 2.0 {
    Some(self.dfd / (self.dfd - 2.0))
  } else {
    None
  }
}

///|
pub fn FDist::variance(self : FDist) -> Double? {
  if self.dfd > 4.0 {
    let d1 = self.dfn
    let d2 = self.dfd
    Some(
      2.0 *
      d2 *
      d2 *
      (d1 + d2 - 2.0) /
      (d1 * (d2 - 2.0) * (d2 - 2.0) * (d2 - 4.0)),
    )
  } else {
    None
  }
}

///|
pub impl @spec.ContinuousDist for FDist with fn log_pdf(self, x) {
  self.log_pdf(x)
}

///|
pub impl @spec.ContinuousDist for FDist with fn pdf(self, x) {
  self.pdf(x)
}

///|
pub impl @spec.ContinuousDist for FDist with fn cdf(self, x) {
  self.cdf(x)
}

///|
pub impl @spec.ContinuousDist for FDist with fn sf(self, x) {
  self.sf(x)
}

///|
pub impl @spec.ContinuousDist for FDist with fn ppf(self, q) {
  self.ppf(q)
}

///|
pub impl @spec.ContinuousDist for FDist with fn mean(self) {
  self.mean()
}

///|
pub impl @spec.ContinuousDist for FDist with fn variance(self) {
  self.variance()
}
