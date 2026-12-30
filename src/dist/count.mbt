///|
#derive(Eq, @debug.Debug)
pub struct Poisson {
  lam : Double
}

///|
pub fn Poisson::new(lam : Double) -> Poisson raise @spec.Refused {
  if lam.is_nan() || lam.is_inf() || lam <= 0.0 {
    raise @spec.InvalidParam("Poisson requires lam > 0")
  }
  { lam, }
}

///|
pub fn[R : @contract.Rng] Poisson::sample(self : Poisson, rng : R) -> Int32 {
  @moonrand.poisson(rng, self.lam).to_int()
}

///|
pub fn Poisson::log_pmf(self : Poisson, k : Int32) -> Double {
  if k < 0 {
    return @double.neg_infinity
  }
  k.to_double() * @math.ln(self.lam) -
  self.lam -
  @special.lgamma(k.to_double() + 1.0)
}

///|
pub fn Poisson::pmf(self : Poisson, k : Int32) -> Double {
  if k < 0 {
    0.0
  } else {
    @math.exp(self.log_pmf(k))
  }
}

///|
pub fn Poisson::cdf(self : Poisson, k : Int32) -> Double {
  if k < 0 {
    0.0
  } else {
    @special.gammaincc((k + 1).to_double(), self.lam)
  }
}

///|
pub fn Poisson::sf(self : Poisson, k : Int32) -> Double {
  1.0 - self.cdf(k)
}

///|
pub fn Poisson::ppf(self : Poisson, q : Double) -> Int32 raise @spec.Refused {
  discrete_ppf_scan(fn(k) { self.cdf(k) }, q, 0)
}

///|
pub fn Poisson::mean(self : Poisson) -> Double? {
  Some(self.lam)
}

///|
pub fn Poisson::variance(self : Poisson) -> Double? {
  Some(self.lam)
}

///|
pub impl @spec.DiscreteDist for Poisson with fn log_pmf(self, k) {
  self.log_pmf(k)
}

///|
pub impl @spec.DiscreteDist for Poisson with fn pmf(self, k) {
  self.pmf(k)
}

///|
pub impl @spec.DiscreteDist for Poisson with fn cdf(self, k) {
  self.cdf(k)
}

///|
pub impl @spec.DiscreteDist for Poisson with fn sf(self, k) {
  self.sf(k)
}

///|
pub impl @spec.DiscreteDist for Poisson with fn ppf(self, q) {
  self.ppf(q)
}

///|
pub impl @spec.DiscreteDist for Poisson with fn mean(self) {
  self.mean()
}

///|
pub impl @spec.DiscreteDist for Poisson with fn variance(self) {
  self.variance()
}

///|
/// Shifted geometric distribution on `k >= 1` trials.
#derive(Eq, @debug.Debug)
pub struct Geometric {
  p : Double
}

///|
pub fn Geometric::new(p : Double) -> Geometric raise @spec.Refused {
  if p.is_nan() || p <= 0.0 || p > 1.0 {
    raise @spec.InvalidParam("Geometric requires p in (0, 1]")
  }
  { p, }
}

///|
pub fn[R : @contract.Rng] Geometric::sample(self : Geometric, rng : R) -> Int32 {
  @moonrand.geometric(rng, self.p).to_int()
}

///|
pub fn Geometric::log_pmf(self : Geometric, k : Int32) -> Double {
  if k < 1 {
    return @double.neg_infinity
  }
  if self.p == 1.0 {
    return if k == 1 { 0.0 } else { @double.neg_infinity }
  }
  @math.ln(self.p) + (k - 1).to_double() * @math.ln(1.0 - self.p)
}

///|
pub fn Geometric::pmf(self : Geometric, k : Int32) -> Double {
  if k < 1 {
    0.0
  } else {
    @math.exp(self.log_pmf(k))
  }
}

///|
pub fn Geometric::cdf(self : Geometric, k : Int32) -> Double {
  if k < 1 {
    0.0
  } else if self.p == 1.0 {
    1.0
  } else {
    1.0 - @math.pow(1.0 - self.p, k.to_double())
  }
}

///|
pub fn Geometric::sf(self : Geometric, k : Int32) -> Double {
  1.0 - self.cdf(k)
}

///|
pub fn Geometric::ppf(
  self : Geometric,
  q : Double,
) -> Int32 raise @spec.Refused {
  check_q(q)
  if q == 0.0 {
    return 1
  }
  if self.p == 1.0 {
    return 1
  }
  if q == 1.0 {
    raise @spec.InvalidParam("Geometric ppf undefined at q == 1.0")
  }
  (@math.ln(1.0 - q) / @math.ln(1.0 - self.p)).ceil().to_int()
}

///|
pub fn Geometric::mean(self : Geometric) -> Double? {
  Some(1.0 / self.p)
}

///|
pub fn Geometric::variance(self : Geometric) -> Double? {
  Some((1.0 - self.p) / (self.p * self.p))
}

///|
pub impl @spec.DiscreteDist for Geometric with fn log_pmf(self, k) {
  self.log_pmf(k)
}

///|
pub impl @spec.DiscreteDist for Geometric with fn pmf(self, k) {
  self.pmf(k)
}

///|
pub impl @spec.DiscreteDist for Geometric with fn cdf(self, k) {
  self.cdf(k)
}

///|
pub impl @spec.DiscreteDist for Geometric with fn sf(self, k) {
  self.sf(k)
}

///|
pub impl @spec.DiscreteDist for Geometric with fn ppf(self, q) {
  self.ppf(q)
}

///|
pub impl @spec.DiscreteDist for Geometric with fn mean(self) {
  self.mean()
}

///|
pub impl @spec.DiscreteDist for Geometric with fn variance(self) {
  self.variance()
}

///|
/// Negative binomial distribution counting failures `k >= 0` before `r` successes.
#derive(Eq, @debug.Debug)
pub struct NegBinomial {
  r : Double
  p : Double
}

///|
pub fn NegBinomial::new(
  r : Double,
  p : Double,
) -> NegBinomial raise @spec.Refused {
  if r.is_nan() || r.is_inf() || r <= 0.0 || p.is_nan() || p <= 0.0 || p > 1.0 {
    raise @spec.InvalidParam("NegBinomial requires r > 0 and p in (0, 1]")
  }
  { r, p, }
}

///|
pub fn NegBinomial::log_pmf(self : NegBinomial, k : Int32) -> Double {
  if k < 0 {
    return @double.neg_infinity
  }
  if self.p == 1.0 {
    return if k == 0 { 0.0 } else { @double.neg_infinity }
  }
  @special.lgamma(k.to_double() + self.r) -
  @special.lgamma(k.to_double() + 1.0) -
  @special.lgamma(self.r) +
  self.r * @math.ln(self.p) +
  k.to_double() * @math.ln(1.0 - self.p)
}

///|
pub fn NegBinomial::pmf(self : NegBinomial, k : Int32) -> Double {
  if k < 0 {
    0.0
  } else {
    @math.exp(self.log_pmf(k))
  }
}

///|
pub fn NegBinomial::cdf(self : NegBinomial, k : Int32) -> Double {
  if k < 0 {
    0.0
  } else {
    @special.incbeta(self.r, (k + 1).to_double(), self.p)
  }
}

///|
pub fn NegBinomial::sf(self : NegBinomial, k : Int32) -> Double {
  1.0 - self.cdf(k)
}

///|
pub fn NegBinomial::ppf(
  self : NegBinomial,
  q : Double,
) -> Int32 raise @spec.Refused {
  discrete_ppf_scan(fn(k) { self.cdf(k) }, q, 0)
}

///|
pub fn NegBinomial::mean(self : NegBinomial) -> Double? {
  Some(self.r * (1.0 - self.p) / self.p)
}

///|
pub fn NegBinomial::variance(self : NegBinomial) -> Double? {
  Some(self.r * (1.0 - self.p) / (self.p * self.p))
}

///|
pub impl @spec.DiscreteDist for NegBinomial with fn log_pmf(self, k) {
  self.log_pmf(k)
}

///|
pub impl @spec.DiscreteDist for NegBinomial with fn pmf(self, k) {
  self.pmf(k)
}

///|
pub impl @spec.DiscreteDist for NegBinomial with fn cdf(self, k) {
  self.cdf(k)
}

///|
pub impl @spec.DiscreteDist for NegBinomial with fn sf(self, k) {
  self.sf(k)
}

///|
pub impl @spec.DiscreteDist for NegBinomial with fn ppf(self, q) {
  self.ppf(q)
}

///|
pub impl @spec.DiscreteDist for NegBinomial with fn mean(self) {
  self.mean()
}

///|
pub impl @spec.DiscreteDist for NegBinomial with fn variance(self) {
  self.variance()
}
