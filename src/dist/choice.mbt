///|
/// Zero-inflated Poisson distribution with structural zero probability `pi` and rate `lam > 0`.
#derive(Eq, @debug.Debug)
pub struct ZeroPoisson {
  pi : Double
  lam : Double
}

///|
/// Constructs a `ZeroPoisson` distribution with `0 <= pi <= 1` and `lam > 0`.
pub fn ZeroPoisson::new(
  pi : Double,
  lam : Double,
) -> ZeroPoisson raise @spec.Refused {
  if pi < 0.0 || pi > 1.0 || pi.is_nan() {
    raise @spec.InvalidParam("pi must be in [0, 1]")
  }
  if lam <= 0.0 || lam.is_nan() || lam.is_inf() {
    raise @spec.InvalidParam("lam must be finite and positive")
  }
  { pi, lam, }
}

///|
pub fn ZeroPoisson::pmf(self : ZeroPoisson, k : Int32) -> Double {
  if k < 0 {
    0.0
  } else if k == 0 {
    self.pi + (1.0 - self.pi) * @math.exp(-self.lam)
  } else {
    (1.0 - self.pi) *
    @math.exp(
      k.to_double() * @math.ln(self.lam) -
      self.lam -
      @special.lgamma(k.to_double() + 1.0),
    )
  }
}

///|
pub fn ZeroPoisson::log_pmf(self : ZeroPoisson, k : Int32) -> Double {
  let p = self.pmf(k)
  if p <= 0.0 {
    @double.neg_infinity
  } else {
    @math.ln(p)
  }
}

///|
pub fn ZeroPoisson::cdf(self : ZeroPoisson, k : Int32) -> Double {
  if k < 0 {
    0.0
  } else {
    let pois_cdf = @special.gammaincc(k.to_double() + 1.0, self.lam)
    (self.pi + (1.0 - self.pi) * pois_cdf).clamp(min=0.0, max=1.0)
  }
}

///|
pub fn ZeroPoisson::sf(self : ZeroPoisson, k : Int32) -> Double {
  1.0 - self.cdf(k)
}

///|
pub fn ZeroPoisson::ppf(
  self : ZeroPoisson,
  q : Double,
) -> Int32 raise @spec.Refused {
  discrete_ppf_scan(fn(k) { self.cdf(k) }, q, 0)
}

///|
pub fn ZeroPoisson::mean(self : ZeroPoisson) -> Double? {
  Some((1.0 - self.pi) * self.lam)
}

///|
pub fn ZeroPoisson::variance(self : ZeroPoisson) -> Double? {
  let m = (1.0 - self.pi) * self.lam
  Some(m * (1.0 + self.pi * self.lam))
}

///|
pub impl @spec.DiscreteDist for ZeroPoisson with fn pmf(self, k) {
  self.pmf(k)
}

///|
pub impl @spec.DiscreteDist for ZeroPoisson with fn log_pmf(self, k) {
  self.log_pmf(k)
}

///|
pub impl @spec.DiscreteDist for ZeroPoisson with fn cdf(self, k) {
  self.cdf(k)
}

///|
pub impl @spec.DiscreteDist for ZeroPoisson with fn sf(self, k) {
  self.sf(k)
}

///|
pub impl @spec.DiscreteDist for ZeroPoisson with fn ppf(self, q) {
  self.ppf(q)
}

///|
pub impl @spec.DiscreteDist for ZeroPoisson with fn mean(self) {
  self.mean()
}

///|
pub impl @spec.DiscreteDist for ZeroPoisson with fn variance(self) {
  self.variance()
}

///|
/// Zipf (Zeta) power-law discrete distribution on `{1, 2, ...}` with exponent `s > 1`.
#derive(Eq, @debug.Debug)
pub struct Zipf {
  s : Double
  zeta_s : Double
}

///|
/// Constructs a `Zipf` distribution with exponent `s > 1`.
pub fn Zipf::new(s : Double) -> Zipf raise @spec.Refused {
  if s <= 1.0 || s.is_nan() || s.is_inf() {
    raise @spec.InvalidParam("Zipf exponent s must be > 1")
  }
  { s, zeta_s: @special.zeta(s), }
}

///|
pub fn Zipf::log_pmf(self : Zipf, k : Int32) -> Double {
  if k < 1 {
    @double.neg_infinity
  } else {
    -self.s * @math.ln(k.to_double()) - @math.ln(self.zeta_s)
  }
}

///|
pub fn Zipf::pmf(self : Zipf, k : Int32) -> Double {
  @math.exp(self.log_pmf(k))
}

///|
pub fn Zipf::cdf(self : Zipf, k : Int32) -> Double {
  if k < 1 {
    0.0
  } else {
    let mut s = 0.0
    for i = 1; i <= k; i = i + 1 {
      s += self.pmf(i)
    }
    s.clamp(min=0.0, max=1.0)
  }
}

///|
pub fn Zipf::sf(self : Zipf, k : Int32) -> Double {
  1.0 - self.cdf(k)
}

///|
pub fn Zipf::ppf(self : Zipf, q : Double) -> Int32 raise @spec.Refused {
  discrete_ppf_scan(fn(k) { self.cdf(k) }, q, 1)
}

///|
pub fn Zipf::mean(self : Zipf) -> Double? {
  if self.s > 2.0 {
    Some(@special.zeta(self.s - 1.0) / self.zeta_s)
  } else {
    None
  }
}

///|
pub fn Zipf::variance(self : Zipf) -> Double? {
  if self.s > 3.0 {
    let m = @special.zeta(self.s - 1.0) / self.zeta_s
    let e2 = @special.zeta(self.s - 2.0) / self.zeta_s
    Some(e2 - m * m)
  } else {
    None
  }
}

///|
pub impl @spec.DiscreteDist for Zipf with fn pmf(self, k) {
  self.pmf(k)
}

///|
pub impl @spec.DiscreteDist for Zipf with fn log_pmf(self, k) {
  self.log_pmf(k)
}

///|
pub impl @spec.DiscreteDist for Zipf with fn cdf(self, k) {
  self.cdf(k)
}

///|
pub impl @spec.DiscreteDist for Zipf with fn sf(self, k) {
  self.sf(k)
}

///|
pub impl @spec.DiscreteDist for Zipf with fn ppf(self, q) {
  self.ppf(q)
}

///|
pub impl @spec.DiscreteDist for Zipf with fn mean(self) {
  self.mean()
}

///|
pub impl @spec.DiscreteDist for Zipf with fn variance(self) {
  self.variance()
}

///|
/// Discrete categorical distribution over `{0, ..., K - 1}` with log-domain Gumbel-Max sampling.
#derive(Eq, @debug.Debug)
pub struct CategoricalDist {
  probs : Array[Double]
  log_probs : Array[Double]
}

///|
/// Constructs a `CategoricalDist` from non-negative probability weights that sum to a positive value.
pub fn CategoricalDist::new(
  probs : ArrayView[Double],
) -> CategoricalDist raise @spec.Refused {
  if probs.length() == 0 {
    raise @spec.InvalidParam("categorical probs must be non-empty")
  }
  let mut sum = 0.0
  for p in probs {
    if p < 0.0 || p.is_nan() || p.is_inf() {
      raise @spec.InvalidParam("categorical probs must be finite and >= 0")
    }
    sum += p
  }
  if sum <= 0.0 {
    raise @spec.InvalidParam("categorical probs must sum to > 0")
  }
  let norm = Array::makei(probs.length(), fn(i) { probs[i] / sum })
  let lp = Array::makei(norm.length(), fn(i) {
    if norm[i] <= 0.0 {
      @double.neg_infinity
    } else {
      @math.ln(norm[i])
    }
  })
  { probs: norm, log_probs: lp, }
}

///|
pub fn CategoricalDist::pmf(self : CategoricalDist, k : Int32) -> Double {
  if k < 0 || k >= self.probs.length() {
    0.0
  } else {
    self.probs[k]
  }
}

///|
pub fn CategoricalDist::log_pmf(self : CategoricalDist, k : Int32) -> Double {
  if k < 0 || k >= self.log_probs.length() {
    @double.neg_infinity
  } else {
    self.log_probs[k]
  }
}

///|
pub fn CategoricalDist::cdf(self : CategoricalDist, k : Int32) -> Double {
  if k < 0 {
    return 0.0
  }
  if k >= self.probs.length() - 1 {
    return 1.0
  }
  let mut s = 0.0
  for i = 0; i <= k; i = i + 1 {
    s += self.probs[i]
  }
  s.clamp(min=0.0, max=1.0)
}

///|
pub fn CategoricalDist::sf(self : CategoricalDist, k : Int32) -> Double {
  1.0 - self.cdf(k)
}

///|
pub fn CategoricalDist::ppf(
  self : CategoricalDist,
  q : Double,
) -> Int32 raise @spec.Refused {
  check_q(q)
  let mut s = 0.0
  for i = 0; i < self.probs.length(); i = i + 1 {
    s += self.probs[i]
    if s >= q {
      return i
    }
  }
  self.probs.length() - 1
}

///|
pub fn CategoricalDist::mean(self : CategoricalDist) -> Double? {
  let mut m = 0.0
  for i = 0; i < self.probs.length(); i = i + 1 {
    m += i.to_double() * self.probs[i]
  }
  Some(m)
}

///|
pub fn CategoricalDist::variance(self : CategoricalDist) -> Double? {
  let mut m = 0.0
  let mut e2 = 0.0
  for i = 0; i < self.probs.length(); i = i + 1 {
    let x = i.to_double()
    m += x * self.probs[i]
    e2 += x * x * self.probs[i]
  }
  Some(if e2 - m * m < 0.0 { 0.0 } else { e2 - m * m })
}

///|
/// Samples via the log-domain Gumbel-Max trick to avoid underflow on extreme logits.
pub fn[R : @contract.Rng] CategoricalDist::sample(
  self : CategoricalDist,
  rng : R,
) -> Int32 {
  let mut best_i = 0
  let mut best_v = @double.neg_infinity
  for i = 0; i < self.log_probs.length(); i = i + 1 {
    let u = rng_unit(rng).clamp(min=1.0e-15, max=1.0 - 1.0e-15)
    let g = -@math.ln(-@math.ln(u))
    let v = self.log_probs[i] + g
    if v > best_v {
      best_v = v
      best_i = i
    }
  }
  best_i
}

///|
pub impl @spec.DiscreteDist for CategoricalDist with fn pmf(self, k) {
  self.pmf(k)
}

///|
pub impl @spec.DiscreteDist for CategoricalDist with fn log_pmf(self, k) {
  self.log_pmf(k)
}

///|
pub impl @spec.DiscreteDist for CategoricalDist with fn cdf(self, k) {
  self.cdf(k)
}

///|
pub impl @spec.DiscreteDist for CategoricalDist with fn sf(self, k) {
  self.sf(k)
}

///|
pub impl @spec.DiscreteDist for CategoricalDist with fn ppf(self, q) {
  self.ppf(q)
}

///|
pub impl @spec.DiscreteDist for CategoricalDist with fn mean(self) {
  self.mean()
}

///|
pub impl @spec.DiscreteDist for CategoricalDist with fn variance(self) {
  self.variance()
}
