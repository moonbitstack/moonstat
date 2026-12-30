///|
/// Hypergeometric distribution: `total` population, `good` successes in population, `draws` samples.
#derive(Eq, @debug.Debug)
pub struct Hypergeometric {
  total : Int32
  good : Int32
  draws : Int32
}

///|
pub fn Hypergeometric::new(
  total : Int32,
  good : Int32,
  draws : Int32,
) -> Hypergeometric raise @spec.Refused {
  if total < 0 || good < 0 || good > total || draws < 0 || draws > total {
    raise @spec.InvalidParam(
      "Hypergeometric requires 0 <= good, draws <= total",
    )
  }
  { total, good, draws, }
}

///|
fn Hypergeometric::hyper_min_k(self : Hypergeometric) -> Int32 {
  let d = self.draws + self.good - self.total
  if d > 0 {
    d
  } else {
    0
  }
}

///|
fn Hypergeometric::hyper_max_k(self : Hypergeometric) -> Int32 {
  if self.draws < self.good {
    self.draws
  } else {
    self.good
  }
}

///|
pub fn Hypergeometric::log_pmf(self : Hypergeometric, k : Int32) -> Double {
  let lo = self.hyper_min_k()
  let hi = self.hyper_max_k()
  if k < lo || k > hi {
    return @double.neg_infinity
  }
  log_choose(self.good, k) +
  log_choose(self.total - self.good, self.draws - k) -
  log_choose(self.total, self.draws)
}

///|
pub fn Hypergeometric::pmf(self : Hypergeometric, k : Int32) -> Double {
  let lo = self.hyper_min_k()
  let hi = self.hyper_max_k()
  if k < lo || k > hi {
    0.0
  } else {
    @math.exp(self.log_pmf(k))
  }
}

///|
pub fn Hypergeometric::cdf(self : Hypergeometric, k : Int32) -> Double {
  let lo = self.hyper_min_k()
  let hi = self.hyper_max_k()
  if k < lo {
    return 0.0
  }
  if k >= hi {
    return 1.0
  }
  let mut s = 0.0
  for i in lo..<=k {
    s += self.pmf(i)
  }
  if s > 1.0 {
    1.0
  } else {
    s
  }
}

///|
pub fn Hypergeometric::sf(self : Hypergeometric, k : Int32) -> Double {
  1.0 - self.cdf(k)
}

///|
pub fn Hypergeometric::ppf(
  self : Hypergeometric,
  q : Double,
) -> Int32 raise @spec.Refused {
  check_q(q)
  let lo = self.hyper_min_k()
  let hi = self.hyper_max_k()
  if q == 0.0 {
    return lo
  }
  if q == 1.0 {
    return hi
  }
  let mut acc = 0.0
  for k in lo..<=hi {
    acc += self.pmf(k)
    if acc >= q {
      return k
    }
  }
  hi
}

///|
pub fn Hypergeometric::mean(self : Hypergeometric) -> Double? {
  if self.total == 0 {
    Some(0.0)
  } else {
    Some(
      self.draws.to_double() * self.good.to_double() / self.total.to_double(),
    )
  }
}

///|
pub fn Hypergeometric::variance(self : Hypergeometric) -> Double? {
  if self.total <= 1 {
    Some(0.0)
  } else {
    let m = self.total.to_double()
    let k = self.good.to_double()
    let n = self.draws.to_double()
    Some(n * (k / m) * (1.0 - k / m) * ((m - n) / (m - 1.0)))
  }
}

///|
pub impl @spec.DiscreteDist for Hypergeometric with fn log_pmf(self, k) {
  self.log_pmf(k)
}

///|
pub impl @spec.DiscreteDist for Hypergeometric with fn pmf(self, k) {
  self.pmf(k)
}

///|
pub impl @spec.DiscreteDist for Hypergeometric with fn cdf(self, k) {
  self.cdf(k)
}

///|
pub impl @spec.DiscreteDist for Hypergeometric with fn sf(self, k) {
  self.sf(k)
}

///|
pub impl @spec.DiscreteDist for Hypergeometric with fn ppf(self, q) {
  self.ppf(q)
}

///|
pub impl @spec.DiscreteDist for Hypergeometric with fn mean(self) {
  self.mean()
}

///|
pub impl @spec.DiscreteDist for Hypergeometric with fn variance(self) {
  self.variance()
}

///|
/// Beta-Binomial overdispersed count distribution on `{0, ..., n}` with `alpha > 0`, `beta > 0`.
#derive(Eq, @debug.Debug)
pub struct BetaBinomial {
  n : Int32
  alpha : Double
  beta : Double
}

///|
/// Constructs a `BetaBinomial` distribution with `n >= 0`, `alpha > 0`, `beta > 0`.
pub fn BetaBinomial::new(
  n : Int32,
  alpha : Double,
  beta : Double,
) -> BetaBinomial raise @spec.Refused {
  if n < 0 {
    raise @spec.InvalidParam("n must be non-negative")
  }
  if alpha <= 0.0 || alpha.is_nan() || alpha.is_inf() {
    raise @spec.InvalidParam("alpha must be finite and positive")
  }
  if beta <= 0.0 || beta.is_nan() || beta.is_inf() {
    raise @spec.InvalidParam("beta must be finite and positive")
  }
  { n, alpha, beta, }
}

///|
pub fn BetaBinomial::log_pmf(self : BetaBinomial, k : Int32) -> Double {
  if k < 0 || k > self.n {
    @double.neg_infinity
  } else {
    let kf = k.to_double()
    let nf = self.n.to_double()
    log_choose(self.n, k) +
    @special.lgamma(kf + self.alpha) +
    @special.lgamma(nf - kf + self.beta) -
    @special.lgamma(nf + self.alpha + self.beta) -
    @special.lgamma(self.alpha) -
    @special.lgamma(self.beta) +
    @special.lgamma(self.alpha + self.beta)
  }
}

///|
pub fn BetaBinomial::pmf(self : BetaBinomial, k : Int32) -> Double {
  @math.exp(self.log_pmf(k))
}

///|
pub fn BetaBinomial::cdf(self : BetaBinomial, k : Int32) -> Double {
  if k < 0 {
    return 0.0
  }
  if k >= self.n {
    return 1.0
  }
  let mut s = 0.0
  for i = 0; i <= k; i = i + 1 {
    s += self.pmf(i)
  }
  s.clamp(min=0.0, max=1.0)
}

///|
pub fn BetaBinomial::sf(self : BetaBinomial, k : Int32) -> Double {
  1.0 - self.cdf(k)
}

///|
pub fn BetaBinomial::ppf(
  self : BetaBinomial,
  q : Double,
) -> Int32 raise @spec.Refused {
  check_q(q)
  let mut s = 0.0
  for i = 0; i <= self.n; i = i + 1 {
    s += self.pmf(i)
    if s >= q {
      return i
    }
  }
  self.n
}

///|
pub fn BetaBinomial::mean(self : BetaBinomial) -> Double? {
  Some(self.n.to_double() * self.alpha / (self.alpha + self.beta))
}

///|
pub fn BetaBinomial::variance(self : BetaBinomial) -> Double? {
  let nf = self.n.to_double()
  let ab = self.alpha + self.beta
  Some(nf * self.alpha * self.beta * (ab + nf) / (ab * ab * (ab + 1.0)))
}

///|
pub impl @spec.DiscreteDist for BetaBinomial with fn pmf(self, k) {
  self.pmf(k)
}

///|
pub impl @spec.DiscreteDist for BetaBinomial with fn log_pmf(self, k) {
  self.log_pmf(k)
}

///|
pub impl @spec.DiscreteDist for BetaBinomial with fn cdf(self, k) {
  self.cdf(k)
}

///|
pub impl @spec.DiscreteDist for BetaBinomial with fn sf(self, k) {
  self.sf(k)
}

///|
pub impl @spec.DiscreteDist for BetaBinomial with fn ppf(self, q) {
  self.ppf(q)
}

///|
pub impl @spec.DiscreteDist for BetaBinomial with fn mean(self) {
  self.mean()
}

///|
pub impl @spec.DiscreteDist for BetaBinomial with fn variance(self) {
  self.variance()
}
