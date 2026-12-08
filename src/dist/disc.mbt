///|
fn log_choose(n : Int32, k : Int32) -> Double {
  @special.lgamma(n.to_double() + 1.0) -
  @special.lgamma(k.to_double() + 1.0) -
  @special.lgamma((n - k).to_double() + 1.0)
}

///|
fn discrete_ppf_scan(
  cdf_fn : (Int32) -> Double,
  q : Double,
  start : Int32,
) -> Int32 raise @spec.Refused {
  check_q(q)
  if q == 1.0 {
    raise @spec.InvalidParam(
      "discrete ppf undefined at q == 1.0 for unbounded support",
    )
  }
  let mut k = start
  for _ in 0..<100000 {
    if cdf_fn(k) >= q {
      return k
    }
    k += 1
  }
  raise @spec.NotConverged(iters=100000)
}

///|
#derive(Eq, @debug.Debug)
pub struct Bernoulli {
  p : Double
}

///|
pub fn Bernoulli::new(p : Double) -> Bernoulli raise @spec.Refused {
  if p.is_nan() || p < 0.0 || p > 1.0 {
    raise @spec.InvalidParam("Bernoulli requires p in [0, 1]")
  }
  { p, }
}

///|
pub fn[R : @contract.Rng] Bernoulli::sample(self : Bernoulli, rng : R) -> Int32 {
  if @moonrand.bernoulli(rng, p=self.p) {
    1
  } else {
    0
  }
}

///|
pub fn Bernoulli::log_pmf(self : Bernoulli, k : Int32) -> Double {
  if k == 0 {
    if self.p == 1.0 {
      @double.neg_infinity
    } else {
      @math.ln(1.0 - self.p)
    }
  } else if k == 1 {
    if self.p == 0.0 {
      @double.neg_infinity
    } else {
      @math.ln(self.p)
    }
  } else {
    @double.neg_infinity
  }
}

///|
pub fn Bernoulli::pmf(self : Bernoulli, k : Int32) -> Double {
  if k == 0 {
    1.0 - self.p
  } else if k == 1 {
    self.p
  } else {
    0.0
  }
}

///|
pub fn Bernoulli::cdf(self : Bernoulli, k : Int32) -> Double {
  if k < 0 {
    0.0
  } else if k == 0 {
    1.0 - self.p
  } else {
    1.0
  }
}

///|
pub fn Bernoulli::sf(self : Bernoulli, k : Int32) -> Double {
  1.0 - self.cdf(k)
}

///|
pub fn Bernoulli::ppf(
  self : Bernoulli,
  q : Double,
) -> Int32 raise @spec.Refused {
  check_q(q)
  if q <= 1.0 - self.p {
    0
  } else {
    1
  }
}

///|
pub fn Bernoulli::mean(self : Bernoulli) -> Double? {
  Some(self.p)
}

///|
pub fn Bernoulli::variance(self : Bernoulli) -> Double? {
  Some(self.p * (1.0 - self.p))
}

///|
pub impl @spec.DiscreteDist for Bernoulli with fn log_pmf(self, k) {
  self.log_pmf(k)
}

///|
pub impl @spec.DiscreteDist for Bernoulli with fn pmf(self, k) {
  self.pmf(k)
}

///|
pub impl @spec.DiscreteDist for Bernoulli with fn cdf(self, k) {
  self.cdf(k)
}

///|
pub impl @spec.DiscreteDist for Bernoulli with fn sf(self, k) {
  self.sf(k)
}

///|
pub impl @spec.DiscreteDist for Bernoulli with fn ppf(self, q) {
  self.ppf(q)
}

///|
pub impl @spec.DiscreteDist for Bernoulli with fn mean(self) {
  self.mean()
}

///|
pub impl @spec.DiscreteDist for Bernoulli with fn variance(self) {
  self.variance()
}

///|
#derive(Eq, @debug.Debug)
pub struct Binomial {
  n : Int32
  p : Double
}

///|
pub fn Binomial::new(n : Int32, p : Double) -> Binomial raise @spec.Refused {
  if n < 0 || p.is_nan() || p < 0.0 || p > 1.0 {
    raise @spec.InvalidParam("Binomial requires n >= 0 and p in [0, 1]")
  }
  { n, p, }
}

///|
pub fn[R : @contract.Rng] Binomial::sample(self : Binomial, rng : R) -> Int32 {
  @moonrand.binomialvariate(rng, self.n.to_int64(), self.p).to_int()
}

///|
pub fn Binomial::log_pmf(self : Binomial, k : Int32) -> Double {
  if k < 0 || k > self.n {
    return @double.neg_infinity
  }
  if self.p == 0.0 {
    return if k == 0 { 0.0 } else { @double.neg_infinity }
  }
  if self.p == 1.0 {
    return if k == self.n { 0.0 } else { @double.neg_infinity }
  }
  log_choose(self.n, k) +
  k.to_double() * @math.ln(self.p) +
  (self.n - k).to_double() * @math.ln(1.0 - self.p)
}

///|
pub fn Binomial::pmf(self : Binomial, k : Int32) -> Double {
  if k < 0 || k > self.n {
    0.0
  } else {
    @math.exp(self.log_pmf(k))
  }
}

///|
pub fn Binomial::cdf(self : Binomial, k : Int32) -> Double {
  if k < 0 {
    0.0
  } else if k >= self.n {
    1.0
  } else {
    let mut s = 0.0
    for i in 0..<=k {
      s += self.pmf(i)
    }
    if s > 1.0 {
      1.0
    } else {
      s
    }
  }
}

///|
pub fn Binomial::sf(self : Binomial, k : Int32) -> Double {
  1.0 - self.cdf(k)
}

///|
pub fn Binomial::ppf(self : Binomial, q : Double) -> Int32 raise @spec.Refused {
  check_q(q)
  if q == 0.0 {
    return 0
  }
  if q == 1.0 {
    return self.n
  }
  let mut acc = 0.0
  for k in 0..<=self.n {
    acc += self.pmf(k)
    if acc >= q {
      return k
    }
  }
  self.n
}

///|
pub fn Binomial::mean(self : Binomial) -> Double? {
  Some(self.n.to_double() * self.p)
}

///|
pub fn Binomial::variance(self : Binomial) -> Double? {
  Some(self.n.to_double() * self.p * (1.0 - self.p))
}

///|
pub impl @spec.DiscreteDist for Binomial with fn log_pmf(self, k) {
  self.log_pmf(k)
}

///|
pub impl @spec.DiscreteDist for Binomial with fn pmf(self, k) {
  self.pmf(k)
}

///|
pub impl @spec.DiscreteDist for Binomial with fn cdf(self, k) {
  self.cdf(k)
}

///|
pub impl @spec.DiscreteDist for Binomial with fn sf(self, k) {
  self.sf(k)
}

///|
pub impl @spec.DiscreteDist for Binomial with fn ppf(self, q) {
  self.ppf(q)
}

///|
pub impl @spec.DiscreteDist for Binomial with fn mean(self) {
  self.mean()
}

///|
pub impl @spec.DiscreteDist for Binomial with fn variance(self) {
  self.variance()
}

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
/// Shifted geometric distribution on `k >= 1` trials (matching `scipy.stats.geom`).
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
