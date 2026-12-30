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
