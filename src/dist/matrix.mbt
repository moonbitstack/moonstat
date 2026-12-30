///|
/// Dirichlet distribution over the `(k - 1)`-simplex parameterized by positive concentrations `alpha`.
pub struct Dirichlet {
  alpha : Array[Double]
  alpha0 : Double
  log_norm : Double
}

///|
/// Construct a validated `Dirichlet` distribution.
pub fn Dirichlet::new(
  alpha : ArrayView[Double],
) -> Dirichlet raise @spec.Refused {
  @spec.check_finite_array(alpha, 2)
  let k = alpha.length()
  let ac = Array::makei(k, fn(i) { alpha[i] })
  let mut a0 = 0.0
  let mut sum_lg = 0.0
  for v in ac {
    if v <= 0.0 {
      raise @spec.InvalidParam("Dirichlet alpha parameters must be > 0")
    }
    a0 += v
    sum_lg += @special.lgamma(v)
  }
  { alpha: ac, alpha0: a0, log_norm: @special.lgamma(a0) - sum_lg, }
}

///|
/// Number of simplex categories `k`.
pub fn Dirichlet::dim(self : Dirichlet) -> Int32 {
  self.alpha.length()
}

///|
/// Analytic mean vector `alpha_i / sum(alpha)`.
pub fn Dirichlet::mean(self : Dirichlet) -> Array[Double] {
  self.alpha.map(fn(a) { a / self.alpha0 })
}

///|
/// Marginal variance vector.
pub fn Dirichlet::variance(self : Dirichlet) -> Array[Double] {
  let denom = self.alpha0 * self.alpha0 * (self.alpha0 + 1.0)
  self.alpha.map(fn(a) { a * (self.alpha0 - a) / denom })
}

///|
/// Evaluate log probability density at simplex point `x`.
pub fn Dirichlet::log_pdf(
  self : Dirichlet,
  x : ArrayView[Double],
) -> Double raise @spec.Refused {
  let k = self.alpha.length()
  if x.length() != k {
    raise @spec.ShapeMismatch("x length must match Dirichlet dimension")
  }
  let mut sum_x = 0.0
  let mut acc = self.log_norm
  for i = 0; i < k; i = i + 1 {
    if x[i] <= 0.0 || x[i].is_nan() || x[i].is_inf() {
      raise @spec.InvalidParam("Dirichlet support requires x_i > 0")
    }
    sum_x += x[i]
    acc += (self.alpha[i] - 1.0) * @math.ln(x[i])
  }
  if (sum_x - 1.0).abs() > 1.0e-6 {
    raise @spec.InvalidParam("Dirichlet support requires sum(x) == 1")
  }
  acc
}

///|
/// Evaluate probability density at simplex point `x`.
pub fn Dirichlet::pdf(
  self : Dirichlet,
  x : ArrayView[Double],
) -> Double raise @spec.Refused {
  @math.exp(self.log_pdf(x))
}

///|
/// Differential entropy in nats.
pub fn Dirichlet::entropy(self : Dirichlet) -> Double {
  let k = self.alpha.length().to_double()
  let psi_a0 = @special.digamma(self.alpha0)
  let mut acc = -self.log_norm + (self.alpha0 - k) * psi_a0
  for a in self.alpha {
    acc -= (a - 1.0) * @special.digamma(a)
  }
  acc
}

///|
/// Draw one simplex sample vector via normalized Gamma variates.
pub fn[R : @contract.Rng] Dirichlet::sample(
  self : Dirichlet,
  rng : R,
) -> Array[Double] {
  let k = self.alpha.length()
  let out = Array::make(k, 0.0)
  let mut total = 0.0
  for i = 0; i < k; i = i + 1 {
    let g = @moonrand.gammavariate(rng, self.alpha[i], 1.0)
    out[i] = g
    total += g
  }
  if total <= 0.0 {
    return Array::make(k, 1.0 / k.to_double())
  }
  for i = 0; i < k; i = i + 1 {
    out[i] /= total
  }
  out
}

///|
/// Draw `n` independent simplex sample vectors.
pub fn[R : @contract.Rng] Dirichlet::sample_n(
  self : Dirichlet,
  rng : R,
  n : Int32,
) -> Array[Array[Double]] raise @spec.Refused {
  if n < 0 {
    raise @spec.InvalidParam("sample count must be >= 0")
  }
  Array::makei(n, fn(_) { self.sample(rng) })
}

///|
/// Multinomial count distribution for `n` trials with category probabilities `probs`.
pub struct Multinomial {
  n : Int32
  probs : Array[Double]
}

///|
/// Construct a validated `Multinomial` distribution.
pub fn Multinomial::new(
  n : Int32,
  probs : ArrayView[Double],
) -> Multinomial raise @spec.Refused {
  if n < 0 {
    raise @spec.InvalidParam("Multinomial requires n >= 0")
  }
  @spec.check_finite_array(probs, 2)
  let mut s = 0.0
  let pc = Array::makei(probs.length(), fn(i) { probs[i] })
  for p in pc {
    if p < 0.0 {
      raise @spec.InvalidParam("Multinomial probabilities must be >= 0")
    }
    s += p
  }
  if (s - 1.0).abs() > 1.0e-6 {
    raise @spec.InvalidParam("Multinomial probabilities must sum to 1")
  }
  { n, probs: pc, }
}

///|
/// Analytic expected count vector `n * probs`.
pub fn Multinomial::mean(self : Multinomial) -> Array[Double] {
  let nf = self.n.to_double()
  self.probs.map(fn(p) { nf * p })
}

///|
/// Evaluate log probability mass at count vector `counts`.
pub fn Multinomial::log_pmf(
  self : Multinomial,
  counts : ArrayView[Int32],
) -> Double raise @spec.Refused {
  let k = self.probs.length()
  if counts.length() != k {
    raise @spec.ShapeMismatch("counts length must match Multinomial dimension")
  }
  let mut total = 0
  let mut acc = @special.lgamma(self.n.to_double() + 1.0)
  for i = 0; i < k; i = i + 1 {
    let c = counts[i]
    if c < 0 {
      return @double.neg_infinity
    }
    total += c
    acc -= @special.lgamma(c.to_double() + 1.0)
    if c > 0 {
      if self.probs[i] <= 0.0 {
        return @double.neg_infinity
      }
      acc += c.to_double() * @math.ln(self.probs[i])
    }
  }
  if total != self.n {
    return @double.neg_infinity
  }
  acc
}

///|
/// Evaluate probability mass at count vector `counts`.
pub fn Multinomial::pmf(
  self : Multinomial,
  counts : ArrayView[Int32],
) -> Double raise @spec.Refused {
  let lp = self.log_pmf(counts)
  if lp == @double.neg_infinity {
    0.0
  } else {
    @math.exp(lp)
  }
}

///|
/// Draw one multinomial count vector using `rng`.
pub fn[R : @contract.Rng] Multinomial::sample(
  self : Multinomial,
  rng : R,
) -> Array[Int32] {
  let k = self.probs.length()
  let out = Array::make(k, 0)
  for _ in 0..<self.n {
    let u = @moonrand.random(rng)
    let mut cdf = 0.0
    let mut picked = k - 1
    for j = 0; j < k; j = j + 1 {
      cdf += self.probs[j]
      if u < cdf {
        picked = j
        break
      }
    }
    out[picked] += 1
  }
  out
}

///|
/// Draw `m` independent multinomial count vectors.
pub fn[R : @contract.Rng] Multinomial::sample_n(
  self : Multinomial,
  rng : R,
  m : Int32,
) -> Array[Array[Int32]] raise @spec.Refused {
  if m < 0 {
    raise @spec.InvalidParam("sample count must be >= 0")
  }
  Array::makei(m, fn(_) { self.sample(rng) })
}
