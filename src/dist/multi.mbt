///|
fn chol_lower(
  cov : Array[Array[Double]],
) -> Array[Array[Double]] raise @spec.Refused {
  let d = cov.length()
  if d == 0 {
    raise @spec.InvalidParam("covariance matrix must be non-empty")
  }
  for row in cov {
    if row.length() != d {
      raise @spec.ShapeMismatch("covariance matrix must be square")
    }
    for v in row {
      if v.is_nan() || v.is_inf() {
        raise @spec.InvalidParam("covariance matrix must be finite")
      }
    }
  }
  let l = Array::makei(d, fn(_) { Array::make(d, 0.0) })
  for i = 0; i < d; i = i + 1 {
    for j = 0; j <= i; j = j + 1 {
      let mut s = cov[i][j]
      for k = 0; k < j; k = k + 1 {
        s -= l[i][k] * l[j][k]
      }
      if i == j {
        if s <= 0.0 {
          raise @spec.SingularMatrix(
            "covariance matrix must be positive definite",
          )
        }
        l[i][j] = s.sqrt()
      } else {
        l[i][j] = s / l[j][j]
      }
    }
  }
  l
}

///|
fn solve_lower(
  l : Array[Array[Double]],
  b : ArrayView[Double],
) -> Array[Double] {
  let d = l.length()
  let y = Array::make(d, 0.0)
  for i = 0; i < d; i = i + 1 {
    let mut s = b[i]
    for k = 0; k < i; k = k + 1 {
      s -= l[i][k] * y[k]
    }
    y[i] = s / l[i][i]
  }
  y
}

///|
fn solve_spd_mat(
  l : Array[Array[Double]],
  rhs : Array[Array[Double]],
) -> Array[Array[Double]] {
  let d = l.length()
  let out = Array::makei(d, fn(_) { Array::make(d, 0.0) })
  for c = 0; c < d; c = c + 1 {
    let b = Array::makei(d, fn(i) { rhs[i][c] })
    let y = solve_lower(l, b[:])
    for i = d - 1; i >= 0; i = i - 1 {
      let mut s = y[i]
      for k = i + 1; k < d; k = k + 1 {
        s -= l[k][i] * out[k][c]
      }
      out[i][c] = s / l[i][i]
    }
  }
  out
}

///|
fn ln_mv_gamma(a : Double, p : Int32) -> Double {
  let pf = p.to_double()
  let mut acc = 0.25 * pf * (pf - 1.0) * @math.ln(@math.PI)
  for j = 1; j <= p; j = j + 1 {
    acc += @special.lgamma(a + 0.5 * (1.0 - j.to_double()))
  }
  acc
}

///|
/// Multivariate Normal distribution parameterized by mean vector and SPD covariance matrix.
pub struct MvNormal {
  mean : Array[Double]
  cov : Array[Array[Double]]
  chol : Array[Array[Double]]
  log_det : Double
}

///|
/// Construct a validated `MvNormal` distribution using Cholesky factorization.
pub fn MvNormal::new(
  mean : ArrayView[Double],
  cov : Array[Array[Double]],
) -> MvNormal raise @spec.Refused {
  let d = mean.length()
  @spec.check_finite_array(mean, 1)
  if cov.length() != d {
    raise @spec.ShapeMismatch("mean length must match covariance dimension")
  }
  let chol = chol_lower(cov)
  let mut log_det = 0.0
  for i = 0; i < d; i = i + 1 {
    log_det += 2.0 * @math.ln(chol[i][i])
  }
  let mc = Array::makei(d, fn(i) { mean[i] })
  let cc = Array::makei(d, fn(i) { cov[i].copy() })
  { mean: mc, cov: cc, chol, log_det, }
}

///|
/// Dimension of this multivariate normal distribution.
pub fn MvNormal::dim(self : MvNormal) -> Int32 {
  self.mean.length()
}

///|
/// Evaluate log probability density at `x`.
pub fn MvNormal::log_pdf(
  self : MvNormal,
  x : ArrayView[Double],
) -> Double raise @spec.Refused {
  let d = self.mean.length()
  if x.length() != d {
    raise @spec.ShapeMismatch("x length must match distribution dimension")
  }
  let diff = Array::makei(d, fn(i) { x[i] - self.mean[i] })
  let y = solve_lower(self.chol, diff[:])
  let mut quad = 0.0
  for v in y {
    quad += v * v
  }
  -0.5 * (d.to_double() * @math.ln(2.0 * @math.PI) + self.log_det + quad)
}

///|
/// Evaluate probability density at `x`.
pub fn MvNormal::pdf(
  self : MvNormal,
  x : ArrayView[Double],
) -> Double raise @spec.Refused {
  @math.exp(self.log_pdf(x))
}

///|
/// Differential entropy in nats.
pub fn MvNormal::entropy(self : MvNormal) -> Double {
  let d = self.mean.length().to_double()
  0.5 * (d * (1.0 + @math.ln(2.0 * @math.PI)) + self.log_det)
}

///|
/// Exact Kullback-Leibler divergence `KL(self || other)`.
pub fn MvNormal::kl_div(
  self : MvNormal,
  other : MvNormal,
) -> Double raise @spec.Refused {
  let d = self.mean.length()
  if other.mean.length() != d {
    raise @spec.ShapeMismatch("MvNormal dimensions must match for kl_div")
  }
  let prod = solve_spd_mat(other.chol, self.cov)
  let mut tr = 0.0
  for i = 0; i < d; i = i + 1 {
    tr += prod[i][i]
  }
  let diff = Array::makei(d, fn(i) { other.mean[i] - self.mean[i] })
  let y = solve_lower(other.chol, diff[:])
  let mut quad = 0.0
  for v in y {
    quad += v * v
  }
  0.5 * (tr + quad - d.to_double() + other.log_det - self.log_det)
}

///|
/// Draw one sample vector using `rng`.
pub fn[R : @contract.Rng] MvNormal::sample(
  self : MvNormal,
  rng : R,
) -> Array[Double] {
  let d = self.mean.length()
  let z = Array::makei(d, fn(_) { @moonrand.normalvariate(rng) })
  let out = Array::makei(d, fn(i) { self.mean[i] })
  for i = 0; i < d; i = i + 1 {
    let mut s = 0.0
    for j = 0; j <= i; j = j + 1 {
      s += self.chol[i][j] * z[j]
    }
    out[i] += s
  }
  out
}

///|
/// Draw `n` independent sample vectors.
pub fn[R : @contract.Rng] MvNormal::sample_n(
  self : MvNormal,
  rng : R,
  n : Int32,
) -> Array[Array[Double]] raise @spec.Refused {
  if n < 0 {
    raise @spec.InvalidParam("sample count must be >= 0")
  }
  Array::makei(n, fn(_) { self.sample(rng) })
}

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

///|
/// Wishart distribution over `p x p` symmetric positive-definite matrices.
pub struct Wishart {
  df : Double
  scale : Array[Array[Double]]
  chol : Array[Array[Double]]
  log_det : Double
}

///|
/// Construct a validated `Wishart` distribution with degrees of freedom `df > p - 1`.
pub fn Wishart::new(
  df : Double,
  scale : Array[Array[Double]],
) -> Wishart raise @spec.Refused {
  let p = scale.length()
  if p == 0 {
    raise @spec.InvalidParam("Wishart scale matrix must be non-empty")
  }
  if df.is_nan() || df.is_inf() || df <= (p - 1).to_double() {
    raise @spec.InvalidParam("Wishart requires df > p - 1")
  }
  let chol = chol_lower(scale)
  let mut log_det = 0.0
  for i = 0; i < p; i = i + 1 {
    log_det += 2.0 * @math.ln(chol[i][i])
  }
  let sc = Array::makei(p, fn(i) { scale[i].copy() })
  { df, scale: sc, chol, log_det, }
}

///|
/// Matrix dimension `p`.
pub fn Wishart::dim(self : Wishart) -> Int32 {
  self.scale.length()
}

///|
/// Analytic expected matrix `df * scale`.
pub fn Wishart::mean(self : Wishart) -> Array[Array[Double]] {
  let p = self.scale.length()
  Array::makei(p, fn(i) {
    Array::makei(p, fn(j) { self.df * self.scale[i][j] })
  })
}

///|
/// Evaluate log density at symmetric positive-definite matrix `x`.
pub fn Wishart::log_pdf(
  self : Wishart,
  x : Array[Array[Double]],
) -> Double raise @spec.Refused {
  let p = self.scale.length()
  if x.length() != p {
    raise @spec.ShapeMismatch("Wishart matrix dimension mismatch")
  }
  let lx = chol_lower(x)
  let mut log_det_x = 0.0
  for i = 0; i < p; i = i + 1 {
    log_det_x += 2.0 * @math.ln(lx[i][i])
  }
  let prod = solve_spd_mat(self.chol, x)
  let mut tr = 0.0
  for i = 0; i < p; i = i + 1 {
    tr += prod[i][i]
  }
  let pf = p.to_double()
  0.5 * (self.df - pf - 1.0) * log_det_x -
  0.5 * tr -
  0.5 * self.df * pf * @math.ln(2.0) -
  0.5 * self.df * self.log_det -
  ln_mv_gamma(0.5 * self.df, p)
}

///|
/// Evaluate density at symmetric positive-definite matrix `x`.
pub fn Wishart::pdf(
  self : Wishart,
  x : Array[Array[Double]],
) -> Double raise @spec.Refused {
  @math.exp(self.log_pdf(x))
}

///|
/// Differential entropy in nats.
pub fn Wishart::entropy(self : Wishart) -> Double {
  let p = self.scale.length()
  let pf = p.to_double()
  let mut mv_dig = 0.0
  for j = 1; j <= p; j = j + 1 {
    mv_dig += @special.digamma(0.5 * (self.df + 1.0 - j.to_double()))
  }
  0.5 * (pf + 1.0) * self.log_det +
  0.5 * pf * (pf + 1.0) * @math.ln(2.0) +
  ln_mv_gamma(0.5 * self.df, p) -
  0.5 * (self.df - pf - 1.0) * mv_dig +
  0.5 * self.df * pf
}

///|
/// Draw one SPD matrix sample via Bartlett decomposition.
pub fn[R : @contract.Rng] Wishart::sample(
  self : Wishart,
  rng : R,
) -> Array[Array[Double]] {
  let p = self.scale.length()
  let a = Array::makei(p, fn(_) { Array::make(p, 0.0) })
  for i = 0; i < p; i = i + 1 {
    let k = self.df - i.to_double()
    a[i][i] = @moonrand.gammavariate(rng, 0.5 * k, 2.0).sqrt()
    for j = 0; j < i; j = j + 1 {
      a[i][j] = @moonrand.normalvariate(rng)
    }
  }
  // C = L * A, return C * C^T
  let c = Array::makei(p, fn(_) { Array::make(p, 0.0) })
  for i = 0; i < p; i = i + 1 {
    for j = 0; j < p; j = j + 1 {
      let mut s = 0.0
      for k = j; k <= i; k = k + 1 {
        s += self.chol[i][k] * a[k][j]
      }
      c[i][j] = s
    }
  }
  Array::makei(p, fn(i) {
    Array::makei(p, fn(j) {
      let mut s = 0.0
      for k = 0; k < p; k = k + 1 {
        s += c[i][k] * c[j][k]
      }
      s
    })
  })
}
