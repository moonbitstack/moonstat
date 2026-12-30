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
pub impl @spec.MultivariateDist for MvNormal with fn dim(self) {
  self.dim()
}

///|
pub impl @spec.MultivariateDist for MvNormal with fn pdf(self, x) {
  self.pdf(x)
}

///|
pub impl @spec.MultivariateDist for MvNormal with fn log_pdf(self, x) {
  self.log_pdf(x)
}

///|
pub impl @spec.MultivariateDist for MvNormal with fn mean(self) {
  Some(self.mean.copy())
}

///|
pub impl @spec.MultivariateDist for MvNormal with fn cov(self) {
  let d = self.dim()
  let out = Array::makei(d, fn(_) { Array::make(d, 0.0) })
  for i = 0; i < d; i = i + 1 {
    for j = 0; j < d; j = j + 1 {
      let mut s = 0.0
      let lim = if i < j { i } else { j }
      for k = 0; k <= lim; k = k + 1 {
        s += self.chol[i][k] * self.chol[j][k]
      }
      out[i][j] = s
    }
  }
  Some(out)
}

///|
/// Multivariate Student's t distribution with `df > 0`, location `mean`, and positive-definite `scale`.
#derive(Eq, @debug.Debug)
pub struct MvStudentT {
  df : Double
  mean : Array[Double]
  chol : Array[Array[Double]]
  log_det : Double
}

///|
/// Constructs a `MvStudentT` distribution with `df > 0` and SPD `scale` matrix.
pub fn MvStudentT::new(
  df : Double,
  mean : ArrayView[Double],
  scale : Array[Array[Double]],
) -> MvStudentT raise @spec.Refused {
  if df <= 0.0 || df.is_nan() || df.is_inf() {
    raise @spec.InvalidParam("df must be finite and positive")
  }
  let l = chol_lower(scale)
  if mean.length() != l.length() {
    raise @spec.ShapeMismatch("mean length must match scale matrix dimension")
  }
  let mut log_det = 0.0
  for i = 0; i < l.length(); i = i + 1 {
    log_det += @math.ln(l[i][i])
  }
  log_det *= 2.0
  { df, mean: mean.to_owned(), chol: l, log_det, }
}

///|
pub fn MvStudentT::dim(self : MvStudentT) -> Int32 {
  self.mean.length()
}

///|
pub fn MvStudentT::log_pdf(
  self : MvStudentT,
  x : ArrayView[Double],
) -> Double raise @spec.Refused {
  let d = self.dim()
  if x.length() != d {
    raise @spec.ShapeMismatch("x length must match distribution dimension")
  }
  let diff = Array::makei(d, fn(i) { x[i] - self.mean[i] })
  let z = solve_lower(self.chol, diff[:])
  let mut quad = 0.0
  for v in z {
    quad += v * v
  }
  let df = self.df
  let pd = d.to_double()
  @special.lgamma(0.5 * (df + pd)) -
  @special.lgamma(0.5 * df) -
  0.5 * pd * @math.ln(df * @math.PI) -
  0.5 * self.log_det -
  0.5 * (df + pd) * ln1p(quad / df)
}

///|
pub fn MvStudentT::pdf(
  self : MvStudentT,
  x : ArrayView[Double],
) -> Double raise @spec.Refused {
  @math.exp(self.log_pdf(x))
}

///|
pub fn MvStudentT::cov(self : MvStudentT) -> Array[Array[Double]]? {
  if self.df <= 2.0 {
    return None
  }
  let d = self.dim()
  let factor = self.df / (self.df - 2.0)
  let out = Array::makei(d, fn(_) { Array::make(d, 0.0) })
  for i = 0; i < d; i = i + 1 {
    for j = 0; j < d; j = j + 1 {
      let mut s = 0.0
      let lim = if i < j { i } else { j }
      for k = 0; k <= lim; k = k + 1 {
        s += self.chol[i][k] * self.chol[j][k]
      }
      out[i][j] = factor * s
    }
  }
  Some(out)
}

///|
pub fn[R : @contract.Rng] MvStudentT::sample(
  self : MvStudentT,
  rng : R,
) -> Array[Double] {
  let d = self.dim()
  let g = @moonrand.gammavariate(rng, 0.5 * self.df, 2.0) / self.df
  let inv_s = 1.0 / g.sqrt()
  let z = Array::makei(d, fn(_) {
    @moonrand.normalvariate(rng, mu=0.0, sigma=1.0)
  })
  Array::makei(d, fn(i) {
    let mut s = self.mean[i]
    for k = 0; k <= i; k = k + 1 {
      s += inv_s * self.chol[i][k] * z[k]
    }
    s
  })
}

///|
pub impl @spec.MultivariateDist for MvStudentT with fn dim(self) {
  self.dim()
}

///|
pub impl @spec.MultivariateDist for MvStudentT with fn pdf(self, x) {
  self.pdf(x)
}

///|
pub impl @spec.MultivariateDist for MvStudentT with fn log_pdf(self, x) {
  self.log_pdf(x)
}

///|
pub impl @spec.MultivariateDist for MvStudentT with fn mean(self) {
  if self.df > 1.0 {
    Some(self.mean.copy())
  } else {
    None
  }
}

///|
pub impl @spec.MultivariateDist for MvStudentT with fn cov(self) {
  self.cov()
}
