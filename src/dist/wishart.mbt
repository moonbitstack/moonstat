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

///|
/// Inverse-Wishart conjugate prior distribution over `p x p` SPD covariance matrices.
#derive(Eq, @debug.Debug)
pub struct InvWishart {
  df : Double
  scale : Array[Array[Double]]
  chol : Array[Array[Double]]
  log_det : Double
}

///|
/// Constructs an `InvWishart` distribution with `df > p - 1` and SPD `scale`.
pub fn InvWishart::new(
  df : Double,
  scale : Array[Array[Double]],
) -> InvWishart raise @spec.Refused {
  let l = chol_lower(scale)
  let p = l.length()
  if df <= (p - 1).to_double() || df.is_nan() || df.is_inf() {
    raise @spec.InvalidParam("InvWishart df must be > dim - 1")
  }
  let mut log_det = 0.0
  for i = 0; i < p; i = i + 1 {
    log_det += @math.ln(l[i][i])
  }
  log_det *= 2.0
  { df, scale: scale.map(fn(r) { r.copy() }), chol: l, log_det, }
}

///|
pub fn InvWishart::dim(self : InvWishart) -> Int32 {
  self.scale.length()
}

///|
pub fn InvWishart::mean(self : InvWishart) -> Array[Array[Double]]? {
  let p = self.dim()
  if self.df <= (p + 1).to_double() {
    return None
  }
  let denom = self.df - (p + 1).to_double()
  Some(
    Array::makei(p, fn(i) {
      Array::makei(p, fn(j) { self.scale[i][j] / denom })
    }),
  )
}

///|
pub fn InvWishart::log_pdf(
  self : InvWishart,
  x : Array[Array[Double]],
) -> Double raise @spec.Refused {
  let p = self.dim()
  let lx = chol_lower(x)
  if lx.length() != p {
    raise @spec.ShapeMismatch("matrix dimension mismatch")
  }
  let mut log_det_x = 0.0
  for i = 0; i < p; i = i + 1 {
    log_det_x += @math.ln(lx[i][i])
  }
  log_det_x *= 2.0
  let x_inv_psi = solve_spd_mat(lx, self.scale)
  let mut tr = 0.0
  for i = 0; i < p; i = i + 1 {
    tr += x_inv_psi[i][i]
  }
  let pf = p.to_double()
  0.5 * self.df * self.log_det -
  0.5 * self.df * pf * @math.ln(2.0) -
  ln_mv_gamma(0.5 * self.df, p) -
  0.5 * (self.df + pf + 1.0) * log_det_x -
  0.5 * tr
}

///|
pub fn InvWishart::pdf(
  self : InvWishart,
  x : Array[Array[Double]],
) -> Double raise @spec.Refused {
  @math.exp(self.log_pdf(x))
}

///|
/// LKJ prior distribution over Cholesky factors of `dim x dim` correlation matrices.
#derive(Eq, @debug.Debug)
pub struct LkjCholesky {
  dim : Int32
  eta : Double
}

///|
/// Constructs an `LkjCholesky` distribution with `dim >= 2` and shape `eta > 0`.
pub fn LkjCholesky::new(
  dim : Int32,
  eta~ : Double = 1.0,
) -> LkjCholesky raise @spec.Refused {
  if dim < 2 {
    raise @spec.InvalidParam("LkjCholesky dim must be >= 2")
  }
  if eta <= 0.0 || eta.is_nan() || eta.is_inf() {
    raise @spec.InvalidParam("LkjCholesky eta must be finite and positive")
  }
  { dim, eta, }
}

///|
/// Evaluates the unnormalized log density `(2 * eta - 2 + dim - i)` over diagonal entries `L[i][i]`.
pub fn LkjCholesky::log_pdf_diag(
  self : LkjCholesky,
  l : Array[Array[Double]],
) -> Double raise @spec.Refused {
  if l.length() != self.dim {
    raise @spec.ShapeMismatch("Cholesky factor dimension mismatch")
  }
  let mut lp = 0.0
  for i = 0; i < self.dim; i = i + 1 {
    if l[i].length() != self.dim || l[i][i] <= 0.0 {
      raise @spec.InvalidParam("invalid Cholesky factor")
    }
    let exp_i = (self.dim - i - 1).to_double() + 2.0 * self.eta - 2.0
    lp += exp_i * @math.ln(l[i][i])
  }
  lp
}

///|
/// Samples a correlation matrix `R = L L^T` using the Lewandowski-Kurowicka-Joe onion method.
pub fn[R : @contract.Rng] LkjCholesky::sample_corr(
  self : LkjCholesky,
  rng : R,
) -> Array[Array[Double]] {
  let d = self.dim
  let l = Array::makei(d, fn(_) { Array::make(d, 0.0) })
  l[0][0] = 1.0
  let beta0 = self.eta + 0.5 * (d.to_double() - 2.0)
  for k = 1; k < d; k = k + 1 {
    let b = beta0 - 0.5 * (k - 1).to_double()
    let y = @moonrand.betavariate(rng, 0.5 * k.to_double(), b)
    let raw = Array::makei(k, fn(_) {
      @moonrand.normalvariate(rng, mu=0.0, sigma=1.0)
    })
    let mut norm2 = 0.0
    for v in raw {
      norm2 += v * v
    }
    let norm = norm2.sqrt().max(1.0e-15)
    let r = y.sqrt()
    for j = 0; j < k; j = j + 1 {
      l[k][j] = r * raw[j] / norm
    }
    l[k][k] = (1.0 - y).max(0.0).sqrt()
  }
  Array::makei(d, fn(i) {
    Array::makei(d, fn(j) {
      let mut s = 0.0
      let lim = if i < j { i } else { j }
      for m = 0; m <= lim; m = m + 1 {
        s += l[i][m] * l[j][m]
      }
      s
    })
  })
}
