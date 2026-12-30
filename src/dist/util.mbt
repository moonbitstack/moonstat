///|
fn ln1p(x : Double) -> Double {
  @math.ln(1.0 + x)
}

///|
fn ndtri(p : Double) -> Double {
  2.0.sqrt() * @special.erfinv(2.0 * p - 1.0)
}

///|
fn[R : @contract.Rng] rng_unit(rng : R) -> Double {
  @moonrand.uniform(rng, 0.0, 1.0)
}

///|
fn check_q(q : Double) -> Unit raise @spec.Refused {
  if q.is_nan() || q < 0.0 || q > 1.0 {
    raise @spec.InvalidParam("quantile q must be in [0, 1]")
  }
}

///|
fn invert_cdf(
  cdf_fn : (Double) -> Double,
  q : Double,
  lo_init : Double,
  hi_init : Double,
  expand_lo : Bool,
  expand_hi : Bool,
) -> Double raise @spec.Refused {
  check_q(q)
  if q == 0.0 {
    return lo_init
  }
  if q == 1.0 {
    return hi_init
  }
  let mut lo = lo_init
  let mut hi = hi_init
  if expand_lo {
    for _ in 0..<80 {
      if cdf_fn(lo) <= q {
        break
      }
      lo = lo * 2.0 - 1.0
    }
  }
  if expand_hi {
    for _ in 0..<80 {
      if cdf_fn(hi) >= q {
        break
      }
      hi = if hi <= 0.0 { 1.0 } else { hi * 2.0 }
    }
  }
  for _ in 0..<100 {
    let mid = 0.5 * (lo + hi)
    if hi - lo <= 1.0e-13 * (1.0 + mid.abs()) {
      return mid
    }
    if cdf_fn(mid) < q {
      lo = mid
    } else {
      hi = mid
    }
  }
  0.5 * (lo + hi)
}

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
