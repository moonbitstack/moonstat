///|
pub fn check_finite_array(
  xs : ArrayView[Double],
  need : Int32,
) -> Unit raise Refused {
  if xs.length() < need {
    raise InsufficientData(need~, got=xs.length())
  }
  for x in xs {
    if x.is_nan() || x.is_inf() {
      raise InvalidParam("non-finite value in data")
    }
  }
}

///|
pub fn check_level(level : Double) -> Unit raise Refused {
  if level.is_nan() || level <= 0.0 || level >= 1.0 {
    raise InvalidParam("confidence level must be in (0, 1)")
  }
}

///|
pub fn mean(xs : ArrayView[Double]) -> Double raise Refused {
  check_finite_array(xs, 1)
  let mut sum = 0.0
  for x in xs {
    sum += x
  }
  sum / xs.length().to_double()
}

///|
pub fn variance(
  xs : ArrayView[Double],
  ddof~ : Int32 = 1,
) -> Double raise Refused {
  if ddof < 0 {
    raise InvalidParam("ddof must be >= 0")
  }
  check_finite_array(xs, ddof + 1)
  let m = mean(xs)
  let mut ss = 0.0
  for x in xs {
    let d = x - m
    ss += d * d
  }
  ss / (xs.length() - ddof).to_double()
}

///|
pub fn std(xs : ArrayView[Double], ddof~ : Int32 = 1) -> Double raise Refused {
  variance(xs, ddof~).sqrt()
}

///|
pub fn sorted_copy(xs : ArrayView[Double]) -> Array[Double] raise Refused {
  check_finite_array(xs, 1)
  let out = Array::makei(xs.length(), fn(i) { xs[i] })
  out.sort()
  out
}

///|
pub fn quantile(xs : ArrayView[Double], q : Double) -> Double raise Refused {
  if q.is_nan() || q < 0.0 || q > 1.0 {
    raise InvalidParam("quantile q must be in [0, 1]")
  }
  let s = sorted_copy(xs)
  let n = s.length()
  if n == 1 {
    return s[0]
  }
  let pos = q * (n - 1).to_double()
  let lo = pos.floor().to_int()
  let hi = pos.ceil().to_int()
  let frac = pos - lo.to_double()
  s[lo] * (1.0 - frac) + s[hi] * frac
}

///|
pub fn median(xs : ArrayView[Double]) -> Double raise Refused {
  quantile(xs, 0.5)
}

///|
pub fn iqr(xs : ArrayView[Double]) -> Double raise Refused {
  quantile(xs, 0.75) - quantile(xs, 0.25)
}

///|
pub fn skewness(xs : ArrayView[Double]) -> Double raise Refused {
  check_finite_array(xs, 3)
  let n = xs.length().to_double()
  let m = mean(xs)
  let mut m2 = 0.0
  let mut m3 = 0.0
  for x in xs {
    let d = x - m
    let d2 = d * d
    m2 += d2
    m3 += d2 * d
  }
  m2 /= n
  m3 /= n
  if m2 <= 0.0 {
    return 0.0
  }
  m3 / @math.pow(m2, 1.5)
}

///|
/// Excess kurtosis (0.0 for Normal distribution, matching SciPy `fisher=True`).
pub fn kurtosis(xs : ArrayView[Double]) -> Double raise Refused {
  check_finite_array(xs, 4)
  let n = xs.length().to_double()
  let m = mean(xs)
  let mut m2 = 0.0
  let mut m4 = 0.0
  for x in xs {
    let d = x - m
    let d2 = d * d
    m2 += d2
    m4 += d2 * d2
  }
  m2 /= n
  m4 /= n
  if m2 <= 0.0 {
    return 0.0
  }
  m4 / (m2 * m2) - 3.0
}

///|
pub fn covariance(
  xs : ArrayView[Double],
  ys : ArrayView[Double],
  ddof~ : Int32 = 1,
) -> Double raise Refused {
  if xs.length() != ys.length() {
    raise ShapeMismatch("xs and ys must have equal length")
  }
  if ddof < 0 {
    raise InvalidParam("ddof must be >= 0")
  }
  check_finite_array(xs, ddof + 1)
  check_finite_array(ys, ddof + 1)
  let mx = mean(xs)
  let my = mean(ys)
  let mut s = 0.0
  for i in 0..<xs.length() {
    s += (xs[i] - mx) * (ys[i] - my)
  }
  s / (xs.length() - ddof).to_double()
}

///|
pub fn correlation(
  xs : ArrayView[Double],
  ys : ArrayView[Double],
) -> Double raise Refused {
  let cov = covariance(xs, ys, ddof=1)
  let sx = std(xs, ddof=1)
  let sy = std(ys, ddof=1)
  if sx <= 0.0 || sy <= 0.0 {
    raise InvalidParam("zero variance in correlation input")
  }
  let r = cov / (sx * sy)
  if r > 1.0 {
    1.0
  } else if r < -1.0 {
    -1.0
  } else {
    r
  }
}

///|
/// Compute 1-based average ranks with tie averaging (matching `scipy.stats.rankdata`).
pub fn ranks(xs : ArrayView[Double]) -> Array[Double] raise Refused {
  check_finite_array(xs, 1)
  let n = xs.length()
  let idx = Array::makei(n, fn(i) { i })
  idx.sort_by(fn(a, b) { xs[a].compare(xs[b]) })
  let out = Array::make(n, 0.0)
  let mut i = 0
  while i < n {
    let mut j = i + 1
    while j < n && xs[idx[j]] == xs[idx[i]] {
      j += 1
    }
    let avg = 0.5 * ((i + 1).to_double() + j.to_double())
    for k in i..<j {
      out[idx[k]] = avg
    }
    i = j
  }
  out
}
