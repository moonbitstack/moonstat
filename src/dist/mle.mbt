///|
/// Maximum-likelihood fit for `LogNormal` (`mu`, `sigma > 0`) on strictly positive samples.
pub fn LogNormal::mle(xs : ArrayView[Double]) -> LogNormal raise @spec.Refused {
  @spec.check_finite_array(xs, 2)
  let logs = Array::make(xs.length(), 0.0)
  for i = 0; i < xs.length(); i = i + 1 {
    if xs[i] <= 0.0 {
      raise @spec.InvalidParam("LogNormal::mle requires all x > 0")
    }
    logs[i] = @math.ln(xs[i])
  }
  let mu = @spec.mean(logs[:])
  let sigma = @spec.std(logs[:], ddof=0)
  if sigma <= 0.0 {
    raise @spec.InvalidParam("LogNormal::mle requires non-constant samples")
  }
  LogNormal::new(mu~, sigma~)
}

///|
/// Maximum-likelihood fit for `Uniform` (`a = min`, `b = max`).
pub fn Uniform::mle(xs : ArrayView[Double]) -> Uniform raise @spec.Refused {
  @spec.check_finite_array(xs, 2)
  let mut lo = xs[0]
  let mut hi = xs[0]
  for x in xs {
    if x < lo {
      lo = x
    }
    if x > hi {
      hi = x
    }
  }
  Uniform::new(a=lo, b=hi)
}

///|
/// Maximum-likelihood fit for `Laplace` (`loc = median`, `scale = mean |x - median|`).
pub fn Laplace::mle(xs : ArrayView[Double]) -> Laplace raise @spec.Refused {
  @spec.check_finite_array(xs, 2)
  let loc = @spec.median(xs)
  let mut s = 0.0
  for x in xs {
    s += (x - loc).abs()
  }
  let scale = s / xs.length().to_double()
  Laplace::new(loc~, scale~)
}

///|
/// Maximum-likelihood fit for `Rayleigh` (`sigma = sqrt(mean(x^2) / 2)`).
pub fn Rayleigh::mle(xs : ArrayView[Double]) -> Rayleigh raise @spec.Refused {
  @spec.check_finite_array(xs, 2)
  let mut s = 0.0
  for x in xs {
    if x < 0.0 {
      raise @spec.InvalidParam("Rayleigh::mle requires all x >= 0")
    }
    s += x * x
  }
  Rayleigh::new(sigma=(s / (2.0 * xs.length().to_double())).sqrt())
}

///|
/// Maximum-likelihood fit for `HalfNormal` (`sigma = sqrt(mean(x^2))`).
pub fn HalfNormal::mle(
  xs : ArrayView[Double],
) -> HalfNormal raise @spec.Refused {
  @spec.check_finite_array(xs, 2)
  let mut s = 0.0
  for x in xs {
    if x < 0.0 {
      raise @spec.InvalidParam("HalfNormal::mle requires all x >= 0")
    }
    s += x * x
  }
  HalfNormal::new(sigma=(s / xs.length().to_double()).sqrt())
}

///|
/// Maximum-likelihood fit for Type-I `Pareto` (`scale = min(x)`, `alpha = n / sum ln(x/scale)`).
pub fn Pareto::mle(xs : ArrayView[Double]) -> Pareto raise @spec.Refused {
  @spec.check_finite_array(xs, 2)
  let mut xmin = xs[0]
  for x in xs {
    if x <= 0.0 {
      raise @spec.InvalidParam("Pareto::mle requires all x > 0")
    }
    if x < xmin {
      xmin = x
    }
  }
  let mut s = 0.0
  for x in xs {
    s += @math.ln(x / xmin)
  }
  if s <= 0.0 {
    raise @spec.InvalidParam("Pareto::mle requires non-constant samples")
  }
  Pareto::new(xs.length().to_double() / s, scale=xmin)
}

///|
/// Inverse-transform sampling for `Pareto`.
pub fn[R : @contract.Rng] Pareto::sample(self : Pareto, rng : R) -> Double {
  let u = rng_unit(rng).clamp(min=1.0e-15, max=1.0 - 1.0e-15)
  self.scale * @math.pow(1.0 - u, -1.0 / self.alpha)
}

///|
/// Inverse-transform sampling for `GenExtreme`.
pub fn[R : @contract.Rng] GenExtreme::sample(
  self : GenExtreme,
  rng : R,
) -> Double {
  let u = rng_unit(rng).clamp(min=1.0e-15, max=1.0 - 1.0e-15)
  let t = -@math.ln(u)
  if self.xi.abs() < 1.0e-10 {
    self.loc - self.scale * @math.ln(t)
  } else {
    self.loc + self.scale * (@math.pow(t, -self.xi) - 1.0) / self.xi
  }
}

///|
/// Maximum-likelihood fit for `Gamma` via Newton-Raphson on the digamma score equation.
pub fn Gamma::mle(xs : ArrayView[Double]) -> Gamma raise @spec.Refused {
  @spec.check_finite_array(xs, 2)
  let mut sum_x = 0.0
  let mut sum_log = 0.0
  for x in xs {
    if x <= 0.0 {
      raise @spec.InvalidParam("Gamma::mle requires all x > 0")
    }
    sum_x += x
    sum_log += @math.ln(x)
  }
  let n = xs.length().to_double()
  let mean_x = sum_x / n
  let s = @math.ln(mean_x) - sum_log / n
  if s <= 1.0e-15 {
    raise @spec.InvalidParam("Gamma::mle requires non-constant samples")
  }
  // Minka initial guess + safeguarded Newton on ln(k) - digamma(k) = s
  let mut k = (3.0 - s + ((s - 3.0) * (s - 3.0) + 24.0 * s).sqrt()) / (12.0 * s)
  k = k.max(1.0e-4)
  for _ in 0..<50 {
    let eps = (k * 1.0e-5).max(1.0e-7)
    let dg = (@special.lgamma(k + eps) - @special.lgamma(k - eps)) / (2.0 * eps)
    let tg = (
        @special.lgamma(k + eps) -
        2.0 * @special.lgamma(k) +
        @special.lgamma(k - eps)
      ) /
      (eps * eps)
    let f = @math.ln(k) - dg - s
    let fp = 1.0 / k - tg
    if fp.abs() <= 1.0e-15 {
      break
    }
    let step = f / fp
    let k_next = (k - step).max(1.0e-5)
    if (k_next - k).abs() < 1.0e-10 * k {
      k = k_next
      break
    }
    k = k_next
  }
  Gamma::new(k, rate=k / mean_x)
}

///|
/// Maximum-likelihood fit for `Gumbel` via Newton-Raphson on the scale score equation.
pub fn Gumbel::mle(xs : ArrayView[Double]) -> Gumbel raise @spec.Refused {
  @spec.check_finite_array(xs, 2)
  let mean_x = @spec.mean(xs)
  let sd = @spec.std(xs, ddof=0)
  if sd <= 0.0 {
    raise @spec.InvalidParam("Gumbel::mle requires non-constant samples")
  }
  let mut beta = (sd * 6.0.sqrt() / @math.PI).max(1.0e-6)
  let n = xs.length().to_double()
  for _ in 0..<40 {
    let mut s0 = 0.0
    let mut s1 = 0.0
    let mut s2 = 0.0
    for x in xs {
      let e = @math.exp(-(x - mean_x) / beta)
      s0 += e
      s1 += x * e
      s2 += x * x * e
    }
    let r = s1 / s0
    let f = beta - (mean_x - r)
    let dr = (s2 / s0 - r * r) / (beta * beta)
    let fp = 1.0 + dr
    if fp.abs() <= 1.0e-15 {
      break
    }
    let b_next = (beta - f / fp).max(1.0e-8)
    if (b_next - beta).abs() < 1.0e-10 * beta {
      beta = b_next
      break
    }
    beta = b_next
  }
  let mut s0 = 0.0
  for x in xs {
    s0 += @math.exp(-x / beta)
  }
  let loc = -beta * @math.ln(s0 / n)
  Gumbel::new(loc~, scale=beta)
}
