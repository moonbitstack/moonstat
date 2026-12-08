///|
#derive(Eq, @debug.Debug)
pub(all) enum BootMethod {
  Percentile
  Basic
  Bca
}

///|
#derive(Eq, @debug.Debug)
pub struct JackknifeResult {
  estimate : Double
  bias : Double
  se : Double
  leave_one_out : Array[Double]
}

///|
pub fn jackknife(
  xs : ArrayView[Double],
  stat_fn : (ArrayView[Double]) -> Double raise @spec.Refused,
) -> JackknifeResult raise @spec.Refused {
  @spec.check_finite_array(xs, 2)
  let n = xs.length()
  let est = stat_fn(xs)
  let loo : Array[Double] = []
  let buf = Array::make(n - 1, 0.0)
  for i in 0..<n {
    let mut k = 0
    for j in 0..<n {
      if j != i {
        buf[k] = xs[j]
        k += 1
      }
    }
    loo.push(stat_fn(buf))
  }
  let mean_loo = @spec.mean(loo)
  let nf = n.to_double()
  let bias = (nf - 1.0) * (mean_loo - est)
  let mut ss = 0.0
  for v in loo {
    let d = v - mean_loo
    ss += d * d
  }
  let se = ((nf - 1.0) / nf * ss).sqrt()
  { estimate: est, bias, se, leave_one_out: loo, }
}

///|
pub fn[R : @contract.Rng] bootstrap_ci(
  xs : ArrayView[Double],
  stat_fn : (ArrayView[Double]) -> Double raise @spec.Refused,
  rng : R,
  n_resamples~ : Int32 = 1000,
  level~ : Double = 0.95,
  method_~ : BootMethod = Percentile,
) -> @spec.ConfInt raise @spec.Refused {
  @spec.check_level(level)
  @spec.check_finite_array(xs, 2)
  if n_resamples < 20 {
    raise @spec.InvalidParam("n_resamples must be >= 20")
  }
  let n = xs.length()
  let est = stat_fn(xs)
  let boots = Array::make(n_resamples, 0.0)
  let sample = Array::make(n, 0.0)
  for b in 0..<n_resamples {
    for i in 0..<n {
      let idx = @moonrand.randrange(rng, n.to_int64()).to_int()
      sample[i] = xs[idx]
    }
    boots[b] = stat_fn(sample)
  }
  let alpha = 1.0 - level
  match method_ {
    Percentile => {
      let lo = @spec.quantile(boots, 0.5 * alpha)
      let hi = @spec.quantile(boots, 1.0 - 0.5 * alpha)
      { lower: lo, upper: hi, level, estimate: est, }
    }
    Basic => {
      let q_hi = @spec.quantile(boots, 1.0 - 0.5 * alpha)
      let q_lo = @spec.quantile(boots, 0.5 * alpha)
      {
        lower: 2.0 * est - q_hi,
        upper: 2.0 * est - q_lo,
        level,
        estimate: est,
      }
    }
    Bca => {
      let mut below = 0
      for b in boots {
        if b < est {
          below += 1
        }
      }
      let norm = @dist.Normal::new()
      let prop = below.to_double() / n_resamples.to_double()
      let clamped = if prop <= 0.0 {
        0.5 / n_resamples.to_double()
      } else if prop >= 1.0 {
        1.0 - 0.5 / n_resamples.to_double()
      } else {
        prop
      }
      let z0 = norm.ppf(clamped)
      let jk = jackknife(xs, stat_fn)
      let jk_mean = @spec.mean(jk.leave_one_out)
      let mut num = 0.0
      let mut den = 0.0
      for v in jk.leave_one_out {
        let d = jk_mean - v
        num += d * d * d
        den += d * d
      }
      let acc = if den <= 0.0 { 0.0 } else { num / (6.0 * den * den.sqrt()) }
      let z_lo = norm.ppf(0.5 * alpha)
      let z_hi = norm.ppf(1.0 - 0.5 * alpha)
      let a1 = norm.cdf(z0 + (z0 + z_lo) / (1.0 - acc * (z0 + z_lo)))
      let a2 = norm.cdf(z0 + (z0 + z_hi) / (1.0 - acc * (z0 + z_hi)))
      let lo = @spec.quantile(boots, a1)
      let hi = @spec.quantile(boots, a2)
      { lower: lo, upper: hi, level, estimate: est, }
    }
  }
}

///|
pub fn[R : @contract.Rng] permutation_test(
  xs : ArrayView[Double],
  ys : ArrayView[Double],
  stat_fn : (ArrayView[Double], ArrayView[Double]) -> Double raise @spec.Refused,
  rng : R,
  n_resamples~ : Int32 = 1000,
  alternative~ : @spec.Alternative = TwoSided,
) -> @spec.TestResult raise @spec.Refused {
  @spec.check_finite_array(xs, 1)
  @spec.check_finite_array(ys, 1)
  if n_resamples < 20 {
    raise @spec.InvalidParam("n_resamples must be >= 20")
  }
  let n1 = xs.length()
  let n2 = ys.length()
  let observed = stat_fn(xs, ys)
  let pool = Array::makei(n1 + n2, fn(i) {
    if i < n1 {
      xs[i]
    } else {
      ys[i - n1]
    }
  })
  let gx = Array::make(n1, 0.0)
  let gy = Array::make(n2, 0.0)
  let mut extreme = 0
  for _ in 0..<n_resamples {
    @moonrand.shuffle(rng, pool)
    for i in 0..<n1 {
      gx[i] = pool[i]
    }
    for j in 0..<n2 {
      gy[j] = pool[n1 + j]
    }
    let s = stat_fn(gx, gy)
    let hit = match alternative {
      TwoSided => s.abs() >= observed.abs() - 1.0e-12
      Greater => s >= observed - 1.0e-12
      Less => s <= observed + 1.0e-12
    }
    if hit {
      extreme += 1
    }
  }
  let p_value = (extreme + 1).to_double() / (n_resamples + 1).to_double()
  {
    test_name: "permutation_test",
    stat: observed,
    p_value,
    df: None,
    ci: None,
    effect: None,
  }
}
