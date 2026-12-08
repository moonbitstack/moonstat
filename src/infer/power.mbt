///|
pub fn power_z_test(
  effect_size : Double,
  n : Int32,
  alpha~ : Double = 0.05,
  alternative~ : @spec.Alternative = TwoSided,
) -> Double raise @spec.Refused {
  if effect_size.is_nan() ||
    effect_size.is_inf() ||
    n <= 0 ||
    alpha <= 0.0 ||
    alpha >= 1.0 {
    raise @spec.InvalidParam(
      "power_z_test requires finite effect_size, n > 0, alpha in (0, 1)",
    )
  }
  let norm = @dist.Normal::new()
  let ncp = effect_size * n.to_double().sqrt()
  match alternative {
    TwoSided => {
      let z_crit = norm.ppf(1.0 - 0.5 * alpha)
      norm.sf(z_crit - ncp) + norm.cdf(-z_crit - ncp)
    }
    Greater => {
      let z_crit = norm.ppf(1.0 - alpha)
      norm.sf(z_crit - ncp)
    }
    Less => {
      let z_crit = norm.ppf(alpha)
      norm.cdf(z_crit - ncp)
    }
  }
}

///|
pub fn sample_size_z_test(
  effect_size : Double,
  power~ : Double = 0.8,
  alpha~ : Double = 0.05,
  alternative~ : @spec.Alternative = TwoSided,
) -> Int32 raise @spec.Refused {
  if effect_size == 0.0 ||
    effect_size.is_nan() ||
    power <= 0.0 ||
    power >= 1.0 ||
    alpha <= 0.0 ||
    alpha >= 1.0 {
    raise @spec.InvalidParam(
      "sample_size_z_test requires non-zero effect_size and alpha, power in (0, 1)",
    )
  }
  let norm = @dist.Normal::new()
  let za = match alternative {
    TwoSided => norm.ppf(1.0 - 0.5 * alpha)
    Less | Greater => norm.ppf(1.0 - alpha)
  }
  let zb = norm.ppf(power)
  let raw = (za + zb) / effect_size.abs()
  let n = (raw * raw).ceil().to_int()
  if n < 1 {
    1
  } else {
    n
  }
}
