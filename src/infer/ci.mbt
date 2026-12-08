///|
#derive(Eq, @debug.Debug)
pub(all) enum PropMethod {
  Wilson
  ClopperPearson
  Wald
}

///|
pub fn mean_ci(
  xs : ArrayView[Double],
  level~ : Double = 0.95,
) -> @spec.ConfInt raise @spec.Refused {
  @spec.check_level(level)
  @spec.check_finite_array(xs, 2)
  let n = xs.length().to_double()
  let m = @spec.mean(xs)
  let se = @spec.std(xs, ddof=1) / n.sqrt()
  let t = @dist.StudentT::new(n - 1.0)
  let crit = t.ppf(0.5 + 0.5 * level)
  let half = crit * se
  { lower: m - half, upper: m + half, level, estimate: m, }
}

///|
pub fn mean_z_ci(
  xs : ArrayView[Double],
  sigma~ : Double,
  level~ : Double = 0.95,
) -> @spec.ConfInt raise @spec.Refused {
  @spec.check_level(level)
  if sigma.is_nan() || sigma.is_inf() || sigma <= 0.0 {
    raise @spec.InvalidParam("sigma must be > 0")
  }
  @spec.check_finite_array(xs, 1)
  let n = xs.length().to_double()
  let m = @spec.mean(xs)
  let se = sigma / n.sqrt()
  let norm = @dist.Normal::new()
  let half = norm.ppf(0.5 + 0.5 * level) * se
  { lower: m - half, upper: m + half, level, estimate: m, }
}

///|
pub fn mean_diff_ci(
  xs : ArrayView[Double],
  ys : ArrayView[Double],
  equal_var~ : Bool = false,
  level~ : Double = 0.95,
) -> @spec.ConfInt raise @spec.Refused {
  @spec.check_level(level)
  @spec.check_finite_array(xs, 2)
  @spec.check_finite_array(ys, 2)
  let n1 = xs.length().to_double()
  let n2 = ys.length().to_double()
  let diff = @spec.mean(xs) - @spec.mean(ys)
  let v1 = @spec.variance(xs, ddof=1)
  let v2 = @spec.variance(ys, ddof=1)
  let (se, df) = if equal_var {
    let sp2 = ((n1 - 1.0) * v1 + (n2 - 1.0) * v2) / (n1 + n2 - 2.0)
    ((sp2 * (1.0 / n1 + 1.0 / n2)).sqrt(), n1 + n2 - 2.0)
  } else {
    let a = v1 / n1
    let b = v2 / n2
    let se_val = (a + b).sqrt()
    let df_val = (a + b) * (a + b) / (a * a / (n1 - 1.0) + b * b / (n2 - 1.0))
    (se_val, df_val)
  }
  let t = @dist.StudentT::new(df)
  let half = t.ppf(0.5 + 0.5 * level) * se
  { lower: diff - half, upper: diff + half, level, estimate: diff, }
}

///|
pub fn proportion_ci(
  successes : Int32,
  trials : Int32,
  level~ : Double = 0.95,
  method_~ : PropMethod = Wilson,
) -> @spec.ConfInt raise @spec.Refused {
  @spec.check_level(level)
  if trials <= 0 || successes < 0 || successes > trials {
    raise @spec.InvalidParam("requires trials > 0 and 0 <= successes <= trials")
  }
  let k = successes.to_double()
  let n = trials.to_double()
  let p = k / n
  let alpha = 1.0 - level
  match method_ {
    Wilson => {
      let z = @dist.Normal::new().ppf(1.0 - 0.5 * alpha)
      let z2 = z * z
      let denom = 1.0 + z2 / n
      let center = (p + z2 / (2.0 * n)) / denom
      let half = z * (p * (1.0 - p) / n + z2 / (4.0 * n * n)).sqrt() / denom
      {
        lower: @cmp.maximum(0.0, center - half),
        upper: @cmp.minimum(1.0, center + half),
        level,
        estimate: p,
      }
    }
    ClopperPearson => {
      let lower = if successes == 0 {
        0.0
      } else {
        @dist.Beta::new(k, n - k + 1.0).ppf(0.5 * alpha)
      }
      let upper = if successes == trials {
        1.0
      } else {
        @dist.Beta::new(k + 1.0, n - k).ppf(1.0 - 0.5 * alpha)
      }
      { lower, upper, level, estimate: p, }
    }
    Wald => {
      let z = @dist.Normal::new().ppf(1.0 - 0.5 * alpha)
      let half = z * (p * (1.0 - p) / n).sqrt()
      {
        lower: @cmp.maximum(0.0, p - half),
        upper: @cmp.minimum(1.0, p + half),
        level,
        estimate: p,
      }
    }
  }
}

///|
pub fn variance_ci(
  xs : ArrayView[Double],
  level~ : Double = 0.95,
) -> @spec.ConfInt raise @spec.Refused {
  @spec.check_level(level)
  @spec.check_finite_array(xs, 2)
  let n = xs.length().to_double()
  let df = n - 1.0
  let s2 = @spec.variance(xs, ddof=1)
  let c2 = @dist.ChiSquared::new(df)
  let alpha = 1.0 - level
  let lo = df * s2 / c2.ppf(1.0 - 0.5 * alpha)
  let hi = df * s2 / c2.ppf(0.5 * alpha)
  { lower: lo, upper: hi, level, estimate: s2, }
}
