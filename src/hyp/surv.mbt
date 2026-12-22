///|
/// Fleming-Harrington `G^{rho, gamma}` weighted two-sample log-rank test.
/// Reduces exactly to the standard Mantel-Haenszel log-rank test when `rho = 0, gamma = 0`.
pub fn log_rank_weighted(
  t1 : ArrayView[Double],
  e1 : ArrayView[Bool],
  t2 : ArrayView[Double],
  e2 : ArrayView[Bool],
  rho~ : Double = 0.0,
  gamma~ : Double = 0.0,
) -> @spec.TestResult raise @spec.Refused {
  if rho < 0.0 || gamma < 0.0 || rho.is_nan() || gamma.is_nan() {
    raise @spec.InvalidParam("Fleming-Harrington rho and gamma must be >= 0")
  }
  let n1 = t1.length()
  let n2 = t2.length()
  @spec.check_finite_array(t1, 1)
  @spec.check_finite_array(t2, 1)
  if e1.length() != n1 || e2.length() != n2 {
    raise @spec.ShapeMismatch(
      "survival time and event indicator lengths must match",
    )
  }
  let all_t : Array[Double] = Array(capacity=n1 + n2)
  for i = 0; i < n1; i = i + 1 {
    if e1[i] {
      all_t.push(t1[i])
    }
  }
  for i = 0; i < n2; i = i + 1 {
    if e2[i] {
      all_t.push(t2[i])
    }
  }
  if all_t.is_empty() {
    raise @spec.InvalidParam(
      "log_rank_test requires at least one observed event",
    )
  }
  all_t.sort()
  let uniq_t : Array[Double] = []
  for v in all_t {
    if uniq_t.is_empty() || uniq_t[uniq_t.length() - 1] != v {
      uniq_t.push(v)
    }
  }
  let mut num = 0.0
  let mut var_sum = 0.0
  let mut s_prev = 1.0
  for ut in uniq_t {
    let mut r1 = 0.0
    let mut d1 = 0.0
    let mut r2 = 0.0
    let mut d2 = 0.0
    for i = 0; i < n1; i = i + 1 {
      if t1[i] >= ut {
        r1 += 1.0
        if t1[i] == ut && e1[i] {
          d1 += 1.0
        }
      }
    }
    for i = 0; i < n2; i = i + 1 {
      if t2[i] >= ut {
        r2 += 1.0
        if t2[i] == ut && e2[i] {
          d2 += 1.0
        }
      }
    }
    let r = r1 + r2
    let d = d1 + d2
    if r > 0.0 && d > 0.0 {
      let w = if rho == 0.0 && gamma == 0.0 {
        1.0
      } else {
        let s_clamped = @cmp.maximum(0.0, @cmp.minimum(1.0, s_prev))
        @math.pow(s_clamped, rho) * @math.pow(1.0 - s_clamped, gamma)
      }
      num += w * (d1 - d * (r1 / r))
      if r > 1.0 {
        var_sum += w * w * (r1 * r2 * d * (r - d) / (r * r * (r - 1.0)))
      }
      s_prev *= 1.0 - d / r
    }
  }
  let chi2 = if var_sum > 0.0 { num * num / var_sum } else { 0.0 }
  let p_value = @dist.ChiSquared::new(1.0).sf(chi2)
  let name = if rho == 0.0 && gamma == 0.0 {
    "log_rank"
  } else {
    "log_rank_weighted"
  }
  {
    test_name: name,
    stat: chi2,
    p_value,
    df: Some(1.0),
    ci: None,
    effect: Some(num),
  }
}

///|
/// Two-sample Mantel-Haenszel log-rank test comparing right-censored survival curves.
pub fn log_rank_test(
  t1 : ArrayView[Double],
  e1 : ArrayView[Bool],
  t2 : ArrayView[Double],
  e2 : ArrayView[Bool],
) -> @spec.TestResult raise @spec.Refused {
  log_rank_weighted(t1, e1, t2, e2, rho=0.0, gamma=0.0)
}
