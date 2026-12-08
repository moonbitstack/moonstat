///|
fn tail_p_from_cdf(cdf_val : Double, alt : @spec.Alternative) -> Double {
  let p = match alt {
    TwoSided => 2.0 * @cmp.minimum(cdf_val, 1.0 - cdf_val)
    Less => cdf_val
    Greater => 1.0 - cdf_val
  }
  if p < 0.0 {
    0.0
  } else if p > 1.0 {
    1.0
  } else {
    p
  }
}

///|
pub fn t_test_1samp(
  xs : ArrayView[Double],
  popmean~ : Double = 0.0,
  alternative~ : @spec.Alternative = TwoSided,
  level~ : Double = 0.95,
) -> @spec.TestResult raise @spec.Refused {
  @spec.check_finite_array(xs, 2)
  if popmean.is_nan() || popmean.is_inf() {
    raise @spec.InvalidParam("popmean must be finite")
  }
  let n = xs.length().to_double()
  let m = @spec.mean(xs)
  let s = @spec.std(xs, ddof=1)
  if s <= 0.0 {
    raise @spec.InvalidParam("zero sample variance in t_test_1samp")
  }
  let se = s / n.sqrt()
  let stat = (m - popmean) / se
  let df = n - 1.0
  let t = @dist.StudentT::new(df)
  let p_value = tail_p_from_cdf(t.cdf(stat), alternative)
  let ci = @infer.mean_ci(xs, level~)
  {
    test_name: "t_test_1samp",
    stat,
    p_value,
    df: Some(df),
    ci: Some(ci),
    effect: Some((m - popmean) / s),
  }
}

///|
pub fn t_test_ind(
  xs : ArrayView[Double],
  ys : ArrayView[Double],
  equal_var~ : Bool = false,
  alternative~ : @spec.Alternative = TwoSided,
  level~ : Double = 0.95,
) -> @spec.TestResult raise @spec.Refused {
  @spec.check_finite_array(xs, 2)
  @spec.check_finite_array(ys, 2)
  let n1 = xs.length().to_double()
  let n2 = ys.length().to_double()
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
  if se <= 0.0 {
    raise @spec.InvalidParam("zero pooled standard error in t_test_ind")
  }
  let stat = (@spec.mean(xs) - @spec.mean(ys)) / se
  let t = @dist.StudentT::new(df)
  let p_value = tail_p_from_cdf(t.cdf(stat), alternative)
  let ci = @infer.mean_diff_ci(xs, ys, equal_var~, level~)
  let eff = @infer.cohens_d(xs, ys)
  {
    test_name: "t_test_ind",
    stat,
    p_value,
    df: Some(df),
    ci: Some(ci),
    effect: Some(eff),
  }
}

///|
pub fn t_test_paired(
  xs : ArrayView[Double],
  ys : ArrayView[Double],
  alternative~ : @spec.Alternative = TwoSided,
  level~ : Double = 0.95,
) -> @spec.TestResult raise @spec.Refused {
  if xs.length() != ys.length() {
    raise @spec.ShapeMismatch("paired samples must have equal length")
  }
  @spec.check_finite_array(xs, 2)
  @spec.check_finite_array(ys, 2)
  let diffs = Array::makei(xs.length(), fn(i) { xs[i] - ys[i] })
  let res = t_test_1samp(diffs, popmean=0.0, alternative~, level~)
  { ..res, test_name: "t_test_paired", }
}

///|
pub fn z_test_1samp(
  xs : ArrayView[Double],
  popmean~ : Double = 0.0,
  sigma~ : Double,
  alternative~ : @spec.Alternative = TwoSided,
  level~ : Double = 0.95,
) -> @spec.TestResult raise @spec.Refused {
  @spec.check_finite_array(xs, 1)
  if sigma.is_nan() || sigma.is_inf() || sigma <= 0.0 {
    raise @spec.InvalidParam("sigma must be > 0")
  }
  let se = sigma / xs.length().to_double().sqrt()
  let stat = (@spec.mean(xs) - popmean) / se
  let norm = @dist.Normal::new()
  let p_value = tail_p_from_cdf(norm.cdf(stat), alternative)
  let ci = @infer.mean_z_ci(xs, sigma~, level~)
  {
    test_name: "z_test_1samp",
    stat,
    p_value,
    df: None,
    ci: Some(ci),
    effect: None,
  }
}

///|
pub fn f_test_var(
  xs : ArrayView[Double],
  ys : ArrayView[Double],
  alternative~ : @spec.Alternative = TwoSided,
) -> @spec.TestResult raise @spec.Refused {
  @spec.check_finite_array(xs, 2)
  @spec.check_finite_array(ys, 2)
  let v1 = @spec.variance(xs, ddof=1)
  let v2 = @spec.variance(ys, ddof=1)
  if v2 <= 0.0 {
    raise @spec.InvalidParam("second sample has zero variance")
  }
  let stat = v1 / v2
  let dfn = (xs.length() - 1).to_double()
  let f = @dist.FDist::new(dfn, (ys.length() - 1).to_double())
  let p_value = tail_p_from_cdf(f.cdf(stat), alternative)
  {
    test_name: "f_test_var",
    stat,
    p_value,
    df: Some(dfn),
    ci: None,
    effect: None,
  }
}

///|
pub fn anova_oneway(
  groups : Array[Array[Double]],
) -> @spec.TestResult raise @spec.Refused {
  if groups.length() < 2 {
    raise @spec.InvalidParam("anova_oneway requires at least 2 groups")
  }
  let mut total_n = 0
  let mut grand_sum = 0.0
  for g in groups {
    @spec.check_finite_array(g, 1)
    total_n += g.length()
    for x in g {
      grand_sum += x
    }
  }
  if total_n <= groups.length() {
    raise @spec.InsufficientData(need=groups.length() + 1, got=total_n)
  }
  let grand_mean = grand_sum / total_n.to_double()
  let mut ss_between = 0.0
  let mut ss_within = 0.0
  for g in groups {
    let gm = @spec.mean(g)
    let d = gm - grand_mean
    ss_between += g.length().to_double() * d * d
    for x in g {
      let dw = x - gm
      ss_within += dw * dw
    }
  }
  let df_between = (groups.length() - 1).to_double()
  let df_within = (total_n - groups.length()).to_double()
  let ms_between = ss_between / df_between
  let ms_within = ss_within / df_within
  if ms_within <= 0.0 {
    raise @spec.InvalidParam("zero within-group variance in anova_oneway")
  }
  let stat = ms_between / ms_within
  let p_value = @dist.FDist::new(df_between, df_within).sf(stat)
  let eta2 = @infer.eta_squared(ss_between, ss_between + ss_within)
  {
    test_name: "anova_oneway",
    stat,
    p_value,
    df: Some(df_between),
    ci: None,
    effect: Some(eta2),
  }
}
