///|
fn eval_poly(coeffs : ArrayView[Double], x : Double) -> Double {
  let mut acc = 0.0
  for i = coeffs.length() - 1; i >= 0; i = i - 1 {
    acc = acc * x + coeffs[i]
  }
  acc
}

///|
/// Shapiro-Wilk test of normality (Royston 1995 approximation).
pub fn shapiro_wilk(
  xs : ArrayView[Double],
) -> @spec.TestResult raise @spec.Refused {
  @spec.check_finite_array(xs, 3)
  let y = @spec.sorted_copy(xs)
  let n = y.length()
  let nf = n.to_double()
  let norm = @dist.Normal::new()
  let m = Array::makei(n, i => {
    norm.ppf((i.to_double() + 1.0 - 0.375) / (nf + 0.25))
  })
  let mut sum_m2 = 0.0
  for v in m {
    sum_m2 += v * v
  }
  let inv_sqrt_m2 = 1.0 / sum_m2.sqrt()
  let a = Array::makei(n, fn(i) { m[i] * inv_sqrt_m2 })
  let u = 1.0 / nf.sqrt()
  if n >= 6 {
    let c1 : Array[Double] = [
      0.0, 0.221157, -0.147981, -2.07119, 4.434685, -2.706056,
    ]
    let c2 : Array[Double] = [
      0.0, 0.042981, -0.293762, -1.752461, 5.682633, -3.582633,
    ]
    let an = a[n - 1] + eval_poly(c1[:], u)
    let an1 = a[n - 2] + eval_poly(c2[:], u)
    let phi = (sum_m2 - 2.0 * m[n - 1] * m[n - 1] - 2.0 * m[n - 2] * m[n - 2]) /
      (1.0 - 2.0 * an * an - 2.0 * an1 * an1)
    let eps = phi.sqrt()
    for i = 2; i < n - 2; i = i + 1 {
      a[i] = m[i] / eps
    }
    a[n - 1] = an
    a[0] = -an
    a[n - 2] = an1
    a[1] = -an1
  } else if n > 3 {
    let c1 : Array[Double] = [
      0.0, 0.221157, -0.147981, -2.07119, 4.434685, -2.706056,
    ]
    let an = a[n - 1] + eval_poly(c1[:], u)
    let phi = (sum_m2 - 2.0 * m[n - 1] * m[n - 1]) / (1.0 - 2.0 * an * an)
    let eps = phi.sqrt()
    for i = 1; i < n - 1; i = i + 1 {
      a[i] = m[i] / eps
    }
    a[n - 1] = an
    a[0] = -an
  }
  let mean_y = @spec.mean(y[:])
  let mut s2 = 0.0
  let mut b = 0.0
  for i = 0; i < n; i = i + 1 {
    let d = y[i] - mean_y
    s2 += d * d
    b += a[i] * y[i]
  }
  if s2 <= 0.0 {
    raise @spec.InvalidParam("shapiro_wilk requires non-constant data")
  }
  let w = @cmp.minimum(1.0, @cmp.maximum(0.0, b * b / s2))
  let p_value = if n == 3 {
    let pi6 = 6.0 / @math.PI
    let st = @math.asin(w.sqrt())
    @cmp.maximum(0.0, @cmp.minimum(1.0, pi6 * (st - 1.0471975511965976)))
  } else if w >= 1.0 {
    1.0
  } else if n <= 11 {
    let gamma = 0.459 * nf - 2.273
    let y1 = -@math.ln(gamma - @math.ln(1.0 - w))
    let mu = -0.0006714 * nf * nf * nf +
      0.025054 * nf * nf -
      0.39978 * nf +
      0.5440
    let sigma = @math.exp(
      -0.0020322 * nf * nf * nf + 0.062767 * nf * nf - 0.77857 * nf + 1.3822,
    )
    norm.sf((y1 - mu) / sigma)
  } else {
    let x = @math.ln(nf)
    let y1 = @math.ln(1.0 - w)
    let mu = 0.0038915 * x * x * x - 0.083751 * x * x - 0.31082 * x - 1.5861
    let sigma = @math.exp(0.0030302 * x * x - 0.082676 * x - 0.4803)
    norm.sf((y1 - mu) / sigma)
  }
  {
    test_name: "shapiro_wilk",
    stat: w,
    p_value,
    df: None,
    ci: None,
    effect: None,
  }
}

///|
/// Anderson-Darling test for normality with Stephens (1986) modified statistic p-value.
pub fn anderson_darling(
  xs : ArrayView[Double],
) -> @spec.TestResult raise @spec.Refused {
  @spec.check_finite_array(xs, 3)
  let y = @spec.sorted_copy(xs)
  let n = y.length()
  let nf = n.to_double()
  let m = @spec.mean(y[:])
  let s = @spec.std(y[:], ddof=1)
  if s <= 0.0 {
    raise @spec.InvalidParam("anderson_darling requires non-constant data")
  }
  let norm = @dist.Normal::new()
  let mut sum = 0.0
  for i = 0; i < n; i = i + 1 {
    let z1 = (y[i] - m) / s
    let z2 = (y[n - 1 - i] - m) / s
    let c1 = @cmp.maximum(1.0e-15, @cmp.minimum(1.0 - 1.0e-15, norm.cdf(z1)))
    let c2 = @cmp.maximum(1.0e-15, @cmp.minimum(1.0 - 1.0e-15, norm.sf(z2)))
    sum += (2.0 * i.to_double() + 1.0) * (@math.ln(c1) + @math.ln(c2))
  }
  let a2 = -nf - sum / nf
  let a2_star = a2 * (1.0 + 0.75 / nf + 2.25 / (nf * nf))
  let p_value = if a2_star >= 0.6 {
    @math.exp(1.2937 - 5.709 * a2_star + 0.0186 * a2_star * a2_star)
  } else if a2_star >= 0.34 {
    @math.exp(0.9177 - 4.279 * a2_star - 1.38 * a2_star * a2_star)
  } else if a2_star >= 0.2 {
    1.0 - @math.exp(-8.318 + 42.796 * a2_star - 59.938 * a2_star * a2_star)
  } else {
    1.0 - @math.exp(-13.436 + 101.14 * a2_star - 223.73 * a2_star * a2_star)
  }
  {
    test_name: "anderson_darling",
    stat: a2,
    p_value: @cmp.maximum(0.0, @cmp.minimum(1.0, p_value)),
    df: None,
    ci: None,
    effect: Some(a2_star),
  }
}

///|
/// Levene / Brown-Forsythe test for equality of variances across `groups`.
/// `center` supports `"median"` (Brown-Forsythe, default) and `"mean"`.
pub fn levene_test(
  groups : Array[Array[Double]],
  center~ : String = "median",
) -> @spec.TestResult raise @spec.Refused {
  let k = groups.length()
  if k < 2 {
    raise @spec.InvalidParam("levene_test requires at least 2 groups")
  }
  let z_groups : Array[Array[Double]] = Array(capacity=k)
  let mut total_n = 0
  for g in groups {
    @spec.check_finite_array(g[:], 2)
    let c = match center {
      "median" => @spec.median(g[:])
      "mean" => @spec.mean(g[:])
      _ => raise @spec.InvalidParam("center must be \"median\" or \"mean\"")
    }
    let zg = g.map(fn(v) { (v - c).abs() })
    total_n += zg.length()
    z_groups.push(zg)
  }
  if total_n <= k {
    raise @spec.InsufficientData(need=k + 1, got=total_n)
  }
  let mut sum_all = 0.0
  for zg in z_groups {
    for v in zg {
      sum_all += v
    }
  }
  let grand_mean = sum_all / total_n.to_double()
  let mut ss_between = 0.0
  let mut ss_within = 0.0
  for zg in z_groups {
    let mg = @spec.mean(zg[:])
    let dm = mg - grand_mean
    ss_between += zg.length().to_double() * dm * dm
    for v in zg {
      let dw = v - mg
      ss_within += dw * dw
    }
  }
  let df1 = (k - 1).to_double()
  let df2 = (total_n - k).to_double()
  let stat = if ss_within == 0.0 {
    0.0
  } else {
    ss_between / df1 / (ss_within / df2)
  }
  let p_value = @dist.FDist::new(df1, df2).sf(stat)
  {
    test_name: "levene_test",
    stat,
    p_value,
    df: Some(df1),
    ci: None,
    effect: None,
  }
}

///|
/// Friedman non-parametric repeated-measures test across `blocks[treatment][subject]`.
pub fn friedman_test(
  blocks : Array[Array[Double]],
) -> @spec.TestResult raise @spec.Refused {
  let k = blocks.length()
  if k < 3 {
    raise @spec.InvalidParam("friedman_test requires at least 3 treatments")
  }
  let n = blocks[0].length()
  if n < 2 {
    raise @spec.InsufficientData(need=2, got=n)
  }
  for row in blocks {
    if row.length() != n {
      raise @spec.ShapeMismatch(
        "all treatment groups must have equal block count",
      )
    }
    @spec.check_finite_array(row[:], 2)
  }
  let rank_sums = Array::make(k, 0.0)
  let mut tie_term = 0.0
  for j = 0; j < n; j = j + 1 {
    let col = Array::makei(k, fn(i) { blocks[i][j] })
    let rk = @spec.ranks(col[:])
    for i = 0; i < k; i = i + 1 {
      rank_sums[i] += rk[i]
    }
    let sorted = @spec.sorted_copy(col[:])
    let mut idx = 0
    while idx < k {
      let mut end = idx + 1
      while end < k && sorted[end] == sorted[idx] {
        end = end + 1
      }
      let t = (end - idx).to_double()
      if t > 1.0 {
        tie_term += t * t * t - t
      }
      idx = end
    }
  }
  let kf = k.to_double()
  let nf = n.to_double()
  let mut sum_r2 = 0.0
  for r in rank_sums {
    sum_r2 += r * r
  }
  let raw = 12.0 / (nf * kf * (kf + 1.0)) * sum_r2 - 3.0 * nf * (kf + 1.0)
  let denom = 1.0 - tie_term / (nf * kf * (kf * kf - 1.0))
  let stat = if denom > 0.0 { raw / denom } else { 0.0 }
  let df = (k - 1).to_double()
  let p_value = @dist.ChiSquared::new(df).sf(stat)
  {
    test_name: "friedman_test",
    stat,
    p_value,
    df: Some(df),
    ci: None,
    effect: None,
  }
}

///|
/// McNemar's test for paired binary discordant counts `(b, c)`.
pub fn mcnemar_test(
  b : Int32,
  c : Int32,
  exact~ : Bool = false,
  continuity~ : Bool = true,
) -> @spec.TestResult raise @spec.Refused {
  if b < 0 || c < 0 {
    raise @spec.InvalidParam("McNemar discordant counts must be >= 0")
  }
  let total = b + c
  if total == 0 {
    return {
      test_name: "mcnemar_test",
      stat: 0.0,
      p_value: 1.0,
      df: if exact {
        None
      } else {
        Some(1.0)
      },
      ci: None,
      effect: Some(0.0),
    }
  }
  if exact {
    let bin = @dist.Binomial::new(total, 0.5)
    let min_bc = if b < c { b } else { c }
    let p_value = @cmp.minimum(1.0, 2.0 * bin.cdf(min_bc))
    {
      test_name: "mcnemar_exact",
      stat: min_bc.to_double(),
      p_value,
      df: None,
      ci: None,
      effect: Some((b - c).to_double() / total.to_double()),
    }
  } else {
    let diff = (b - c).to_double().abs()
    let adj = if continuity { @cmp.maximum(0.0, diff - 1.0) } else { diff }
    let chi2 = adj * adj / total.to_double()
    let p_value = @dist.ChiSquared::new(1.0).sf(chi2)
    {
      test_name: "mcnemar_test",
      stat: chi2,
      p_value,
      df: Some(1.0),
      ci: None,
      effect: Some((b - c).to_double() / total.to_double()),
    }
  }
}

///|
/// Exact Fisher test for a 2x2 contingency table `[[a, b], [c, d]]`.
/// `effect` holds the sample odds ratio `(a * d) / (b * c)`.
pub fn fisher_exact(
  a : Int32,
  b : Int32,
  c : Int32,
  d : Int32,
  alternative~ : @spec.Alternative = TwoSided,
) -> @spec.TestResult raise @spec.Refused {
  if a < 0 || b < 0 || c < 0 || d < 0 {
    raise @spec.InvalidParam("Fisher exact table counts must be >= 0")
  }
  let r1 = a + b
  let c1 = a + c
  let total = a + b + c + d
  if total == 0 {
    raise @spec.InvalidParam("Fisher exact table cannot be all zeros")
  }
  let hg = @dist.Hypergeometric::new(total, c1, r1)
  let lo = if r1 - (total - c1) > 0 { r1 - (total - c1) } else { 0 }
  let hi = if r1 < c1 { r1 } else { c1 }
  let p_obs = hg.pmf(a)
  let mut p_value = 0.0
  match alternative {
    Less =>
      for k = lo; k <= a; k = k + 1 {
        p_value += hg.pmf(k)
      }
    Greater =>
      for k = a; k <= hi; k = k + 1 {
        p_value += hg.pmf(k)
      }
    TwoSided => {
      let cutoff = p_obs * (1.0 + 1.0e-7)
      for k = lo; k <= hi; k = k + 1 {
        let pk = hg.pmf(k)
        if pk <= cutoff {
          p_value += pk
        }
      }
    }
  }
  let odds_ratio = if b == 0 || c == 0 {
    if a == 0 || d == 0 {
      0.0 / 0.0
    } else {
      1.0 / 0.0
    }
  } else {
    a.to_double() * d.to_double() / (b.to_double() * c.to_double())
  }
  {
    test_name: "fisher_exact",
    stat: odds_ratio,
    p_value: @cmp.minimum(1.0, @cmp.maximum(0.0, p_value)),
    df: None,
    ci: None,
    effect: Some(odds_ratio),
  }
}

///|
/// Two One-Sided Tests (TOST) equivalence test for two independent samples against bounds `[low, high]`.
pub fn tost_ind(
  x : ArrayView[Double],
  y : ArrayView[Double],
  low~ : Double,
  high~ : Double,
  equal_var~ : Bool = false,
) -> @spec.TestResult raise @spec.Refused {
  if low >= high || low.is_nan() || high.is_nan() {
    raise @spec.InvalidParam("TOST requires low < high")
  }
  @spec.check_finite_array(x, 2)
  @spec.check_finite_array(y, 2)
  let n1 = x.length().to_double()
  let n2 = y.length().to_double()
  let m1 = @spec.mean(x)
  let m2 = @spec.mean(y)
  let v1 = @spec.variance(x, ddof=1)
  let v2 = @spec.variance(y, ddof=1)
  let (se, df) = if equal_var {
    let df_eq = n1 + n2 - 2.0
    let sp2 = ((n1 - 1.0) * v1 + (n2 - 1.0) * v2) / df_eq
    ((sp2 * (1.0 / n1 + 1.0 / n2)).sqrt(), df_eq)
  } else {
    let s1 = v1 / n1
    let s2 = v2 / n2
    let se_w = (s1 + s2).sqrt()
    let df_w = (s1 + s2) *
      (s1 + s2) /
      (s1 * s1 / (n1 - 1.0) + s2 * s2 / (n2 - 1.0))
    (se_w, df_w)
  }
  if se <= 0.0 {
    raise @spec.InvalidParam("zero standard error in tost_ind")
  }
  let diff = m1 - m2
  let t_low = (diff - low) / se
  let t_high = (diff - high) / se
  let td = @dist.StudentT::new(df)
  let p_low = td.sf(t_low)
  let p_high = td.cdf(t_high)
  let p_value = @cmp.maximum(p_low, p_high)
  let stat = if p_low >= p_high { t_low } else { t_high }
  {
    test_name: "tost_ind",
    stat,
    p_value,
    df: Some(df),
    ci: None,
    effect: Some(diff),
  }
}
