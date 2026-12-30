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
