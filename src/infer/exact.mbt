///|
/// Exact cumulative distribution function of the noncentral F distribution `F(dfn, dfd, nc)`
/// via the Poisson-weighted regularized incomplete beta series.
pub fn noncentral_f_cdf(
  x : Double,
  dfn : Double,
  dfd : Double,
  nc : Double,
) -> Double raise @spec.Refused {
  if x.is_nan() || dfn <= 0.0 || dfd <= 0.0 || nc < 0.0 || nc.is_inf() {
    raise @spec.InvalidParam("noncentral_f_cdf requires dfn>0, dfd>0, nc>=0")
  }
  if x <= 0.0 {
    return 0.0
  }
  if x.is_inf() {
    return 1.0
  }
  let half_nc = 0.5 * nc
  let z = dfn * x / (dfn * x + dfd)
  let b = 0.5 * dfd
  // Center summation at the mode of the Poisson(half_nc) weights to avoid underflow.
  let k0 = half_nc.floor().to_int()
  let ln_p0 = if half_nc == 0.0 {
    0.0
  } else {
    -half_nc +
    k0.to_double() * @math.ln(half_nc) -
    @special.lgamma(k0.to_double() + 1.0)
  }
  let p0 = @math.exp(ln_p0)
  let mut total = p0 * @dist.Beta::new(0.5 * dfn + k0.to_double(), b).cdf(z)
  // Forward terms
  let mut pw = p0
  for k = k0 + 1; k <= k0 + 500; k = k + 1 {
    if half_nc == 0.0 {
      break
    }
    pw *= half_nc / k.to_double()
    let term = pw * @dist.Beta::new(0.5 * dfn + k.to_double(), b).cdf(z)
    total += term
    if pw < 1.0e-15 && term < 1.0e-15 {
      break
    }
  }
  // Backward terms
  pw = p0
  for k = k0 - 1; k >= 0; k = k - 1 {
    pw *= (k + 1).to_double() / half_nc
    let term = pw * @dist.Beta::new(0.5 * dfn + k.to_double(), b).cdf(z)
    total += term
    if pw < 1.0e-15 && term < 1.0e-15 {
      break
    }
  }
  @cmp.maximum(0.0, @cmp.minimum(1.0, total))
}

///|
/// Exact cumulative distribution function of the noncentral Student's t distribution `t(df, nc)`
/// (Lenth 1989 / Benton-Krishnamoorthy series).
pub fn noncentral_t_cdf(
  x : Double,
  df : Double,
  nc : Double,
) -> Double raise @spec.Refused {
  if x.is_nan() || df <= 0.0 || nc.is_nan() || nc.is_inf() {
    raise @spec.InvalidParam("noncentral_t_cdf requires df > 0 and finite nc")
  }
  if x < 0.0 {
    return 1.0 - noncentral_t_cdf(-x, df, -nc)
  }
  if x == 0.0 {
    return @dist.Normal::new().cdf(-nc)
  }
  if nc == 0.0 {
    return @dist.StudentT::new(df).cdf(x)
  }
  let f_neg = @dist.Normal::new().cdf(-nc)
  let half_nc2 = 0.5 * nc * nc
  let y = x * x / (x * x + df)
  let b = 0.5 * df
  let sign_nc = if nc >= 0.0 { 1.0 } else { -1.0 }
  let sqrt2 = 2.0.sqrt()
  let mut sum = 0.0
  for j = 0; j < 400; j = j + 1 {
    let jf = j.to_double()
    let ln_pj = -half_nc2 + jf * @math.ln(half_nc2) - @special.lgamma(jf + 1.0)
    let ln_qj = -half_nc2 +
      jf * @math.ln(half_nc2) -
      @special.lgamma(jf + 1.5) +
      @math.ln(nc.abs() / sqrt2)
    let pj = @math.exp(ln_pj)
    let qj = @math.exp(ln_qj)
    let t1 = pj * @dist.Beta::new(jf + 0.5, b).cdf(y)
    let t2 = sign_nc * qj * @dist.Beta::new(jf + 1.0, b).cdf(y)
    sum += t1 + t2
    if j > half_nc2.to_int() + 10 && pj < 1.0e-15 && qj < 1.0e-15 {
      break
    }
  }
  @cmp.maximum(0.0, @cmp.minimum(1.0, f_neg + 0.5 * sum))
}

///|
/// Exact statistical power of a Student's t-test using the noncentral t distribution.
/// `kind` supports `"two_sample"` (default, `n` per group), `"one_sample"`, and `"paired"`.
pub fn power_t_test(
  effect_size~ : Double,
  n~ : Int32,
  alpha~ : Double = 0.05,
  kind~ : String = "two_sample",
  alternative~ : @spec.Alternative = TwoSided,
) -> Double raise @spec.Refused {
  if effect_size.is_nan() ||
    effect_size.is_inf() ||
    n < 2 ||
    alpha <= 0.0 ||
    alpha >= 1.0 {
    raise @spec.InvalidParam(
      "power_t_test requires finite effect_size, n>=2, alpha in (0,1)",
    )
  }
  let nf = n.to_double()
  let (df, ncp) = match kind {
    "two_sample" => (2.0 * nf - 2.0, effect_size * (0.5 * nf).sqrt())
    "one_sample" | "paired" => (nf - 1.0, effect_size * nf.sqrt())
    _ =>
      raise @spec.InvalidParam(
        "kind must be \"two_sample\", \"one_sample\", or \"paired\"",
      )
  }
  let td = @dist.StudentT::new(df)
  match alternative {
    TwoSided => {
      let crit = td.ppf(1.0 - 0.5 * alpha)
      1.0 - (noncentral_t_cdf(crit, df, ncp) - noncentral_t_cdf(-crit, df, ncp))
    }
    Greater => {
      let crit = td.ppf(1.0 - alpha)
      1.0 - noncentral_t_cdf(crit, df, ncp)
    }
    Less => {
      let crit = td.ppf(alpha)
      noncentral_t_cdf(crit, df, ncp)
    }
  }
}

///|
/// Minimum sample size `n` (per group for `"two_sample"`) achieving at least `power` in an exact t-test.
pub fn sample_size_t_test(
  effect_size~ : Double,
  power~ : Double = 0.8,
  alpha~ : Double = 0.05,
  kind~ : String = "two_sample",
  alternative~ : @spec.Alternative = TwoSided,
) -> Int32 raise @spec.Refused {
  if effect_size == 0.0 ||
    effect_size.is_nan() ||
    effect_size.is_inf() ||
    power <= 0.0 ||
    power >= 1.0 ||
    alpha <= 0.0 ||
    alpha >= 1.0 {
    raise @spec.InvalidParam(
      "sample_size_t_test requires non-zero finite effect_size and alpha, power in (0, 1)",
    )
  }
  let mut lo = 2
  let mut hi = 4
  while hi < 1_000_000 &&
        power_t_test(effect_size~, n=hi, alpha~, kind~, alternative~) < power {
    lo = hi
    hi = hi * 2
  }
  while lo < hi {
    let mid = lo + (hi - lo) / 2
    if power_t_test(effect_size~, n=mid, alpha~, kind~, alternative~) >= power {
      hi = mid
    } else {
      lo = mid + 1
    }
  }
  lo
}

///|
/// Exact statistical power of a balanced one-way ANOVA F-test using the noncentral F distribution.
pub fn power_anova_oneway(
  effect_f~ : Double,
  k_groups~ : Int32,
  n_per_group~ : Int32,
  alpha~ : Double = 0.05,
) -> Double raise @spec.Refused {
  if effect_f < 0.0 ||
    effect_f.is_nan() ||
    k_groups < 2 ||
    n_per_group < 2 ||
    alpha <= 0.0 ||
    alpha >= 1.0 {
    raise @spec.InvalidParam(
      "power_anova_oneway requires effect_f>=0, k_groups>=2, n_per_group>=2, alpha in (0,1)",
    )
  }
  let dfn = (k_groups - 1).to_double()
  let dfd = (k_groups * (n_per_group - 1)).to_double()
  let nc = effect_f * effect_f * (k_groups * n_per_group).to_double()
  let f_crit = @dist.FDist::new(dfn, dfd).ppf(1.0 - alpha)
  1.0 - noncentral_f_cdf(f_crit, dfn, dfd, nc)
}

///|
/// Normal-approximation statistical power for a two-sample proportion z-test.
pub fn power_proportion_2samp(
  p1~ : Double,
  p2~ : Double,
  n1~ : Int32,
  n2? : Int32,
  alpha~ : Double = 0.05,
  alternative~ : @spec.Alternative = TwoSided,
) -> Double raise @spec.Refused {
  let m2 = match n2 {
    Some(v) => v
    None => n1
  }
  if p1 <= 0.0 ||
    p1 >= 1.0 ||
    p2 <= 0.0 ||
    p2 >= 1.0 ||
    n1 < 1 ||
    m2 < 1 ||
    alpha <= 0.0 ||
    alpha >= 1.0 {
    raise @spec.InvalidParam(
      "power_proportion_2samp requires p1,p2,alpha in (0,1) and n1,n2 >= 1",
    )
  }
  let n1f = n1.to_double()
  let n2f = m2.to_double()
  let h = 2.0 * @math.asin(p1.sqrt()) - 2.0 * @math.asin(p2.sqrt())
  let ncp = h * (n1f * n2f / (n1f + n2f)).sqrt()
  let norm = @dist.Normal::new()
  match alternative {
    TwoSided => {
      let zc = norm.ppf(1.0 - 0.5 * alpha)
      norm.sf(zc - ncp) + norm.cdf(-zc - ncp)
    }
    Greater => {
      let zc = norm.ppf(1.0 - alpha)
      norm.sf(zc - ncp)
    }
    Less => {
      let zc = norm.ppf(alpha)
      norm.cdf(zc - ncp)
    }
  }
}
