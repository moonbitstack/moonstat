///|
#derive(Eq, @debug.Debug)
pub(all) enum PAdjustMethod {
  Bonferroni
  Holm
  BhFdr
}

///|
pub fn chi2_gof(
  observed : ArrayView[Double],
  expected? : ArrayView[Double],
) -> @spec.TestResult raise @spec.Refused {
  @spec.check_finite_array(observed, 2)
  let mut total_obs = 0.0
  for o in observed {
    if o < 0.0 {
      raise @spec.InvalidParam("observed frequencies must be >= 0")
    }
    total_obs += o
  }
  let exp_arr : Array[Double] = match expected {
    Some(e) => {
      if e.length() != observed.length() {
        raise @spec.ShapeMismatch(
          "observed and expected must have equal length",
        )
      }
      @spec.check_finite_array(e, 2)
      Array::makei(e.length(), fn(i) { e[i] })
    }
    None =>
      Array::make(observed.length(), total_obs / observed.length().to_double())
  }
  let mut stat = 0.0
  for i in 0..<observed.length() {
    if exp_arr[i] <= 0.0 {
      raise @spec.InvalidParam("expected frequencies must be > 0")
    }
    let d = observed[i] - exp_arr[i]
    stat += d * d / exp_arr[i]
  }
  let df = (observed.length() - 1).to_double()
  let p_value = @dist.ChiSquared::new(df).sf(stat)
  {
    test_name: "chi2_gof",
    stat,
    p_value,
    df: Some(df),
    ci: None,
    effect: None,
  }
}

///|
pub fn chi2_contingency(
  table : Array[Array[Double]],
  correction~ : Bool = true,
) -> @spec.TestResult raise @spec.Refused {
  let rows = table.length()
  if rows < 2 {
    raise @spec.InvalidParam("contingency table requires >= 2 rows")
  }
  let cols = table[0].length()
  if cols < 2 {
    raise @spec.InvalidParam("contingency table requires >= 2 cols")
  }
  let row_sums = Array::make(rows, 0.0)
  let col_sums = Array::make(cols, 0.0)
  let mut total = 0.0
  for r in 0..<rows {
    if table[r].length() != cols {
      raise @spec.ShapeMismatch("contingency table must be rectangular")
    }
    for c in 0..<cols {
      let v = table[r][c]
      if v.is_nan() || v.is_inf() || v < 0.0 {
        raise @spec.InvalidParam("contingency counts must be finite and >= 0")
      }
      row_sums[r] += v
      col_sums[c] += v
      total += v
    }
  }
  if total <= 0.0 {
    raise @spec.InvalidParam("contingency table total must be > 0")
  }
  let yates = correction && rows == 2 && cols == 2
  let mut stat = 0.0
  for r in 0..<rows {
    for c in 0..<cols {
      let exp = row_sums[r] * col_sums[c] / total
      if exp <= 0.0 {
        raise @spec.InvalidParam("expected cell count is 0")
      }
      let mut diff = (table[r][c] - exp).abs()
      if yates {
        diff = @cmp.maximum(0.0, diff - 0.5)
      }
      stat += diff * diff / exp
    }
  }
  let df = ((rows - 1) * (cols - 1)).to_double()
  let p_value = @dist.ChiSquared::new(df).sf(stat)
  let v = @infer.cramers_v(stat, total.round().to_int(), rows, cols)
  {
    test_name: "chi2_contingency",
    stat,
    p_value,
    df: Some(df),
    ci: None,
    effect: Some(v),
  }
}

///|
pub fn jarque_bera(
  xs : ArrayView[Double],
) -> @spec.TestResult raise @spec.Refused {
  @spec.check_finite_array(xs, 4)
  let n = xs.length().to_double()
  let s = @spec.skewness(xs)
  let k = @spec.kurtosis(xs)
  let stat = n / 6.0 * (s * s + 0.25 * k * k)
  let p_value = @dist.ChiSquared::new(2.0).sf(stat)
  {
    test_name: "jarque_bera",
    stat,
    p_value,
    df: Some(2.0),
    ci: None,
    effect: None,
  }
}

///|
fn ks_asymptotic_sf(z : Double) -> Double {
  if z <= 0.0 {
    return 1.0
  }
  let mut sum = 0.0
  for k in 1..<=100 {
    let kf = k.to_double()
    let term = @math.exp(-2.0 * kf * kf * z * z)
    sum += (if k % 2 == 1 { 1.0 } else { -1.0 }) * term
    if term < 1.0e-15 {
      break
    }
  }
  let p = 2.0 * sum
  if p < 0.0 {
    0.0
  } else if p > 1.0 {
    1.0
  } else {
    p
  }
}

///|
pub fn ks_1samp(
  xs : ArrayView[Double],
  dist : &@spec.ContinuousDist,
) -> @spec.TestResult raise @spec.Refused {
  let s = @spec.sorted_copy(xs)
  let n = s.length().to_double()
  let mut d_max = 0.0
  for i in 0..<s.length() {
    let f_val = dist.cdf(s[i])
    let d_plus = (i + 1).to_double() / n - f_val
    let d_minus = f_val - i.to_double() / n
    let d = @cmp.maximum(d_plus, d_minus)
    if d > d_max {
      d_max = d
    }
  }
  let en = n.sqrt()
  let p_value = ks_asymptotic_sf((en + 0.12 + 0.11 / en) * d_max)
  {
    test_name: "ks_1samp",
    stat: d_max,
    p_value,
    df: None,
    ci: None,
    effect: None,
  }
}

///|
pub fn ks_2samp(
  xs : ArrayView[Double],
  ys : ArrayView[Double],
) -> @spec.TestResult raise @spec.Refused {
  let sx = @spec.sorted_copy(xs)
  let sy = @spec.sorted_copy(ys)
  let n1 = sx.length()
  let n2 = sy.length()
  let mut i = 0
  let mut j = 0
  let mut d_max = 0.0
  while i < n1 && j < n2 {
    if sx[i] <= sy[j] {
      let v = sx[i]
      while i < n1 && sx[i] == v {
        i += 1
      }
      while j < n2 && sy[j] == v {
        j += 1
      }
    } else {
      let v = sy[j]
      while j < n2 && sy[j] == v {
        j += 1
      }
    }
    let diff = (i.to_double() / n1.to_double() - j.to_double() / n2.to_double()).abs()
    if diff > d_max {
      d_max = diff
    }
  }
  let en = (n1.to_double() * n2.to_double() / (n1 + n2).to_double()).sqrt()
  let p_value = ks_asymptotic_sf((en + 0.12 + 0.11 / en) * d_max)
  {
    test_name: "ks_2samp",
    stat: d_max,
    p_value,
    df: None,
    ci: None,
    effect: None,
  }
}

///|
fn tie_correction_sum(sorted : Array[Double]) -> Double {
  let n = sorted.length()
  let mut tie_sum = 0.0
  let mut i = 0
  while i < n {
    let mut j = i + 1
    while j < n && sorted[j] == sorted[i] {
      j += 1
    }
    let t = (j - i).to_double()
    if t > 1.0 {
      tie_sum += t * t * t - t
    }
    i = j
  }
  tie_sum
}

///|
pub fn mann_whitney_u(
  xs : ArrayView[Double],
  ys : ArrayView[Double],
  alternative~ : @spec.Alternative = TwoSided,
  use_continuity~ : Bool = true,
) -> @spec.TestResult raise @spec.Refused {
  @spec.check_finite_array(xs, 1)
  @spec.check_finite_array(ys, 1)
  let n1 = xs.length()
  let n2 = ys.length()
  let combined = Array::makei(n1 + n2, fn(i) {
    if i < n1 {
      xs[i]
    } else {
      ys[i - n1]
    }
  })
  let rk = @spec.ranks(combined)
  let mut r1 = 0.0
  for i in 0..<n1 {
    r1 += rk[i]
  }
  let n1f = n1.to_double()
  let n2f = n2.to_double()
  let u1 = r1 - 0.5 * n1f * (n1f + 1.0)
  let u2 = n1f * n2f - u1
  let big_n = n1f + n2f
  let sorted_all = @spec.sorted_copy(combined)
  let t_corr = tie_correction_sum(sorted_all)
  let mu = 0.5 * n1f * n2f
  let var_u = n1f *
    n2f /
    12.0 *
    (big_n + 1.0 - t_corr / (big_n * (big_n - 1.0)))
  if var_u <= 0.0 {
    raise @spec.InvalidParam("all values identical in mann_whitney_u")
  }
  let sd = var_u.sqrt()
  let cc = if use_continuity { 0.5 } else { 0.0 }
  let norm = @dist.Normal::new()
  let p_value = match alternative {
    TwoSided => {
      let u_big = @cmp.maximum(u1, u2)
      let z = (u_big - mu - cc) / sd
      let p = 2.0 * norm.sf(if z < 0.0 { 0.0 } else { z })
      if p > 1.0 {
        1.0
      } else {
        p
      }
    }
    Greater => norm.sf((u1 - mu - cc) / sd)
    Less => norm.cdf((u1 - mu + cc) / sd)
  }
  {
    test_name: "mann_whitney_u",
    stat: u1,
    p_value,
    df: None,
    ci: None,
    effect: None,
  }
}

///|
pub fn wilcoxon_signed_rank(
  xs : ArrayView[Double],
  ys? : ArrayView[Double],
  alternative~ : @spec.Alternative = TwoSided,
) -> @spec.TestResult raise @spec.Refused {
  @spec.check_finite_array(xs, 1)
  let diffs : Array[Double] = match ys {
    Some(y) => {
      if xs.length() != y.length() {
        raise @spec.ShapeMismatch("paired arrays must have equal length")
      }
      @spec.check_finite_array(y, 1)
      let out : Array[Double] = []
      for i in 0..<xs.length() {
        let d = xs[i] - y[i]
        if d != 0.0 {
          out.push(d)
        }
      }
      out
    }
    None => {
      let out : Array[Double] = []
      for x in xs {
        if x != 0.0 {
          out.push(x)
        }
      }
      out
    }
  }
  let n = diffs.length()
  if n == 0 {
    raise @spec.InsufficientData(need=1, got=0)
  }
  let abs_d = Array::makei(n, fn(i) { diffs[i].abs() })
  let rk = @spec.ranks(abs_d)
  let mut w_plus = 0.0
  let mut w_minus = 0.0
  for i in 0..<n {
    if diffs[i] > 0.0 {
      w_plus += rk[i]
    } else {
      w_minus += rk[i]
    }
  }
  let stat = match alternative {
    TwoSided => @cmp.minimum(w_plus, w_minus)
    Greater => w_plus
    Less => w_minus
  }
  let nf = n.to_double()
  let mu = 0.25 * nf * (nf + 1.0)
  let sorted_abs = @spec.sorted_copy(abs_d)
  let t_corr = tie_correction_sum(sorted_abs)
  let var_w = (nf * (nf + 1.0) * (2.0 * nf + 1.0) - 0.5 * t_corr) / 24.0
  let p_value = if n <= 12 {
    // Exact distribution by enumerating all 2^n sign assignments
    let limit = 1 << n
    let mut hits = 0
    for mask in 0..<limit {
      let mut s = 0.0
      for i in 0..<n {
        if ((mask >> i) & 1) == 1 {
          s += rk[i]
        }
      }
      let match_tail = match alternative {
        TwoSided =>
          s <= @cmp.minimum(w_plus, w_minus) + 1.0e-12 ||
          s >= @cmp.maximum(w_plus, w_minus) - 1.0e-12
        Greater => s >= w_plus - 1.0e-12
        Less => s <= w_plus + 1.0e-12
      }
      if match_tail {
        hits += 1
      }
    }
    hits.to_double() / limit.to_double()
  } else {
    if var_w <= 0.0 {
      raise @spec.InvalidParam("zero variance in wilcoxon_signed_rank")
    }
    let sd = var_w.sqrt()
    let norm = @dist.Normal::new()
    match alternative {
      TwoSided => {
        let z = ((w_plus - mu).abs() - 0.5) / sd
        let p = 2.0 * norm.sf(if z < 0.0 { 0.0 } else { z })
        if p > 1.0 {
          1.0
        } else {
          p
        }
      }
      Greater => norm.sf((w_plus - mu - 0.5) / sd)
      Less => norm.cdf((w_plus - mu + 0.5) / sd)
    }
  }
  {
    test_name: "wilcoxon_signed_rank",
    stat,
    p_value,
    df: None,
    ci: None,
    effect: None,
  }
}

///|
pub fn kruskal_wallis(
  groups : Array[Array[Double]],
) -> @spec.TestResult raise @spec.Refused {
  if groups.length() < 2 {
    raise @spec.InvalidParam("kruskal_wallis requires >= 2 groups")
  }
  let combined : Array[Double] = []
  for g in groups {
    @spec.check_finite_array(g, 1)
    for x in g {
      combined.push(x)
    }
  }
  let big_n = combined.length()
  let rk = @spec.ranks(combined)
  let mut offset = 0
  let mut h = 0.0
  let big_nf = big_n.to_double()
  for g in groups {
    let ni = g.length()
    let mut ri = 0.0
    for j in 0..<ni {
      ri += rk[offset + j]
    }
    offset += ni
    h += ri * ri / ni.to_double()
  }
  h = 12.0 / (big_nf * (big_nf + 1.0)) * h - 3.0 * (big_nf + 1.0)
  let t_corr = tie_correction_sum(@spec.sorted_copy(combined))
  let denom = 1.0 - t_corr / (big_nf * big_nf * big_nf - big_nf)
  if denom <= 0.0 {
    raise @spec.InvalidParam("all values identical in kruskal_wallis")
  }
  let stat = h / denom
  let df = (groups.length() - 1).to_double()
  let p_value = @dist.ChiSquared::new(df).sf(stat)
  {
    test_name: "kruskal_wallis",
    stat,
    p_value,
    df: Some(df),
    ci: None,
    effect: None,
  }
}

///|
pub fn pearson_r(
  xs : ArrayView[Double],
  ys : ArrayView[Double],
) -> @spec.TestResult raise @spec.Refused {
  let r = @spec.correlation(xs, ys)
  let n = xs.length().to_double()
  let df = n - 2.0
  if df <= 0.0 {
    raise @spec.InsufficientData(need=3, got=xs.length())
  }
  let p_value = if (1.0 - r * r).abs() < 1.0e-15 {
    0.0
  } else {
    let t_stat = r * (df / (1.0 - r * r)).sqrt()
    tail_p_from_cdf(@dist.StudentT::new(df).cdf(t_stat), TwoSided)
  }
  {
    test_name: "pearson_r",
    stat: r,
    p_value,
    df: Some(df),
    ci: None,
    effect: Some(r),
  }
}

///|
pub fn spearman_rho(
  xs : ArrayView[Double],
  ys : ArrayView[Double],
) -> @spec.TestResult raise @spec.Refused {
  if xs.length() != ys.length() {
    raise @spec.ShapeMismatch("xs and ys must have equal length")
  }
  @spec.check_finite_array(xs, 3)
  @spec.check_finite_array(ys, 3)
  let rx = @spec.ranks(xs)
  let ry = @spec.ranks(ys)
  let r = @spec.correlation(rx, ry)
  let n = xs.length().to_double()
  let df = n - 2.0
  let p_value = if (1.0 - r * r).abs() < 1.0e-15 {
    0.0
  } else {
    let t_stat = r * (df / (1.0 - r * r)).sqrt()
    tail_p_from_cdf(@dist.StudentT::new(df).cdf(t_stat), TwoSided)
  }
  {
    test_name: "spearman_rho",
    stat: r,
    p_value,
    df: Some(df),
    ci: None,
    effect: Some(r),
  }
}

///|
pub fn kendall_tau(
  xs : ArrayView[Double],
  ys : ArrayView[Double],
) -> @spec.TestResult raise @spec.Refused {
  if xs.length() != ys.length() {
    raise @spec.ShapeMismatch("xs and ys must have equal length")
  }
  @spec.check_finite_array(xs, 2)
  @spec.check_finite_array(ys, 2)
  let n = xs.length()
  let mut concordant = 0.0
  let mut discordant = 0.0
  let mut tx = 0.0
  let mut ty = 0.0
  for i in 0..<n {
    for j in (i + 1)..<n {
      let dx = xs[i] - xs[j]
      let dy = ys[i] - ys[j]
      let prod = dx * dy
      if prod > 0.0 {
        concordant += 1.0
      } else if prod < 0.0 {
        discordant += 1.0
      } else if dx == 0.0 && dy != 0.0 {
        tx += 1.0
      } else if dy == 0.0 && dx != 0.0 {
        ty += 1.0
      }
    }
  }
  let nf = n.to_double()
  let n0 = 0.5 * nf * (nf - 1.0)
  let denom = ((n0 - tx) * (n0 - ty)).sqrt()
  if denom <= 0.0 {
    raise @spec.InvalidParam("zero denominator in kendall_tau")
  }
  let tau = (concordant - discordant) / denom
  let s = concordant - discordant
  let var_s = nf * (nf - 1.0) * (2.0 * nf + 5.0) / 18.0
  let p_value = if n <= 10 && tx == 0.0 && ty == 0.0 && s.abs() == n0 {
    // Exact extreme two-sided p = 2 / n!
    let mut fact = 1.0
    for k in 2..<=n {
      fact *= k.to_double()
    }
    2.0 / fact
  } else {
    let z = s / var_s.sqrt()
    tail_p_from_cdf(@dist.Normal::new().cdf(z), TwoSided)
  }
  {
    test_name: "kendall_tau",
    stat: tau,
    p_value,
    df: None,
    ci: None,
    effect: Some(tau),
  }
}

///|
pub fn adjust_pvalues(
  pvalues : ArrayView[Double],
  method_~ : PAdjustMethod = BhFdr,
) -> Array[Double] raise @spec.Refused {
  @spec.check_finite_array(pvalues, 1)
  for p in pvalues {
    if p < 0.0 || p > 1.0 {
      raise @spec.InvalidParam("p-values must be in [0, 1]")
    }
  }
  let m = pvalues.length()
  let mf = m.to_double()
  match method_ {
    Bonferroni =>
      Array::makei(m, fn(i) {
        let v = pvalues[i] * mf
        if v > 1.0 {
          1.0
        } else {
          v
        }
      })
    Holm => {
      let idx = Array::makei(m, fn(i) { i })
      idx.sort_by(fn(a, b) { pvalues[a].compare(pvalues[b]) })
      let out = Array::make(m, 0.0)
      let mut prev = 0.0
      for k in 0..<m {
        let raw = pvalues[idx[k]] * (m - k).to_double()
        let v = @cmp.minimum(1.0, @cmp.maximum(prev, raw))
        out[idx[k]] = v
        prev = v
      }
      out
    }
    BhFdr => {
      let idx = Array::makei(m, fn(i) { i })
      idx.sort_by(fn(a, b) { pvalues[a].compare(pvalues[b]) })
      let out = Array::make(m, 0.0)
      let mut next_min = 1.0
      for rev in 0..<m {
        let k = m - 1 - rev
        let raw = pvalues[idx[k]] * mf / (k + 1).to_double()
        let v = @cmp.minimum(next_min, raw)
        out[idx[k]] = v
        next_min = v
      }
      out
    }
  }
}
