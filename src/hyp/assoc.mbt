///|
#derive(Eq, @debug.Debug)
pub(all) enum PAdjustMethod {
  Bonferroni
  Holm
  BhFdr
  ByFdr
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
    ByFdr => {
      let mut c_m = 0.0
      for i = 1; i <= m; i = i + 1 {
        c_m += 1.0 / i.to_double()
      }
      let idx = Array::makei(m, fn(i) { i })
      idx.sort_by(fn(a, b) { pvalues[a].compare(pvalues[b]) })
      let out = Array::make(m, 0.0)
      let mut next_min = 1.0
      for rev in 0..<m {
        let k = m - 1 - rev
        let raw = pvalues[idx[k]] * mf * c_m / (k + 1).to_double()
        let v = @cmp.minimum(next_min, raw)
        out[idx[k]] = v
        next_min = v
      }
      out
    }
  }
}

///|
/// Computes Storey q-values estimating the positive false discovery rate for each p-value.
pub fn q_values(
  pvalues : ArrayView[Double],
  pi0_lambda~ : Double = 0.5,
) -> Array[Double] raise @spec.Refused {
  @spec.check_finite_array(pvalues, 1)
  if pi0_lambda <= 0.0 || pi0_lambda >= 1.0 {
    raise @spec.InvalidParam("pi0_lambda must be in (0, 1)")
  }
  for p in pvalues {
    if p < 0.0 || p > 1.0 {
      raise @spec.InvalidParam("p-values must be in [0, 1]")
    }
  }
  let m = pvalues.length()
  let mf = m.to_double()
  let mut above = 0
  for p in pvalues {
    if p > pi0_lambda {
      above += 1
    }
  }
  let pi0_hat = @cmp.minimum(1.0, above.to_double() / (mf * (1.0 - pi0_lambda)))
  let pi0 = if pi0_hat <= 0.0 { 1.0 / mf } else { pi0_hat }
  let bh = adjust_pvalues(pvalues, method_=BhFdr)
  Array::makei(m, fn(i) { @cmp.minimum(1.0, pi0 * bh[i]) })
}
