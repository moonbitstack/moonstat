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
