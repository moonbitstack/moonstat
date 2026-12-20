///|
/// Two-sample Mantel-Haenszel log-rank test comparing right-censored survival curves.
pub fn log_rank_test(
  t1 : ArrayView[Double],
  e1 : ArrayView[Bool],
  t2 : ArrayView[Double],
  e2 : ArrayView[Bool],
) -> @spec.TestResult raise @spec.Refused {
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
  let mut o1 = 0.0
  let mut exp1 = 0.0
  let mut var1 = 0.0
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
      o1 += d1
      exp1 += d * (r1 / r)
      if r > 1.0 {
        var1 += r1 * r2 * d * (r - d) / (r * r * (r - 1.0))
      }
    }
  }
  let chi2 = if var1 > 0.0 {
    let diff = o1 - exp1
    diff * diff / var1
  } else {
    0.0
  }
  let p_value = @dist.ChiSquared::new(1.0).sf(chi2)
  {
    test_name: "log_rank",
    stat: chi2,
    p_value,
    df: Some(1.0),
    ci: None,
    effect: Some(o1 - exp1),
  }
}

///|
/// Population Stability Index measuring distribution drift between `expected` and `actual`.
pub fn psi(
  expected : ArrayView[Double],
  actual : ArrayView[Double],
  bins~ : Int32 = 10,
  eps~ : Double = 1.0e-6,
) -> Double raise @spec.Refused {
  if bins < 2 {
    raise @spec.InvalidParam("psi requires bins >= 2")
  }
  if eps <= 0.0 || eps.is_nan() || eps.is_inf() {
    raise @spec.InvalidParam("psi eps must be finite and > 0")
  }
  @spec.check_finite_array(expected, 2)
  @spec.check_finite_array(actual, 2)
  let sorted_exp = @spec.sorted_copy(expected)
  let cuts : Array[Double] = Array(capacity=bins - 1)
  for b = 1; b < bins; b = b + 1 {
    cuts.push(@spec.quantile(sorted_exp[:], b.to_double() / bins.to_double()))
  }
  let exp_cnt = Array::make(bins, 0.0)
  let act_cnt = Array::make(bins, 0.0)
  for v in expected {
    let mut bi = bins - 1
    for j = 0; j < cuts.length(); j = j + 1 {
      if v <= cuts[j] {
        bi = j
        break
      }
    }
    exp_cnt[bi] += 1.0
  }
  for v in actual {
    let mut bi = bins - 1
    for j = 0; j < cuts.length(); j = j + 1 {
      if v <= cuts[j] {
        bi = j
        break
      }
    }
    act_cnt[bi] += 1.0
  }
  let ne = expected.length().to_double()
  let na = actual.length().to_double()
  let mut total = 0.0
  for b = 0; b < bins; b = b + 1 {
    let pe = @cmp.maximum(eps, exp_cnt[b] / ne)
    let pa = @cmp.maximum(eps, act_cnt[b] / na)
    total += (pa - pe) * @math.ln(pa / pe)
  }
  total
}

///|
/// Symmetric Jensen-Shannon divergence between two non-negative discrete distributions.
/// Bounded in `[0, 1]` when `base = 2.0`.
pub fn js_divergence(
  p : ArrayView[Double],
  q : ArrayView[Double],
  base~ : Double = 2.0,
) -> Double raise @spec.Refused {
  if base <= 1.0 || base.is_nan() || base.is_inf() {
    raise @spec.InvalidParam("js_divergence base must be finite and > 1")
  }
  @spec.check_finite_array(p, 1)
  @spec.check_finite_array(q, 1)
  if p.length() != q.length() {
    raise @spec.ShapeMismatch("p and q must have equal length")
  }
  let mut sp = 0.0
  let mut sq = 0.0
  for i = 0; i < p.length(); i = i + 1 {
    if p[i] < 0.0 || q[i] < 0.0 {
      raise @spec.InvalidParam("distribution weights must be non-negative")
    }
    sp += p[i]
    sq += q[i]
  }
  if sp <= 0.0 || sq <= 0.0 {
    raise @spec.InvalidParam("distribution sums must be strictly positive")
  }
  let mut kl_pm = 0.0
  let mut kl_qm = 0.0
  for i = 0; i < p.length(); i = i + 1 {
    let pi = p[i] / sp
    let qi = q[i] / sq
    let mi = 0.5 * (pi + qi)
    if pi > 0.0 && mi > 0.0 {
      kl_pm += pi * @math.ln(pi / mi)
    }
    if qi > 0.0 && mi > 0.0 {
      kl_qm += qi * @math.ln(qi / mi)
    }
  }
  let js = 0.5 * (kl_pm + kl_qm) / @math.ln(base)
  @cmp.maximum(0.0, js)
}
