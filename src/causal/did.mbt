///|
/// Result of Difference-in-Differences (DiD) regression estimation.
#derive(Eq, @debug.Debug)
pub(all) struct DidResult {
  effect : CausalEffect
  treat_main : Double
  post_main : Double
  r2 : Double
}

///|
/// Canonical 2x2 Difference-in-Differences estimator (`y = b0 + b1*treat + b2*post + tau*(treat*post)`).
pub fn diff_in_diff(
  y : ArrayView[Double],
  treated : ArrayView[Int32],
  post : ArrayView[Int32],
  level~ : Double = 0.95,
) -> DidResult raise @spec.Refused {
  let n = y.length()
  if n < 6 || treated.length() != n || post.length() != n {
    raise @spec.ShapeMismatch(
      "y, treated, and post must have equal length >= 6",
    )
  }
  let x = Array::makei(n, fn(i) {
    let t = if treated[i] != 0 { 1.0 } else { 0.0 }
    let p = if post[i] != 0 { 1.0 } else { 0.0 }
    [1.0, t, p, t * p]
  })
  let fit = @glm.ols(x, y, cov_type=@glm.CovType::HC1)
  let eff = make_effect("diff_in_diff", fit.params[3], fit.se[3], level)
  {
    effect: eff,
    treat_main: fit.params[1],
    post_main: fit.params[2],
    r2: fit.r2,
  }
}

///|
/// Event-study DiD estimating dynamic treatment effects at each relative period (excluding `ref_period`).
pub fn event_study_did(
  y : ArrayView[Double],
  treated : ArrayView[Int32],
  rel_time : ArrayView[Int32],
  ref_period~ : Int32 = -1,
  level~ : Double = 0.95,
) -> Array[(Int32, CausalEffect)] raise @spec.Refused {
  let n = y.length()
  if n < 8 || treated.length() != n || rel_time.length() != n {
    raise @spec.ShapeMismatch(
      "y, treated, and rel_time must have equal length >= 8",
    )
  }
  let seen : Map[Int32, Bool] = Map([])
  let periods : Array[Int32] = []
  for t in rel_time {
    if t != ref_period && !seen.contains(t) {
      seen[t] = true
      periods.push(t)
    }
  }
  periods.sort()
  if periods.length() == 0 {
    raise @spec.InvalidParam(
      "event_study_did requires periods other than ref_period",
    )
  }
  let x = Array::makei(n, fn(i) {
    let tr = if treated[i] != 0 { 1.0 } else { 0.0 }
    let row : Array[Double] = [1.0, tr]
    for p in periods {
      row.push(if rel_time[i] == p { 1.0 } else { 0.0 })
    }
    for p in periods {
      row.push(if treated[i] != 0 && rel_time[i] == p { 1.0 } else { 0.0 })
    }
    row
  })
  let fit = @glm.ols(x, y, cov_type=@glm.CovType::HC1)
  let offset = 2 + periods.length()
  let out : Array[(Int32, CausalEffect)] = []
  for j = 0; j < periods.length(); j = j + 1 {
    let idx = offset + j
    out.push(
      (
        periods[j],
        make_effect("event_study_did", fit.params[idx], fit.se[idx], level),
      ),
    )
  }
  out
}

///|
/// Joint Wald chi-square parallel pre-trends test across pre-treatment (`t < ref_period`) event-study effects.
pub fn pre_trend_test(
  effects : Array[(Int32, CausalEffect)],
  ref_period~ : Int32 = -1,
) -> @spec.TestResult raise @spec.Refused {
  let mut chi2 = 0.0
  let mut k = 0
  for item in effects {
    let (t, eff) = item
    if t < ref_period && eff.se > 0.0 {
      chi2 += eff.z_stat * eff.z_stat
      k += 1
    }
  }
  if k == 0 {
    raise @spec.InsufficientData(need=1, got=0)
  }
  let df = k.to_double()
  let p_val = @dist.ChiSquared::new(df).sf(chi2)
  {
    test_name: "did_pre_trend",
    stat: chi2,
    p_value: p_val,
    df: Some(df),
    ci: None,
    effect: None,
  }
}
