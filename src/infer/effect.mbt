///|
pub fn cohens_d(
  xs : ArrayView[Double],
  ys : ArrayView[Double],
) -> Double raise @spec.Refused {
  @spec.check_finite_array(xs, 2)
  @spec.check_finite_array(ys, 2)
  let n1 = xs.length().to_double()
  let n2 = ys.length().to_double()
  let v1 = @spec.variance(xs, ddof=1)
  let v2 = @spec.variance(ys, ddof=1)
  let sp = (((n1 - 1.0) * v1 + (n2 - 1.0) * v2) / (n1 + n2 - 2.0)).sqrt()
  if sp <= 0.0 {
    raise @spec.InvalidParam("zero pooled standard deviation in cohens_d")
  }
  (@spec.mean(xs) - @spec.mean(ys)) / sp
}

///|
pub fn hedges_g(
  xs : ArrayView[Double],
  ys : ArrayView[Double],
) -> Double raise @spec.Refused {
  let d = cohens_d(xs, ys)
  let df = (xs.length() + ys.length() - 2).to_double()
  let j = 1.0 - 3.0 / (4.0 * df - 1.0)
  d * j
}

///|
pub fn glass_delta(
  xs : ArrayView[Double],
  control : ArrayView[Double],
) -> Double raise @spec.Refused {
  @spec.check_finite_array(xs, 1)
  @spec.check_finite_array(control, 2)
  let sc = @spec.std(control, ddof=1)
  if sc <= 0.0 {
    raise @spec.InvalidParam("zero control standard deviation in glass_delta")
  }
  (@spec.mean(xs) - @spec.mean(control)) / sc
}

///|
pub fn cramers_v(
  chi2_stat : Double,
  n : Int32,
  rows : Int32,
  cols : Int32,
) -> Double raise @spec.Refused {
  if chi2_stat < 0.0 || n <= 0 || rows < 2 || cols < 2 {
    raise @spec.InvalidParam(
      "cramers_v requires chi2 >= 0, n > 0, rows >= 2, cols >= 2",
    )
  }
  let min_dim = if rows < cols { rows - 1 } else { cols - 1 }
  (chi2_stat / (n.to_double() * min_dim.to_double())).sqrt()
}

///|
pub fn eta_squared(
  ss_between : Double,
  ss_total : Double,
) -> Double raise @spec.Refused {
  if ss_between < 0.0 || ss_total <= 0.0 || ss_between > ss_total {
    raise @spec.InvalidParam(
      "eta_squared requires 0 <= ss_between <= ss_total and ss_total > 0",
    )
  }
  ss_between / ss_total
}

///|
pub fn omega_squared(
  ss_between : Double,
  ss_total : Double,
  df_between : Double,
  ms_within : Double,
) -> Double raise @spec.Refused {
  if ss_total <= 0.0 || df_between <= 0.0 || ms_within < 0.0 {
    raise @spec.InvalidParam(
      "omega_squared requires positive ss_total and df_between",
    )
  }
  let num = ss_between - df_between * ms_within
  let den = ss_total + ms_within
  let v = num / den
  if v < 0.0 {
    0.0
  } else {
    v
  }
}
