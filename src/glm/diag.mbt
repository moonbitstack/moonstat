
///|
/// Likelihood-ratio test comparing nested models with deviances `dev_null >= dev_alt` and `df_diff` extra parameters.
pub fn lr_test(
  dev_null : Double,
  dev_alt : Double,
  df_diff : Int32,
) -> @spec.TestResult raise @spec.Refused {
  if df_diff < 1 {
    raise @spec.InvalidParam("lr_test requires df_diff >= 1")
  }
  let stat = (dev_null - dev_alt).max(0.0)
  let df = df_diff.to_double()
  let p_value = @dist.ChiSquared::new(df).sf(stat)
  {
    test_name: "likelihood_ratio",
    stat,
    p_value,
    df: Some(df),
    ci: None,
    effect: None,
  }
}

///|
/// Variance Inflation Factor (VIF) for each predictor column of design matrix `x` (`n x p`).
pub fn vif(x : Array[Array[Double]]) -> Array[Double] raise @spec.Refused {
  let n = x.length()
  if n < 3 {
    raise @spec.InsufficientData(need=3, got=n)
  }
  let p = x[0].length()
  if p < 2 {
    raise @spec.InvalidParam("vif requires at least 2 predictor columns")
  }
  let out = Array::make(p, 1.0)
  for j = 0; j < p; j = j + 1 {
    let yj = Array::makei(n, fn(i) { x[i][j] })
    let x_other = Array::makei(n, fn(i) {
      let row : Array[Double] = [1.0]
      for k = 0; k < p; k = k + 1 {
        if k != j {
          row.push(x[i][k])
        }
      }
      row
    })
    let fit = ols(x_other, yj[:])
    let r2 = fit.r2.clamp(min=0.0, max=1.0 - 1.0e-12)
    out[j] = 1.0 / (1.0 - r2)
  }
  out
}
