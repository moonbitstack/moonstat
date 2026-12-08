///|
fn series_to_f64(s : @col.Series) -> Array[Double] raise @spec.Refused {
  let n = s.len()
  let out = Array::make(n, 0.0)
  for i in 0..<n {
    let sc = s.get(i)
    let v = match sc.as_f64() {
      Some(f) => f
      None =>
        match sc.as_i64() {
          Some(k) => k.to_double()
          None =>
            raise @spec.ColumnError(
              "column " + s.name() + " contains null or non-numeric value",
            )
        }
    }
    if v.is_nan() || v.is_inf() {
      raise @spec.ColumnError(
        "column " + s.name() + " contains non-finite value",
      )
    }
    out[i] = v
  }
  out
}

///|
fn design_from_df(
  df : @col.DataFrame,
  y_col : String,
  x_cols : Array[String],
  add_intercept : Bool,
) -> (Array[Array[Double]], Array[Double]) raise @spec.Refused {
  let y_ser = df.column(y_col) catch {
    e => raise @spec.ColumnError(e.message())
  }
  let y = series_to_f64(y_ser)
  let x_vecs : Array[Array[Double]] = []
  for c in x_cols {
    let s = df.column(c) catch { e => raise @spec.ColumnError(e.message()) }
    x_vecs.push(series_to_f64(s))
  }
  let n = y.length()
  let rows = Array::makei(n, fn(i) {
    let r : Array[Double] = if add_intercept { [1.0] } else { [] }
    for xv in x_vecs {
      r.push(xv[i])
    }
    r
  })
  (rows, y)
}

///|
pub fn ols_df(
  df : @col.DataFrame,
  y_col~ : String,
  x_cols~ : Array[String],
  add_intercept~ : Bool = true,
  cov_type~ : CovType = NonRobust,
) -> LinearFit raise @spec.Refused {
  let (x, y) = design_from_df(df, y_col, x_cols, add_intercept)
  ols(x, y, cov_type~)
}

///|
pub fn glm_df(
  df : @col.DataFrame,
  y_col~ : String,
  x_cols~ : Array[String],
  family : &@spec.Family,
  link : &@spec.Link,
  add_intercept~ : Bool = true,
) -> GlmFit raise @spec.Refused {
  let (x, y) = design_from_df(df, y_col, x_cols, add_intercept)
  fit_glm(x, y, family, link)
}
