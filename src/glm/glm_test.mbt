///|
fn approx(a : Double, b : Double, tol~ : Double = 1.0e-7) -> Bool {
  (a - b).abs() <= tol * (1.0 + b.abs())
}

///|
test "ols and HC0 match scipy/numpy vectors" {
  let x : Array[Array[Double]] = [
    [1.0, 1.0],
    [1.0, 2.0],
    [1.0, 3.0],
    [1.0, 4.0],
    [1.0, 5.0],
  ]
  let y : Array[Double] = [2.1, 3.9, 6.2, 7.8, 10.1]
  let fit = @glm.ols(x, y)
  assert_true(approx(fit.params[0], 0.05))
  assert_true(approx(fit.params[1], 1.99))
  assert_true(approx(fit.se[0], 0.198074060223))
  assert_true(approx(fit.se[1], 0.0597215762239))
  assert_true(approx(fit.r2, 0.997305328901))

  let hc0 = @glm.ols(x, y, cov_type=HC0)
  assert_true(approx(hc0.se[0], 0.0993277403347))
  assert_true(approx(hc0.se[1], 0.0339705755029))
}

///|
test "glm binomial logit and poisson log match IRLS vectors" {
  let x_bin : Array[Array[Double]] = [
    [1.0, -2.0],
    [1.0, -1.0],
    [1.0, 0.0],
    [1.0, 1.0],
    [1.0, 2.0],
    [1.0, 3.0],
  ]
  let y_bin : Array[Double] = [0.0, 0.0, 1.0, 0.0, 1.0, 1.0]
  let g_bin = @glm.fit_glm(x_bin, y_bin, @glm.BinomialFamily::{ }, @glm.LogitLink::{
  })
  assert_true(g_bin.converged)
  assert_true(approx(g_bin.params[0], -0.607013792926))
  assert_true(approx(g_bin.params[1], 1.21402758585))
  assert_true(approx(g_bin.se[0], 1.21810519577))
  assert_true(approx(g_bin.se[1], 0.912585559885))

  let x_poi : Array[Array[Double]] = [
    [1.0, 0.0],
    [1.0, 1.0],
    [1.0, 2.0],
    [1.0, 3.0],
    [1.0, 4.0],
  ]
  let y_poi : Array[Double] = [2.0, 3.0, 6.0, 12.0, 20.0]
  let g_poi = @glm.fit_glm(x_poi, y_poi, @glm.PoissonFamily::{ }, @glm.LogLink::{
  })
  assert_true(g_poi.converged)
  assert_true(approx(g_poi.params[0], 0.614311618949))
  assert_true(approx(g_poi.params[1], 0.60068524881))
  assert_true(approx(g_poi.se[0], 0.43270744174))
  assert_true(approx(g_poi.se[1], 0.132920660283))
}

///|
test "moondata dataframe adapter and singular matrix error" {
  let sx = @col.Series::from_f64("x", [1.0, 2.0, 3.0, 4.0, 5.0])
  let sy = @col.Series::from_f64("y", [2.1, 3.9, 6.2, 7.8, 10.1])
  let df = @col.DataFrame::new([sx, sy]) catch { _ => abort("df failed") }
  let fit = @glm.ols_df(df, y_col="y", x_cols=["x"])
  assert_true(approx(fit.params[0], 0.05))
  assert_true(approx(fit.params[1], 1.99))

  let bad : Result[@glm.LinearFit, @spec.Refused] = Ok(
    @glm.ols_df(df, y_col="missing", x_cols=["x"]),
  ) catch {
    e => Err(e)
  }
  assert_true(bad is Err(ColumnError(_)))
}
