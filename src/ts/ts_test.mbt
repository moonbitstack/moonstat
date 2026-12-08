///|
fn approx(a : Double, b : Double, tol~ : Double = 1.0e-8) -> Bool {
  (a - b).abs() <= tol * (1.0 + b.abs())
}

///|
test "acf matches numpy reference vector and ljung_box detects trend" {
  let data : Array[Double] = [
    1.2, 1.9, 2.4, 2.1, 2.8, 3.3, 3.0, 3.7, 4.1, 3.9, 4.5, 4.8,
  ]
  let r = @ts.acf(data, nlags=4)
  assert_true(approx(r[0], 1.0))
  assert_true(approx(r[1], 0.655043900232))
  assert_true(approx(r[2], 0.429759628236))
  assert_true(approx(r[3], 0.346292640799))
  assert_true(approx(r[4], 0.0382250735098))

  let p = @ts.pacf(data, nlags=3)
  assert_true(approx(p[1], r[1]))

  let lb = @ts.ljung_box(data, lags=3)
  assert_true(lb.p_value < 0.05)
}

///|
test "decompose, holt, arima, and adf run cleanly" {
  let series : Array[Double] = [
    10.0, 12.0, 14.0, 11.0, 14.0, 16.0, 18.0, 15.0, 18.0, 20.0, 22.0, 19.0,
  ]
  let dec = @ts.decompose(series, period=4)
  assert_eq(dec.seasonal.length(), 12)
  let h = @ts.holt(series)
  let fc = h.forecast(3)
  assert_eq(fc.length(), 3)
  let arima = @ts.fit_arima(series, p=1, d=1)
  let afc = arima.forecast(2)
  assert_eq(afc.length(), 2)
  let adf = @ts.adf_test(series, max_lag=1)
  assert_true(adf.stat.is_nan() == false)
}
