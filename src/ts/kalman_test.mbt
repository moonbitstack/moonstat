///|
test "SA14 kpss_test holt_winters and fit_sarimax" {
  let seasonal : Array[Double] = []
  let pat : Array[Double] = [2.0, -1.0, -2.0, 1.0]
  for t = 0; t < 32; t = t + 1 {
    seasonal.push(10.0 + 0.5 * t.to_double() + pat[t % 4])
  }
  let hw = @ts.holt_winters(
    seasonal[:],
    period=4,
    alpha=0.4,
    beta=0.2,
    gamma=0.3,
  )
  let fc = hw.forecast_seasonal(4, period=4)
  assert_eq(fc.length(), 4)
  assert_true((fc[0] - (10.0 + 0.5 * 32.0 + pat[0])).abs() < 1.5)

  let sx = @ts.fit_sarimax(seasonal[:], p=1, d=1, q=0, sp=1, sd=0, sq=0, s=4)
  let (pts, lo, hi) = sx.forecast(4)
  assert_eq(pts.length(), 4)
  assert_true(lo[0] <= pts[0] && pts[0] <= hi[0])

  let rw : Array[Double] = []
  for t = 0; t < 40; t = t + 1 {
    rw.push(t.to_double() * 2.0)
  }
  let kp = @ts.kpss_test(rw[:], regression="c")
  assert_true(kp.p_value < 0.05)
}

///|
test "SA19 kalman_filter kalman_smooth auto_arima coint_test and granger_causality" {
  let spec : @ts.KalmanSpec = {
    transition: [[1.0]],
    observation: [[1.0]],
    process_cov: [[0.1]],
    obs_cov: [[0.5]],
    init_mean: [0.0],
    init_cov: [[1.0]],
  }
  let obs : Array[Array[Double]] = [[1.0], [2.1], [2.9], [4.0], [5.1]]
  let sm = @ts.kalman_smooth(obs, spec)
  assert_eq(sm.filtered_means.length(), 5)
  assert_eq(sm.smoothed_means.length(), 5)
  assert_true(sm.smoothed_covs[0][0][0] <= sm.filtered_covs[0][0][0] + 1.0e-12)
  assert_true(sm.log_lik.is_finite())

  // Cointegrated pair y = 2*x + stationary oscillation
  let x : Array[Double] = []
  let y : Array[Double] = []
  for t = 0; t < 40; t = t + 1 {
    let xt = t.to_double() + (if t % 3 == 0 { 0.3 } else { -0.15 })
    let yt = 2.0 * xt + (if t % 2 == 0 { 0.5 } else { -0.5 })
    x.push(xt)
    y.push(yt)
  }
  let ct = @ts.coint_test(y[:], x[:], max_lag=1)
  assert_true((ct.effect.unwrap() - 2.0).abs() < 0.05)

  // Granger causality: y[t] driven by x[t-1]
  let gx : Array[Double] = []
  let gy : Array[Double] = [0.0]
  for t = 0; t < 35; t = t + 1 {
    let v = (t % 5).to_double() - 2.0
    gx.push(v + (if t % 7 == 0 { 1.2 } else { 0.0 }))
  }
  for t = 1; t < 35; t = t + 1 {
    gy.push(
      0.2 * gy[t - 1] +
      2.5 * gx[t - 1] +
      (if t % 2 == 0 { 0.05 } else { -0.05 }),
    )
  }
  let gc = @ts.granger_causality(gy[:], gx[:], max_lag=1)
  assert_true(gc.p_value < 0.001)

  let ar_series : Array[Double] = [1.0, 0.7]
  for t = 2; t < 45; t = t + 1 {
    let noise = if t % 3 == 0 { 0.1 } else if t % 3 == 1 { -0.07 } else { 0.02 }
    ar_series.push(0.6 * ar_series[t - 1] + noise)
  }
  let aa = @ts.auto_arima(ar_series[:], max_p=2, max_d=0, max_q=1, ic="bic")
  assert_true(aa.ic_value.is_finite())
}
