///|
test "stl_decompose, mstl, fit_var, garch, and pelt_changepoints" {
  let ys = Array::makei(48, fn(i) {
    let t = i.to_double()
    let seasonal = match i % 4 {
      0 => 2.0
      1 => 0.0
      2 => -2.0
      _ => 0.0
    }
    10.0 + 0.2 * t + seasonal + (if i == 20 { 15.0 } else { 0.0 })
  })
  let res = @ts.stl_decompose(ys[:], 4, robust=true)
  assert_eq(res.trend.length(), 48)
  assert_true(res.weights[20] < 0.5)
  let ms = @ts.mstl(ys[:], [4, 8])
  assert_eq(ms.seasonals.length(), 2)

  let data = Array::makei(30, fn(i) {
    let t = i.to_double()
    [0.5 * @math.sin(t * 0.4), 0.5 * @math.cos(t * 0.4)]
  })
  let vf = @ts.fit_var(data, 1)
  let irf = @ts.var_irf(vf, 4)
  assert_eq(irf.length(), 5)
  assert_eq(irf[0][0][0], 1.0)

  let rets = Array::makei(60, fn(i) {
    let amp = if i < 30 { 0.5 } else { 2.0 }
    amp * @math.sin(i.to_double() * 1.7)
  })
  let gf = @ts.fit_garch(rets[:], kind=@ts.Garch11)
  assert_true(gf.alpha + gf.beta < 1.0)
  let fcast = gf.forecast_var(5)
  assert_eq(fcast.length(), 5)
  let eg = @ts.fit_garch(rets[:], kind=@ts.Egarch)
  assert_true(eg.log_likelihood.is_finite())
  let gjr = @ts.fit_garch(rets[:], kind=@ts.GjrGarch, student_df=5.0)
  assert_true(gjr.log_likelihood.is_finite())
  let lm = @ts.arch_lm_test(rets[:], lags=3)
  assert_true(lm.p_value >= 0.0 && lm.p_value <= 1.0)

  let step = Array::makei(40, fn(i) { if i < 20 { 0.0 } else { 10.0 } })
  let cps = @ts.pelt_changepoints(step[:], penalty=50.0, min_size=2)
  assert_eq(cps, [20])
  let step2 = Array::makei(60, fn(i) {
    if i < 20 {
      0.0
    } else if i < 40 {
      10.0
    } else {
      -5.0
    }
  })
  let cps2 = @ts.pelt_changepoints(step2[:], penalty=50.0, min_size=2)
  assert_eq(cps2, [20, 40])

  // Multivariate Johansen trace test on 3-series cointegrated system.
  let coint_data = Array::makei(50, fn(i) {
    let t = i.to_double()
    let rw = t * 0.5 + @math.sin(t * 0.3)
    [rw, rw + 0.2 * @math.cos(t * 0.7), 0.5 * rw + 0.1 * @math.sin(t * 1.1)]
  })
  let jres = @ts.johansen_test(coint_data, lag=1)
  assert_eq(jres.test_name, "johansen_trace")
  assert_true(jres.stat >= 0.0)
  assert_true(jres.p_value >= 0.0 && jres.p_value <= 1.0)
}
