///|
test "kaplan_meier and nelson_aalen survival estimates" {
  let times : Array[Double] = [1.0, 2.0, 3.0, 4.0, 5.0, 6.0]
  let events : Array[Bool] = [true, false, true, true, false, true]
  let km = @glm.kaplan_meier(times[:], events[:])
  assert_eq(km.times, [1.0, 3.0, 4.0, 6.0])
  assert_true((km.survival[0] - 5.0 / 6.0).abs() < 1.0e-12)
  assert_true((km.survival[1] - 5.0 / 6.0 * 0.75).abs() < 1.0e-12)
  assert_true((km.survival_at(0.5) - 1.0).abs() < 1.0e-12)
  assert_true((km.survival_at(3.5) - km.survival[1]).abs() < 1.0e-12)
  assert_eq(km.median_survival(), Some(4.0))

  let na = @glm.nelson_aalen(times[:], events[:])
  assert_eq(na.times.length(), 4)
  assert_true(na.cum_hazard[3] > na.cum_hazard[0])
}

///|
test "fit_cox_ph, fit_weibull_aft, and TweedieFamily GLM converge" {
  let x : Array[Array[Double]] = [
    [0.0],
    [0.0],
    [0.0],
    [0.0],
    [1.0],
    [1.0],
    [1.0],
    [1.0],
  ]
  let times : Array[Double] = [10.0, 12.0, 15.0, 18.0, 2.0, 3.0, 4.0, 5.0]
  let events : Array[Bool] = [true, true, false, true, true, true, true, true]
  let cox = @glm.fit_cox_ph(x, times[:], events[:])
  assert_true(cox.params[0] > 0.0)
  assert_true(cox.concordance > 0.7)
  let risks = cox.predict_risk([[0.0], [1.0]])
  assert_true(risks[1] > risks[0])

  let x_aft : Array[Array[Double]] = [
    [1.0, 0.0],
    [1.0, 0.0],
    [1.0, 0.0],
    [1.0, 0.0],
    [1.0, 1.0],
    [1.0, 1.0],
    [1.0, 1.0],
    [1.0, 1.0],
  ]
  let aft = @glm.fit_weibull_aft(x_aft, times[:], events[:])
  assert_true(aft.converged)
  assert_true(aft.params[1] < 0.0)
  assert_true(aft.scale > 0.0)

  let tw = @glm.TweedieFamily::new(var_power=1.5)
  let pl = @glm.PowerLink::new(0.0)
  let x_t : Array[Array[Double]] = [
    [1.0, 0.0],
    [1.0, 1.0],
    [1.0, 2.0],
    [1.0, 3.0],
    [1.0, 4.0],
  ]
  let y_t : Array[Double] = [0.0, 1.2, 2.8, 5.5, 11.0]
  let gfit = @glm.fit_glm(x_t, y_t[:], tw, pl)
  assert_true(gfit.converged)
  assert_true(gfit.params[1] > 0.0)
}
