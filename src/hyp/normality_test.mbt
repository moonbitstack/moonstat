///|
test "SA16 fisher_exact matches SciPy 1.17.1" {
  let r2 = @hyp.fisher_exact(8, 2, 1, 5, alternative=TwoSided)
  assert_true((r2.stat - 20.0).abs() < 1.0e-12)
  assert_true((r2.p_value - 0.034965034965034975).abs() < 1.0e-12)
  let rg = @hyp.fisher_exact(8, 2, 1, 5, alternative=Greater)
  assert_true((rg.p_value - 0.024475524475524483).abs() < 1.0e-12)
  let rl = @hyp.fisher_exact(8, 2, 1, 5, alternative=Less)
  assert_true((rl.p_value - 0.9991258741258742).abs() < 1.0e-12)
}

///|
test "SA16 levene friedman shapiro anderson mcnemar tost match SciPy 1.17.1" {
  let g1 : Array[Double] = [
    8.88, 9.12, 9.04, 8.98, 9.00, 9.08, 9.01, 8.85, 9.06, 8.99,
  ]
  let g2 : Array[Double] = [
    8.88, 8.95, 9.29, 9.44, 9.15, 9.58, 8.36, 9.18, 8.67, 9.05,
  ]
  let g3 : Array[Double] = [
    8.95, 9.12, 8.95, 8.85, 9.03, 8.84, 9.07, 8.98, 8.86, 8.98,
  ]
  let lm = @hyp.levene_test([g1, g2, g3], center="median")
  assert_true((lm.stat - 7.584952754501659).abs() < 1.0e-10)
  assert_true((lm.p_value - 0.0024315059672496793).abs() < 1.0e-10)
  let ln = @hyp.levene_test([g1, g2, g3], center="mean")
  assert_true((ln.stat - 7.905194483442054).abs() < 1.0e-10)
  assert_true((ln.p_value - 0.001983795817472729).abs() < 1.0e-10)

  let fr = @hyp.friedman_test([
    [1.0, 2.0, 3.0, 4.0, 5.0],
    [2.0, 3.0, 5.0, 6.0, 7.0],
    [4.0, 5.0, 6.0, 8.0, 9.0],
  ])
  assert_true((fr.stat - 10.0).abs() < 1.0e-10)
  assert_true((fr.p_value - 0.006737946999085469).abs() < 1.0e-10)

  let xs : Array[Double] = [
    0.1, -0.4, 0.7, 1.2, -0.9, 0.3, 0.5, -0.2, 0.8, -0.6, 0.2, 1.0,
  ]
  let sw = @hyp.shapiro_wilk(xs[:])
  assert_true((sw.stat - 0.9753316127104226).abs() < 5.0e-3)
  assert_true(sw.p_value > 0.5)
  let ad = @hyp.anderson_darling(xs[:])
  assert_true((ad.stat - 0.13842193439849915).abs() < 1.0e-10)

  let mc = @hyp.mcnemar_test(12, 2, exact=true)
  assert_true(mc.p_value < 0.02)
  let mc2 = @hyp.mcnemar_test(12, 2, exact=false, continuity=true)
  assert_true(mc2.stat > 5.0)

  let tost = @hyp.tost_ind(
    [10.0, 10.1, 9.9, 10.0, 10.05],
    [10.0, 9.95, 10.05, 10.02, 9.98],
    low=-0.5,
    high=0.5,
  )
  assert_true(tost.p_value < 0.01)
}
