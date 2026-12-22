///|
test "SA18 ols_hac ols_clustered and fit_lmm" {
  let x : Array[Array[Double]] = []
  let y : Array[Double] = []
  let clusters : Array[Int32] = []
  for g = 0; g < 6; g = g + 1 {
    let shift = (g - 2).to_double() * 1.5
    for j = 0; j < 6; j = j + 1 {
      let xv = j.to_double()
      x.push([1.0, xv])
      y.push(2.0 + 3.0 * xv + shift + (if j % 2 == 0 { 0.1 } else { -0.1 }))
      clusters.push(g)
    }
  }
  let base = @glm.ols(x, y[:])
  let hac = @glm.ols_hac(x, y[:], max_lags=2)
  let cl = @glm.ols_clustered(x, y[:], clusters[:])
  assert_true((hac.params[1] - base.params[1]).abs() < 1.0e-10)
  assert_true((cl.params[1] - base.params[1]).abs() < 1.0e-10)
  assert_true(hac.se[0] > 0.0 && cl.se[0] > base.se[0])

  let lmm = @glm.fit_lmm(x, y[:], groups=clusters[:], reml=true)
  assert_true(lmm.converged)
  assert_true((lmm.fixed_effects[1] - 3.0).abs() < 0.05)
  assert_true(lmm.random_cov[0][0] > 1.0)
  assert_eq(lmm.random_effects.length(), 6)
}
