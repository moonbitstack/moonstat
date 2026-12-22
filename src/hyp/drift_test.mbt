///|
test "js_divergence matches SciPy 1.17.1 and is symmetric bounded" {
  let p : Array[Double] = [0.2, 0.3, 0.5]
  let q : Array[Double] = [0.1, 0.4, 0.5]
  let d1 = @hyp.js_divergence(p[:], q[:], base=2.0)
  let d2 = @hyp.js_divergence(q[:], p[:], base=2.0)
  assert_true((d1 - 0.017425777279838586).abs() < 1.0e-12)
  assert_true((d1 - d2).abs() < 1.0e-14)
  assert_true(@hyp.js_divergence(p[:], p[:], base=2.0).abs() < 1.0e-14)
}

///|
test "psi detects identical vs shifted distributions" {
  let base : Array[Double] = [1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0, 10.0]
  let shifted : Array[Double] = [
    8.0, 9.0, 10.0, 11.0, 12.0, 13.0, 14.0, 15.0, 16.0, 17.0,
  ]
  assert_true(@hyp.psi(base[:], base[:], bins=5) < 1.0e-12)
  assert_true(@hyp.psi(base[:], shifted[:], bins=5) > 0.5)
}

///|
test "wasserstein_1d matches SciPy 1.17.1 and mmd_rbf detects shift" {
  let u1 : Array[Double] = [0.0, 1.0, 3.0]
  let v1 : Array[Double] = [5.0, 6.0, 8.0]
  assert_true((@hyp.wasserstein_1d(u1[:], v1[:]) - 5.0).abs() < 1.0e-12)
  let u2 : Array[Double] = [0.0, 1.0, 3.0, 4.0]
  let v2 : Array[Double] = [1.0, 2.0, 2.0, 5.0, 7.0]
  assert_true((@hyp.wasserstein_1d(u2[:], v2[:]) - 1.6).abs() < 1.0e-12)
  assert_true(@hyp.wasserstein_1d(u1[:], u1[:]).abs() < 1.0e-12)
  assert_true(@hyp.mmd_rbf(u1[:], u1[:], sigma=1.0).abs() < 1.0e-12)
  assert_true(@hyp.mmd_rbf(u1[:], v1[:], sigma=1.0) > 0.5)
}
