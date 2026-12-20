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
test "log_rank_test separates distinct survival groups" {
  let t1 : Array[Double] = [1.0, 2.0, 3.0, 4.0, 5.0, 6.0]
  let e1 : Array[Bool] = [true, true, true, true, true, true]
  let t2 : Array[Double] = [10.0, 12.0, 14.0, 16.0, 18.0, 20.0]
  let e2 : Array[Bool] = [true, true, true, true, false, false]
  let res = @hyp.log_rank_test(t1[:], e1[:], t2[:], e2[:])
  assert_eq(res.test_name, "log_rank")
  assert_true(res.stat > 8.0)
  assert_true(res.p_value < 0.005)
}
