///|
fn approx(a : Double, b : Double, tol~ : Double = 1.0e-8) -> Bool {
  (a - b).abs() <= tol * (1.0 + b.abs())
}

///|
test "proportion CIs match scipy vectors" {
  let w = @infer.proportion_ci(35, 50, level=0.95, method_=Wilson)
  assert_true(approx(w.lower, 0.562496495355))
  assert_true(approx(w.upper, 0.808964464991))

  let cp = @infer.proportion_ci(35, 50, level=0.95, method_=ClopperPearson)
  assert_true(approx(cp.lower, 0.553917674339))
  assert_true(approx(cp.upper, 0.821382154336))
}

///|
test "mean CI, effect sizes, and power" {
  let xs : Array[Double] = [2.3, 2.7, 3.1, 2.9, 3.4, 2.8, 3.0, 3.2]
  let ys : Array[Double] = [1.9, 2.2, 2.5, 2.1, 2.4, 2.0, 2.3]
  let ci = @infer.mean_ci(xs)
  assert_true(ci.lower < ci.estimate && ci.estimate < ci.upper)
  let d = @infer.cohens_d(xs, ys)
  let g = @infer.hedges_g(xs, ys)
  assert_true(d > 2.0 && g < d)
  let n = @infer.sample_size_z_test(0.5, power=0.8, alpha=0.05)
  assert_true(n >= 31 && n <= 33)
}
