///|
test "bootstrap, jackknife, and permutation_test" {
  let xs : Array[Double] = [2.1, 2.5, 2.9, 3.0, 3.3, 2.8, 2.7, 3.1]
  let ys : Array[Double] = [1.2, 1.4, 1.5, 1.1, 1.6, 1.3]
  let rng = @moonrand.seeded(b"moonstat-boot-01")
  let mean_fn = fn(a : ArrayView[Double]) -> Double raise @spec.Refused {
    @spec.mean(a)
  }
  let ci_p = @resample.bootstrap_ci(
    xs,
    mean_fn,
    rng,
    n_resamples=300,
    method_=Percentile,
  )
  let ci_b = @resample.bootstrap_ci(
    xs,
    mean_fn,
    rng,
    n_resamples=300,
    method_=Bca,
  )
  assert_true(ci_p.lower < ci_p.estimate && ci_p.estimate < ci_p.upper)
  assert_true(ci_b.lower < ci_b.estimate && ci_b.estimate < ci_b.upper)
  let jk = @resample.jackknife(xs, mean_fn)
  assert_true(jk.bias.abs() < 1.0e-12)
  let diff_fn = fn(
    a : ArrayView[Double],
    b : ArrayView[Double],
  ) -> Double raise @spec.Refused {
    @spec.mean(a) - @spec.mean(b)
  }
  let pt = @resample.permutation_test(xs, ys, diff_fn, rng, n_resamples=300)
  assert_true(pt.p_value < 0.05)
}
