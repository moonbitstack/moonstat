///|
test "SA17 noncentral t/F CDF match SciPy 1.17.1 and exact power monotone roundtrip" {
  let pt = @infer.noncentral_t_cdf(1.5, 10.0, 2.0)
  assert_true((pt - 0.304785447376042).abs() < 1.0e-6)
  let pf = @infer.noncentral_f_cdf(2.5, 3.0, 20.0, 4.0)
  assert_true((pf - 0.5919306492361608).abs() < 1.0e-6)

  let n_req = @infer.sample_size_t_test(effect_size=0.5, power=0.8, alpha=0.05)
  assert_true(n_req >= 60 && n_req <= 70)
  let p_at_n = @infer.power_t_test(effect_size=0.5, n=n_req, alpha=0.05)
  let p_below = @infer.power_t_test(effect_size=0.5, n=n_req - 1, alpha=0.05)
  assert_true(p_at_n >= 0.8)
  assert_true(p_below < 0.8)

  let pa = @infer.power_anova_oneway(effect_f=0.4, k_groups=3, n_per_group=20)
  assert_true(pa > 0.7 && pa < 0.99)
  let pp = @infer.power_proportion_2samp(p1=0.5, p2=0.7, n1=100)
  assert_true(pp > 0.8)
}
