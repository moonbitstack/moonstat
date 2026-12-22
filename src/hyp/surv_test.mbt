///|
test "log_rank_test and weighted Fleming-Harrington" {
  let t1 : Array[Double] = [1.0, 2.0, 3.0, 4.0, 5.0, 6.0]
  let e1 : Array[Bool] = [true, true, true, true, true, true]
  let t2 : Array[Double] = [10.0, 12.0, 14.0, 16.0, 18.0, 20.0]
  let e2 : Array[Bool] = [true, true, true, true, false, false]
  let res = @hyp.log_rank_test(t1[:], e1[:], t2[:], e2[:])
  assert_eq(res.test_name, "log_rank")
  assert_true(res.stat > 8.0)
  assert_true(res.p_value < 0.005)
  let fh00 = @hyp.log_rank_weighted(
    t1[:],
    e1[:],
    t2[:],
    e2[:],
    rho=0.0,
    gamma=0.0,
  )
  assert_true((fh00.stat - res.stat).abs() < 1.0e-12)
  let fh10 = @hyp.log_rank_weighted(
    t1[:],
    e1[:],
    t2[:],
    e2[:],
    rho=1.0,
    gamma=0.0,
  )
  assert_eq(fh10.test_name, "log_rank_weighted")
  assert_true(fh10.stat > 0.0 && fh10.p_value < 0.05)
}
