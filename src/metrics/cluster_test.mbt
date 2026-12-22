///|
test "SA20 clustering metrics match scikit-learn 1.8.0" {
  let yt : Array[Int32] = [0, 0, 1, 1, 2, 2, 2, 1]
  let yp : Array[Int32] = [1, 1, 0, 0, 2, 2, 0, 0]
  assert_true(
    (@metrics.adjusted_rand_index(yt[:], yp[:]) - 0.5454545454545454).abs() <
    1.0e-12,
  )
  assert_true(
    (@metrics.normalized_mutual_info(yt[:], yp[:]) - 0.7550042924856722).abs() <
    1.0e-12,
  )
  assert_true(
    (@metrics.adjusted_mutual_info(yt[:], yp[:]) - 0.621821443082715).abs() <
    1.0e-12,
  )
  let hcv = @metrics.v_measure_score(yt[:], yp[:])
  assert_true((hcv.homogeneity - 0.740187826963828).abs() < 1.0e-12)
  assert_true((hcv.completeness - 0.7704260414863778).abs() < 1.0e-12)
  assert_true((hcv.v_measure - 0.7550042924856724).abs() < 1.0e-12)
  assert_true(
    (@metrics.fowlkes_mallows(yt[:], yp[:]) - 0.668153104781061).abs() < 1.0e-12,
  )
  // Perfect permuted labeling == 1.0
  assert_true(
    (@metrics.adjusted_rand_index([0, 0, 1, 1], [2, 2, 5, 5]) - 1.0).abs() <
    1.0e-12,
  )

  let ratings : Array[Array[Int32]] = [[3, 0], [0, 3], [3, 0], [0, 3]]
  assert_true((@metrics.fleiss_kappa(ratings) - 1.0).abs() < 1.0e-12)

  let dm = @metrics.diebold_mariano([0.1, -0.1, 0.2, -0.15, 0.1, 0.05], [
    1.0, -1.2, 0.9, -1.1, 1.3, 0.8,
  ])
  assert_true(dm.stat < -3.0 && dm.p_value < 0.01)
}

///|
test "SA13 IPCW integrated_brier_score and rliable probability_of_improvement optimality_gap" {
  let times : Array[Double] = [2.0, 5.0, 8.0, 10.0]
  let events : Array[Bool] = [true, true, false, true]
  let good : Array[Array[Double]] = [
    [0.1, 0.05, 0.01],
    [0.9, 0.2, 0.05],
    [0.95, 0.85, 0.7],
    [0.99, 0.95, 0.85],
  ]
  let bad : Array[Array[Double]] = [
    [0.9, 0.9, 0.9],
    [0.9, 0.9, 0.9],
    [0.1, 0.1, 0.1],
    [0.1, 0.1, 0.1],
  ]
  let eval_t : Array[Double] = [3.0, 6.0, 9.0]
  let ibs_g = @metrics.integrated_brier_score(
    times[:],
    events[:],
    good,
    eval_t[:],
  )
  let ibs_b = @metrics.integrated_brier_score(
    times[:],
    events[:],
    bad,
    eval_t[:],
  )
  assert_true(ibs_g < ibs_b)

  let poi = @metrics.probability_of_improvement([2.0, 3.0, 4.0], [1.0, 2.5, 3.5])
  assert_true((poi - 6.0 / 9.0).abs() < 1.0e-12)
  let gap = @metrics.optimality_gap([0.5, 0.8, 1.2], gamma=1.0)
  assert_true((gap - (0.5 + 0.2) / 3.0).abs() < 1.0e-12)
}
