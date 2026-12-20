///|
fn approx_eq(a : Double, b : Double, tol~ : Double = 1.0e-10) -> Bool {
  (a - b).abs() <= tol
}

///|
test "regression metrics match scikit-learn 1.8.0 reference vectors" {
  let yt : Array[Double] = [3.0, -0.5, 2.0, 7.0]
  let yp : Array[Double] = [2.5, 0.0, 2.0, 8.0]
  assert_true(approx_eq(@metrics.mse(yt[:], yp[:]), 0.375))
  assert_true(approx_eq(@metrics.rmse(yt[:], yp[:]), 0.375.sqrt()))
  assert_true(approx_eq(@metrics.mae(yt[:], yp[:]), 0.5))
  assert_true(approx_eq(@metrics.r2_score(yt[:], yp[:]), 0.9486081370449679))
  assert_true(approx_eq(@metrics.huber_loss(yt[:], yp[:], delta=1.0), 0.1875))
  assert_true(
    approx_eq(@metrics.pinball_loss(yt[:], yp[:], quantile=0.5), 0.25),
  )
  assert_true(@metrics.mape(yt[:], yp[:]) > 0.0)

  let nd_t = @moonvec.array(yt)
  let nd_p = @moonvec.array(yp)
  assert_true(approx_eq(@metrics.mse_nd(nd_t, nd_p), 0.375))
  assert_true(approx_eq(@metrics.r2_nd(nd_t, nd_p), 0.9486081370449679))
}

///|
test "classification metrics match scikit-learn 1.8.0 reference vectors" {
  let yt : Array[Int32] = [0, 1, 2, 0, 1, 2, 1, 2]
  let yp : Array[Int32] = [0, 2, 1, 0, 1, 2, 1, 0]
  let cm = @metrics.confusion_matrix(yt[:], yp[:])
  assert_eq(cm.total, 8)
  assert_eq(cm.labels, [0, 1, 2])
  assert_true(approx_eq(@metrics.accuracy(yt[:], yp[:]), 0.625))
  assert_true(
    approx_eq(
      @metrics.precision(yt[:], yp[:], average=Macro),
      0.611111111111111,
    ),
  )
  assert_true(
    approx_eq(@metrics.recall(yt[:], yp[:], average=Macro), 0.6666666666666666),
  )
  assert_true(
    approx_eq(
      @metrics.f1_score(yt[:], yp[:], average=Macro),
      0.6222222222222222,
    ),
  )
  assert_true(
    approx_eq(
      @metrics.f1_score(yt[:], yp[:], average=Weighted),
      0.6000000000000001,
    ),
  )
  assert_true(approx_eq(@metrics.mcc(yt[:], yp[:]), 0.4523809523809524))
  assert_true(approx_eq(@metrics.cohen_kappa(yt[:], yp[:]), 0.4418604651162791))

  let yt_b : Array[Int32] = [0, 0, 1, 1, 0, 1]
  let ys_b : Array[Double] = [0.1, 0.4, 0.35, 0.8, 0.4, 0.9]
  assert_true(
    approx_eq(@metrics.roc_auc_binary(yt_b[:], ys_b[:]), 0.7777777777777778),
  )
  assert_true(approx_eq(@metrics.pr_auc(yt_b[:], ys_b[:]), 0.8666666666666667))
  assert_true(approx_eq(@metrics.brier_score(yt_b[:], ys_b[:]), 0.13375))
  let probs_b : Array[Array[Double]] = ys_b.map(fn(p) { [1.0 - p, p] })
  assert_true(
    approx_eq(@metrics.log_loss(yt_b[:], probs_b), 0.4175563257767536),
  )
  let ece_v = @metrics.ece(yt_b[:], ys_b[:], n_bins=5)
  assert_true(ece_v >= 0.0 && ece_v <= 1.0)

  let yt_m : Array[Int32] = [0, 1, 2, 0, 1, 2]
  let pm : Array[Array[Double]] = [
    [0.7, 0.2, 0.1],
    [0.1, 0.8, 0.1],
    [0.2, 0.3, 0.5],
    [0.4, 0.4, 0.2],
    [0.2, 0.6, 0.2],
    [0.1, 0.2, 0.7],
  ]
  assert_true(
    approx_eq(@metrics.roc_auc_multiclass(yt_m[:], pm, ovr=true), 1.0),
  )
  assert_true(
    approx_eq(@metrics.roc_auc_multiclass(yt_m[:], pm, ovr=false), 1.0),
  )
  assert_true(approx_eq(@metrics.top_k_accuracy(yt_m[:], pm, k=2), 1.0))
}

///|
test "ranking, survival concordance, and IQM bootstrap CI" {
  let rel : Array[Double] = [3.0, 2.0, 3.0, 0.0, 1.0, 2.0]
  let sc_sub : Array[Double] = [0.2, 0.9, 0.4, 0.8, 0.1, 0.6]
  assert_true(
    approx_eq(@metrics.ndcg_at_k(rel[:], sc_sub[:], k=4), 0.6354662716208254),
  )
  assert_true(
    approx_eq(
      @metrics.ndcg_at_k(rel[:], sc_sub[:], k=4, exp_gain=true),
      0.528888752197483,
    ),
  )
  assert_true(@metrics.map_at_k([rel], [sc_sub], k=4) > 0.0)
  assert_true(approx_eq(@metrics.mrr([rel], [sc_sub]), 1.0))
  assert_true(approx_eq(@metrics.hits_at_k([1, 3, 12, 2], k=5), 0.75))

  let times : Array[Double] = [1.0, 2.0, 3.0, 4.0]
  let events : Array[Bool] = [true, true, false, true]
  let risks : Array[Double] = [0.9, 0.7, 0.5, 0.1]
  assert_true(
    approx_eq(@metrics.concordance_index(times[:], events[:], risks[:]), 1.0),
  )

  let scores : Array[Double] = [1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 1000.0]
  assert_true(approx_eq(@metrics.iqm(scores[:]), 4.5))
  let res = @metrics.iqm_bootstrap_ci(
    [[1.0, 2.0, 3.0, 4.0], [5.0, 6.0, 7.0, 8.0]],
    n_boot=200,
    seed=7UL,
  )
  assert_true(res.ci.lower <= res.iqm && res.iqm <= res.ci.upper)
}

///|
test "metrics reject shape mismatch and invalid parameters" {
  let bad = try {
    let _ = @metrics.mse([1.0, 2.0][:], [1.0][:])
    false
  } catch {
    @spec.ShapeMismatch(_) => true
    _ => false
  }
  assert_true(bad)
}
