///|
test "StatConfig resolve, ErrorClassified, BY-FDR, ANOVA, GLM, and calibration metrics" {
  let cfg = @moonstat.StatConfig::new(level=0.99, max_iter=50)
  let resolved = @moonstat.StatConfig::resolve(config=cfg, level=0.9)
  assert_eq(resolved.level, 0.9)
  assert_eq(resolved.max_iter, 50)
  let e = @moonstat.Refused::SingularMatrix("bad")
  assert_eq(e.error_class(), @moonward.ErrorClass::Broken)

  let ps = [0.01, 0.03, 0.2]
  let bh = @moonstat.adjust_pvalues(ps[:], method_=BhFdr)
  let by = @moonstat.adjust_pvalues(ps[:], method_=ByFdr)
  for i = 0; i < 3; i = i + 1 {
    assert_true(by[i] >= bh[i] && by[i] <= 1.0)
  }
  let qv = @moonstat.q_values(ps[:])
  assert_eq(qv.length(), 3)

  let groups = [[1.0, 1.2, 0.8], [5.0, 5.1, 4.9], [9.0, 8.8, 9.2]]
  assert_eq(@moonstat.dunn_test(groups).length(), 3)
  assert_eq(@moonstat.tukey_hsd(groups).length(), 3)
  let cells = [[[1.0, 1.1], [2.0, 2.1]], [[5.0, 5.1], [6.0, 6.1]]]
  let tw = @moonstat.anova_twoway(cells)
  assert_true(tw.effect_a.p_value < 0.01)
  let rm = @moonstat.anova_rm([
    [1.0, 5.0, 9.0],
    [1.2, 5.1, 8.9],
    [0.9, 4.8, 9.2],
  ])
  assert_true(rm.p_value < 0.01)

  let nb = @moonstat.NegBinomialFamily::new(alpha=0.5)
  let cl = @moonstat.CloglogLink::new()
  let glm_fit = @moonstat.fit_glm(
    [[1.0, 0.0], [1.0, 1.0], [1.0, 2.0], [1.0, 3.0]],
    [1.0, 2.0, 4.0, 8.0],
    nb,
    @moonstat.LogLink::new(),
  )
  assert_eq(glm_fit.params.length(), 2)
  assert_true(
    (@moonstat.Link::inv_link(cl, @moonstat.Link::link(cl, 0.3)) - 0.3).abs() <
    1.0e-9,
  )
  assert_true(@moonstat.lr_test(12.0, 4.0, 2).p_value < 0.05)

  let yt = [0, 0, 1, 1]
  let yp = [0, 1, 1, 1]
  let prob = [0.1, 0.6, 0.8, 0.9]
  assert_true((@moonstat.balanced_accuracy(yt[:], yp[:]) - 0.75).abs() < 1.0e-9)
  assert_true(@moonstat.mce(yt[:], prob[:]) >= 0.0)
  assert_true(@moonstat.adaptive_ece(yt[:], prob[:]) >= 0.0)
  let (fpr, fnr, _) = @moonstat.det_curve(yt[:], prob[:])
  assert_eq(fpr.length(), fnr.length())

  let aj = @moonstat.aalen_johansen([1.0, 2.0, 2.0, 3.0], [1, 2, 0, 1])
  assert_true(aj.cif.length() > 0)
  let cox = @moonstat.fit_cox_efron(
    [[0.0], [1.0], [0.2], [1.2], [0.5], [1.5]],
    [1.0, 2.0, 2.0, 3.0, 4.0, 5.0],
    [1, 1, 1, 0, 1, 0],
  )
  assert_eq(cox.params.length(), 1)
  assert_eq(
    @moonstat.check_ph_assumption(
      cox,
      [[0.0], [1.0], [0.2], [1.2], [0.5], [1.5]],
      [1.0, 2.0, 2.0, 3.0, 4.0, 5.0],
      [1, 1, 1, 0, 1, 0],
    ).length(),
    1,
  )
}
