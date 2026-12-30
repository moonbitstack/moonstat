///|
test "ipw_ate and aipw_ate recover constant treatment effect" {
  let n = 40
  let y : Array[Double] = []
  let t : Array[Int32] = []
  let e : Array[Double] = []
  let m1 : Array[Double] = []
  let m0 : Array[Double] = []
  for i = 0; i < n; i = i + 1 {
    let x = i.to_double() / 10.0
    let tr = if i % 2 == 0 { 1 } else { 0 }
    t.push(tr)
    e.push(0.5)
    m0.push(1.0 + 0.5 * x)
    m1.push(3.5 + 0.5 * x)
    y.push(if tr == 1 { 3.5 + 0.5 * x } else { 1.0 + 0.5 * x })
  }
  let r_ipw = @causal.ipw_ate(y[:], t[:], e[:])
  let r_aipw = @causal.aipw_ate(y[:], t[:], e[:], m1[:], m0[:])
  assert_true((r_ipw.estimate - 2.5).abs() < 0.25)
  assert_true((r_aipw.estimate - 2.5).abs() < 1.0e-9)
  assert_true(
    r_aipw.ci.lower <= r_aipw.estimate && r_aipw.estimate <= r_aipw.ci.upper,
  )
}

///|
test "double_ml_plr, diff_in_diff, iv_2sls, and rdd_local_poly recover effects" {
  let n = 60
  let xs : Array[Array[Double]] = []
  let ds : Array[Double] = []
  let ys : Array[Double] = []
  for i = 0; i < n; i = i + 1 {
    let x = (i - 30).to_double() / 10.0
    let d = 0.5 * x +
      (if i % 3 == 0 { 1.0 } else if i % 3 == 1 { -1.0 } else { 0.0 })
    xs.push([x])
    ds.push(d)
    ys.push(3.0 * d + 2.0 * x + 0.01 * (i % 5).to_double())
  }
  let plr = @causal.double_ml_plr(xs, ds[:], ys[:], folds=4)
  assert_true((plr.estimate - 3.0).abs() < 0.1)

  let dy : Array[Double] = []
  let dt : Array[Int32] = []
  let dp : Array[Int32] = []
  for g = 0; g < 2; g = g + 1 {
    for p = 0; p < 2; p = p + 1 {
      for r = 0; r < 5; r = r + 1 {
        dt.push(g)
        dp.push(p)
        dy.push(
          1.0 +
          2.0 * g.to_double() +
          3.0 * p.to_double() +
          4.0 * (g * p).to_double() +
          0.05 * r.to_double(),
        )
      }
    }
  }
  let did = @causal.diff_in_diff(dy[:], dt[:], dp[:])
  assert_true((did.effect.estimate - 4.0).abs() < 0.2)

  let iy : Array[Double] = []
  let id : Array[Double] = []
  let iz : Array[Array[Double]] = []
  let ix : Array[Array[Double]] = []
  for i = 0; i < 40; i = i + 1 {
    let z = (i % 7).to_double() - 3.0
    let x = (i * 3 % 5).to_double() - 2.0
    let u = 0.1 * ((i % 4).to_double() - 1.5)
    let d = 0.5 + 3.0 * z + 0.2 * x + 0.3 * u
    iy.push(1.0 + 2.0 * d + x + u)
    id.push(d)
    iz.push([z])
    ix.push([x])
  }
  let iv = @causal.iv_2sls(iy[:], id[:], iz, ix)
  assert_true(!iv.weak_instrument)
  assert_true((iv.params[2] - 2.0).abs() < 0.2)

  let ry : Array[Double] = []
  let rx : Array[Double] = []
  for i = 0; i < 30; i = i + 1 {
    let r = (i - 15).to_double() / 10.0
    rx.push(r)
    ry.push(
      2.0 + r + (if r >= 0.0 { 5.0 } else { 0.0 }) + 0.01 * (i % 3).to_double(),
    )
  }
  let rdd = @causal.rdd_local_poly(ry[:], rx[:], 0.0, 1.0)
  assert_true((rdd.estimate - 5.0).abs() < 0.2)

  let wh = @causal.wu_hausman_test(iy[:], id[:], iz, ix)
  assert_eq(wh.test_name, "wu_hausman")
  assert_true(wh.stat >= 0.0 && wh.p_value >= 0.0 && wh.p_value <= 1.0)

  let es_y : Array[Double] = []
  let es_t : Array[Int32] = []
  let es_rel : Array[Int32] = []
  for g = 0; g < 2; g = g + 1 {
    for rel = -3; rel <= 1; rel = rel + 1 {
      for r = 0; r < 4; r = r + 1 {
        es_t.push(g)
        es_rel.push(rel)
        let eff = if g == 1 && rel >= 0 { 3.0 } else { 0.0 }
        es_y.push(
          1.0 +
          g.to_double() +
          0.2 * rel.to_double() +
          eff +
          0.01 * r.to_double(),
        )
      }
    }
  }
  let es = @causal.event_study_did(es_y[:], es_t[:], es_rel[:], ref_period=-1)
  let pt = @causal.pre_trend_test(es, ref_period=-1)
  assert_eq(pt.test_name, "did_pre_trend")
  assert_true(pt.p_value > 0.5)
}
