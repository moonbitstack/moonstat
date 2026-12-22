///|
test "SA15 MvNormal log_pdf entropy kl_div and diagonal equivalence" {
  let mvn = @dist.MvNormal::new([0.0, 0.0], [[2.0, 0.5], [0.5, 1.5]])
  let lp = mvn.log_pdf([0.5, -1.0])
  assert_true((lp - -2.866404794975858).abs() < 1.0e-12)
  assert_true(mvn.kl_div(mvn).abs() < 1.0e-12)

  // Diagonal MvNormal log_pdf equals sum of independent 1D Normal log_pdfs.
  let diag = @dist.MvNormal::new([1.0, -2.0], [[4.0, 0.0], [0.0, 9.0]])
  let n1 = @dist.Normal::new(mu=1.0, sigma=2.0)
  let n2 = @dist.Normal::new(mu=-2.0, sigma=3.0)
  assert_true(
    (diag.log_pdf([0.5, 1.0]) - (n1.log_pdf(0.5) + n2.log_pdf(1.0))).abs() <
    1.0e-12,
  )
  let rng = @moonrand.seeded(b"moonstat-multi-0001")
  let samples = mvn.sample_n(rng, 20)
  assert_eq(samples.length(), 20)
  assert_eq(samples[0].length(), 2)
}

///|
test "SA15 Dirichlet Multinomial Wishart match SciPy 1.17.1" {
  let dir = @dist.Dirichlet::new([2.0, 3.0, 4.0])
  assert_true(
    (dir.log_pdf([0.2, 0.3, 0.5]) - 2.0228711901914433).abs() < 1.0e-12,
  )
  let dm = dir.mean()
  assert_true((dm[0] + dm[1] + dm[2] - 1.0).abs() < 1.0e-12)

  let mul = @dist.Multinomial::new(10, [0.2, 0.3, 0.5])
  assert_true((mul.log_pmf([2, 3, 5]) - -2.4645159601402664).abs() < 1.0e-12)
  assert_eq(mul.pmf([2, 3, 4]), 0.0)

  let w = @dist.Wishart::new(5.0, [[1.0, 0.2], [0.2, 2.0]])
  assert_eq(w.dim(), 2)
  let wm = w.mean()
  assert_true((wm[0][0] - 5.0).abs() < 1.0e-12)
  assert_true((wm[1][1] - 10.0).abs() < 1.0e-12)
  assert_true(w.log_pdf([[2.0, 0.3], [0.3, 3.0]]).is_finite())
  let rng = @moonrand.seeded(b"moonstat-wishart-01")
  let draw = w.sample(rng)
  assert_eq(draw.length(), 2)
  assert_true((draw[0][1] - draw[1][0]).abs() < 1.0e-12)
}
