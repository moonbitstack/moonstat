///|
test "descriptive stats and ranks" {
  let xs : Array[Double] = [10.0, 20.0, 20.0, 30.0, 40.0]
  assert_true((@spec.mean(xs) - 24.0).abs() < 1.0e-12)
  assert_true((@spec.variance(xs) - 130.0).abs() < 1.0e-12)
  assert_true((@spec.median(xs) - 20.0).abs() < 1.0e-12)
  assert_true((@spec.quantile(xs, 0.25) - 20.0).abs() < 1.0e-12)
  let rk = @spec.ranks(xs)
  assert_true((rk[0] - 1.0).abs() < 1.0e-12)
  assert_true((rk[1] - 2.5).abs() < 1.0e-12)
  assert_true((rk[2] - 2.5).abs() < 1.0e-12)
  assert_true((rk[3] - 4.0).abs() < 1.0e-12)
}

///|
test "descriptive validation refuses invalid domains" {
  let empty : Array[Double] = []
  let r1 : Result[Double, @spec.Refused] = Ok(@spec.mean(empty)) catch {
    e => Err(e)
  }
  assert_true(r1 is Err(InsufficientData(_)))
  let bad : Array[Double] = [1.0, @double.not_a_number]
  let r2 : Result[Double, @spec.Refused] = Ok(@spec.mean(bad)) catch {
    e => Err(e)
  }
  assert_true(r2 is Err(InvalidParam(_)))
  let r3 : Result[Double, @spec.Refused] = Ok(@spec.quantile([1.0, 2.0], 1.5)) catch {
    e => Err(e)
  }
  assert_true(r3 is Err(InvalidParam(_)))
}
