///|
fn check_pair(
  y_true : ArrayView[Double],
  y_pred : ArrayView[Double],
  min_len~ : Int32 = 1,
) -> Int32 raise @spec.Refused {
  @spec.check_finite_array(y_true, min_len)
  @spec.check_finite_array(y_pred, min_len)
  if y_true.length() != y_pred.length() {
    raise @spec.ShapeMismatch(
      "y_true and y_pred lengths must match (got \{y_true.length()} vs \{y_pred.length()})",
    )
  }
  y_true.length()
}

///|
/// Mean squared error between `y_true` and `y_pred`.
pub fn mse(
  y_true : ArrayView[Double],
  y_pred : ArrayView[Double],
) -> Double raise @spec.Refused {
  let n = check_pair(y_true, y_pred)
  let mut acc = 0.0
  for i = 0; i < n; i = i + 1 {
    let d = y_true[i] - y_pred[i]
    acc += d * d
  }
  acc / n.to_double()
}

///|
/// Root mean squared error between `y_true` and `y_pred`.
pub fn rmse(
  y_true : ArrayView[Double],
  y_pred : ArrayView[Double],
) -> Double raise @spec.Refused {
  mse(y_true, y_pred).sqrt()
}

///|
/// Mean absolute error between `y_true` and `y_pred`.
pub fn mae(
  y_true : ArrayView[Double],
  y_pred : ArrayView[Double],
) -> Double raise @spec.Refused {
  let n = check_pair(y_true, y_pred)
  let mut acc = 0.0
  for i = 0; i < n; i = i + 1 {
    acc += (y_true[i] - y_pred[i]).abs()
  }
  acc / n.to_double()
}

///|
/// Mean absolute percentage error guarding zero denominators with `eps`.
pub fn mape(
  y_true : ArrayView[Double],
  y_pred : ArrayView[Double],
  eps~ : Double = 1.0e-12,
) -> Double raise @spec.Refused {
  if eps <= 0.0 || eps.is_nan() || eps.is_inf() {
    raise @spec.InvalidParam("mape eps must be finite and > 0")
  }
  let n = check_pair(y_true, y_pred)
  let mut acc = 0.0
  for i = 0; i < n; i = i + 1 {
    let denom = @cmp.maximum(y_true[i].abs(), eps)
    acc += (y_true[i] - y_pred[i]).abs() / denom
  }
  acc / n.to_double()
}

///|
/// Mean Huber loss transitioning from quadratic to linear at threshold `delta`.
pub fn huber_loss(
  y_true : ArrayView[Double],
  y_pred : ArrayView[Double],
  delta~ : Double = 1.0,
) -> Double raise @spec.Refused {
  if delta <= 0.0 || delta.is_nan() || delta.is_inf() {
    raise @spec.InvalidParam("huber_loss delta must be finite and > 0")
  }
  let n = check_pair(y_true, y_pred)
  let mut acc = 0.0
  for i = 0; i < n; i = i + 1 {
    let a = (y_true[i] - y_pred[i]).abs()
    if a <= delta {
      acc += 0.5 * a * a
    } else {
      acc += delta * (a - 0.5 * delta)
    }
  }
  acc / n.to_double()
}

///|
/// Mean quantile (pinball) loss for target `quantile` in `(0, 1)`.
pub fn pinball_loss(
  y_true : ArrayView[Double],
  y_pred : ArrayView[Double],
  quantile~ : Double = 0.5,
) -> Double raise @spec.Refused {
  if quantile <= 0.0 || quantile >= 1.0 || quantile.is_nan() {
    raise @spec.InvalidParam("pinball_loss quantile must be in (0, 1)")
  }
  let n = check_pair(y_true, y_pred)
  let mut acc = 0.0
  for i = 0; i < n; i = i + 1 {
    let diff = y_true[i] - y_pred[i]
    acc += if diff >= 0.0 { quantile * diff } else { (quantile - 1.0) * diff }
  }
  acc / n.to_double()
}

///|
/// Coefficient of determination (R^2); returns `1.0` when both arrays are identical and constant.
pub fn r2_score(
  y_true : ArrayView[Double],
  y_pred : ArrayView[Double],
) -> Double raise @spec.Refused {
  let n = check_pair(y_true, y_pred, min_len=2)
  let m = @spec.mean(y_true)
  let mut sse = 0.0
  let mut sst = 0.0
  for i = 0; i < n; i = i + 1 {
    let e = y_true[i] - y_pred[i]
    let d = y_true[i] - m
    sse += e * e
    sst += d * d
  }
  if sst == 0.0 {
    if sse == 0.0 {
      1.0
    } else {
      0.0
    }
  } else {
    1.0 - sse / sst
  }
}

///|
/// Mean squared error over two matching `@moonvec.NDArray` tensors.
pub fn mse_nd(
  y_true : @moonvec.NDArray,
  y_pred : @moonvec.NDArray,
) -> Double raise @spec.Refused {
  let yt = y_true.to_doubles() catch {
    _ => raise @spec.InvalidParam("cannot read y_true NDArray as doubles")
  }
  let yp = y_pred.to_doubles() catch {
    _ => raise @spec.InvalidParam("cannot read y_pred NDArray as doubles")
  }
  mse(yt[:], yp[:])
}

///|
/// Coefficient of determination over two matching `@moonvec.NDArray` tensors.
pub fn r2_nd(
  y_true : @moonvec.NDArray,
  y_pred : @moonvec.NDArray,
) -> Double raise @spec.Refused {
  let yt = y_true.to_doubles() catch {
    _ => raise @spec.InvalidParam("cannot read y_true NDArray as doubles")
  }
  let yp = y_pred.to_doubles() catch {
    _ => raise @spec.InvalidParam("cannot read y_pred NDArray as doubles")
  }
  r2_score(yt[:], yp[:])
}
