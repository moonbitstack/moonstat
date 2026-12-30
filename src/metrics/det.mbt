
///|
/// Maximum Calibration Error (MCE) across equal-width confidence bins in `[0, 1]`.
pub fn mce(
  y_true : ArrayView[Int32],
  y_prob : ArrayView[Double],
  n_bins~ : Int32 = 10,
) -> Double raise @spec.Refused {
  let n = y_true.length()
  if n == 0 || y_prob.length() != n {
    raise @spec.ShapeMismatch(
      "y_true and y_prob must be non-empty and equal length",
    )
  }
  if n_bins < 1 {
    raise @spec.InvalidParam("n_bins must be >= 1")
  }
  let counts = Array::make(n_bins, 0)
  let conf_sum = Array::make(n_bins, 0.0)
  let acc_sum = Array::make(n_bins, 0.0)
  for i = 0; i < n; i = i + 1 {
    let p = y_prob[i].clamp(min=0.0, max=1.0)
    let mut b = (p * n_bins.to_double()).to_int()
    if b >= n_bins {
      b = n_bins - 1
    }
    counts[b] += 1
    conf_sum[b] += p
    acc_sum[b] += if y_true[i] != 0 { 1.0 } else { 0.0 }
  }
  let mut max_err = 0.0
  for b = 0; b < n_bins; b = b + 1 {
    if counts[b] > 0 {
      let c = counts[b].to_double()
      let err = (acc_sum[b] / c - conf_sum[b] / c).abs()
      if err > max_err {
        max_err = err
      }
    }
  }
  max_err
}

///|
/// Adaptive (equal-frequency quantile-binned) Expected Calibration Error.
pub fn adaptive_ece(
  y_true : ArrayView[Int32],
  y_prob : ArrayView[Double],
  n_bins~ : Int32 = 10,
) -> Double raise @spec.Refused {
  let n = y_true.length()
  if n == 0 || y_prob.length() != n {
    raise @spec.ShapeMismatch(
      "y_true and y_prob must be non-empty and equal length",
    )
  }
  if n_bins < 1 {
    raise @spec.InvalidParam("n_bins must be >= 1")
  }
  let idx = Array::makei(n, fn(i) { i })
  idx.sort_by(fn(a, b) { y_prob[a].compare(y_prob[b]) })
  let bins = @cmp.minimum(n_bins, n)
  let mut err_sum = 0.0
  for b = 0; b < bins; b = b + 1 {
    let start = b * n / bins
    let end = (b + 1) * n / bins
    let count = end - start
    if count <= 0 {
      continue
    }
    let mut conf = 0.0
    let mut acc = 0.0
    for j = start; j < end; j = j + 1 {
      let k = idx[j]
      conf += y_prob[k].clamp(min=0.0, max=1.0)
      acc += if y_true[k] != 0 { 1.0 } else { 0.0 }
    }
    let cf = count.to_double()
    err_sum += cf / n.to_double() * (acc / cf - conf / cf).abs()
  }
  err_sum
}

///|
/// Detection Error Tradeoff (DET) curve returning `(fpr, fnr, thresholds)`.
pub fn det_curve(
  y_true : ArrayView[Int32],
  y_score : ArrayView[Double],
) -> (Array[Double], Array[Double], Array[Double]) raise @spec.Refused {
  let n = y_true.length()
  if n == 0 || y_score.length() != n {
    raise @spec.ShapeMismatch(
      "y_true and y_score must be non-empty and equal length",
    )
  }
  let mut n_pos = 0.0
  let mut n_neg = 0.0
  for y in y_true {
    if y != 0 {
      n_pos += 1.0
    } else {
      n_neg += 1.0
    }
  }
  if n_pos == 0.0 || n_neg == 0.0 {
    raise @spec.InvalidParam(
      "det_curve requires both positive and negative labels",
    )
  }
  let idx = Array::makei(n, fn(i) { i })
  idx.sort_by(fn(a, b) { y_score[b].compare(y_score[a]) })
  let fpr : Array[Double] = []
  let fnr : Array[Double] = []
  let thr : Array[Double] = []
  let mut tp = 0.0
  let mut fp = 0.0
  let mut i = 0
  while i < n {
    let s = y_score[idx[i]]
    while i < n && y_score[idx[i]] == s {
      if y_true[idx[i]] != 0 {
        tp += 1.0
      } else {
        fp += 1.0
      }
      i += 1
    }
    fpr.push(fp / n_neg)
    fnr.push((n_pos - tp) / n_pos)
    thr.push(s)
  }
  (fpr, fnr, thr)
}
