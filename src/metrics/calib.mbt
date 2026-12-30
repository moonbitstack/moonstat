///|
/// Exact binary ROC-AUC using average-rank Mann-Whitney U equivalence with tie handling.
pub fn roc_auc_binary(
  y_true : ArrayView[Int32],
  y_score : ArrayView[Double],
) -> Double raise @spec.Refused {
  let n = y_true.length()
  @spec.check_finite_array(y_score, 2)
  if y_score.length() != n {
    raise @spec.ShapeMismatch("y_true and y_score lengths must match")
  }
  let mut pos_count = 0.0
  let mut neg_count = 0.0
  for i = 0; i < n; i = i + 1 {
    if y_true[i] == 1 {
      pos_count += 1.0
    } else if y_true[i] == 0 {
      neg_count += 1.0
    } else {
      raise @spec.InvalidParam("roc_auc_binary expects labels in {0, 1}")
    }
  }
  if pos_count == 0.0 || neg_count == 0.0 {
    raise @spec.InvalidParam(
      "roc_auc_binary requires both positive and negative classes",
    )
  }
  let rks = @spec.ranks(y_score)
  let mut rank_sum_pos = 0.0
  for i = 0; i < n; i = i + 1 {
    if y_true[i] == 1 {
      rank_sum_pos += rks[i]
    }
  }
  let u = rank_sum_pos - pos_count * (pos_count + 1.0) / 2.0
  u / (pos_count * neg_count)
}

///|
/// Macro-averaged multi-class ROC-AUC using One-vs-Rest (`ovr=true`) or One-vs-One (`ovr=false`).
pub fn roc_auc_multiclass(
  y_true : ArrayView[Int32],
  probs : Array[Array[Double]],
  ovr~ : Bool = true,
) -> Double raise @spec.Refused {
  let n = y_true.length()
  if n < 2 || probs.length() != n {
    raise @spec.ShapeMismatch(
      "y_true and probs row counts must match and be >= 2",
    )
  }
  let c = probs[0].length()
  if c < 2 {
    raise @spec.InvalidParam("roc_auc_multiclass requires at least 2 classes")
  }
  for row in probs {
    if row.length() != c {
      raise @spec.ShapeMismatch("all probability rows must have equal width")
    }
    @spec.check_finite_array(row[:], 2)
  }
  if ovr {
    let mut sum = 0.0
    let mut used = 0.0
    for cls = 0; cls < c; cls = cls + 1 {
      let bin_y : Array[Int32] = Array(capacity=n)
      let bin_s : Array[Double] = Array(capacity=n)
      let mut has_pos = false
      let mut has_neg = false
      for i = 0; i < n; i = i + 1 {
        if y_true[i] == cls {
          bin_y.push(1)
          has_pos = true
        } else {
          bin_y.push(0)
          has_neg = true
        }
        bin_s.push(probs[i][cls])
      }
      if has_pos && has_neg {
        sum += roc_auc_binary(bin_y[:], bin_s[:])
        used += 1.0
      }
    }
    if used == 0.0 {
      raise @spec.InvalidParam(
        "no class has both positive and negative examples",
      )
    }
    sum / used
  } else {
    let mut sum = 0.0
    let mut pairs = 0.0
    for a = 0; a < c; a = a + 1 {
      for b = a + 1; b < c; b = b + 1 {
        let bin_y : Array[Int32] = []
        let bin_sa : Array[Double] = []
        let bin_yb : Array[Int32] = []
        let bin_sb : Array[Double] = []
        let mut na = 0
        let mut nb = 0
        for i = 0; i < n; i = i + 1 {
          if y_true[i] == a {
            bin_y.push(1)
            bin_sa.push(probs[i][a])
            bin_yb.push(0)
            bin_sb.push(probs[i][b])
            na = na + 1
          } else if y_true[i] == b {
            bin_y.push(0)
            bin_sa.push(probs[i][a])
            bin_yb.push(1)
            bin_sb.push(probs[i][b])
            nb = nb + 1
          }
        }
        if na > 0 && nb > 0 {
          let auc_ab = roc_auc_binary(bin_y[:], bin_sa[:])
          let auc_ba = roc_auc_binary(bin_yb[:], bin_sb[:])
          sum += 0.5 * (auc_ab + auc_ba)
          pairs += 1.0
        }
      }
    }
    if pairs == 0.0 {
      raise @spec.InvalidParam("no valid class pairs found for OvO ROC-AUC")
    }
    sum / pairs
  }
}

///|
/// Average precision (step-integrated precision-recall AUC) for binary labels `{0, 1}`.
pub fn pr_auc(
  y_true : ArrayView[Int32],
  y_score : ArrayView[Double],
) -> Double raise @spec.Refused {
  let n = y_true.length()
  @spec.check_finite_array(y_score, 1)
  if y_score.length() != n {
    raise @spec.ShapeMismatch("y_true and y_score lengths must match")
  }
  let mut total_pos = 0.0
  let order : Array[Int32] = Array::makei(n, fn(i) { i })
  for i = 0; i < n; i = i + 1 {
    if y_true[i] == 1 {
      total_pos += 1.0
    } else if y_true[i] != 0 {
      raise @spec.InvalidParam("pr_auc expects labels in {0, 1}")
    }
  }
  if total_pos == 0.0 {
    return 0.0
  }
  order.sort_by(fn(a, b) {
    if y_score[b] < y_score[a] {
      -1
    } else if y_score[b] > y_score[a] {
      1
    } else {
      a.compare(b)
    }
  })
  let mut tp = 0.0
  let mut fp = 0.0
  let mut prev_recall = 0.0
  let mut ap = 0.0
  let mut i = 0
  while i < n {
    let cur_score = y_score[order[i]]
    while i < n && y_score[order[i]] == cur_score {
      if y_true[order[i]] == 1 {
        tp += 1.0
      } else {
        fp += 1.0
      }
      i = i + 1
    }
    let rec = tp / total_pos
    let prec = tp / (tp + fp)
    ap += (rec - prev_recall) * prec
    prev_recall = rec
  }
  ap
}

///|
/// Multi-class or binary cross-entropy log loss clipping probabilities to `[eps, 1 - eps]`.
pub fn log_loss(
  y_true : ArrayView[Int32],
  probs : Array[Array[Double]],
  eps~ : Double = 1.0e-15,
) -> Double raise @spec.Refused {
  if eps <= 0.0 || eps >= 0.5 || eps.is_nan() {
    raise @spec.InvalidParam("log_loss eps must be in (0, 0.5)")
  }
  let n = y_true.length()
  if n == 0 || probs.length() != n {
    raise @spec.ShapeMismatch(
      "y_true and probs row counts must match and be >= 1",
    )
  }
  let c = probs[0].length()
  if c < 2 {
    raise @spec.InvalidParam("log_loss requires at least 2 probability columns")
  }
  let mut acc = 0.0
  for i = 0; i < n; i = i + 1 {
    let row = probs[i]
    if row.length() != c {
      raise @spec.ShapeMismatch("all probability rows must have equal width")
    }
    @spec.check_finite_array(row[:], 2)
    let cls = y_true[i]
    if cls < 0 || cls >= c {
      raise @spec.InvalidParam("class label \{cls} out of bounds [0, \{c})")
    }
    let mut row_sum = 0.0
    for j = 0; j < c; j = j + 1 {
      row_sum += @cmp.minimum(1.0 - eps, @cmp.maximum(eps, row[j]))
    }
    let p_raw = @cmp.minimum(1.0 - eps, @cmp.maximum(eps, row[cls]))
    let p = p_raw / row_sum
    acc -= @math.ln(p)
  }
  acc / n.to_double()
}

///|
/// Binary Brier score (mean squared error of predicted probabilities against `{0, 1}` targets).
pub fn brier_score(
  y_true : ArrayView[Int32],
  y_prob : ArrayView[Double],
) -> Double raise @spec.Refused {
  let n = y_true.length()
  @spec.check_finite_array(y_prob, 1)
  if y_prob.length() != n {
    raise @spec.ShapeMismatch("y_true and y_prob lengths must match")
  }
  let mut acc = 0.0
  for i = 0; i < n; i = i + 1 {
    if y_true[i] != 0 && y_true[i] != 1 {
      raise @spec.InvalidParam("brier_score expects binary labels in {0, 1}")
    }
    let d = y_prob[i] - y_true[i].to_double()
    acc += d * d
  }
  acc / n.to_double()
}

///|
/// Expected Calibration Error across `n_bins` equal-width confidence bins in `[0, 1]`.
pub fn ece(
  y_true : ArrayView[Int32],
  y_prob : ArrayView[Double],
  n_bins~ : Int32 = 10,
) -> Double raise @spec.Refused {
  if n_bins < 1 {
    raise @spec.InvalidParam("ece n_bins must be >= 1")
  }
  let n = y_true.length()
  @spec.check_finite_array(y_prob, 1)
  if y_prob.length() != n {
    raise @spec.ShapeMismatch("y_true and y_prob lengths must match")
  }
  let counts = Array::make(n_bins, 0)
  let sum_p = Array::make(n_bins, 0.0)
  let sum_y = Array::make(n_bins, 0.0)
  for i = 0; i < n; i = i + 1 {
    let p = @cmp.minimum(1.0, @cmp.maximum(0.0, y_prob[i]))
    let mut b = (p * n_bins.to_double()).to_int()
    if b >= n_bins {
      b = n_bins - 1
    }
    counts[b] = counts[b] + 1
    sum_p[b] += p
    sum_y[b] += y_true[i].to_double()
  }
  let mut err = 0.0
  for b = 0; b < n_bins; b = b + 1 {
    if counts[b] > 0 {
      let c = counts[b].to_double()
      err += c / n.to_double() * (sum_y[b] / c - sum_p[b] / c).abs()
    }
  }
  err
}
