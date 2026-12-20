///|
/// Averaging strategy for multi-class classification metrics.
#derive(Eq, @debug.Debug)
pub(all) enum AverageKind {
  Binary
  Macro
  Micro
  Weighted
}

///|
/// Confusion matrix over sorted distinct class labels (`rows = true`, `cols = pred`).
#derive(Eq, @debug.Debug)
pub(all) struct ConfusionMatrix {
  labels : Array[Int32]
  counts : Array[Array[Int32]]
  total : Int32
}

///|
fn check_label_pair(
  y_true : ArrayView[Int32],
  y_pred : ArrayView[Int32],
) -> Int32 raise @spec.Refused {
  let n = y_true.length()
  if n == 0 {
    raise @spec.InsufficientData(need=1, got=0)
  }
  if y_pred.length() != n {
    raise @spec.ShapeMismatch(
      "y_true and y_pred lengths must match (got \{n} vs \{y_pred.length()})",
    )
  }
  n
}

///|
/// Build a confusion matrix with rows indexing true labels and columns indexing predictions.
pub fn confusion_matrix(
  y_true : ArrayView[Int32],
  y_pred : ArrayView[Int32],
) -> ConfusionMatrix raise @spec.Refused {
  let n = check_label_pair(y_true, y_pred)
  let seen : Map[Int32, Bool] = Map([])
  let labels : Array[Int32] = []
  for i = 0; i < n; i = i + 1 {
    if !seen.contains(y_true[i]) {
      seen[y_true[i]] = true
      labels.push(y_true[i])
    }
    if !seen.contains(y_pred[i]) {
      seen[y_pred[i]] = true
      labels.push(y_pred[i])
    }
  }
  labels.sort()
  let k = labels.length()
  let index_of : Map[Int32, Int32] = Map([])
  for i = 0; i < k; i = i + 1 {
    index_of[labels[i]] = i
  }
  let counts : Array[Array[Int32]] = Array::makei(k, fn(_r) {
    Array::make(k, 0)
  })
  for i = 0; i < n; i = i + 1 {
    let r = index_of[y_true[i]]
    let c = index_of[y_pred[i]]
    counts[r][c] = counts[r][c] + 1
  }
  { labels, counts, total: n, }
}

///|
/// Fraction of exact label matches between `y_true` and `y_pred`.
pub fn accuracy(
  y_true : ArrayView[Int32],
  y_pred : ArrayView[Int32],
) -> Double raise @spec.Refused {
  let n = check_label_pair(y_true, y_pred)
  let mut correct = 0
  for i = 0; i < n; i = i + 1 {
    if y_true[i] == y_pred[i] {
      correct = correct + 1
    }
  }
  correct.to_double() / n.to_double()
}

///|
fn class_prf(
  cm : ConfusionMatrix,
  idx : Int32,
) -> (Double, Double, Double, Int32) {
  let k = cm.labels.length()
  let tp = cm.counts[idx][idx].to_double()
  let mut fp = 0.0
  let mut fn_ = 0.0
  let mut support = 0
  for i = 0; i < k; i = i + 1 {
    support = support + cm.counts[idx][i]
    if i != idx {
      fp += cm.counts[i][idx].to_double()
      fn_ += cm.counts[idx][i].to_double()
    }
  }
  let p = if tp + fp > 0.0 { tp / (tp + fp) } else { 0.0 }
  let r = if tp + fn_ > 0.0 { tp / (tp + fn_) } else { 0.0 }
  let f = if p + r > 0.0 { 2.0 * p * r / (p + r) } else { 0.0 }
  (p, r, f, support)
}

///|
fn aggregate_prf(
  y_true : ArrayView[Int32],
  y_pred : ArrayView[Int32],
  kind : Int32, // 0=precision, 1=recall, 2=f1
  average : AverageKind,
  pos_label : Int32,
) -> Double raise @spec.Refused {
  let cm = confusion_matrix(y_true, y_pred)
  let k = cm.labels.length()
  match average {
    Binary => {
      let mut found = -1
      for i = 0; i < k; i = i + 1 {
        if cm.labels[i] == pos_label {
          found = i
          break
        }
      }
      if found < 0 {
        return 0.0
      }
      let (p, r, f, _) = class_prf(cm, found)
      if kind == 0 {
        p
      } else if kind == 1 {
        r
      } else {
        f
      }
    }
    Micro => accuracy(y_true, y_pred)
    Macro => {
      let mut acc = 0.0
      for i = 0; i < k; i = i + 1 {
        let (p, r, f, _) = class_prf(cm, i)
        acc += if kind == 0 { p } else if kind == 1 { r } else { f }
      }
      acc / k.to_double()
    }
    Weighted => {
      let mut acc = 0.0
      let mut tot = 0.0
      for i = 0; i < k; i = i + 1 {
        let (p, r, f, sup) = class_prf(cm, i)
        let w = sup.to_double()
        let v = if kind == 0 { p } else if kind == 1 { r } else { f }
        acc += w * v
        tot += w
      }
      if tot > 0.0 {
        acc / tot
      } else {
        0.0
      }
    }
  }
}

///|
/// Classification precision with `Binary`, `Macro`, `Micro`, or `Weighted` averaging.
pub fn precision(
  y_true : ArrayView[Int32],
  y_pred : ArrayView[Int32],
  average~ : AverageKind = Binary,
  pos_label~ : Int32 = 1,
) -> Double raise @spec.Refused {
  aggregate_prf(y_true, y_pred, 0, average, pos_label)
}

///|
/// Classification recall with `Binary`, `Macro`, `Micro`, or `Weighted` averaging.
pub fn recall(
  y_true : ArrayView[Int32],
  y_pred : ArrayView[Int32],
  average~ : AverageKind = Binary,
  pos_label~ : Int32 = 1,
) -> Double raise @spec.Refused {
  aggregate_prf(y_true, y_pred, 1, average, pos_label)
}

///|
/// Classification F1 score with `Binary`, `Macro`, `Micro`, or `Weighted` averaging.
pub fn f1_score(
  y_true : ArrayView[Int32],
  y_pred : ArrayView[Int32],
  average~ : AverageKind = Binary,
  pos_label~ : Int32 = 1,
) -> Double raise @spec.Refused {
  aggregate_prf(y_true, y_pred, 2, average, pos_label)
}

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

///|
/// Matthews correlation coefficient generalizing to binary and multi-class confusion matrices.
pub fn mcc(
  y_true : ArrayView[Int32],
  y_pred : ArrayView[Int32],
) -> Double raise @spec.Refused {
  let cm = confusion_matrix(y_true, y_pred)
  let k = cm.labels.length()
  let s = cm.total.to_double()
  let mut c = 0.0
  let t = Array::make(k, 0.0)
  let p = Array::make(k, 0.0)
  for i = 0; i < k; i = i + 1 {
    c += cm.counts[i][i].to_double()
    for j = 0; j < k; j = j + 1 {
      let v = cm.counts[i][j].to_double()
      t[i] += v
      p[j] += v
    }
  }
  let mut pk_tk = 0.0
  let mut pk2 = 0.0
  let mut tk2 = 0.0
  for i = 0; i < k; i = i + 1 {
    pk_tk += p[i] * t[i]
    pk2 += p[i] * p[i]
    tk2 += t[i] * t[i]
  }
  let num = c * s - pk_tk
  let d1 = s * s - pk2
  let d2 = s * s - tk2
  let denom = (d1 * d2).sqrt()
  if denom == 0.0 {
    0.0
  } else {
    num / denom
  }
}

///|
/// Cohen's kappa inter-rater agreement statistic adjusted for chance agreement.
pub fn cohen_kappa(
  y_true : ArrayView[Int32],
  y_pred : ArrayView[Int32],
) -> Double raise @spec.Refused {
  let cm = confusion_matrix(y_true, y_pred)
  let k = cm.labels.length()
  let n = cm.total.to_double()
  let mut agree = 0.0
  let row_s = Array::make(k, 0.0)
  let col_s = Array::make(k, 0.0)
  for i = 0; i < k; i = i + 1 {
    agree += cm.counts[i][i].to_double()
    for j = 0; j < k; j = j + 1 {
      let v = cm.counts[i][j].to_double()
      row_s[i] += v
      col_s[j] += v
    }
  }
  let po = agree / n
  let mut pe = 0.0
  for i = 0; i < k; i = i + 1 {
    pe += row_s[i] / n * (col_s[i] / n)
  }
  if pe >= 1.0 {
    1.0
  } else {
    (po - pe) / (1.0 - pe)
  }
}

///|
/// Fraction of samples whose true label falls within the top `k` highest-scoring classes.
pub fn top_k_accuracy(
  y_true : ArrayView[Int32],
  scores : Array[Array[Double]],
  k~ : Int32 = 5,
) -> Double raise @spec.Refused {
  if k < 1 {
    raise @spec.InvalidParam("top_k_accuracy k must be >= 1")
  }
  let n = y_true.length()
  if n == 0 || scores.length() != n {
    raise @spec.ShapeMismatch(
      "y_true and scores row counts must match and be >= 1",
    )
  }
  let c = scores[0].length()
  if c == 0 {
    raise @spec.InvalidParam("top_k_accuracy scores must have >= 1 column")
  }
  let mut hits = 0
  for i = 0; i < n; i = i + 1 {
    let row = scores[i]
    if row.length() != c {
      raise @spec.ShapeMismatch("all score rows must have equal width")
    }
    let label = y_true[i]
    if label < 0 || label >= c {
      raise @spec.InvalidParam("class label \{label} out of bounds [0, \{c})")
    }
    let target_score = row[label]
    let mut strictly_greater = 0
    for j = 0; j < c; j = j + 1 {
      if row[j] > target_score {
        strictly_greater = strictly_greater + 1
      }
    }
    if strictly_greater < k {
      hits = hits + 1
    }
  }
  hits.to_double() / n.to_double()
}
