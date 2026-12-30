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

///|
/// Macro-averaged recall across all observed classes (balanced accuracy).
pub fn balanced_accuracy(
  y_true : ArrayView[Int32],
  y_pred : ArrayView[Int32],
) -> Double raise @spec.Refused {
  recall(y_true, y_pred, average=Macro)
}
