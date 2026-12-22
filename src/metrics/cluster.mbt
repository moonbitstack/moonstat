///|
/// Homogeneity, completeness, and V-measure clustering evaluation summary.
#derive(Eq, @debug.Debug)
pub(all) struct VMeasureResult {
  homogeneity : Double
  completeness : Double
  v_measure : Double
}

///|
fn comb2(n : Int32) -> Double {
  let nf = n.to_double()
  0.5 * nf * (nf - 1.0)
}

///|
fn contingency(
  labels_true : ArrayView[Int32],
  labels_pred : ArrayView[Int32],
) -> (Array[Array[Int32]], Array[Int32], Array[Int32], Int32) raise @spec.Refused {
  let n = labels_true.length()
  if n == 0 || labels_pred.length() != n {
    raise @spec.ShapeMismatch(
      "labels_true and labels_pred must have equal non-zero length",
    )
  }
  let true_map : Map[Int32, Int32] = Map([])
  let pred_map : Map[Int32, Int32] = Map([])
  let rows : Array[Int32] = []
  let cols : Array[Int32] = []
  for i = 0; i < n; i = i + 1 {
    let t = labels_true[i]
    let p = labels_pred[i]
    let ti = match true_map.get(t) {
      Some(idx) => idx
      None => {
        let idx = true_map.length()
        true_map[t] = idx
        idx
      }
    }
    let pi = match pred_map.get(p) {
      Some(idx) => idx
      None => {
        let idx = pred_map.length()
        pred_map[p] = idx
        idx
      }
    }
    rows.push(ti)
    cols.push(pi)
  }
  let nr = true_map.length()
  let nc = pred_map.length()
  let mat = Array::makei(nr, fn(_) { Array::make(nc, 0) })
  let a = Array::make(nr, 0)
  let b = Array::make(nc, 0)
  for i = 0; i < n; i = i + 1 {
    mat[rows[i]][cols[i]] += 1
    a[rows[i]] += 1
    b[cols[i]] += 1
  }
  (mat, a, b, n)
}

///|
fn entropy_from_counts(counts : Array[Int32], n : Int32) -> Double {
  let nf = n.to_double()
  let mut h = 0.0
  for c in counts {
    if c > 0 {
      let p = c.to_double() / nf
      h -= p * @math.ln(p)
    }
  }
  h
}

///|
fn mutual_info_and_entropies(
  labels_true : ArrayView[Int32],
  labels_pred : ArrayView[Int32],
) -> (Double, Double, Double, Array[Int32], Array[Int32], Int32) raise @spec.Refused {
  let (mat, a, b, n) = contingency(labels_true, labels_pred)
  let nf = n.to_double()
  let hu = entropy_from_counts(a, n)
  let hv = entropy_from_counts(b, n)
  let mut mi = 0.0
  for i = 0; i < a.length(); i = i + 1 {
    for j = 0; j < b.length(); j = j + 1 {
      let nij = mat[i][j]
      if nij > 0 {
        let nijf = nij.to_double()
        mi += nijf /
          nf *
          @math.ln(nf * nijf / (a[i].to_double() * b[j].to_double()))
      }
    }
  }
  (mi, hu, hv, a, b, n)
}

///|
fn avg_entropy(
  hu : Double,
  hv : Double,
  average : String,
) -> Double raise @spec.Refused {
  match average {
    "arithmetic" => 0.5 * (hu + hv)
    "geometric" => (hu * hv).sqrt()
    "min" => @cmp.minimum(hu, hv)
    "max" => @cmp.maximum(hu, hv)
    _ =>
      raise @spec.InvalidParam(
        "average must be arithmetic, geometric, min, or max",
      )
  }
}

///|
fn ln_fact(n : Int32) -> Double {
  let mut s = 0.0
  for i = 2; i <= n; i = i + 1 {
    s += @math.ln(i.to_double())
  }
  s
}

///|
fn expected_mutual_info(
  a : Array[Int32],
  b : Array[Int32],
  n : Int32,
) -> Double {
  let nf = n.to_double()
  let ln_n_fact = ln_fact(n)
  let mut emi = 0.0
  for ai in a {
    let ln_ai = ln_fact(ai)
    let ln_n_ai = ln_fact(n - ai)
    for bj in b {
      let ln_bj = ln_fact(bj)
      let ln_n_bj = ln_fact(n - bj)
      let start = if ai + bj - n > 1 { ai + bj - n } else { 1 }
      let stop = if ai < bj { ai } else { bj }
      for nij = start; nij <= stop; nij = nij + 1 {
        let nijf = nij.to_double()
        let term_mi = nijf /
          nf *
          @math.ln(nf * nijf / (ai.to_double() * bj.to_double()))
        let ln_p = ln_ai +
          ln_bj +
          ln_n_ai +
          ln_n_bj -
          ln_n_fact -
          ln_fact(nij) -
          ln_fact(ai - nij) -
          ln_fact(bj - nij) -
          ln_fact(n - ai - bj + nij)
        emi += term_mi * @math.exp(ln_p)
      }
    }
  }
  emi
}

///|
/// Adjusted Rand Index (Hubert & Arabie 1985) matching `scikit-learn`.
pub fn adjusted_rand_index(
  labels_true : ArrayView[Int32],
  labels_pred : ArrayView[Int32],
) -> Double raise @spec.Refused {
  let (mat, a, b, n) = contingency(labels_true, labels_pred)
  if n < 2 {
    return 1.0
  }
  let mut sum_comb_c = 0.0
  for i = 0; i < a.length(); i = i + 1 {
    for j = 0; j < b.length(); j = j + 1 {
      sum_comb_c += comb2(mat[i][j])
    }
  }
  let mut sum_comb_a = 0.0
  for ai in a {
    sum_comb_a += comb2(ai)
  }
  let mut sum_comb_b = 0.0
  for bj in b {
    sum_comb_b += comb2(bj)
  }
  let total_pairs = comb2(n)
  let expected = sum_comb_a * sum_comb_b / total_pairs
  let max_idx = 0.5 * (sum_comb_a + sum_comb_b)
  let denom = max_idx - expected
  if denom == 0.0 {
    return if sum_comb_c == expected { 1.0 } else { 0.0 }
  }
  (sum_comb_c - expected) / denom
}

///|
/// Normalized Mutual Information matching `scikit-learn` (`average`: `"arithmetic"`, `"geometric"`, `"min"`, `"max"`).
pub fn normalized_mutual_info(
  labels_true : ArrayView[Int32],
  labels_pred : ArrayView[Int32],
  average~ : String = "arithmetic",
) -> Double raise @spec.Refused {
  let (mi, hu, hv, _, _, _) = mutual_info_and_entropies(
    labels_true, labels_pred,
  )
  if hu == 0.0 && hv == 0.0 {
    return 1.0
  }
  let denom = avg_entropy(hu, hv, average)
  if denom <= 0.0 {
    0.0
  } else {
    @cmp.maximum(0.0, @cmp.minimum(1.0, mi / denom))
  }
}

///|
/// Adjusted Mutual Information matching `scikit-learn` (chance-corrected NMI).
pub fn adjusted_mutual_info(
  labels_true : ArrayView[Int32],
  labels_pred : ArrayView[Int32],
  average~ : String = "arithmetic",
) -> Double raise @spec.Refused {
  let (mi, hu, hv, a, b, n) = mutual_info_and_entropies(
    labels_true, labels_pred,
  )
  if hu == 0.0 && hv == 0.0 {
    return 1.0
  }
  let emi = expected_mutual_info(a, b, n)
  let denom = avg_entropy(hu, hv, average) - emi
  if denom.abs() < 1.0e-15 {
    0.0
  } else {
    (mi - emi) / denom
  }
}

///|
/// Homogeneity, completeness, and harmonic V-measure score matching `scikit-learn`.
pub fn v_measure_score(
  labels_true : ArrayView[Int32],
  labels_pred : ArrayView[Int32],
  beta~ : Double = 1.0,
) -> VMeasureResult raise @spec.Refused {
  if beta < 0.0 || beta.is_nan() || beta.is_inf() {
    raise @spec.InvalidParam("v_measure_score beta must be finite and >= 0")
  }
  let (mi, hu, hv, _, _, _) = mutual_info_and_entropies(
    labels_true, labels_pred,
  )
  let homogeneity = if hu == 0.0 { 1.0 } else { mi / hu }
  let completeness = if hv == 0.0 { 1.0 } else { mi / hv }
  let v_measure = if homogeneity + completeness == 0.0 {
    0.0
  } else {
    (1.0 + beta) *
    homogeneity *
    completeness /
    (beta * homogeneity + completeness)
  }
  { homogeneity, completeness, v_measure, }
}

///|
/// Fowlkes-Mallows index (geometric mean of pairwise precision and recall).
pub fn fowlkes_mallows(
  labels_true : ArrayView[Int32],
  labels_pred : ArrayView[Int32],
) -> Double raise @spec.Refused {
  let (mat, a, b, n) = contingency(labels_true, labels_pred)
  if n < 2 {
    return 1.0
  }
  let mut tp = 0.0
  for i = 0; i < a.length(); i = i + 1 {
    for j = 0; j < b.length(); j = j + 1 {
      let nij = mat[i][j].to_double()
      tp += nij * (nij - 1.0)
    }
  }
  let mut p_sum = 0.0
  for ai in a {
    let f = ai.to_double()
    p_sum += f * (f - 1.0)
  }
  let mut q_sum = 0.0
  for bj in b {
    let f = bj.to_double()
    q_sum += f * (f - 1.0)
  }
  if p_sum == 0.0 && q_sum == 0.0 {
    return 1.0
  }
  if p_sum == 0.0 || q_sum == 0.0 {
    return 0.0
  }
  tp / (p_sum * q_sum).sqrt()
}

///|
/// Fleiss' kappa for multi-rater nominal agreement.
/// `ratings[subject][category]` holds the number of raters assigning that category.
pub fn fleiss_kappa(
  ratings : Array[Array[Int32]],
) -> Double raise @spec.Refused {
  let n = ratings.length()
  if n == 0 {
    raise @spec.InsufficientData(need=1, got=0)
  }
  let k = ratings[0].length()
  if k < 2 {
    raise @spec.InvalidParam("fleiss_kappa requires at least 2 categories")
  }
  let mut r_total = 0
  for j = 0; j < k; j = j + 1 {
    if ratings[0][j] < 0 {
      raise @spec.InvalidParam("rating counts must be >= 0")
    }
    r_total += ratings[0][j]
  }
  if r_total < 2 {
    raise @spec.InvalidParam(
      "fleiss_kappa requires at least 2 raters per subject",
    )
  }
  let col_sums = Array::make(k, 0.0)
  let mut p_sum = 0.0
  let rf = r_total.to_double()
  for row in ratings {
    if row.length() != k {
      raise @spec.ShapeMismatch(
        "all rating rows must have equal category count",
      )
    }
    let mut row_s = 0
    let mut sq_s = 0.0
    for j = 0; j < k; j = j + 1 {
      let c = row[j]
      if c < 0 {
        raise @spec.InvalidParam("rating counts must be >= 0")
      }
      row_s += c
      col_sums[j] += c.to_double()
      sq_s += c.to_double() * c.to_double()
    }
    if row_s != r_total {
      raise @spec.InvalidParam(
        "each subject must have the same number of raters",
      )
    }
    p_sum += (sq_s - rf) / (rf * (rf - 1.0))
  }
  let nf = n.to_double()
  let p_bar = p_sum / nf
  let mut pe = 0.0
  for j = 0; j < k; j = j + 1 {
    let pj = col_sums[j] / (nf * rf)
    pe += pj * pj
  }
  if (1.0 - pe).abs() < 1.0e-15 {
    1.0
  } else {
    (p_bar - pe) / (1.0 - pe)
  }
}

///|
/// Diebold-Mariano test comparing two forecast error series `e1` and `e2` at horizon `h`.
pub fn diebold_mariano(
  e1 : ArrayView[Double],
  e2 : ArrayView[Double],
  h~ : Int32 = 1,
  power~ : Int32 = 2,
) -> @spec.TestResult raise @spec.Refused {
  let n = e1.length()
  @spec.check_finite_array(e1, 2)
  @spec.check_finite_array(e2, 2)
  if e2.length() != n {
    raise @spec.ShapeMismatch("e1 and e2 must have equal length")
  }
  if h < 1 || power < 1 {
    raise @spec.InvalidParam("diebold_mariano requires h >= 1 and power >= 1")
  }
  let d = Array::makei(n, fn(i) {
    @math.pow(e1[i].abs(), power.to_double()) -
    @math.pow(e2[i].abs(), power.to_double())
  })
  let d_bar = @spec.mean(d[:])
  let nf = n.to_double()
  let mut gamma0 = 0.0
  for v in d {
    let dv = v - d_bar
    gamma0 += dv * dv
  }
  gamma0 /= nf
  let mut var_d = gamma0
  let max_lag = if h - 1 < n - 1 { h - 1 } else { n - 1 }
  for lag = 1; lag <= max_lag; lag = lag + 1 {
    let mut g = 0.0
    for t = lag; t < n; t = t + 1 {
      g += (d[t] - d_bar) * (d[t - lag] - d_bar)
    }
    var_d += 2.0 * (g / nf)
  }
  let stat = if var_d <= 0.0 { 0.0 } else { d_bar / (var_d / nf).sqrt() }
  let norm = @dist.Normal::new()
  let c = norm.cdf(stat)
  let p_value = 2.0 * @cmp.minimum(c, 1.0 - c)
  {
    test_name: "diebold_mariano",
    stat,
    p_value,
    df: None,
    ci: None,
    effect: Some(d_bar),
  }
}
