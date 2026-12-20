///|
fn sort_indices_desc(scores : ArrayView[Double]) -> Array[Int32] {
  let n = scores.length()
  let order : Array[Int32] = Array::makei(n, fn(i) { i })
  order.sort_by(fn(a, b) {
    if scores[b] < scores[a] {
      -1
    } else if scores[b] > scores[a] {
      1
    } else {
      a.compare(b)
    }
  })
  order
}

///|
/// Normalized Discounted Cumulative Gain at cutoff `k`.
/// Uses linear gain `rel` by default (`exp_gain=false`) or exponential gain `2^rel - 1` when `exp_gain=true`.
pub fn ndcg_at_k(
  relevances : ArrayView[Double],
  scores : ArrayView[Double],
  k~ : Int32 = 10,
  exp_gain~ : Bool = false,
) -> Double raise @spec.Refused {
  if k < 1 {
    raise @spec.InvalidParam("ndcg_at_k k must be >= 1")
  }
  let n = check_pair(relevances, scores)
  let limit = @cmp.minimum(n, k)
  let pred_order = sort_indices_desc(scores)
  let ideal_order = sort_indices_desc(relevances)
  let ln2 = @math.ln(2.0)
  let mut dcg = 0.0
  let mut idcg = 0.0
  for i = 0; i < limit; i = i + 1 {
    let disc = 1.0 / (@math.ln((i + 2).to_double()) / ln2)
    let r_p = relevances[pred_order[i]]
    let r_i = relevances[ideal_order[i]]
    let g_p = if exp_gain { @math.pow(2.0, r_p) - 1.0 } else { r_p }
    let g_i = if exp_gain { @math.pow(2.0, r_i) - 1.0 } else { r_i }
    dcg += g_p * disc
    idcg += g_i * disc
  }
  if idcg == 0.0 {
    0.0
  } else {
    dcg / idcg
  }
}

///|
/// Mean Average Precision at cutoff `k` over a list of ranked queries.
pub fn map_at_k(
  relevances_list : Array[Array[Double]],
  scores_list : Array[Array[Double]],
  k~ : Int32 = 10,
) -> Double raise @spec.Refused {
  if k < 1 {
    raise @spec.InvalidParam("map_at_k k must be >= 1")
  }
  let q = relevances_list.length()
  if q == 0 || scores_list.length() != q {
    raise @spec.ShapeMismatch(
      "relevances_list and scores_list lengths must match and be >= 1",
    )
  }
  let mut sum_ap = 0.0
  for qi = 0; qi < q; qi = qi + 1 {
    let rels = relevances_list[qi]
    let scs = scores_list[qi]
    let n = check_pair(rels[:], scs[:])
    let order = sort_indices_desc(scs[:])
    let limit = @cmp.minimum(n, k)
    let mut total_pos = 0.0
    for r in rels {
      if r > 0.0 {
        total_pos += 1.0
      }
    }
    if total_pos > 0.0 {
      let mut hits = 0.0
      let mut ap = 0.0
      for i = 0; i < limit; i = i + 1 {
        if rels[order[i]] > 0.0 {
          hits += 1.0
          ap += hits / (i + 1).to_double()
        }
      }
      sum_ap += ap / @cmp.minimum(total_pos, limit.to_double())
    }
  }
  sum_ap / q.to_double()
}

///|
/// Mean Reciprocal Rank across ranked queries.
pub fn mrr(
  relevances_list : Array[Array[Double]],
  scores_list : Array[Array[Double]],
) -> Double raise @spec.Refused {
  let q = relevances_list.length()
  if q == 0 || scores_list.length() != q {
    raise @spec.ShapeMismatch(
      "relevances_list and scores_list lengths must match and be >= 1",
    )
  }
  let mut sum_rr = 0.0
  for qi = 0; qi < q; qi = qi + 1 {
    let rels = relevances_list[qi]
    let scs = scores_list[qi]
    let n = check_pair(rels[:], scs[:])
    let order = sort_indices_desc(scs[:])
    for i = 0; i < n; i = i + 1 {
      if rels[order[i]] > 0.0 {
        sum_rr += 1.0 / (i + 1).to_double()
        break
      }
    }
  }
  sum_rr / q.to_double()
}

///|
/// Fraction of 1-based positive target ranks that are `<= k` (link prediction standard).
pub fn hits_at_k(
  ranks : ArrayView[Int32],
  k~ : Int32 = 10,
) -> Double raise @spec.Refused {
  if k < 1 {
    raise @spec.InvalidParam("hits_at_k k must be >= 1")
  }
  let n = ranks.length()
  if n == 0 {
    raise @spec.InsufficientData(need=1, got=0)
  }
  let mut hits = 0
  for r in ranks {
    if r < 1 {
      raise @spec.InvalidParam("hits_at_k ranks must be 1-based (>= 1)")
    }
    if r <= k {
      hits = hits + 1
    }
  }
  hits.to_double() / n.to_double()
}
