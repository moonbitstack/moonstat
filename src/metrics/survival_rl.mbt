///|
/// Harrell's concordance index (C-index) for right-censored survival risk predictions.
pub fn concordance_index(
  times : ArrayView[Double],
  events : ArrayView[Bool],
  risk_scores : ArrayView[Double],
) -> Double raise @spec.Refused {
  let n = times.length()
  @spec.check_finite_array(times, 2)
  @spec.check_finite_array(risk_scores, 2)
  if events.length() != n || risk_scores.length() != n {
    raise @spec.ShapeMismatch(
      "times, events, and risk_scores lengths must match",
    )
  }
  let mut concordant = 0.0
  let mut comparable = 0.0
  for i = 0; i < n; i = i + 1 {
    for j = i + 1; j < n; j = j + 1 {
      let ti = times[i]
      let tj = times[j]
      let ei = events[i]
      let ej = events[j]
      if ti == tj {
        if ei && ej {
          comparable += 1.0
          if risk_scores[i] == risk_scores[j] {
            concordant += 1.0
          } else {
            concordant += 0.5
          }
        }
      } else if ti < tj && ei {
        comparable += 1.0
        if risk_scores[i] > risk_scores[j] {
          concordant += 1.0
        } else if risk_scores[i] == risk_scores[j] {
          concordant += 0.5
        }
      } else if tj < ti && ej {
        comparable += 1.0
        if risk_scores[j] > risk_scores[i] {
          concordant += 1.0
        } else if risk_scores[i] == risk_scores[j] {
          concordant += 0.5
        }
      }
    }
  }
  if comparable == 0.0 {
    raise @spec.InvalidParam(
      "no comparable event pairs found for concordance_index",
    )
  }
  concordant / comparable
}

///|
/// Interquartile mean summary paired with its stratified bootstrap confidence interval.
#derive(Eq, @debug.Debug)
pub(all) struct IqmResult {
  iqm : Double
  ci : @spec.ConfInt
}

///|
/// Interquartile mean (25%-trimmed mean) over finite scores.
pub fn iqm(scores : ArrayView[Double]) -> Double raise @spec.Refused {
  @spec.check_finite_array(scores, 1)
  let s = @spec.sorted_copy(scores)
  let n = s.length()
  if n < 4 {
    return @spec.mean(s[:])
  }
  let trim = n / 4
  let lo = trim
  let hi = n - trim
  let mut acc = 0.0
  for i = lo; i < hi; i = i + 1 {
    acc += s[i]
  }
  acc / (hi - lo).to_double()
}

///|
/// Stratified bootstrap confidence interval for `iqm` across `[tasks][runs]` benchmark matrices.
pub fn iqm_bootstrap_ci(
  scores_matrix : Array[Array[Double]],
  level~ : Double = 0.95,
  n_boot~ : Int32 = 1000,
  seed~ : UInt64 = 0UL,
) -> IqmResult raise @spec.Refused {
  @spec.check_level(level)
  if n_boot < 20 {
    raise @spec.InvalidParam("iqm_bootstrap_ci requires n_boot >= 20")
  }
  let n_tasks = scores_matrix.length()
  if n_tasks == 0 {
    raise @spec.InsufficientData(need=1, got=0)
  }
  let flat_orig : Array[Double] = []
  for row in scores_matrix {
    @spec.check_finite_array(row[:], 1)
    for v in row {
      flat_orig.push(v)
    }
  }
  let est = iqm(flat_orig[:])
  let boots : Array[Double] = Array(capacity=n_boot)
  let base_key = @key.Key::new(seed)
  let draw_buf : Array[Double] = Array(capacity=flat_orig.length())
  for b = 0; b < n_boot; b = b + 1 {
    draw_buf.clear()
    let bkey = base_key.fold_in(b.to_uint64())
    for t = 0; t < n_tasks; t = t + 1 {
      let row = scores_matrix[t]
      let rlen = row.length()
      let tkey = bkey.fold_in(t.to_uint64())
      for i = 0; i < rlen; i = i + 1 {
        let idx = (tkey.hash_at(i.to_uint64()) % rlen.to_uint64()).to_int()
        draw_buf.push(row[idx])
      }
    }
    boots.push(iqm(draw_buf[:]))
  }
  let alpha = 1.0 - level
  let lower = @spec.quantile(boots[:], 0.5 * alpha)
  let upper = @spec.quantile(boots[:], 1.0 - 0.5 * alpha)
  { iqm: est, ci: { lower, upper, level, estimate: est, }, }
}
