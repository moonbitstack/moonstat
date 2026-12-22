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
fn km_censor_survival(
  times : ArrayView[Double],
  events : ArrayView[Bool],
  t : Double,
) -> Double {
  let n = times.length()
  let cens_t : Array[Double] = []
  for i = 0; i < n; i = i + 1 {
    if !events[i] && times[i] <= t {
      cens_t.push(times[i])
    }
  }
  if cens_t.is_empty() {
    return 1.0
  }
  cens_t.sort()
  let mut g = 1.0
  let mut idx = 0
  while idx < cens_t.length() {
    let ct = cens_t[idx]
    let mut c_count = 0.0
    while idx < cens_t.length() && cens_t[idx] == ct {
      c_count += 1.0
      idx = idx + 1
    }
    let mut at_risk = 0.0
    for i = 0; i < n; i = i + 1 {
      if times[i] >= ct {
        at_risk += 1.0
      }
    }
    if at_risk > 0.0 {
      g *= 1.0 - c_count / at_risk
    }
  }
  @cmp.maximum(1.0e-8, g)
}

///|
/// Inverse-probability-of-censoring weighted (IPCW) Integrated Brier Score across `eval_times`.
/// `surv_probs[i][k]` is the predicted survival probability `S_i(eval_times[k])`.
pub fn integrated_brier_score(
  times : ArrayView[Double],
  events : ArrayView[Bool],
  surv_probs : Array[Array[Double]],
  eval_times : ArrayView[Double],
) -> Double raise @spec.Refused {
  let n = times.length()
  let m = eval_times.length()
  @spec.check_finite_array(times, 2)
  @spec.check_finite_array(eval_times, 2)
  if events.length() != n || surv_probs.length() != n {
    raise @spec.ShapeMismatch(
      "times, events, and surv_probs lengths must match",
    )
  }
  for i = 0; i < m - 1; i = i + 1 {
    if eval_times[i + 1] <= eval_times[i] {
      raise @spec.InvalidParam("eval_times must be strictly increasing")
    }
  }
  for row in surv_probs {
    if row.length() != m {
      raise @spec.ShapeMismatch("surv_probs row width must match eval_times")
    }
  }
  let nf = n.to_double()
  let bs = Array::make(m, 0.0)
  for k = 0; k < m; k = k + 1 {
    let tk = eval_times[k]
    let g_tk = km_censor_survival(times, events, tk)
    let mut sum = 0.0
    for i = 0; i < n; i = i + 1 {
      let sp = surv_probs[i][k]
      if times[i] <= tk && events[i] {
        let g_ti = km_censor_survival(times, events, times[i])
        sum += sp * sp / g_ti
      } else if times[i] > tk {
        let diff = 1.0 - sp
        sum += diff * diff / g_tk
      }
    }
    bs[k] = sum / nf
  }
  let span = eval_times[m - 1] - eval_times[0]
  let mut area = 0.0
  for k = 0; k < m - 1; k = k + 1 {
    area += 0.5 * (bs[k] + bs[k + 1]) * (eval_times[k + 1] - eval_times[k])
  }
  area / span
}
