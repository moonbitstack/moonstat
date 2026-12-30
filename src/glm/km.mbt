///|
/// Non-parametric Kaplan-Meier survival curve estimate with Greenwood standard errors.
#derive(Eq, @debug.Debug)
pub struct KaplanMeierFit {
  times : Array[Double]
  survival : Array[Double]
  se : Array[Double]
  n_at_risk : Array[Int32]
  n_events : Array[Int32]
}

///|
/// Estimate the Kaplan-Meier product-limit survival curve for right-censored observations.
pub fn kaplan_meier(
  times : ArrayView[Double],
  events : ArrayView[Bool],
) -> KaplanMeierFit raise @spec.Refused {
  let n = times.length()
  @spec.check_finite_array(times, 1)
  if events.length() != n {
    raise @spec.ShapeMismatch("times and events lengths must match")
  }
  let event_times : Array[Double] = []
  for i = 0; i < n; i = i + 1 {
    if times[i] < 0.0 {
      raise @spec.InvalidParam("survival times must be non-negative")
    }
    if events[i] {
      event_times.push(times[i])
    }
  }
  event_times.sort()
  let uniq : Array[Double] = []
  for t in event_times {
    if uniq.is_empty() || uniq[uniq.length() - 1] != t {
      uniq.push(t)
    }
  }
  let out_t : Array[Double] = []
  let out_s : Array[Double] = []
  let out_se : Array[Double] = []
  let out_r : Array[Int32] = []
  let out_d : Array[Int32] = []
  let mut surv = 1.0
  let mut greenwood_sum = 0.0
  for ut in uniq {
    let mut at_risk = 0
    let mut d = 0
    for i = 0; i < n; i = i + 1 {
      if times[i] >= ut {
        at_risk = at_risk + 1
        if times[i] == ut && events[i] {
          d = d + 1
        }
      }
    }
    let rf = at_risk.to_double()
    let df = d.to_double()
    surv = surv * (1.0 - df / rf)
    if at_risk > d {
      greenwood_sum += df / (rf * (rf - df))
    }
    out_t.push(ut)
    out_s.push(surv)
    out_se.push(surv * greenwood_sum.sqrt())
    out_r.push(at_risk)
    out_d.push(d)
  }
  {
    times: out_t,
    survival: out_s,
    se: out_se,
    n_at_risk: out_r,
    n_events: out_d,
  }
}

///|
/// Evaluate the right-continuous Kaplan-Meier step survival probability at time `t`.
pub fn KaplanMeierFit::survival_at(self : KaplanMeierFit, t : Double) -> Double {
  let mut s = 1.0
  for i = 0; i < self.times.length(); i = i + 1 {
    if self.times[i] <= t {
      s = self.survival[i]
    } else {
      break
    }
  }
  s
}

///|
/// Return the median survival time (earliest time with `S(t) <= 0.5`), or `None` if unreached.
pub fn KaplanMeierFit::median_survival(self : KaplanMeierFit) -> Double? {
  for i = 0; i < self.times.length(); i = i + 1 {
    if self.survival[i] <= 0.5 {
      return Some(self.times[i])
    }
  }
  None
}

///|
/// Non-parametric Nelson-Aalen cumulative hazard estimate with Aalen standard errors.
#derive(Eq, @debug.Debug)
pub struct NelsonAalenFit {
  times : Array[Double]
  cum_hazard : Array[Double]
  se : Array[Double]
}

///|
/// Estimate the Nelson-Aalen cumulative hazard function for right-censored observations.
pub fn nelson_aalen(
  times : ArrayView[Double],
  events : ArrayView[Bool],
) -> NelsonAalenFit raise @spec.Refused {
  let km = kaplan_meier(times, events)
  let out_h : Array[Double] = Array(capacity=km.times.length())
  let out_se : Array[Double] = Array(capacity=km.times.length())
  let mut h = 0.0
  let mut var_h = 0.0
  for i = 0; i < km.times.length(); i = i + 1 {
    let d = km.n_events[i].to_double()
    let r = km.n_at_risk[i].to_double()
    h += d / r
    var_h += d / (r * r)
    out_h.push(h)
    out_se.push(var_h.sqrt())
  }
  { times: km.times, cum_hazard: out_h, se: out_se, }
}

///|
/// Aalen-Johansen cumulative incidence function (CIF) for competing risks.
#derive(Eq, @debug.Debug)
pub(all) struct AalenJohansenFit {
  times : Array[Double]
  cif : Array[Double]
  survival : Array[Double]
  n_at_risk : Array[Int32]
}

///|
/// Estimates cumulative incidence for target event `target_event` (`event_codes`: `0` = censored, `1, 2, ...` = cause).
pub fn aalen_johansen(
  durations : ArrayView[Double],
  event_codes : ArrayView[Int32],
  target_event~ : Int32 = 1,
) -> AalenJohansenFit raise @spec.Refused {
  let n = durations.length()
  if n == 0 || event_codes.length() != n {
    raise @spec.ShapeMismatch(
      "durations and event_codes must be non-empty and equal length",
    )
  }
  let idx = Array::makei(n, fn(i) { i })
  idx.sort_by(fn(a, b) { durations[a].compare(durations[b]) })
  let times : Array[Double] = []
  let cif : Array[Double] = []
  let survival : Array[Double] = []
  let n_at_risk : Array[Int32] = []
  let mut at_risk = n
  let mut s_prev = 1.0
  let mut cif_cur = 0.0
  let mut i = 0
  while i < n {
    let t = durations[idx[i]]
    let mut d_target = 0
    let mut d_any = 0
    let mut count = 0
    while i < n && durations[idx[i]] == t {
      let ev = event_codes[idx[i]]
      if ev != 0 {
        d_any += 1
        if ev == target_event {
          d_target += 1
        }
      }
      count += 1
      i += 1
    }
    if d_any > 0 {
      cif_cur += s_prev * (d_target.to_double() / at_risk.to_double())
      s_prev *= 1.0 - d_any.to_double() / at_risk.to_double()
      times.push(t)
      cif.push(cif_cur)
      survival.push(s_prev)
      n_at_risk.push(at_risk)
    }
    at_risk -= count
  }
  { times, cif, survival, n_at_risk, }
}
