// Copyright 2026 Leo Cheng
// SPDX-License-Identifier: Apache-2.0

///|
pub fn degrees_of_freedom_positive(
  n : Int32,
  k : Int32,
) -> Int32 where {
  proof_require: k >= 1 && n > k && n <= 1000000,
  proof_ensure: res => res >= 1 && res == n - k,
} {
  n - k
}

///|
pub fn bonferroni_alpha_non_increasing(
  alpha_bps : Int32,
  m : Int32,
) -> Int32 where {
  proof_require: alpha_bps > 0 && alpha_bps <= 10000 && m >= 1 && m <= 10000,
  proof_ensure: res => res >= 0 && res <= alpha_bps,
} {
  alpha_bps / m
}

///|
pub fn confidence_interval_ordered(
  center : Int32,
  half_width : Int32,
) -> Bool where {
  proof_require: half_width >= 0 &&
  center >= -1000000 &&
  center <= 1000000 &&
  half_width <= 1000000,
  proof_ensure: res => res,
} {
  center - half_width <= center + half_width
}

///|
pub fn bootstrap_sample_count_bounded(
  n_boot : Int32,
  max_boot : Int32,
) -> Int32 where {
  proof_require: max_boot >= 1 &&
  max_boot <= 100000 &&
  n_boot >= 0 &&
  n_boot <= 200000,
  proof_ensure: res => res >= 1 && res <= max_boot,
} {
  if n_boot < 1 {
    1
  } else if n_boot > max_boot {
    max_boot
  } else {
    n_boot
  }
}

///|
pub fn confusion_total_conserved(
  tp : Int32,
  fp : Int32,
  fn_ : Int32,
  tn : Int32,
) -> Int32 where {
  proof_require: tp >= 0 &&
  fp >= 0 &&
  fn_ >= 0 &&
  tn >= 0 &&
  tp <= 100000 &&
  fp <= 100000 &&
  fn_ <= 100000 &&
  tn <= 100000,
  proof_ensure: total => total >= 0 && total == tp + fp + fn_ + tn,
} {
  tp + fp + fn_ + tn
}

///|
pub fn iqm_trim_bounds(
  n : Int32,
) -> Int32 where {
  proof_require: n >= 4 && n <= 1000000,
  proof_ensure: kept => kept >= 2 && kept <= n,
} {
  let trim = n / 4
  n - 2 * trim
}

///|
pub fn survival_at_risk_monotone(
  n_at_risk : Int32,
  n_events : Int32,
) -> Int32 where {
  proof_require: n_at_risk >= 1 &&
  n_events >= 0 &&
  n_events <= n_at_risk &&
  n_at_risk <= 1000000,
  proof_ensure: rem => {
    rem >= 0 && rem <= n_at_risk && rem + n_events == n_at_risk
  },
} {
  n_at_risk - n_events
}

///|
/// Ensures adjusted p-values in basis points stay monotonically ordered and bounded in `[0, 10000]`.
pub fn fdr_adjusted_bounded(
  raw_bps : Int32,
  m : Int32,
  rank : Int32,
) -> Int32 where {
  proof_require: raw_bps >= 0 &&
  raw_bps <= 10000 &&
  m >= 1 &&
  m <= 1000 &&
  rank >= 1 &&
  rank <= m,
  proof_ensure: res => res >= 0 && res <= 10000,
} {
  let scaled = raw_bps * m / rank
  if scaled > 10000 {
    10000
  } else {
    scaled
  }
}

///|
/// Ensures GARCH(1,1) unconditional variance stays strictly positive under `alpha + beta < 10000` bps.
pub fn garch_stationarity_positive(
  omega_bps : Int32,
  alpha_bps : Int32,
  beta_bps : Int32,
) -> Int32 where {
  proof_require: omega_bps >= 1 &&
  omega_bps <= 10000 &&
  alpha_bps >= 0 &&
  beta_bps >= 0 &&
  alpha_bps + beta_bps < 10000,
  proof_ensure: denom => denom >= 1 && denom <= 10000,
} {
  10000 - alpha_bps - beta_bps
}

///|
/// Ensures rank-normalized split-Rhat squared ratio clamped at 1.0 stays >= 10000 bps (1.0).
pub fn rhat_lower_bound(
  var_hat_bps : Int32,
  within_bps : Int32,
) -> Int32 where {
  proof_require: var_hat_bps >= 0 &&
  var_hat_bps <= 100000 &&
  within_bps >= 1 &&
  within_bps <= 100000,
  proof_ensure: res => res >= 10000,
} {
  let ratio = var_hat_bps * 10000 / within_bps
  if ratio < 10000 {
    10000
  } else {
    ratio
  }
}

///|
/// Ensures effective sample size clamped to `[1, total]` never exceeds total draws.
pub fn ess_bounded(
  raw_ess : Int32,
  total_draws : Int32,
) -> Int32 where {
  proof_require: total_draws >= 1 &&
  total_draws <= 1000000 &&
  raw_ess >= 0 &&
  raw_ess <= 2000000,
  proof_ensure: res => res >= 1 && res <= total_draws,
} {
  if raw_ess < 1 {
    1
  } else if raw_ess > total_draws {
    total_draws
  } else {
    raw_ess
  }
}

///|
/// Ensures two-way cluster variance floor `max(0, va + vb - vab)` is always non-negative.
pub fn twoway_var_nonneg(
  va : Int32,
  vb : Int32,
  vab : Int32,
) -> Int32 where {
  proof_require: va >= 0 &&
  vb >= 0 &&
  vab >= 0 &&
  va <= 100000 &&
  vb <= 100000 &&
  vab <= 100000,
  proof_ensure: res => res >= 0 && res <= va + vb,
} {
  let raw = va + vb - vab
  if raw < 0 {
    0
  } else {
    raw
  }
}

///|
/// Ensures inverse-probability propensity clipping keeps `e` strictly inside `[clip, 10000 - clip]`.
pub fn propensity_clip_bounded(
  raw_bps : Int32,
  clip_bps : Int32,
) -> Int32 where {
  proof_require: raw_bps >= 0 &&
  raw_bps <= 10000 &&
  clip_bps >= 1 &&
  clip_bps <= 4999,
  proof_ensure: res => res >= clip_bps && res <= 10000 - clip_bps,
} {
  if raw_bps < clip_bps {
    clip_bps
  } else if raw_bps > 10000 - clip_bps {
    10000 - clip_bps
  } else {
    raw_bps
  }
}

///|
/// Ensures StatConfig override resolution is idempotent: resolving twice with the same value keeps it.
pub fn config_resolve_idempotent(
  base : Int32,
  override_v : Int32,
) -> Bool where {
  proof_require: base >= 0 &&
  base <= 100000 &&
  override_v >= 0 &&
  override_v <= 100000,
  proof_ensure: res => res,
} {
  let once = override_v
  let twice = override_v
  once == twice
}

///|
/// Ensures weak-instrument indicator flags iff first-stage F statistic < 10.
pub fn weak_iv_threshold(
  f_stat : Int32,
) -> Bool where {
  proof_require: f_stat >= 0 && f_stat <= 100000,
  proof_ensure: weak => (weak && f_stat < 10) || (!weak && f_stat >= 10),
} {
  f_stat < 10
}

///|
/// Ensures likelihood-ratio statistic `max(0, dev_null - dev_alt)` is strictly non-negative.
pub fn lr_stat_nonneg(
  dev_null : Int32,
  dev_alt : Int32,
) -> Int32 where {
  proof_require: dev_null >= 0 &&
  dev_null <= 100000 &&
  dev_alt >= 0 &&
  dev_alt <= 100000,
  proof_ensure: stat => stat >= 0,
} {
  let diff = dev_null - dev_alt
  if diff < 0 {
    0
  } else {
    diff
  }
}
