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
