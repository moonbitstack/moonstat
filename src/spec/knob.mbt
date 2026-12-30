///|
/// Policy for handling `NaN` values in statistical routines.
#derive(Eq, @debug.Debug)
pub(all) enum NanPolicy {
  Propagate
  Omit
  Raise
}

///|
/// Shared configuration record for statistical estimation, inference, and resampling.
#derive(Eq, @debug.Debug)
pub(all) struct StatConfig {
  level : Double
  max_iter : Int32
  tol : Double
  nan_policy : NanPolicy
  n_resamples : Int32
  cov_type : String
  p_adjust : String
}

///|
/// Default `StatConfig` preset (`level=0.95`, `max_iter=200`, `tol=1e-9`).
pub fn StatConfig::default() -> StatConfig {
  {
    level: 0.95,
    max_iter: 200,
    tol: 1.0e-9,
    nan_policy: Raise,
    n_resamples: 2000,
    cov_type: "classical",
    p_adjust: "bh",
  }
}

///|
/// Constructs a `StatConfig` from optional fields, falling back to `StatConfig::default()`.
pub fn StatConfig::new(
  level~ : Double = 0.95,
  max_iter~ : Int32 = 200,
  tol~ : Double = 1.0e-9,
  nan_policy~ : NanPolicy = Raise,
  n_resamples~ : Int32 = 2000,
  cov_type~ : String = "classical",
  p_adjust~ : String = "bh",
) -> StatConfig {
  { level, max_iter, tol, nan_policy, n_resamples, cov_type, p_adjust, }
}

///|
/// Merges two `StatConfig` records using `@moonknob.Merge`.
pub impl @moonknob.Mergeable for StatConfig with fn merge_into(
  self,
  other,
  merge,
  prefix,
) {
  let d = StatConfig::default()
  let k = fn(name : String) { @moonknob.Merge::scoped_name(prefix, name) }
  let level = merge.pick(
    k("level"),
    self.level,
    if other.level == d.level {
      None
    } else {
      Some(other.level)
    },
  )
  let max_iter = merge.pick(
    k("max_iter"),
    self.max_iter,
    if other.max_iter == d.max_iter {
      None
    } else {
      Some(other.max_iter)
    },
  )
  let tol = merge.pick(
    k("tol"),
    self.tol,
    if other.tol == d.tol {
      None
    } else {
      Some(other.tol)
    },
  )
  let nan_policy = merge.pick(
    k("nan_policy"),
    self.nan_policy,
    if other.nan_policy == d.nan_policy {
      None
    } else {
      Some(other.nan_policy)
    },
  )
  let n_resamples = merge.pick(
    k("n_resamples"),
    self.n_resamples,
    if other.n_resamples == d.n_resamples {
      None
    } else {
      Some(other.n_resamples)
    },
  )
  let cov_type = merge.pick(
    k("cov_type"),
    self.cov_type,
    if other.cov_type == d.cov_type {
      None
    } else {
      Some(other.cov_type)
    },
  )
  let p_adjust = merge.pick(
    k("p_adjust"),
    self.p_adjust,
    if other.p_adjust == d.p_adjust {
      None
    } else {
      Some(other.p_adjust)
    },
  )
  { level, max_iter, tol, nan_policy, n_resamples, cov_type, p_adjust, }
}

///|
/// Three-layer `Preset < StatConfig < Flat` configuration resolution via `@moonknob.Merge`.
#callsite(autofill(loc))
pub fn StatConfig::resolve(
  config? : StatConfig,
  level? : Double,
  max_iter? : Int32,
  tol? : Double,
  nan_policy? : NanPolicy,
  n_resamples? : Int32,
  cov_type? : String,
  p_adjust? : String,
  wins~ : @moonknob.Wins = @moonknob.Wins::Extra,
  clash~ : @moonknob.OnClash[StatConfig] = @moonknob.OnClash::Ignore,
  loc~ : SourceLoc,
) -> StatConfig {
  let preset = StatConfig::default()
  let m = @moonknob.Merge::new(wins)
  let base = match config {
    Some(cfg) => m.combine(preset, cfg)
    None => preset
  }
  let merged : StatConfig = {
    level: m.pick("level", base.level, level),
    max_iter: m.pick("max_iter", base.max_iter, max_iter),
    tol: m.pick("tol", base.tol, tol),
    nan_policy: m.pick("nan_policy", base.nan_policy, nan_policy),
    n_resamples: m.pick("n_resamples", base.n_resamples, n_resamples),
    cov_type: m.pick("cov_type", base.cov_type, cov_type),
    p_adjust: m.pick("p_adjust", base.p_adjust, p_adjust),
  }
  m.settle(clash, base, merged, "StatConfig::resolve", loc~)
}
