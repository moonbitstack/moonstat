///|
/// Unified domain/validation error across all `moonstat` subpackages.
#derive(Eq, @debug.Debug)
pub(all) suberror Refused {
  InvalidParam(String)
  InsufficientData(need~ : Int32, got~ : Int32)
  ShapeMismatch(String)
  NotConverged(iters~ : Int32)
  SingularMatrix(String)
  ColumnError(String)
}

///|
pub fn Refused::message(self : Refused) -> String {
  match self {
    InvalidParam(msg) => "invalid parameter: " + msg
    InsufficientData(need~, got~) =>
      "insufficient data: need " + need.to_string() + ", got " + got.to_string()
    ShapeMismatch(msg) => "shape mismatch: " + msg
    NotConverged(iters~) =>
      "did not converge in " + iters.to_string() + " iterations"
    SingularMatrix(msg) => "singular matrix: " + msg
    ColumnError(msg) => "column error: " + msg
  }
}

///|
/// Maps a `Refused` error to the shared `@moonward.ErrorClass` taxonomy.
pub fn Refused::error_class(self : Refused) -> @moonward.ErrorClass {
  match self {
    InvalidParam(_)
    | InsufficientData(..)
    | ShapeMismatch(_)
    | ColumnError(_) => @moonward.ErrorClass::Refused
    NotConverged(..) => @moonward.ErrorClass::Exceeded
    SingularMatrix(_) => @moonward.ErrorClass::Broken
  }
}

///|
pub impl @moonward.ErrorClassified for Refused with fn error_class(self) {
  self.error_class()
}

///|
/// Alternative hypothesis direction for statistical tests and intervals.
#derive(Eq, @debug.Debug)
pub(all) enum Alternative {
  TwoSided
  Less
  Greater
}

///|
/// Confidence interval estimate `[lower, upper]` at `level` in `(0, 1)`.
#derive(Eq, @debug.Debug)
pub(all) struct ConfInt {
  lower : Double
  upper : Double
  level : Double
  estimate : Double
}

///|
/// Standardized hypothesis test result returned across parametric and non-parametric tests.
#derive(Eq, @debug.Debug)
pub(all) struct TestResult {
  test_name : String
  stat : Double
  p_value : Double
  df : Double?
  ci : ConfInt?
  effect : Double?
}

///|
/// Open contract for continuous probability distributions (built-in or user-defined).
pub(open) trait ContinuousDist {
  fn pdf(Self, Double) -> Double
  fn log_pdf(Self, Double) -> Double
  fn cdf(Self, Double) -> Double
  fn sf(Self, Double) -> Double
  fn ppf(Self, Double) -> Double raise Refused
  fn mean(Self) -> Double?
  fn variance(Self) -> Double?
}

///|
/// Open contract for discrete probability distributions (built-in or user-defined).
pub(open) trait DiscreteDist {
  fn pmf(Self, Int32) -> Double
  fn log_pmf(Self, Int32) -> Double
  fn cdf(Self, Int32) -> Double
  fn sf(Self, Int32) -> Double
  fn ppf(Self, Double) -> Int32 raise Refused
  fn mean(Self) -> Double?
  fn variance(Self) -> Double?
}

///|
/// Open contract for multivariate probability distributions (built-in or user-defined).
pub(open) trait MultivariateDist {
  fn dim(Self) -> Int32
  fn pdf(Self, ArrayView[Double]) -> Double raise Refused
  fn log_pdf(Self, ArrayView[Double]) -> Double raise Refused
  fn mean(Self) -> Array[Double]?
  fn cov(Self) -> Array[Array[Double]]?
}

///|
/// Open GLM link function contract mapping mean `mu` to linear predictor `eta`.
pub(open) trait Link {
  fn link(Self, Double) -> Double raise Refused
  fn inv_link(Self, Double) -> Double
  fn deriv(Self, Double) -> Double raise Refused
}

///|
/// Open GLM exponential family contract defining variance, deviance, and initialization.
pub(open) trait Family {
  fn name(Self) -> String
  fn variance(Self, Double) -> Double raise Refused
  fn deviance_res(Self, Double, Double) -> Double raise Refused
  fn init_mu(Self, ArrayView[Double]) -> Array[Double] raise Refused
}
