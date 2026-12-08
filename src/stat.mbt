///|
pub using @spec {
  type Refused,
  type Alternative,
  type ConfInt,
  type TestResult,
  trait ContinuousDist,
  trait DiscreteDist,
  trait Link,
  trait Family,
  mean,
  variance,
  std,
  median,
  quantile,
  iqr,
  skewness,
  kurtosis,
  covariance,
  correlation,
  ranks,
}

///|
pub using @dist {
  type Normal,
  type StudentT,
  type ChiSquared,
  type FDist,
  type Beta,
  type Gamma,
  type Exponential,
  type Uniform,
  type LogNormal,
  type Weibull,
  type Cauchy,
  type Laplace,
  type Bernoulli,
  type Binomial,
  type Poisson,
  type Geometric,
  type NegBinomial,
  type Hypergeometric,
}

///|
pub using @infer {
  type PropMethod,
  mean_ci,
  mean_z_ci,
  mean_diff_ci,
  proportion_ci,
  variance_ci,
  cohens_d,
  hedges_g,
  glass_delta,
  cramers_v,
  eta_squared,
  omega_squared,
  power_z_test,
  sample_size_z_test,
}

///|
pub using @hyp {
  type PAdjustMethod,
  t_test_1samp,
  t_test_ind,
  t_test_paired,
  z_test_1samp,
  f_test_var,
  anova_oneway,
  chi2_gof,
  chi2_contingency,
  jarque_bera,
  ks_1samp,
  ks_2samp,
  mann_whitney_u,
  wilcoxon_signed_rank,
  kruskal_wallis,
  pearson_r,
  spearman_rho,
  kendall_tau,
  adjust_pvalues,
}

///|
pub using @resample {
  type BootMethod,
  type JackknifeResult,
  bootstrap_ci,
  jackknife,
  permutation_test,
}

///|
pub using @glm {
  type CovType,
  type LinearFit,
  type GlmFit,
  type Gaussian,
  type BinomialFamily,
  type PoissonFamily,
  type GammaFamily,
  type IdentityLink,
  type LogLink,
  type LogitLink,
  type InverseLink,
  type ProbitLink,
  ols,
  wls,
  fit_glm,
  ols_df,
  glm_df,
}

///|
pub using @ts {
  type DecomposeKind,
  type DecomposeResult,
  type EtsFit,
  type ArFit,
  type ArimaFit,
  diff,
  acf,
  pacf,
  ljung_box,
  decompose,
  ses,
  holt,
  fit_ar,
  fit_arima,
  adf_test,
}
