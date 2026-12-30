#!/usr/bin/env python3
"""Generate docs/api.html from pkg.generated.mbti files and /// source comments.

The generator also fills the small set of changing figures used by the static
pages (`<!--gen:name-->value<!--/gen-->`): the module version, package count,
distribution counts, and the number of public declarations in the API.
"""

import html
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DOCS = ROOT / "docs"
SRC = ROOT / "src"

PACKAGES = [
    ("moonstat", SRC, "moonstat",
     "Root facade that re-exports the main statistical API, distributions, tests, models, and time-series tools."),
    ("moonstat/spec", SRC / "spec", "spec",
     "Shared refusal errors, result records, open distribution/family/link traits, and descriptive statistics."),
    ("moonstat/dist", SRC / "dist", "dist",
     "Twenty-four continuous, ten discrete, and seven multivariate distributions with density, distribution, quantile, MLE, and sampling methods."),
    ("moonstat/infer", SRC / "infer", "infer",
     "Confidence intervals, standardized effect sizes, power, and sample-size planning."),
    ("moonstat/hyp", SRC / "hyp", "hyp",
     "Parametric, categorical, goodness-of-fit, and rank-based hypothesis tests with multiplicity adjustment."),
    ("moonstat/resample", SRC / "resample", "resample",
     "Bootstrap confidence intervals, jackknife estimates, and permutation tests."),
    ("moonstat/glm", SRC / "glm", "glm",
     "Ordinary and weighted least squares, robust covariance estimators, and IRLS generalized linear models."),
    ("moonstat/ts", SRC / "ts", "ts",
     "Autocorrelation, LOESS STL/MSTL decomposition, ETS, AR/ARIMA/SARIMAX, VAR, GARCH volatility, PELT changepoints, and unit-root testing."),
    ("moonstat/bayes", SRC / "bayes", "bayes",
     "Open LogPosterior contract, multi-chain NUTS HMC, ADVI variational inference, and ArviZ-style convergence/PSIS-LOO diagnostics."),
    ("moonstat/causal", SRC / "causal", "causal",
     "Causal inference estimators: IPW, AIPW, DoubleML (PLR/IRM), Diff-in-Diff, event study, 2SLS instrumental variables, and sharp RDD."),
    ("moonstat/metrics", SRC / "metrics", "metrics",
     "Regression, classification, calibration, ranking, link-prediction, survival concordance, and IQM evaluation metrics."),
    ("moonstat/laws", SRC / "laws", "laws",
     "Executable specification functions checked by the formal proof pipeline."),
]

PKG_DESC = {name: desc for name, _, _, desc in PACKAGES}
SHORT_TO_PKG = {short: name for name, _, short, _ in PACKAGES}

ALIAS = {
    "spec": "moonbitstack/moonstat/spec",
    "dist": "moonbitstack/moonstat/dist",
    "infer": "moonbitstack/moonstat/infer",
    "hyp": "moonbitstack/moonstat/hyp",
    "resample": "moonbitstack/moonstat/resample",
    "glm": "moonbitstack/moonstat/glm",
    "ts": "moonbitstack/moonstat/ts",
    "bayes": "moonbitstack/moonstat/bayes",
    "causal": "moonbitstack/moonstat/causal",
    "metrics": "moonbitstack/moonstat/metrics",
}

DIST_TYPES = {
    "Normal": "Normal (Gaussian) distribution with location `mu` and standard deviation `sigma > 0`.",
    "StudentT": "Student's t distribution with degrees of freedom `df > 0`.",
    "ChiSquared": "Chi-squared distribution with `df > 0` degrees of freedom.",
    "FDist": "F distribution with numerator degrees of freedom `dfn > 0` and denominator `dfd > 0`.",
    "Beta": "Beta distribution on `[0, 1]` with shape parameters `alpha > 0` and `beta > 0`.",
    "Gamma": "Gamma distribution with shape `k > 0` and rate parameter `rate > 0`.",
    "Exponential": "Exponential distribution with rate `lambda > 0`.",
    "Uniform": "Continuous uniform distribution on the interval `[a, b]` with `a < b`.",
    "LogNormal": "Log-normal distribution whose logarithm is normal with location `mu` and scale `sigma > 0`.",
    "Weibull": "Weibull distribution with shape `k > 0` and scale `lambda > 0`.",
    "Cauchy": "Cauchy distribution with location `loc` and scale `scale > 0`.",
    "Laplace": "Laplace (double exponential) distribution with location `loc` and scale `scale > 0`.",
    "Bernoulli": "Bernoulli distribution on `{0, 1}` with success probability `p` in `[0, 1]`.",
    "Binomial": "Binomial count distribution with `n >= 0` trials and success probability `p` in `[0, 1]`.",
    "Poisson": "Poisson count distribution with rate `lambda > 0`.",
    "Geometric": "Geometric distribution counting trials `k >= 1` until the first success with probability `p` in `(0, 1]`.",
    "NegBinomial": "Negative binomial distribution counting failures `k >= 0` before `r > 0` successes.",
    "Hypergeometric": "Hypergeometric distribution for `draws` draws without replacement from a population of `total` containing `good` successes.",
}

PARAM_DOCS = {
    "Normal": {"mu": "Mean of the distribution.", "sigma": "Standard deviation; must be strictly positive."},
    "StudentT": {"df": "Degrees of freedom; must be strictly positive."},
    "ChiSquared": {"df": "Degrees of freedom; must be strictly positive."},
    "FDist": {"dfn": "Numerator degrees of freedom; must be positive.", "dfd": "Denominator degrees of freedom; must be positive."},
    "Beta": {"alpha": "First shape parameter; must be positive.", "beta": "Second shape parameter; must be positive."},
    "Gamma": {"k": "Shape parameter; must be positive.", "shape": "Shape parameter; must be positive.", "rate": "Rate parameter; must be positive."},
    "Exponential": {"rate": "Rate parameter; must be positive."},
    "Uniform": {"a": "Lower support endpoint.", "b": "Upper support endpoint; must exceed `a`."},
    "LogNormal": {"mu": "Location of the underlying normal distribution.", "sigma": "Standard deviation of the underlying normal; must be positive."},
    "Weibull": {"k": "Shape parameter; must be positive.", "scale": "Scale parameter; must be positive."},
    "Cauchy": {"loc": "Location of the peak.", "scale": "Half-width at half-maximum; must be positive."},
    "Laplace": {"loc": "Location of the peak.", "scale": "Scale parameter; must be positive."},
    "Bernoulli": {"p": "Success probability in `[0, 1]`."},
    "Binomial": {"n": "Number of trials; must be non-negative.", "p": "Success probability in `[0, 1]`."},
    "Poisson": {"lam": "Mean rate; must be positive."},
    "Geometric": {"p": "Success probability in `(0, 1]`."},
    "NegBinomial": {"r": "Number of successes; must be positive.", "p": "Success probability in `(0, 1)`."},
    "Hypergeometric": {"total": "Population size.", "good": "Number of success items in the population.", "draws": "Number of items drawn without replacement."},
}

CONT_DIST_TYPES = [
    "Normal", "TruncNormal", "HalfNormal", "SkewNormal", "StudentT", "ChiSquared",
    "FDist", "Beta", "Gamma", "InvGamma", "InvGaussian", "Exponential", "Uniform",
    "LogNormal", "Weibull", "Cauchy", "HalfCauchy", "Laplace", "Logistic",
    "Rayleigh", "Gumbel", "Pareto", "GenExtreme", "VonMises",
]
DISC_DIST_TYPES = [
    "Bernoulli", "Binomial", "BetaBinomial", "Poisson", "ZeroPoisson",
    "Geometric", "NegBinomial", "Hypergeometric", "Zipf", "CategoricalDist",
]

TYPE_DOCS = {
    **DIST_TYPES,
    "Refused": "Refusal error returned when inputs violate a statistical precondition or a numerical routine fails to converge.",
    "Alternative": "Direction of a one- or two-sided hypothesis test.",
    "ConfInt": "Confidence interval result holding bounds, confidence level, and point estimate.",
    "TestResult": "Hypothesis test result with test name, statistic, p-value, and optional degrees of freedom, interval, and effect size.",
    "ContinuousDist": "Open trait for continuous probability distributions: density, distribution, quantile, and moments.",
    "DiscreteDist": "Open trait for integer-valued probability distributions: mass, distribution, quantile, and moments.",
    "Family": "Open trait for exponential-family variance and deviance functions used by generalized linear models.",
    "Link": "Open trait for GLM link functions mapping the mean to the linear predictor.",
    "PropMethod": "Interval construction method for binomial proportions.",
    "PAdjustMethod": "Multiple-comparison adjustment strategy for p-values.",
    "BootMethod": "Bootstrap confidence-interval construction method.",
    "JackknifeResult": "Leave-one-out jackknife estimate with bias, standard error, and per-observation estimates.",
    "CovType": "Covariance estimator used for regression standard errors.",
    "Gaussian": "Gaussian family with identity variance `1` for ordinary least squares through the GLM interface.",
    "BinomialFamily": "Binomial GLM family for proportions and binary responses, typically paired with `LogitLink` or `ProbitLink`.",
    "PoissonFamily": "Poisson GLM family for counts, typically paired with `LogLink`.",
    "GammaFamily": "Gamma GLM family for positive continuous responses, typically paired with `InverseLink` or `LogLink`.",
    "IdentityLink": "Identity link `g(mu) = mu` with inverse `g^-1(eta) = eta`.",
    "LogLink": "Log link `g(mu) = ln(mu)` with inverse `exp(eta)`.",
    "LogitLink": "Logit link `g(mu) = ln(mu / (1 - mu))` with logistic inverse.",
    "ProbitLink": "Probit link using the standard normal quantile with normal CDF inverse.",
    "InverseLink": "Inverse link `g(mu) = 1 / mu` with reciprocal inverse.",
    "LinearFit": "Least-squares regression fit with coefficients, standard errors, tests, fitted values, residuals, and information criteria.",
    "GlmFit": "Iteratively reweighted least-squares GLM fit with coefficients, standard errors, tests, fitted means, deviance, AIC, and convergence status.",
    "DecomposeKind": "Seasonal decomposition model: additive or multiplicative.",
    "DecomposeResult": "Classical seasonal decomposition components: trend, seasonal pattern, and residuals.",
    "ArFit": "Fitted autoregressive model with intercept, AR coefficients, residuals, innovation variance, and history for forecasting.",
    "ArimaFit": "Integrated autoregressive model holding differencing order, AR fit, and the tail of the original series.",
    "EtsFit": "Exponential-smoothing state with level, trend, seasonal components, fitted values, and sum of squared errors.",
}

METHOD_TYPES = {
    "pdf": "Evaluates the probability density at `x`.",
    "log_pdf": "Evaluates the log probability density at `x`.",
    "cdf": "Evaluates the cumulative distribution function at `x`.",
    "sf": "Evaluates the survival function `1 - cdf(x)`.",
    "ppf": "Evaluates the inverse distribution (quantile) at probability `q`.",
    "pmf": "Evaluates the probability mass at integer `k`.",
    "log_pmf": "Evaluates the log probability mass at integer `k`.",
    "mean": "Returns the analytic expectation, or `None` when it is undefined.",
    "variance": "Returns the analytic variance, or `None` when it is undefined.",
    "sample": "Draws one variate using the supplied random-number generator.",
    "sample_n": "Draws `n` independent variates into a new array.",
    "mle": "Fits the distribution parameters by maximum likelihood from observed data.",
    "dim": "Returns the dimension of the distribution.",
    "cov": "Returns the analytic covariance matrix, or `None` when undefined.",
    "log_pdf_diag": "Evaluates the unnormalized log density over the Cholesky factor diagonal.",
    "sample_corr": "Samples a random positive-definite correlation matrix.",
    "forecast_var": "Forecasts future conditional variance steps.",
    "error_class": "Maps this error to the shared `@moonward.ErrorClass` taxonomy.",
    "resolve": "Resolves configuration across `Preset < Config < Flat` layers using `@moonknob.Merge`.",
    "default": "Returns the default preset value.",
    "new": "Constructs a new value with validated parameters.",
}

FIELD_DOCS = {
    "ConfInt.lower": "Lower bound of the interval.",
    "ConfInt.upper": "Upper bound of the interval.",
    "ConfInt.level": "Confidence level, between 0 and 1.",
    "ConfInt.estimate": "Point estimate around which the interval is built.",
    "TestResult.test_name": "Identifier of the test that produced this result.",
    "TestResult.stat": "Value of the test statistic.",
    "TestResult.p_value": "Probability of a result at least as extreme under the null hypothesis.",
    "TestResult.df": "Degrees of freedom when the reference distribution requires them.",
    "TestResult.ci": "Companion confidence interval when the test defines one.",
    "TestResult.effect": "Standardized effect size when the test reports one.",
    "Alternative.TwoSided": "Reject for large absolute statistic values in either direction.",
    "Alternative.Less": "Reject for small statistic values in the lower tail.",
    "Alternative.Greater": "Reject for large statistic values in the upper tail.",
    "PropMethod.Wilson": "Wilson score interval with better coverage near 0 and 1.",
    "PropMethod.ClopperPearson": "Exact Clopper-Pearson interval based on the beta distribution.",
    "PropMethod.Wald": "Classical normal-approximation Wald interval.",
    "PAdjustMethod.Bonferroni": "Multiply p-values by the number of tests and truncate at 1.",
    "PAdjustMethod.Holm": "Step-down Holm-Bonferroni procedure controlling family-wise error.",
    "PAdjustMethod.BhFdr": "Benjamini-Hochberg step-up procedure controlling false discovery rate.",
    "BootMethod.Percentile": "Percentile interval from the bootstrap distribution quantiles.",
    "BootMethod.Basic": "Reverse-percentile (basic) interval using reflected bootstrap quantiles.",
    "BootMethod.Bca": "Bias-corrected and accelerated interval using jackknife acceleration.",
    "CovType.NonRobust": "Classical homoskedastic ordinary least-squares covariance.",
    "CovType.HC0": "White heteroskedasticity-consistent sandwich covariance without small-sample correction.",
    "CovType.HC1": "HC0 with the `n / (n - k)` degrees-of-freedom correction.",
    "CovType.HC3": "Leverage-weighted HC3 covariance for stronger leverage adjustment.",
    "JackknifeResult.estimate": "Point estimate computed on the full sample.",
    "JackknifeResult.bias": "Jackknife estimate of bias.",
    "JackknifeResult.se": "Jackknife standard error.",
    "JackknifeResult.leave_one_out": "Statistic values with each observation removed in turn.",
    "LinearFit.params": "Estimated regression coefficients in column order.",
    "LinearFit.se": "Standard errors of the coefficients.",
    "LinearFit.t_stats": "Coefficient estimates divided by their standard errors.",
    "LinearFit.p_values": "Two-sided p-values for each coefficient.",
    "LinearFit.fitted": "Fitted values for the training rows.",
    "LinearFit.residuals": "Observed minus fitted values.",
    "LinearFit.r2": "Coefficient of determination.",
    "LinearFit.r2_adj": "Adjusted coefficient of determination.",
    "LinearFit.aic": "Akaike information criterion of the fit.",
    "LinearFit.bic": "Bayesian information criterion of the fit.",
    "LinearFit.df_resid": "Residual degrees of freedom.",
    "GlmFit.params": "Estimated coefficients on the link scale.",
    "GlmFit.se": "Standard errors of the coefficients.",
    "GlmFit.z_stats": "Coefficient estimates divided by their standard errors.",
    "GlmFit.p_values": "Two-sided Wald p-values for each coefficient.",
    "GlmFit.fitted": "Fitted mean responses on the data scale.",
    "GlmFit.deviance": "Residual deviance of the fitted model.",
    "GlmFit.aic": "Akaike information criterion of the fit.",
    "GlmFit.converged": "Whether IRLS met the convergence tolerance.",
    "GlmFit.iters": "Number of IRLS iterations performed.",
    "DecomposeKind.Additive": "Additive model: series = trend + seasonal + residual.",
    "DecomposeKind.Multiplicative": "Multiplicative model: series = trend * seasonal * residual.",
    "DecomposeResult.trend": "Smoothed trend component with `None` at the edges.",
    "DecomposeResult.seasonal": "Repeating seasonal component indexed modulo the period.",
    "DecomposeResult.resid": "Remainder after removing trend and seasonal components.",
    "ArFit.intercept": "Estimated intercept.",
    "ArFit.ar": "Estimated autoregressive coefficients.",
    "ArFit.fitted": "One-step-ahead fitted values over the estimation window.",
    "ArFit.residuals": "Innovation residuals over the estimation window.",
    "ArFit.sigma2": "Estimated innovation variance.",
    "ArFit.history": "Observed observations retained for recursive forecasts.",
    "ArimaFit.d": "Number of first differences applied before the AR fit.",
    "ArimaFit.ar_fit": "Underlying autoregressive fit on the differenced series.",
    "ArimaFit.raw_tail": "Last `d` observations of the original series for integration.",
    "EtsFit.level": "Final level state.",
    "EtsFit.trend": "Final trend state.",
    "EtsFit.seasonal": "Final seasonal component vector.",
    "EtsFit.fitted": "In-sample fitted values.",
    "EtsFit.sse": "Sum of squared one-step forecast errors.",
    "Refused.InvalidParam": "A parameter is outside its valid domain; the message names the constraint.",
    "Refused.InsufficientData": "The sample has fewer observations than the routine requires.",
    "Refused.ShapeMismatch": "Input arrays, matrices, or column selections have incompatible shapes.",
    "Refused.NotConverged": "An iterative solver exhausted its iteration budget before reaching tolerance.",
    "Refused.SingularMatrix": "A design matrix or covariance system is rank deficient or singular.",
    "Refused.ColumnError": "A data-frame column is missing or has an incompatible type.",
}

FN_DOCS = {
    "check_finite_array": "Validates that an array has at least `min_len` entries and that every entry is finite; raises `Refused` otherwise.",
    "check_level": "Validates that a confidence level lies strictly between 0 and 1; raises `Refused::InvalidParam` otherwise.",
    "sorted_copy": "Returns a new array containing the observations in ascending order.",
    "mean": "Arithmetic mean of the observations; requires at least one finite value.",
    "variance": "Sample variance of the observations; `ddof` selects the divisor `n - ddof` (default 1).",
    "std": "Sample standard deviation, the square root of `variance` with the same `ddof` correction.",
    "median": "Median of the observations (the 0.5 quantile) using linear interpolation for even sample sizes.",
    "quantile": "Linear-interpolated sample quantile at probability `q` in `[0, 1]`.",
    "iqr": "Interquartile range, `quantile(0.75) - quantile(0.25)`.",
    "skewness": "Sample skewness, the third standardized central moment of the observations.",
    "kurtosis": "Excess kurtosis, the fourth standardized central moment minus 3.",
    "covariance": "Sample covariance of two equal-length series with optional `ddof` correction.",
    "correlation": "Pearson product-moment correlation coefficient of two equal-length series.",
    "ranks": "One-based average ranks with tie averaging.",
    "Refused::message": "Returns a human-readable explanation of this refusal reason.",
    "mean_ci": "Student-t confidence interval for the population mean at the requested confidence level.",
    "mean_z_ci": "Normal (z) confidence interval for the mean when the population standard deviation `sigma` is known.",
    "mean_diff_ci": "Confidence interval for the difference of two means; Welch by default, pooled when `equal_var` is true.",
    "variance_ci": "Chi-square confidence interval for the population variance of normal data.",
    "proportion_ci": "Confidence interval for a binomial proportion using Wilson, Clopper-Pearson, or Wald construction.",
    "cohens_d": "Cohen's d standardized mean difference using the pooled standard deviation.",
    "hedges_g": "Hedges' g small-sample bias-corrected standardized mean difference.",
    "glass_delta": "Glass's delta standardized mean difference using only the second sample's standard deviation.",
    "cramers_v": "Cramer's V effect size for a contingency table from chi-square, sample size, and dimensions.",
    "eta_squared": "Eta-squared effect size from a test statistic and its degrees of freedom.",
    "omega_squared": "Omega-squared effect size for ANOVA from sums of squares and degrees of freedom.",
    "power_z_test": "Statistical power of a one- or two-sided z test for an effect size, sample size, and alpha.",
    "sample_size_z_test": "Minimum sample size required to reach the requested power in a z test.",
    "t_test_1samp": "One-sample Student-t test of the sample mean against `popmean`.",
    "t_test_ind": "Two-sample t test of equal means; Welch's correction by default, pooled variance when `equal_var` is true.",
    "t_test_paired": "Paired t test on matched observations, equivalent to a one-sample test of the differences.",
    "z_test_1samp": "One-sample z test using the supplied population standard deviation `sigma`.",
    "f_test_var": "F test comparing the variances of two independent samples.",
    "chi2_gof": "Chi-square goodness-of-fit test for observed counts against equal or supplied expected counts.",
    "chi2_contingency": "Pearson chi-square test of independence on a contingency table with optional Yates correction.",
    "jarque_bera": "Jarque-Bera omnibus test of normality based on sample skewness and kurtosis.",
    "ks_1samp": "One-sample Kolmogorov-Smirnov test against a continuous distribution.",
    "ks_2samp": "Two-sample Kolmogorov-Smirnov test comparing two empirical distributions.",
    "mann_whitney_u": "Mann-Whitney U (Wilcoxon rank-sum) test for two independent samples.",
    "wilcoxon_signed_rank": "Wilcoxon signed-rank test for paired observations or a single sample against zero.",
    "kruskal_wallis": "Kruskal-Wallis rank test for equality of location across two or more groups.",
    "anova_oneway": "One-way analysis of variance for equality of means across groups.",
    "pearson_r": "Significance test for Pearson correlation between two series.",
    "spearman_rho": "Spearman rank correlation test between two series.",
    "kendall_tau": "Kendall's tau rank correlation test between two series.",
    "adjust_pvalues": "Multiplicity adjustment for p-values using Bonferroni, Holm, or Benjamini-Hochberg FDR.",
    "bootstrap_ci": "Bootstrap confidence interval for a statistic using percentile, basic, or BCa resampling.",
    "jackknife": "Leave-one-out jackknife estimate with bias and standard error for a supplied statistic.",
    "permutation_test": "Permutation test for a supplied two-sample statistic under label exchange.",
    "ols": "Ordinary least squares regression with classical or HC0/HC1/HC3 robust standard errors.",
    "wls": "Weighted least squares regression with an optional robust covariance estimator.",
    "fit_glm": "Fits a generalized linear model by iteratively reweighted least squares for any family and link.",
    "ols_df": "Ordinary least squares on a `DataFrame`, selecting response and predictor columns by name.",
    "glm_df": "Generalized linear model on a `DataFrame` with the given family and link.",
    "ols_hac": "Ordinary least squares with Newey-West HAC autocorrelation-robust standard errors.",
    "wls_hac": "Weighted least squares with Newey-West HAC autocorrelation-robust standard errors.",
    "ols_clustered": "Ordinary least squares with cluster-robust sandwich standard errors.",
    "wls_clustered": "Weighted least squares with cluster-robust sandwich standard errors.",
    "fit_lmm": "Fits a linear mixed-effects model with random intercept/slopes via EM REML/ML estimation.",
    "wasserstein_1d": "Exact 1D Earth Mover's (Wasserstein-1) distance between two empirical samples.",
    "mmd_rbf": "Squared Maximum Mean Discrepancy (MMD^2) using an RBF kernel.",
    "log_rank_weighted": "Fleming-Harrington `G^{rho, gamma}` weighted two-sample log-rank survival test.",
    "shapiro_wilk": "Shapiro-Wilk test of normality (Royston 1995 approximation).",
    "anderson_darling": "Anderson-Darling test of normality with Stephens modified p-value.",
    "levene_test": "Levene / Brown-Forsythe test for equality of variances across groups.",
    "friedman_test": "Friedman non-parametric repeated-measures rank test across blocks.",
    "mcnemar_test": "McNemar's test for paired binary discordant counts (exact binomial or chi-square).",
    "fisher_exact": "Exact Fisher test for a 2x2 contingency table returning odds ratio and hypergeometric p-value.",
    "tost_ind": "Two One-Sided Tests (TOST) equivalence test for two independent samples.",
    "noncentral_t_cdf": "Exact CDF of the noncentral Student's t distribution.",
    "noncentral_f_cdf": "Exact CDF of the noncentral F distribution.",
    "power_t_test": "Exact statistical power of a Student's t-test via the noncentral t distribution.",
    "sample_size_t_test": "Minimum sample size achieving target power in an exact Student's t-test.",
    "power_anova_oneway": "Exact statistical power of a balanced one-way ANOVA F-test.",
    "power_proportion_2samp": "Normal-approximation statistical power for a two-sample proportion test.",
    "kpss_test": "KPSS stationarity test with Newey-West Bartlett long-run variance.",
    "holt_winters": "Triple exponential smoothing (Holt-Winters) with optional damped trend.",
    "fit_sarimax": "Fits a seasonal ARIMA model with optional exogenous regressors (`SARIMAX`).",
    "kalman_filter": "Forward linear Gaussian Kalman filter returning filtered states and log-likelihood.",
    "kalman_smooth": "Forward Kalman filter followed by Rauch-Tung-Striebel backward smoothing.",
    "auto_arima": "Automatic ARIMA order selection minimizing AICc, AIC, or BIC.",
    "coint_test": "Engle-Granger two-step residual ADF cointegration test.",
    "granger_causality": "Granger causality F-test comparing restricted and unrestricted lagged regressions.",
    "integrated_brier_score": "Inverse-probability-of-censoring weighted (IPCW) Integrated Brier Score.",
    "probability_of_improvement": "Mann-Whitney U probability of improvement `P(X > Y) + 0.5 * P(X == Y)`.",
    "probability_of_improvement_tasks": "Task-averaged probability of improvement across benchmark matrices.",
    "optimality_gap": "Mean shortfall below a target score threshold (`rliable`).",
    "adjusted_rand_index": "Adjusted Rand Index (Hubert & Arabie) matching `scikit-learn`.",
    "normalized_mutual_info": "Normalized Mutual Information matching `scikit-learn`.",
    "adjusted_mutual_info": "Chance-corrected Adjusted Mutual Information matching `scikit-learn`.",
    "v_measure_score": "Homogeneity, completeness, and harmonic V-measure score matching `scikit-learn`.",
    "fowlkes_mallows": "Fowlkes-Mallows index (geometric mean of pairwise precision and recall).",
    "fleiss_kappa": "Fleiss' kappa for multi-rater nominal agreement.",
    "diebold_mariano": "Diebold-Mariano test comparing predictive accuracy of two forecast error series.",
    "acf": "Sample autocorrelation function up to `nlags` lags.",
    "pacf": "Sample partial autocorrelation function up to `nlags` lags.",
    "ljung_box": "Ljung-Box portmanteau test for autocorrelation up to `lags` lags.",
    "diff": "Repeated first differences of a series, `order` times.",
    "decompose": "Classical additive or multiplicative seasonal decomposition with a moving-average trend.",
    "ses": "Simple exponential smoothing fitted by least squares.",
    "holt": "Holt linear-trend exponential smoothing fitted by least squares.",
    "fit_ar": "Maximum-likelihood autoregressive model of order `p` with intercept.",
    "fit_arima": "Fits an ARIMA(p, d, 0) model by differencing `d` times and fitting an autoregressive model.",
    "adf_test": "Augmented Dickey-Fuller unit-root test with the selected maximum lag.",
    "bonferroni_alpha_non_increasing": "Specification: the Bonferroni-adjusted alpha does not increase with the number of comparisons.",
    "bootstrap_sample_count_bounded": "Specification: the bootstrap resample count stays within the configured bound.",
    "confidence_interval_ordered": "Specification: a confidence interval keeps its lower bound at or below its upper bound.",
    "degrees_of_freedom_positive": "Specification: residual degrees of freedom remain positive for a valid design.",
    "confusion_total_conserved": "Specification: confusion-matrix cell counts sum to the total sample count.",
    "iqm_trim_bounds": "Specification: the 25% interquartile trim keeps between two and `n` observations.",
    "survival_at_risk_monotone": "Specification: remaining subjects at risk after observed events stay non-negative and conserved.",
    "mse": "Mean squared error between observed and predicted arrays.",
    "rmse": "Root mean squared error between observed and predicted arrays.",
    "mae": "Mean absolute error between observed and predicted arrays.",
    "mape": "Mean absolute percentage error guarding zero denominators with `eps`.",
    "huber_loss": "Mean Huber loss transitioning from quadratic to linear at `delta`.",
    "pinball_loss": "Mean quantile (pinball) loss for target quantile in `(0, 1)`.",
    "r2_score": "Coefficient of determination (R-squared) between observed and predicted values.",
    "mse_nd": "Mean squared error over two matching `NDArray` tensors.",
    "r2_nd": "Coefficient of determination (R-squared) over two matching `NDArray` tensors.",
    "confusion_matrix": "Confusion matrix over sorted distinct class labels (`rows = true`, `cols = pred`).",
    "accuracy": "Fraction of exact label matches between `y_true` and `y_pred`.",
    "precision": "Classification precision with `Binary`, `Macro`, `Micro`, or `Weighted` averaging.",
    "recall": "Classification recall with `Binary`, `Macro`, `Micro`, or `Weighted` averaging.",
    "f1_score": "Classification F1 score with `Binary`, `Macro`, `Micro`, or `Weighted` averaging.",
    "roc_auc_binary": "Exact binary ROC-AUC using average-rank Mann-Whitney U equivalence with tie handling.",
    "roc_auc_multiclass": "Macro-averaged multi-class ROC-AUC using One-vs-Rest or One-vs-One.",
    "pr_auc": "Average precision (step-integrated precision-recall AUC) for binary labels.",
    "log_loss": "Binary or multi-class cross-entropy log loss clipping probabilities to `[eps, 1 - eps]`.",
    "brier_score": "Binary Brier score (mean squared error of predicted probabilities against `{0, 1}`).",
    "ece": "Expected calibration error across equal-width confidence bins in `[0, 1]`.",
    "mcc": "Matthews correlation coefficient for binary and multi-class confusion matrices.",
    "cohen_kappa": "Cohen's kappa inter-rater agreement statistic adjusted for chance.",
    "top_k_accuracy": "Fraction of samples whose true label falls within the top `k` scored classes.",
    "ndcg_at_k": "Normalized Discounted Cumulative Gain at cutoff `k` with linear or exponential gain.",
    "map_at_k": "Mean Average Precision at cutoff `k` across ranked queries.",
    "mrr": "Mean Reciprocal Rank across ranked queries.",
    "hits_at_k": "Fraction of 1-based positive target ranks at or below `k`.",
    "concordance_index": "Harrell's concordance index (C-index) for right-censored survival risk scores.",
    "iqm": "Interquartile mean (25%-trimmed mean) over finite scores.",
    "iqm_bootstrap_ci": "Stratified bootstrap confidence interval for `iqm` across `[tasks][runs]` matrices.",
    "log_rank_test": "Two-sample Mantel-Haenszel log-rank test comparing right-censored survival curves.",
    "psi": "Population Stability Index measuring quantile-binned distribution drift.",
    "js_divergence": "Symmetric Jensen-Shannon divergence between two non-negative discrete distributions.",
    "kaplan_meier": "Non-parametric Kaplan-Meier survival curve with Greenwood standard errors.",
    "nelson_aalen": "Non-parametric Nelson-Aalen cumulative hazard estimate with Aalen standard errors.",
    "fit_cox_ph": "Cox proportional hazards regression fitted via Breslow partial-likelihood Newton-Raphson.",
    "fit_weibull_aft": "Right-censored Weibull AFT regression fitted via globally concave MLE.",
    "Gaussian::new": "Constructs the Gaussian GLM family with identity variance.",
    "BinomialFamily::new": "Constructs the binomial GLM family.",
    "PoissonFamily::new": "Constructs the Poisson GLM family.",
    "GammaFamily::new": "Constructs the gamma GLM family.",
    "IdentityLink::new": "Constructs the identity link.",
    "LogLink::new": "Constructs the log link.",
    "LogitLink::new": "Constructs the logit link.",
    "ProbitLink::new": "Constructs the probit link.",
    "InverseLink::new": "Constructs the inverse link.",
    "LinearFit::predict": "Predicts response values for new design rows using the fitted coefficients.",
    "GlmFit::predict": "Predicts mean responses for new design rows using the fitted coefficients and link.",
    "ArFit::forecast": "Forecasts future values recursively from the fitted AR model and its history.",
    "ArimaFit::forecast": "Forecasts the integrated series by forecasting differences and restoring the level.",
    "EtsFit::forecast": "Forecasts future values from the final level, trend, and seasonal states.",
}


def esc(text):
    return html.escape(text, quote=False)


def md_inline(text):
    out = esc(text)
    out = re.sub(r"`([^`]+)`", r"<code>\1</code>", out)
    out = re.sub(r"\*\*([^*]+)\*\*", r"<strong>\1</strong>", out)
    return out


def collect_source_docs(pkg_dir):
    docs = {}
    decl_re = re.compile(
        r"^pub(?:\([^)]*\))?\s+(?:fn(?:\[[^\]]*\])?\s+([A-Za-z0-9_:]+)|(?:struct|enum|suberror|trait)\s+([A-Za-z0-9_]+)|using\s+@\w+\s*\{\s*(?:type|trait)\s+([A-Za-z0-9_]+)|let\s+([A-Za-z0-9_]+))"
    )
    for path in sorted(pkg_dir.glob("*.mbt")):
        if path.name.endswith("_test.mbt") or path.name.endswith("_wbtest.mbt"):
            continue
        pending = []
        for raw in path.read_text(encoding="utf-8").splitlines():
            line = raw.strip()
            if line.startswith("///"):
                content = line[3:].strip()
                if content and content != "|":
                    pending.append(content)
                continue
            if not line:
                pending = []
                continue
            if line.startswith("#"):
                continue
            m = decl_re.match(line)
            if m and pending:
                name = next(g for g in m.groups() if g)
                prefix = line.split()[0] if line.startswith("pub(") else "pub"
                if line.startswith("pub fn") or re.match(r"^pub(?:\([^)]*\))?\s+fn", line):
                    key = "fn:" + name
                elif re.search(r"\b(struct|enum|suberror)\b", line.split("{")[0]):
                    key = "type:" + name
                elif re.search(r"\btrait\b", line.split("{")[0]):
                    key = "trait:" + name
                else:
                    key = "let:" + name
                docs.setdefault(key, " ".join(pending))
            pending = []
    return docs


def parse_mbti(text, pkg_name, short):
    lines = text.splitlines()
    raw = []
    section = None
    i = 0
    derive = []
    while i < len(lines):
        line = lines[i].strip()
        if line.startswith("// "):
            section = line[3:].strip()
            i += 1
            continue
        if not line or line.startswith("// Generated") or line.startswith("package "):
            i += 1
            continue
        if line == "import {":
            depth = 1
            i += 1
            while i < len(lines) and depth > 0:
                depth += lines[i].count("{") - lines[i].count("}")
                i += 1
            continue
        if line.startswith("import") and "{" not in line:
            i += 1
            continue
        if line.startswith("#"):
            derive.append(line)
            i += 1
            continue
        if not line.startswith("pub"):
            i += 1
            continue
        block = [line]
        i += 1
        depth = line.count("{") - line.count("}")
        while depth > 0 and i < len(lines):
            b = lines[i].strip()
            block.append(b)
            depth += b.count("{") - b.count("}")
            i += 1
        raw.append({"block": block, "derive": derive[:], "section": section or ""})
        derive = []
    return raw


def parse_decl(item, short):
    block = item["block"]
    first = block[0]
    section = item["section"]
    kind = "item"
    owner = None
    symbol = ""
    fields = []
    methods = []

    m = re.match(r"pub using @(\w+)\s*\{\s*(type|trait)\s+([A-Za-z0-9_]+)\s*\}", first)
    if m:
        return {
            "kind": "re-export", "symbol": m.group(3), "owner": None, "alias": m.group(1),
            "member_kind": m.group(2), "signature": first, "fields": [], "methods": [],
            "section": section, "derive": item["derive"], "short": short,
        }

    m = re.match(r"pub fn(?:\[([^\]]*)\])?\s+([A-Za-z0-9_]+(?:::[A-Za-z0-9_]+)?)", first)
    if m:
        name = m.group(2)
        if "::" in name:
            owner, leaf = name.split("::", 1)
            symbol = name
            kind = "method"
        else:
            symbol = name
            kind = "function"
            if name.endswith("::message"):
                owner = name.split("::")[0]
        return {
            "kind": kind, "symbol": symbol, "owner": owner, "signature": first,
            "fields": [], "methods": [], "section": section, "derive": item["derive"],
            "short": short,
        }

    if re.match(r"pub(?:\([^)]*\))?\s+impl\b", first):
        m = re.search(r"impl\s+(.+?)\s+for\s+([A-Za-z0-9_]+)", first)
        owner = m.group(2) if m else None
        return {
            "kind": "impl", "symbol": first, "owner": owner, "signature": first,
            "fields": [], "methods": [], "section": section, "derive": item["derive"],
            "short": short,
        }

    head = first
    m = re.match(r"pub(?:\([^)]*\))?\s+(struct|enum|suberror|trait)\s+([A-Za-z0-9_]+)", head)
    if m:
        kind = m.group(1)
        symbol = m.group(2)
        body = block[1:]
        if body and body[-1] == "}":
            body = body[:-1]
        body = [b for b in body if b and b != "}"]
        if kind == "trait":
            methods = [b for b in body if b.startswith("fn ")]
        else:
            fields = body
        return {
            "kind": kind, "symbol": symbol, "owner": None, "signature": head,
            "body": "\n".join(block), "fields": fields, "methods": methods,
            "section": section, "derive": item["derive"], "short": short,
        }

    m = re.match(r"pub(?:\([^)]*\))?\s+type\s+([A-Za-z0-9_]+)", head)
    if m:
        return {
            "kind": "type", "symbol": m.group(1), "owner": None, "signature": first,
            "body": "\n".join(block), "fields": [], "methods": [],
            "section": section, "derive": item["derive"], "short": short,
        }

    m = re.match(r"pub(?:\([^)]*\))?\s+let\s+([A-Za-z0-9_]+)", head)
    if m:
        return {
            "kind": "let", "symbol": m.group(1), "owner": None, "signature": first,
            "fields": [], "methods": [], "section": section, "derive": item["derive"],
            "short": short,
        }

    return {
        "kind": "item", "symbol": first, "owner": None, "signature": first,
        "fields": [], "methods": [], "section": section, "derive": item["derive"],
        "short": short,
    }


def member_entry(line):
    m = re.match(r"([A-Za-z_][A-Za-z0-9_]*)\s*(?::\s*(.*))?", line)
    if not m:
        return line, ""
    return m.group(1), (m.group(2) or "").strip()


def describe(item, pkg_key, docs):
    short = item["short"]
    section = item["section"]
    if item["kind"] == "re-export":
        target = ALIAS.get(item["alias"], item["alias"])
        noun = "trait" if item["member_kind"] == "trait" else "type"
        return f"Root-facade re-export of {noun} `{item['symbol']}` from `{target}`."
    if item["kind"] == "impl":
        target = item.get("owner") or "its type"
        return f"Trait implementation attached to `{target}`."
    key_prefix = {"function": "fn", "method": "fn", "struct": "type", "enum": "type", "suberror": "type", "trait": "trait", "let": "let", "type": "type"}.get(item["kind"], "")
    sym = item["symbol"]
    if item["kind"] == "method":
        doc_key = "fn:" + sym
    else:
        doc_key = (key_prefix + ":" + sym) if key_prefix else ""
    if doc_key and doc_key in docs and docs[doc_key].strip():
        return docs[doc_key].strip()
    if item["kind"] in ("struct", "enum", "suberror", "trait", "type") and sym in TYPE_DOCS:
        return TYPE_DOCS[sym]
    if item["kind"] in ("function", "method"):
        if sym in FN_DOCS:
            return FN_DOCS[sym]
        if "::" in sym:
            owner, leaf = sym.split("::", 1)
            if owner in DIST_TYPES:
                if leaf == "new":
                    params = PARAM_DOCS.get(owner, {})
                    detail = "; ".join(f"`{k}`: {v}" for k, v in params.items())
                    return f"Constructs a {owner} distribution with validated parameters. {detail}".strip()
                if leaf in METHOD_TYPES:
                    return f"{METHOD_TYPES[leaf]} {DIST_TYPES[owner]}"
            if leaf in ("new",) and owner in TYPE_DOCS:
                return f"Constructs a {owner} value with default or supplied parameters."
            if leaf in METHOD_TYPES:
                return f"{METHOD_TYPES[leaf]} {TYPE_DOCS.get(owner, '')}".strip()
    if item["kind"] == "impl":
        return "Trait implementation."
    return ""


def doc_for_member(type_name, line):
    leaf, rest = member_entry(line)
    key = f"{type_name}.{leaf}"
    if key in FIELD_DOCS:
        return FIELD_DOCS[key]
    if type_name in PARAM_DOCS and leaf in PARAM_DOCS[type_name]:
        return PARAM_DOCS[type_name][leaf]
    if type_name in DIST_TYPES:
        return f"Distribution parameter `{leaf}`."
    return ""


def anchor_for(short, symbol):
    slug = re.sub(r"[^a-z0-9]+", "-", symbol.lower()).strip("-")
    return f"api-{short}-{slug}"


def method_leaf(line):
    m = re.match(r"fn\s+([A-Za-z0-9_]+)", line)
    if m:
        return m.group(1)
    return member_entry(line)[0]


def render_item(item, docs):
    sym = item["symbol"]
    desc = describe(item, "", docs)
    anchor = anchor_for(item["short"], sym)
    kind_label = {
        "function": "fn", "method": "method", "struct": "struct", "enum": "enum",
        "suberror": "error", "trait": "trait", "impl": "impl", "let": "let",
        "type": "type", "re-export": "export", "item": "item",
    }.get(item["kind"], item["kind"])
    sig = item["signature"]
    parts = [
        f'<article class="api-item api-item--{esc(item["kind"])}" id="{anchor}" data-search="{esc((sym + " " + sig + " " + desc).lower())}">',
        '<div class="api-item__sig">',
        f'<span class="api-item__kind">{kind_label}</span>',
        f"<code>{esc(sig)}</code>",
        f'<a class="anchor" href="#{anchor}" aria-label="Permalink to {esc(sym)}" title="Permalink">&para;</a>',
        "</div>",
    ]
    if desc:
        parts.append(f'<p class="api-desc">{md_inline(desc)}</p>')
    if item["kind"] in ("struct", "enum", "suberror", "trait"):
        if item["fields"]:
            parts.append('<ul class="api-fields">')
            for line in item["fields"]:
                leaf, _ = member_entry(line)
                doc = doc_for_member(sym, line)
                if item["kind"] == "enum" and not doc:
                    doc = f"Variant of `{sym}`."
                if item["kind"] == "suberror" and not doc:
                    doc = f"Refusal variant of `{sym}`."
                if not doc:
                    doc = f"Field of `{sym}`."
                parts.append(f"<li><code>{esc(line)}</code> &mdash; {md_inline(doc)}</li>")
            parts.append("</ul>")
        if item["methods"]:
            parts.append('<ul class="api-fields">')
            for line in item["methods"]:
                leaf = method_leaf(line)
                doc = METHOD_TYPES.get(leaf, f"Trait method of `{sym}`.")
                parts.append(f"<li><code>{esc(line)}</code> &mdash; {md_inline(doc)}</li>")
            parts.append("</ul>")
    if item.get("derive"):
        parts.append(f'<p class="api-desc"><span class="api-item__kind">derive</span> {esc(" ".join(item["derive"]))}</p>')
    parts.append("</article>")
    return "\n".join(parts)


def render_package(pkg, items, docs):
    name, _, short, desc = pkg
    funcs = [it for it in items if it["kind"] == "function"]
    errors = [it for it in items if it["kind"] == "suberror"]
    types = [it for it in items if it["kind"] in ("struct", "enum")]
    traits = [it for it in items if it["kind"] == "trait"]
    reexports = [it for it in items if it["kind"] == "re-export"]
    others = [it for it in items if it["kind"] in ("let", "type", "item")]
    # attach methods/impls to owners
    type_map = {}
    for it in errors + types + traits:
        it["attached"] = []
        type_map[it["symbol"]] = it
    loose = []
    for it in items:
        if it["kind"] in ("method", "impl"):
            owner = it.get("owner")
            if owner and owner in type_map:
                type_map[owner]["attached"].append(it)
            else:
                loose.append(it)
    out = []
    out.append(f'<section class="api-pkg" id="pkg-{short}" data-pkg="{name}" data-search="{esc((name + " " + desc).lower())}">')
    count = len([it for it in items if it["kind"] != "impl"])
    out.append('<div class="api-pkg__head">')
    out.append(f'<span class="path">package {esc(name)}</span>')
    out.append(f"<h2>{esc(short if short != 'moonstat' else 'moonstat (root)')}</h2>")
    out.append(f"<p>{md_inline(desc)}</p>")
    out.append("</div>")

    def group(label, entries, heading=None):
        if not entries:
            return
        out.append('<div class="api-group">')
        out.append(f'<div class="api-group__label">{label}</div>')
        if heading:
            out.append(f"<h3>{heading}</h3>")
        for it in entries:
            out.append(render_item(it, docs))
            for child in it.get("attached", []):
                out.append(render_item(child, docs))
        out.append("</div>")

    if reexports:
        out.append('<div class="api-group">')
        out.append(f'<div class="api-group__label">Re-exports &middot; {len(reexports)} items</div>')
        out.append('<div class="reexport-grid">')
        for it in reexports:
            out.append(render_item(it, docs))
        out.append("</div></div>")
    if funcs:
        group("Functions", funcs)
    if errors:
        group("Errors &amp; error types", errors)
    if types:
        out.append('<div class="api-group">')
        out.append(f'<div class="api-group__label">Types &amp; methods &middot; {len(types)} types</div>')
        for it in types:
            out.append(render_item(it, docs))
            for child in it.get("attached", []):
                out.append(render_item(child, docs))
        out.append("</div>")
    if traits:
        group("Traits", traits)
    if others:
        group("Other declarations", others)
    if loose:
        group("Additional methods", loose)
    out.append("</section>")
    return "\n".join(out)


def page_intro(pkg_count, item_count, version):
    return f"""<!DOCTYPE html>
<html lang="en" data-theme="light">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Reference &mdash; moonstat</title>
<meta name="description" content="Complete API reference for moonstat: distributions, inference, hypothesis tests, resampling, GLM, time series, and formal laws.">
<link rel="icon" href="data:image/svg+xml,%3Csvg xmlns='http://www.w3.org/2000/svg' viewBox='0 0 96 64'%3E%3Cpath d='M8 45C22 45 24 15 46 15C68 15 70 45 84 45' fill='none' stroke='%233C5488' stroke-width='8' stroke-linecap='round'/%3E%3Ccircle cx='66' cy='29' r='6' fill='%23E64B35'/%3E%3C/svg%3E">
<link rel="preconnect" href="https://fonts.googleapis.com">
<link rel="preconnect" href="https://fonts.gstatic.com" crossorigin>
<link href="https://fonts.googleapis.com/css2?family=IBM+Plex+Mono:wght@400;500;600&family=IBM+Plex+Sans:wght@400;500;600;700&family=Source+Serif+4:ital,opsz,wght@0,8..60,300..700;1,8..60,400..600&display=swap" rel="stylesheet">
<link rel="stylesheet" href="assets/theme.css">
<script src="assets/site.js" defer></script>
<script src="assets/api.js" defer></script>
</head>
<body>
<a class="skip" href="#api-main">Skip to the reference</a>
<header class="masthead">
  <div class="masthead__meta"><div class="sheet masthead__strip"><span class="journal-name">Journal of Statistical Inference</span><span class="journal-meta">Vol. 0.1 &middot; Software Article &middot; moonstat <!--gen:version-->{version}<!--/gen--></span></div></div>
  <div class="masthead__bar"><div class="sheet masthead__inner">
    <a class="brand" href="./index.html" aria-label="moonstat overview"><img src="assets/logo.svg" alt="" width="48" height="32"><span class="brand__text"><span class="brand__word">moonstat</span><span class="brand__sub">statistical inference &middot; moonbit</span></span></a>
    <nav class="mainnav" aria-label="Primary">
      <a href="./index.html"><span class="sec">&sect;1</span><span data-zh="概览">Overview</span></a>
      <a href="./guide.html"><span class="sec">&sect;2</span><span data-zh="指南">Guide</span></a>
      <a href="./api.html" aria-current="page"><span class="sec">&sect;3</span><span data-zh="参考">Reference</span></a>
      <a href="./lab.html"><span class="sec">&sect;4</span><span data-zh="图版实验台">Figure lab</span></a>
    </nav>
    <div class="tools">
      <div class="langtoggle" role="group" aria-label="Language"><button type="button" data-lang-set="en">EN</button><button type="button" data-lang-set="zh">&#20013;</button></div>
      <div class="menu">
        <button class="toolbtn" id="theme-button" type="button" aria-haspopup="true" aria-expanded="false" aria-controls="theme-panel">
          <svg viewBox="0 0 20 20" fill="none" stroke="currentColor" stroke-width="1.4" aria-hidden="true"><circle cx="10" cy="10" r="6.5"/><path d="M10 1.5v2M10 16.5v2M1.5 10h2M16.5 10h2M4 4l1.4 1.4M14.6 14.6L16 16M16 4l-1.4 1.4M5.4 14.6L4 16"/></svg>
          <span class="toolbtn__label" data-zh="阅览室">Reading room</span>
        </button>
        <div class="popover" id="theme-panel" hidden>
          <div class="popover__head"><span data-zh="阅览室">Reading room</span><small data-zh="纸色与照明">Paper &amp; lighting</small></div>
          <div class="theme-grid" role="radiogroup" aria-label="Theme">
            <button class="opt" type="button" role="radio" aria-checked="true" data-theme-opt="system"><svg viewBox="0 0 20 20" fill="none" stroke="currentColor" stroke-width="1.4" aria-hidden="true"><rect x="2.5" y="3.5" width="15" height="10" rx="1"/><path d="M7 16.5h6M10 13.5v3M6 8h8"/></svg><span><span data-zh="跟随系统">Follow system</span><small data-zh="跟随系统明暗">Match OS preference</small></span></button>
            <button class="opt" type="button" role="radio" aria-checked="false" data-theme-opt="light"><svg viewBox="0 0 20 20" fill="none" stroke="currentColor" stroke-width="1.4" aria-hidden="true"><circle cx="10" cy="10" r="3.4"/><path d="M10 2.2v1.8M10 16v1.8M2.2 10H4M16 10h1.8M4.5 4.5l1.3 1.3M14.2 14.2l1.3 1.3M15.5 4.5l-1.3 1.3M5.8 14.2l-1.3 1.3"/></svg><span><span data-zh="日间纸本">Light paper</span><small data-zh="暖色抽印纸">Warm offprint stock</small></span></button>
            <button class="opt" type="button" role="radio" aria-checked="false" data-theme-opt="dark"><svg viewBox="0 0 20 20" fill="none" stroke="currentColor" stroke-width="1.4" aria-hidden="true"><path d="M16.2 12.2A7.2 7.2 0 0 1 7.8 3.8a7.4 7.4 0 1 0 8.4 8.4z"/></svg><span><span data-zh="微缩胶片">Dark room</span><small data-zh="银盐底片阅读室">Microfilm viewer</small></span></button>
            <button class="opt" type="button" role="radio" aria-checked="false" data-theme-opt="scheduled"><svg viewBox="0 0 20 20" fill="none" stroke="currentColor" stroke-width="1.4" aria-hidden="true"><circle cx="10" cy="10" r="7"/><path d="M10 5.5V10l3 2"/></svg><span><span data-zh="时段">Scheduled</span><small data-zh="07:00–19:00 日间">07:00–19:00 light</small></span></button>
          </div>
          <div class="tzblock"><label for="tz-input"><span data-zh="时区">Time zone</span><span data-zh="用于定时换主题">for scheduled theme</span></label><div class="tzcombo"><input id="tz-input" type="text" autocomplete="off" spellcheck="false" aria-label="IANA time zone" aria-controls="tz-list"></div><ul class="tzlist scroll" id="tz-list" role="listbox" aria-label="IANA time zones"></ul></div>
        </div>
      </div>
      <a class="repo-link" href="https://github.com/moonbitstack/moonstat" target="_blank" rel="noopener"><svg viewBox="0 0 16 16" fill="currentColor" aria-hidden="true"><path d="M8 .2a8 8 0 0 0-2.5 15.6c.4.1.5-.2.5-.4v-1.5c-2.2.5-2.7-1-2.7-1-.4-.9-.9-1.1-.9-1.1-.7-.5.1-.5.1-.5.8.1 1.2.8 1.2.8.7 1.2 1.9.9 2.3.7.1-.5.3-.9.5-1.1-1.8-.2-3.6-.9-3.6-4a3.1 3.1 0 0 1 .8-2.1c-.1-.2-.4-1 .1-2.1 0 0 .7-.2 2.2.8a7.6 7.6 0 0 1 4 0c1.5-1 2.2-.8 2.2-.8.4 1.1.2 1.9.1 2.1.5.6.8 1.3.8 2.1 0 3.1-1.9 3.8-3.6 4 .3.3.6.8.6 1.6v2.3c0 .2.1.5.5.4A8 8 0 0 0 8 .2z"/></svg><span data-zh="仓库">Repository</span></a>
    </div>
  </div></div>
</header>
<main id="api-main">
  <section class="pagehead">
    <div class="sheet pagehead__grid">
      <div>
        <div class="kicker" data-zh="完整参考 &middot; 生成的索引">Complete reference &middot; generated index</div>
        <h1 class="display" data-zh="Every public name,<br><em>set in order</em>.">Every public name,<br><em>set in order</em>.</h1>
        <p class="standfirst" data-zh="由各包生成的 .mbti 接口与源文档自动排印，覆盖全部公开类型、函数、方法、字段、变体与重导出。">Generated from each package&rsquo;s <code>pkg.generated.mbti</code> interface and source documentation, covering every public type, function, method, field, variant, and re-export.</p>
      </div>
      <div class="pagehead__side">
        <div class="abstract">
          <div class="abstract__label"><span>Index card</span><span>API reference</span></div>
          <p data-zh="本页共收录 {item_count} 条公开声明，分布于 {pkg_count} 个包。左侧按包索引导航；在检索框输入函数名、类型名或说明文字可即时筛选。" data-en="This page indexes {item_count} public declarations across {pkg_count} packages. Use the package rail on the left and type a symbol or phrase into the search field to filter entries immediately.">This page indexes {item_count} public declarations across {pkg_count} packages. Use the package rail on the left and type a symbol or phrase into the search field to filter entries immediately.</p>
        </div>
        <div class="api-tools">
          <label class="api-search" for="api-search">
            <svg viewBox="0 0 20 20" fill="none" stroke="currentColor" stroke-width="1.5" aria-hidden="true"><circle cx="8.5" cy="8.5" r="5.2"/><path d="M12.5 12.5L17 17"/></svg>
            <input id="api-search" type="search" placeholder="Filter symbols or phrases&hellip;" data-zh-placeholder="筛选符号或说明…" autocomplete="off" spellcheck="false" aria-label="Filter API entries">
            <kbd class="api-kbd" aria-hidden="true">/</kbd>
          </label>
          <span class="api-count" id="api-count" data-zh="全部 {item_count} 条">All {item_count} entries</span>
        </div>
      </div>
    </div>
  </section>
  <div class="sheet api-layout">
    <aside class="api-side" aria-label="Packages">
      <h2 data-zh="包索引">Package index</h2>
      <ol>
"""


def page_outro():
    return """      </ol>
    </aside>
    <div class="api-main" id="api-groups">
      <p class="api-intro" data-zh="接口按包分节，节内先列函数，再列错误与类型（方法紧随所属类型），最后是开放 trait。每条声明带有稳定锚点，便于在文章或 issue 中精确引用。">Entries are grouped by package: standalone functions first, then errors and types with their methods nested under the owning type, and open traits last. Every declaration carries a stable anchor for citing from articles or issue threads.</p>
      <div class="api-empty" id="api-empty" data-zh="没有与当前筛选匹配的声明。按 Esc 清空检索。">No declaration matches this filter. Press Esc to clear the search.</div>
__PACKAGES__
      <p class="small">Generated by <code>scripts/gen_api.py</code> from <code>pkg.generated.mbti</code> and <code>///</code> source comments.</p>
    </div>
  </div>
</main>
<footer class="colophon">
  <div class="sheet colophon__grid">
    <div class="colophon__brand"><img src="assets/logo.svg" alt="" width="56" height="38"><div><h3 style="margin-bottom:3px">moonstat</h3><p data-zh="概率分布、置信区间、假设检验、重抽样、广义线性模型与时间序列分析。">Probability distributions, confidence intervals, hypothesis tests, resampling, generalized linear models, and time series analysis.</p><p class="colophon__type">Set in Source Serif 4 &amp; IBM Plex Mono.</p></div></div>
    <div><h3 data-zh="本卷">This issue</h3><ul><li><a href="./index.html#top">Overview</a></li><li><a href="./guide.html">Guide</a></li><li><a href="./api.html">Reference</a></li><li><a href="./lab.html">Figure lab</a></li></ul></div>
    <div><h3 data-zh="外部入口">Elsewhere</h3><ul><li><a href="https://github.com/moonbitstack/moonstat" target="_blank" rel="noopener">GitHub repository &nearr;</a></li><li><a href="https://mooncakes.io/docs/moonbitstack/moonstat" target="_blank" rel="noopener">mooncakes.io docs &nearr;</a></li><li><a href="https://mooncakes.io/skills/moonbitstack/moonstat" target="_blank" rel="noopener">mooncakes.io skill &nearr;</a></li><li><a href="./api.html#pkg-moonstat">Root facade</a></li></ul></div>
  </div>
  <div class="sheet colophon__base"><span>Journal of Statistical Inference &middot; Software Article</span><span>moonstat __VERSION__ &middot; __PKG_COUNT__ packages &middot; MoonBit</span></div>
</footer>
</body>
</html>
"""


def fill_markers(values, only=None):
    pattern = re.compile(r"(<!--gen:([a-z0-9_-]+)-->)(.*?)(<!--/gen-->)", re.S)
    changed = []
    targets = [DOCS / "index.html", DOCS / "guide.html", DOCS / "lab.html"] if only is None else only
    for path in targets:
        if not path.exists():
            continue
        text = path.read_text(encoding="utf-8")
        def repl(m):
            key = m.group(2)
            if key in values:
                return f"{m.group(1)}{values[key]}{m.group(4)}"
            return m.group(0)
        new = pattern.sub(repl, text)
        if new != text:
            path.write_text(new, encoding="utf-8", newline="\n")
            changed.append(path)
    return changed


def main():
    mod_text = (ROOT / "moon.mod").read_text(encoding="utf-8")
    version = re.search(r'^version\s*=\s*"([^"]+)"', mod_text, re.M).group(1)
    pkg_blocks = []
    sidebar = []
    total_items = 0
    parsed_by_pkg = []
    all_sub_docs = {}
    for name, directory, short, desc in PACKAGES:
        if short != "moonstat":
            for k, v in collect_source_docs(directory).items():
                all_sub_docs.setdefault(k, v)
    for name, directory, short, desc in PACKAGES:
        mbti_path = directory / "pkg.generated.mbti"
        if not mbti_path.exists():
            print(f"missing {mbti_path}", file=sys.stderr)
            return 1
        text = mbti_path.read_text(encoding="utf-8")
        raw = parse_mbti(text, name, short)
        items = [parse_decl(r, short) for r in raw]
        docs = collect_source_docs(directory)
        if short == "moonstat":
            for k, v in all_sub_docs.items():
                docs.setdefault(k, v)
        total_items += len(items)
        parsed_by_pkg.append((name, directory, short, desc, items, docs))
        label = "moonstat (root)" if short == "moonstat" else f"moonstat/{short}"
        sidebar.append(f'        <li><a href="#pkg-{short}" data-pkg-link="{short}">{esc(label)}<small>{esc(desc)}</small></a></li>')

    for name, directory, short, desc, items, docs in parsed_by_pkg:
        pkg = (name, directory, short, desc)
        pkg_blocks.append(render_package(pkg, items, docs))

    html_text = page_intro(len(PACKAGES), total_items, version)
    html_text += "\n".join(sidebar)
    html_text += page_outro()
    html_text = html_text.replace("__PACKAGES__", "\n".join(pkg_blocks))
    html_text = html_text.replace("__VERSION__", version)
    html_text = html_text.replace("__PKG_COUNT__", str(len(PACKAGES)))
    (DOCS / "api.html").write_text(html_text, encoding="utf-8", newline="\n")

    values = {
        "version": version,
        "packages": str(len(PACKAGES)),
        "continuous": str(len(CONT_DIST_TYPES)),
        "discrete": str(len(DISC_DIST_TYPES)),
        "api_items": str(total_items),
    }
    changed = fill_markers(values)
    print(f"wrote docs/api.html ({total_items} public declarations, {len(PACKAGES)} packages)")
    for path in changed:
        print(f"updated {path.relative_to(ROOT).as_posix()}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
