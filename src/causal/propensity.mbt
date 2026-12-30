///|
/// Standardized causal treatment effect estimate with asymptotic SE, CI, and p-value.
#derive(Eq, @debug.Debug)
pub(all) struct CausalEffect {
  method_name : String
  estimate : Double
  se : Double
  z_stat : Double
  p_value : Double
  ci : @spec.ConfInt
}

///|
fn make_effect(
  method_name : String,
  estimate : Double,
  se : Double,
  level : Double,
) -> CausalEffect raise @spec.Refused {
  @spec.check_level(level)
  let norm = @dist.Normal::new()
  let z_crit = norm.ppf(0.5 + 0.5 * level)
  let z_stat = if se <= 0.0 { 0.0 } else { estimate / se }
  let p_value = 2.0 * norm.sf(z_stat.abs())
  {
    method_name,
    estimate,
    se,
    z_stat,
    p_value,
    ci: {
      lower: estimate - z_crit * se,
      upper: estimate + z_crit * se,
      level,
      estimate,
    },
  }
}

///|
/// Standardized Mean Difference (SMD) assessing covariate balance between treated and control groups.
pub fn covariate_smd(
  treated : ArrayView[Double],
  control : ArrayView[Double],
) -> Double raise @spec.Refused {
  @spec.check_finite_array(treated, 2)
  @spec.check_finite_array(control, 2)
  let m1 = @spec.mean(treated)
  let m0 = @spec.mean(control)
  let v1 = @spec.variance(treated, ddof=1)
  let v0 = @spec.variance(control, ddof=1)
  let pooled = (0.5 * (v1 + v0)).sqrt()
  if pooled <= 1.0e-15 {
    0.0
  } else {
    (m1 - m0) / pooled
  }
}

///|
/// Inverse Probability Weighting (IPW / Hajek) Average Treatment Effect estimator.
pub fn ipw_ate(
  y : ArrayView[Double],
  treatment : ArrayView[Int32],
  propensity : ArrayView[Double],
  clip~ : Double = 0.01,
  level~ : Double = 0.95,
) -> CausalEffect raise @spec.Refused {
  let n = y.length()
  if n < 4 || treatment.length() != n || propensity.length() != n {
    raise @spec.ShapeMismatch(
      "y, treatment, and propensity must have equal length >= 4",
    )
  }
  let mut w1_sum = 0.0
  let mut w0_sum = 0.0
  let mut y1_sum = 0.0
  let mut y0_sum = 0.0
  let e_arr = Array::makei(n, fn(i) {
    propensity[i].clamp(min=clip, max=1.0 - clip)
  })
  for i = 0; i < n; i = i + 1 {
    if treatment[i] != 0 {
      let w = 1.0 / e_arr[i]
      w1_sum += w
      y1_sum += w * y[i]
    } else {
      let w = 1.0 / (1.0 - e_arr[i])
      w0_sum += w
      y0_sum += w * y[i]
    }
  }
  if w1_sum <= 0.0 || w0_sum <= 0.0 {
    raise @spec.InvalidParam(
      "IPW requires both treated and control observations",
    )
  }
  let mu1 = y1_sum / w1_sum
  let mu0 = y0_sum / w0_sum
  let ate = mu1 - mu0
  let mut var_sum = 0.0
  for i = 0; i < n; i = i + 1 {
    let psi = if treatment[i] != 0 {
      (y[i] - mu1) / e_arr[i]
    } else {
      -(y[i] - mu0) / (1.0 - e_arr[i])
    }
    var_sum += psi * psi
  }
  let se = (var_sum / (n.to_double() * n.to_double())).sqrt()
  make_effect("ipw_ate", ate, se, level)
}

///|
/// Doubly-robust Augmented Inverse Probability Weighting (AIPW) ATE estimator.
pub fn aipw_ate(
  y : ArrayView[Double],
  treatment : ArrayView[Int32],
  propensity : ArrayView[Double],
  mu1_hat : ArrayView[Double],
  mu0_hat : ArrayView[Double],
  clip~ : Double = 0.01,
  level~ : Double = 0.95,
) -> CausalEffect raise @spec.Refused {
  let n = y.length()
  if n < 4 ||
    treatment.length() != n ||
    propensity.length() != n ||
    mu1_hat.length() != n ||
    mu0_hat.length() != n {
    raise @spec.ShapeMismatch(
      "all AIPW input arrays must have equal length >= 4",
    )
  }
  let psi = Array::makei(n, fn(i) {
    let e = propensity[i].clamp(min=clip, max=1.0 - clip)
    let t = if treatment[i] != 0 { 1.0 } else { 0.0 }
    mu1_hat[i] -
    mu0_hat[i] +
    t * (y[i] - mu1_hat[i]) / e -
    (1.0 - t) * (y[i] - mu0_hat[i]) / (1.0 - e)
  })
  let ate = @spec.mean(psi[:])
  let se = @spec.std(psi[:], ddof=1) / n.to_double().sqrt()
  make_effect("aipw_ate", ate, se, level)
}

///|
fn fit_predict_ols(
  x_train : Array[Array[Double]],
  y_train : ArrayView[Double],
  x_test : Array[Array[Double]],
) -> Array[Double] raise @spec.Refused {
  let fit = @glm.ols(x_train, y_train)
  fit.predict(x_test)
}

///|
/// Neyman-orthogonal cross-fitted Double Machine Learning for Partially Linear Regression (`PLR`).
pub fn double_ml_plr(
  x : Array[Array[Double]],
  d : ArrayView[Double],
  y : ArrayView[Double],
  folds~ : Int32 = 5,
  level~ : Double = 0.95,
) -> CausalEffect raise @spec.Refused {
  let n = y.length()
  let k = @cmp.maximum(2, folds)
  if n < k * 3 || x.length() != n || d.length() != n {
    raise @spec.ShapeMismatch(
      "x, d, and y must have matching length >= 3 * folds",
    )
  }
  let y_res = Array::make(n, 0.0)
  let d_res = Array::make(n, 0.0)
  for f = 0; f < k; f = f + 1 {
    let x_tr : Array[Array[Double]] = []
    let y_tr : Array[Double] = []
    let d_tr : Array[Double] = []
    let x_te : Array[Array[Double]] = []
    let te_idx : Array[Int32] = []
    for i = 0; i < n; i = i + 1 {
      let row = [1.0]
      for v in x[i] {
        row.push(v)
      }
      if i % k == f {
        x_te.push(row)
        te_idx.push(i)
      } else {
        x_tr.push(row)
        y_tr.push(y[i])
        d_tr.push(d[i])
      }
    }
    let y_hat = fit_predict_ols(x_tr, y_tr[:], x_te)
    let d_hat = fit_predict_ols(x_tr, d_tr[:], x_te)
    for j = 0; j < te_idx.length(); j = j + 1 {
      let idx = te_idx[j]
      y_res[idx] = y[idx] - y_hat[j]
      d_res[idx] = d[idx] - d_hat[j]
    }
  }
  let mut num = 0.0
  let mut den = 0.0
  for i = 0; i < n; i = i + 1 {
    num += d_res[i] * y_res[i]
    den += d_res[i] * d_res[i]
  }
  if den <= 1.0e-12 {
    raise @spec.SingularMatrix("residualized treatment has zero variance")
  }
  let theta = num / den
  let mut score2 = 0.0
  for i = 0; i < n; i = i + 1 {
    let psi = d_res[i] * (y_res[i] - theta * d_res[i])
    score2 += psi * psi
  }
  let se = score2.sqrt() / den
  make_effect("double_ml_plr", theta, se, level)
}

///|
/// Neyman-orthogonal cross-fitted Double Machine Learning for Interactive Regression Model (`IRM`).
pub fn double_ml_irm(
  x : Array[Array[Double]],
  treatment : ArrayView[Int32],
  y : ArrayView[Double],
  folds~ : Int32 = 5,
  clip~ : Double = 0.02,
  level~ : Double = 0.95,
) -> CausalEffect raise @spec.Refused {
  let n = y.length()
  let k = @cmp.maximum(2, folds)
  if n < k * 4 || x.length() != n || treatment.length() != n {
    raise @spec.ShapeMismatch(
      "x, treatment, and y must have matching length >= 4 * folds",
    )
  }
  let prop = Array::make(n, 0.5)
  let mu1 = Array::make(n, 0.0)
  let mu0 = Array::make(n, 0.0)
  for f = 0; f < k; f = f + 1 {
    let x_tr_all : Array[Array[Double]] = []
    let t_tr_all : Array[Double] = []
    let x1 : Array[Array[Double]] = []
    let y1 : Array[Double] = []
    let x0 : Array[Array[Double]] = []
    let y0 : Array[Double] = []
    let x_te : Array[Array[Double]] = []
    let te_idx : Array[Int32] = []
    for i = 0; i < n; i = i + 1 {
      let row = [1.0]
      for v in x[i] {
        row.push(v)
      }
      if i % k == f {
        x_te.push(row)
        te_idx.push(i)
      } else {
        x_tr_all.push(row)
        t_tr_all.push(if treatment[i] != 0 { 1.0 } else { 0.0 })
        if treatment[i] != 0 {
          x1.push(row)
          y1.push(y[i])
        } else {
          x0.push(row)
          y0.push(y[i])
        }
      }
    }
    let e_hat = fit_predict_ols(x_tr_all, t_tr_all[:], x_te)
    let m1_hat = fit_predict_ols(x1, y1[:], x_te)
    let m0_hat = fit_predict_ols(x0, y0[:], x_te)
    for j = 0; j < te_idx.length(); j = j + 1 {
      let idx = te_idx[j]
      prop[idx] = e_hat[j].clamp(min=clip, max=1.0 - clip)
      mu1[idx] = m1_hat[j]
      mu0[idx] = m0_hat[j]
    }
  }
  let eff = aipw_ate(y, treatment, prop[:], mu1[:], mu0[:], clip~, level~)
  { ..eff, method_name: "double_ml_irm", }
}
