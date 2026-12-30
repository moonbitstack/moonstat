///|
/// Conditional heteroskedasticity volatility model family.
#derive(Eq, @debug.Debug)
pub(all) enum GarchKind {
  Garch11
  Egarch
  GjrGarch
}

///|
/// Fitted GARCH-family volatility model with conditional variance series.
#derive(Eq, @debug.Debug)
pub(all) struct GarchFit {
  kind : GarchKind
  mu : Double
  omega : Double
  alpha : Double
  beta : Double
  gamma : Double
  cond_var : Array[Double]
  log_likelihood : Double
}

///|
fn garch_eval(
  ys : ArrayView[Double],
  kind : GarchKind,
  mu : Double,
  omega : Double,
  alpha : Double,
  beta : Double,
  gamma : Double,
  student_t : @dist.StudentT?,
  t_scale : Double,
) -> (Double, Array[Double]) {
  let n = ys.length()
  let v0 = @spec.variance(ys, ddof=0) catch { _ => 1.0 }
  let var_init = v0.max(1.0e-6)
  let h = Array::make(n, var_init)
  let mut ll = 0.0
  let log_t_scale = @math.ln(t_scale)
  for t = 0; t < n; t = t + 1 {
    if t > 0 {
      let e = ys[t - 1] - mu
      let e2 = e * e
      let h_prev = h[t - 1].max(1.0e-8)
      h[t] = match kind {
        Garch11 => (omega + alpha * e2 + beta * h_prev).max(1.0e-8)
        GjrGarch => {
          let ind = if e < 0.0 { 1.0 } else { 0.0 }
          (omega + (alpha + gamma * ind) * e2 + beta * h_prev).max(1.0e-8)
        }
        Egarch => {
          let z = (e / h_prev.sqrt()).abs()
          let log_h = (omega +
          alpha * (z - (2.0 / @math.PI).sqrt()) +
          gamma * (e / h_prev.sqrt()) +
          beta * @math.ln(h_prev)).clamp(min=-18.0, max=18.0)
          @math.exp(log_h)
        }
      }
    }
    let e = ys[t] - mu
    match student_t {
      None =>
        ll += -0.5 * (@math.ln(2.0 * @math.PI) + @math.ln(h[t]) + e * e / h[t])
      Some(td) => {
        let z = e / (h[t].sqrt() * t_scale)
        ll += td.log_pdf(z) - 0.5 * @math.ln(h[t]) - log_t_scale
      }
    }
  }
  (ll, h)
}

///|
/// Fits `GARCH(1,1)`, `EGARCH(1,1)`, or `GJR-GARCH(1,1)` by Gaussian or Student-t (`student_df > 2`) QMLE grid + coordinate refinement.
pub fn fit_garch(
  ys : ArrayView[Double],
  kind~ : GarchKind = Garch11,
  student_df? : Double,
) -> GarchFit raise @spec.Refused {
  @spec.check_finite_array(ys, 20)
  let (student_t, t_scale) : (@dist.StudentT?, Double) = match student_df {
    None => (None, 1.0)
    Some(df) => {
      if df <= 2.0 || df.is_nan() || df.is_inf() {
        raise @spec.InvalidParam("student_df must be finite and > 2")
      }
      (Some(@dist.StudentT::new(df)), ((df - 2.0) / df).sqrt())
    }
  }
  let mu = @spec.mean(ys)
  let v0 = @spec.variance(ys, ddof=0).max(1.0e-6)
  let mut best_omega = match kind {
    Egarch => 0.1 * @math.ln(v0)
    _ => 0.05 * v0
  }
  let mut best_alpha = 0.08
  let mut best_beta = 0.85
  let mut best_gamma = 0.0
  let (init_ll, init_h) = garch_eval(
    ys, kind, mu, best_omega, best_alpha, best_beta, best_gamma, student_t, t_scale,
  )
  let mut best_ll = init_ll
  let mut best_h = init_h
  // Coarse stationarity-respecting grid search.
  let alphas = [0.03, 0.07, 0.12, 0.2]
  let betas = [0.5, 0.7, 0.82, 0.9]
  for a in alphas {
    for b in betas {
      if kind != Egarch && a + b >= 0.99 {
        continue
      }
      let om = match kind {
        Egarch => (1.0 - b) * @math.ln(v0)
        _ => v0 * (1.0 - a - b).max(0.01)
      }
      let gammas = match kind {
        Garch11 => [0.0]
        _ => [-0.05, 0.0, 0.08]
      }
      for g in gammas {
        let (ll, h) = garch_eval(ys, kind, mu, om, a, b, g, student_t, t_scale)
        if ll > best_ll {
          best_ll = ll
          best_omega = om
          best_alpha = a
          best_beta = b
          best_gamma = g
          best_h = h
        }
      }
    }
  }
  // Continuous coordinate-search QMLE refinement respecting stationarity constraints.
  let mut step_o = best_omega.abs().max(v0 * 0.05) * 0.5
  let mut step_a = 0.04
  let mut step_b = 0.04
  let mut step_g = 0.04
  let is_valid = fn(om : Double, a : Double, b : Double, g : Double) -> Bool {
    match kind {
      Egarch => a >= 0.0 && b > -0.999 && b < 0.999
      Garch11 => om > 1.0e-10 && a >= 0.0 && b >= 0.0 && a + b < 0.999
      GjrGarch =>
        om > 1.0e-10 &&
        a >= 0.0 &&
        a + g >= 0.0 &&
        b >= 0.0 &&
        a + 0.5 * g + b < 0.999
    }
  }
  for _ in 0..<24 {
    let mut improved = false
    for dir in [-1.0, 1.0] {
      let cand_o = best_omega + dir * step_o
      if is_valid(cand_o, best_alpha, best_beta, best_gamma) {
        let (ll, h) = garch_eval(
          ys, kind, mu, cand_o, best_alpha, best_beta, best_gamma, student_t, t_scale,
        )
        if ll > best_ll {
          best_ll = ll
          best_omega = cand_o
          best_h = h
          improved = true
        }
      }
      let cand_a = best_alpha + dir * step_a
      if is_valid(best_omega, cand_a, best_beta, best_gamma) {
        let (ll, h) = garch_eval(
          ys, kind, mu, best_omega, cand_a, best_beta, best_gamma, student_t, t_scale,
        )
        if ll > best_ll {
          best_ll = ll
          best_alpha = cand_a
          best_h = h
          improved = true
        }
      }
      let cand_b = best_beta + dir * step_b
      if is_valid(best_omega, best_alpha, cand_b, best_gamma) {
        let (ll, h) = garch_eval(
          ys, kind, mu, best_omega, best_alpha, cand_b, best_gamma, student_t, t_scale,
        )
        if ll > best_ll {
          best_ll = ll
          best_beta = cand_b
          best_h = h
          improved = true
        }
      }
      if kind != Garch11 {
        let cand_g = best_gamma + dir * step_g
        if is_valid(best_omega, best_alpha, best_beta, cand_g) {
          let (ll, h) = garch_eval(
            ys, kind, mu, best_omega, best_alpha, best_beta, cand_g, student_t, t_scale,
          )
          if ll > best_ll {
            best_ll = ll
            best_gamma = cand_g
            best_h = h
            improved = true
          }
        }
      }
    }
    if !improved {
      step_o *= 0.5
      step_a *= 0.5
      step_b *= 0.5
      step_g *= 0.5
      if step_a < 1.0e-5 && step_b < 1.0e-5 {
        break
      }
    }
  }
  {
    kind,
    mu,
    omega: best_omega,
    alpha: best_alpha,
    beta: best_beta,
    gamma: best_gamma,
    cond_var: best_h,
    log_likelihood: best_ll,
  }
}

///|
/// Multi-step variance forecasts from a fitted GARCH model.
pub fn GarchFit::forecast_var(
  self : GarchFit,
  steps : Int32,
) -> Array[Double] raise @spec.Refused {
  if steps < 1 {
    raise @spec.InvalidParam("forecast steps must be >= 1")
  }
  let mut h = self.cond_var[self.cond_var.length() - 1]
  let persist = match self.kind {
    Garch11 => self.alpha + self.beta
    GjrGarch => self.alpha + 0.5 * self.gamma + self.beta
    Egarch => self.beta
  }
  Array::makei(steps, fn(_) {
    h = match self.kind {
      Egarch => @math.exp(self.omega + persist * @math.ln(h.max(1.0e-8)))
      _ => self.omega + persist * h
    }
    h
  })
}

///|
/// Engle's ARCH-LM test for conditional heteroskedasticity at lag order `lags`.
pub fn arch_lm_test(
  residuals : ArrayView[Double],
  lags~ : Int32 = 5,
) -> @spec.TestResult raise @spec.Refused {
  @spec.check_finite_array(residuals, lags + 5)
  if lags < 1 {
    raise @spec.InvalidParam("arch_lm_test lags must be >= 1")
  }
  let n = residuals.length()
  let e2 = Array::makei(n, fn(i) { residuals[i] * residuals[i] })
  let m = n - lags
  let y = Array::makei(m, fn(i) { e2[i + lags] })
  let cols = 1 + lags
  let xtx = Array::makei(cols, fn(_) { Array::make(cols, 0.0) })
  let xty = Array::make(cols, 0.0)
  for i = 0; i < m; i = i + 1 {
    let row = Array::makei(cols, fn(j) {
      if j == 0 {
        1.0
      } else {
        e2[i + lags - j]
      }
    })
    for a = 0; a < cols; a = a + 1 {
      xty[a] += row[a] * y[i]
      for b = 0; b < cols; b = b + 1 {
        xtx[a][b] += row[a] * row[b]
      }
    }
  }
  for a = 0; a < cols; a = a + 1 {
    xtx[a][a] += 1.0e-9
  }
  let (inv, _) = mat_inv_det(xtx)
  let beta = mat_vec(inv, xty)
  let y_mean = @spec.mean(y[:])
  let mut sst = 0.0
  let mut sse = 0.0
  for i = 0; i < m; i = i + 1 {
    let mut hat = beta[0]
    for j = 1; j < cols; j = j + 1 {
      hat += beta[j] * e2[i + lags - j]
    }
    let dt = y[i] - y_mean
    let de = y[i] - hat
    sst += dt * dt
    sse += de * de
  }
  let r2 = if sst <= 0.0 {
    0.0
  } else {
    (1.0 - sse / sst).clamp(min=0.0, max=1.0)
  }
  let lm = m.to_double() * r2
  let df = lags.to_double()
  let p_val = @dist.ChiSquared::new(df).sf(lm)
  {
    test_name: "arch_lm",
    stat: lm,
    p_value: p_val,
    df: Some(df),
    ci: None,
    effect: Some(r2),
  }
}

///|
/// PELT (Pruned Exact Linear Time) changepoint detection minimizing squared-error cost plus `penalty`.
pub fn pelt_changepoints(
  ys : ArrayView[Double],
  penalty~ : Double = 0.0,
  min_size~ : Int32 = 2,
) -> Array[Int32] raise @spec.Refused {
  @spec.check_finite_array(ys, 2 * @cmp.maximum(1, min_size))
  let n = ys.length()
  let ms = @cmp.maximum(1, min_size)
  let v = @spec.variance(ys, ddof=0).max(1.0e-6)
  let pen = if penalty > 0.0 {
    penalty
  } else {
    2.0 * v * @math.ln(n.to_double())
  }
  let c1 = Array::make(n + 1, 0.0)
  let c2 = Array::make(n + 1, 0.0)
  for i = 0; i < n; i = i + 1 {
    c1[i + 1] = c1[i] + ys[i]
    c2[i + 1] = c2[i] + ys[i] * ys[i]
  }
  let seg_cost = fn(s : Int32, t : Int32) -> Double {
    let len = (t - s).to_double()
    if len <= 0.0 {
      0.0
    } else {
      let sum = c1[t] - c1[s]
      let sq = c2[t] - c2[s]
      (sq - sum * sum / len).max(0.0)
    }
  }
  let f = Array::make(n + 1, @double.infinity)
  let cp = Array::make(n + 1, 0)
  f[0] = -pen
  let mut candidates : Array[Int32] = [0]
  for t = ms; t <= n; t = t + 1 {
    let mut best_val = @double.infinity
    let mut best_s = 0
    for s in candidates {
      if t - s < ms {
        continue
      }
      let cand = f[s] + seg_cost(s, t) + pen
      if cand < best_val {
        best_val = cand
        best_s = s
      }
    }
    f[t] = best_val
    cp[t] = best_s
    let next_cands : Array[Int32] = []
    for s in candidates {
      if t - s < ms || f[s] + seg_cost(s, t) <= f[t] {
        next_cands.push(s)
      }
    }
    next_cands.push(t)
    candidates = next_cands
  }
  let rev : Array[Int32] = []
  let mut cur = cp[n]
  while cur > 0 {
    rev.push(cur)
    cur = cp[cur]
  }
  rev.rev()
}
