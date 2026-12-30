///|
/// Variational posterior family for Automatic Differentiation Variational Inference (`advi_fit`).
#derive(Eq, @debug.Debug)
pub(all) enum AdviKind {
  MeanField
  FullRank
}

///|
/// Result of Gaussian variational inference (`advi_fit`).
#derive(Eq, @debug.Debug)
pub(all) struct AdviResult {
  kind : AdviKind
  mean : Array[Double]
  std : Array[Double]
  elbo_history : Array[Double]
  converged : Bool
}

///|
/// Fits a Gaussian variational approximation maximizing the Evidence Lower Bound (ELBO) via AdaGrad.
pub fn[P : LogPosterior, R : @contract.Rng] advi_fit(
  model : P,
  init : ArrayView[Double],
  rng : R,
  kind~ : AdviKind = MeanField,
  iters~ : Int32 = 500,
  n_mc~ : Int32 = 4,
  step_size~ : Double = 0.05,
  tol~ : Double = 1.0e-4,
) -> AdviResult raise @spec.Refused {
  let d = model.dim()
  if d < 1 || init.length() != d {
    raise @spec.ShapeMismatch("init length must match model dimension")
  }
  if iters < 1 || n_mc < 1 {
    raise @spec.InvalidParam("iters and n_mc must be >= 1")
  }
  let mu = init.to_owned()
  let omega = Array::make(d, -0.5)
  let g2_mu = Array::make(d, 1.0e-6)
  let g2_omega = Array::make(d, 1.0e-6)
  let is_full = kind == FullRank
  // Lower-triangular off-diagonal Cholesky entries stored flat (`l_low[i * d + j]`, `j < i`).
  let l_low = Array::make(d * d, 0.0)
  let g2_l = Array::make(d * d, 1.0e-6)
  let elbo_history : Array[Double] = []
  let mut converged = false
  let mut prev_elbo = @double.neg_infinity
  let mcf = n_mc.to_double()
  for it = 0; it < iters; it = it + 1 {
    let grad_mu = Array::make(d, 0.0)
    let grad_omega = Array::make(d, 0.0)
    let grad_l = Array::make(d * d, 0.0)
    let mut elbo = 0.0
    for _ in 0..<n_mc {
      let eta = Array::makei(d, fn(_) {
        @moonrand.normalvariate(rng, mu=0.0, sigma=1.0)
      })
      let z = Array::makei(d, fn(i) {
        let mut val = mu[i] + @math.exp(omega[i]) * eta[i]
        if is_full {
          for j = 0; j < i; j = j + 1 {
            val += l_low[i * d + j] * eta[j]
          }
        }
        val
      })
      let (lp, g) = model.log_prob_grad(z[:])
      elbo += lp
      for i = 0; i < d; i = i + 1 {
        let s = @math.exp(omega[i])
        grad_mu[i] += g[i]
        grad_omega[i] += g[i] * eta[i] * s
        if is_full {
          for j = 0; j < i; j = j + 1 {
            grad_l[i * d + j] += g[i] * eta[j]
          }
        }
      }
    }
    elbo /= mcf
    let mut entropy = 0.5 * d.to_double() * (1.0 + @math.ln(2.0 * @math.PI))
    for i = 0; i < d; i = i + 1 {
      entropy += omega[i]
      let gm = grad_mu[i] / mcf
      let go = grad_omega[i] / mcf + 1.0
      g2_mu[i] += gm * gm
      g2_omega[i] += go * go
      mu[i] += step_size * gm / g2_mu[i].sqrt()
      omega[i] = (omega[i] + step_size * go / g2_omega[i].sqrt()).clamp(
        min=-10.0,
        max=5.0,
      )
      if is_full {
        for j = 0; j < i; j = j + 1 {
          let idx = i * d + j
          let gl = grad_l[idx] / mcf
          g2_l[idx] += gl * gl
          l_low[idx] = (l_low[idx] + step_size * gl / g2_l[idx].sqrt()).clamp(
            min=-20.0,
            max=20.0,
          )
        }
      }
    }
    let total_elbo = elbo + entropy
    elbo_history.push(total_elbo)
    if it > 20 && (total_elbo - prev_elbo).abs() < tol {
      converged = true
      break
    }
    prev_elbo = total_elbo
  }
  let std = Array::makei(d, fn(i) {
    let diag = @math.exp(omega[i])
    let mut var_i = diag * diag
    if is_full {
      for j = 0; j < i; j = j + 1 {
        let lij = l_low[i * d + j]
        var_i += lij * lij
      }
    }
    var_i.sqrt()
  })
  { kind, mean: mu, std, elbo_history, converged, }
}
