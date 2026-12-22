///|
/// Population Stability Index measuring distribution drift between `expected` and `actual`.
pub fn psi(
  expected : ArrayView[Double],
  actual : ArrayView[Double],
  bins~ : Int32 = 10,
  eps~ : Double = 1.0e-6,
) -> Double raise @spec.Refused {
  if bins < 2 {
    raise @spec.InvalidParam("psi requires bins >= 2")
  }
  if eps <= 0.0 || eps.is_nan() || eps.is_inf() {
    raise @spec.InvalidParam("psi eps must be finite and > 0")
  }
  @spec.check_finite_array(expected, 2)
  @spec.check_finite_array(actual, 2)
  let sorted_exp = @spec.sorted_copy(expected)
  let cuts : Array[Double] = Array(capacity=bins - 1)
  for b = 1; b < bins; b = b + 1 {
    cuts.push(@spec.quantile(sorted_exp[:], b.to_double() / bins.to_double()))
  }
  let exp_cnt = Array::make(bins, 0.0)
  let act_cnt = Array::make(bins, 0.0)
  for v in expected {
    let mut bi = bins - 1
    for j = 0; j < cuts.length(); j = j + 1 {
      if v <= cuts[j] {
        bi = j
        break
      }
    }
    exp_cnt[bi] += 1.0
  }
  for v in actual {
    let mut bi = bins - 1
    for j = 0; j < cuts.length(); j = j + 1 {
      if v <= cuts[j] {
        bi = j
        break
      }
    }
    act_cnt[bi] += 1.0
  }
  let ne = expected.length().to_double()
  let na = actual.length().to_double()
  let mut total = 0.0
  for b = 0; b < bins; b = b + 1 {
    let pe = @cmp.maximum(eps, exp_cnt[b] / ne)
    let pa = @cmp.maximum(eps, act_cnt[b] / na)
    total += (pa - pe) * @math.ln(pa / pe)
  }
  total
}

///|
/// Symmetric Jensen-Shannon divergence between two non-negative discrete distributions.
/// Bounded in `[0, 1]` when `base = 2.0`.
pub fn js_divergence(
  p : ArrayView[Double],
  q : ArrayView[Double],
  base~ : Double = 2.0,
) -> Double raise @spec.Refused {
  if base <= 1.0 || base.is_nan() || base.is_inf() {
    raise @spec.InvalidParam("js_divergence base must be finite and > 1")
  }
  @spec.check_finite_array(p, 1)
  @spec.check_finite_array(q, 1)
  if p.length() != q.length() {
    raise @spec.ShapeMismatch("p and q must have equal length")
  }
  let mut sp = 0.0
  let mut sq = 0.0
  for i = 0; i < p.length(); i = i + 1 {
    if p[i] < 0.0 || q[i] < 0.0 {
      raise @spec.InvalidParam("distribution weights must be non-negative")
    }
    sp += p[i]
    sq += q[i]
  }
  if sp <= 0.0 || sq <= 0.0 {
    raise @spec.InvalidParam("distribution sums must be strictly positive")
  }
  let mut kl_pm = 0.0
  let mut kl_qm = 0.0
  for i = 0; i < p.length(); i = i + 1 {
    let pi = p[i] / sp
    let qi = q[i] / sq
    let mi = 0.5 * (pi + qi)
    if pi > 0.0 && mi > 0.0 {
      kl_pm += pi * @math.ln(pi / mi)
    }
    if qi > 0.0 && mi > 0.0 {
      kl_qm += qi * @math.ln(qi / mi)
    }
  }
  let js = 0.5 * (kl_pm + kl_qm) / @math.ln(base)
  @cmp.maximum(0.0, js)
}

///|
/// Exact 1D Earth Mover's (Wasserstein-1) distance between two empirical samples.
pub fn wasserstein_1d(
  u : ArrayView[Double],
  v : ArrayView[Double],
) -> Double raise @spec.Refused {
  @spec.check_finite_array(u, 1)
  @spec.check_finite_array(v, 1)
  let su = @spec.sorted_copy(u)
  let sv = @spec.sorted_copy(v)
  let nu = su.length()
  let nv = sv.length()
  let combined : Array[Double] = Array(capacity=nu + nv)
  for x in su {
    combined.push(x)
  }
  for x in sv {
    combined.push(x)
  }
  combined.sort()
  let nuf = nu.to_double()
  let nvf = nv.to_double()
  let mut iu = 0
  let mut iv = 0
  let mut dist = 0.0
  for i = 0; i < combined.length() - 1; i = i + 1 {
    let a = combined[i]
    let b = combined[i + 1]
    let delta = b - a
    if delta == 0.0 {
      continue
    }
    while iu < nu && su[iu] <= a {
      iu = iu + 1
    }
    while iv < nv && sv[iv] <= a {
      iv = iv + 1
    }
    let cdf_u = iu.to_double() / nuf
    let cdf_v = iv.to_double() / nvf
    dist += (cdf_u - cdf_v).abs() * delta
  }
  dist
}

///|
/// Biased/unbiased squared Maximum Mean Discrepancy (MMD^2) with an RBF kernel `exp(-||x - y||^2 / (2 * sigma^2))`.
/// When `sigma` is omitted, uses the median pairwise squared-distance heuristic.
pub fn mmd_rbf(
  x : ArrayView[Double],
  y : ArrayView[Double],
  sigma? : Double,
) -> Double raise @spec.Refused {
  @spec.check_finite_array(x, 2)
  @spec.check_finite_array(y, 2)
  let nx = x.length()
  let ny = y.length()
  let bw = match sigma {
    Some(s) => {
      if s <= 0.0 || s.is_nan() || s.is_inf() {
        raise @spec.InvalidParam("mmd_rbf sigma must be finite and > 0")
      }
      s
    }
    None => {
      let dists : Array[Double] = []
      let pooled : Array[Double] = Array(capacity=nx + ny)
      for v in x {
        pooled.push(v)
      }
      for v in y {
        pooled.push(v)
      }
      for i = 0; i < pooled.length(); i = i + 1 {
        for j = i + 1; j < pooled.length(); j = j + 1 {
          let d = pooled[i] - pooled[j]
          if d != 0.0 {
            dists.push(d * d)
          }
        }
      }
      if dists.is_empty() {
        1.0
      } else {
        dists.sort()
        @cmp.maximum(1.0e-6, dists[dists.length() / 2].sqrt())
      }
    }
  }
  let inv_2s2 = 1.0 / (2.0 * bw * bw)
  let mut kxx = 0.0
  for i = 0; i < nx; i = i + 1 {
    for j = 0; j < nx; j = j + 1 {
      let d = x[i] - x[j]
      kxx += @math.exp(-d * d * inv_2s2)
    }
  }
  let mut kyy = 0.0
  for i = 0; i < ny; i = i + 1 {
    for j = 0; j < ny; j = j + 1 {
      let d = y[i] - y[j]
      kyy += @math.exp(-d * d * inv_2s2)
    }
  }
  let mut kxy = 0.0
  for i = 0; i < nx; i = i + 1 {
    for j = 0; j < ny; j = j + 1 {
      let d = x[i] - y[j]
      kxy += @math.exp(-d * d * inv_2s2)
    }
  }
  let nxf = nx.to_double()
  let nyf = ny.to_double()
  let val = kxx / (nxf * nxf) + kyy / (nyf * nyf) - 2.0 * kxy / (nxf * nyf)
  @cmp.maximum(0.0, val)
}
