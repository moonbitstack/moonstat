///|
pub fn Gaussian::new() -> Gaussian {
  Gaussian::{ }
}

///|
pub impl @spec.Family for Gaussian with fn name(_self) {
  "Gaussian"
}

///|
pub impl @spec.Family for Gaussian with fn variance(_self, _mu) {
  1.0
}

///|
pub impl @spec.Family for Gaussian with fn deviance_res(_self, y, mu) {
  let d = y - mu
  d * d
}

///|
pub impl @spec.Family for Gaussian with fn init_mu(_self, ys) {
  Array::makei(ys.length(), fn(i) { ys[i] })
}

///|
pub(all) struct BinomialFamily {}

///|
pub fn BinomialFamily::new() -> BinomialFamily {
  BinomialFamily::{ }
}

///|
pub impl @spec.Family for BinomialFamily with fn name(_self) {
  "Binomial"
}

///|
pub impl @spec.Family for BinomialFamily with fn variance(_self, mu) {
  let m = @cmp.minimum(1.0 - 1.0e-12, @cmp.maximum(1.0e-12, mu))
  m * (1.0 - m)
}

///|
pub impl @spec.Family for BinomialFamily with fn deviance_res(_self, y, mu) {
  let m = @cmp.minimum(1.0 - 1.0e-12, @cmp.maximum(1.0e-12, mu))
  let t1 = if y <= 0.0 { 0.0 } else { y * @math.ln(y / m) }
  let t2 = if y >= 1.0 {
    0.0
  } else {
    (1.0 - y) * @math.ln((1.0 - y) / (1.0 - m))
  }
  2.0 * (t1 + t2)
}

///|
pub impl @spec.Family for BinomialFamily with fn init_mu(_self, ys) {
  let out = Array::make(ys.length(), 0.5)
  for i in 0..<ys.length() {
    if ys[i] < 0.0 || ys[i] > 1.0 {
      raise @spec.InvalidParam("Binomial response must be in [0, 1]")
    }
    out[i] = 0.5 * (ys[i] + 0.5)
  }
  out
}

///|
pub(all) struct PoissonFamily {}

///|
pub fn PoissonFamily::new() -> PoissonFamily {
  PoissonFamily::{ }
}

///|
pub impl @spec.Family for PoissonFamily with fn name(_self) {
  "Poisson"
}

///|
pub impl @spec.Family for PoissonFamily with fn variance(_self, mu) {
  if mu <= 0.0 {
    raise @spec.InvalidParam("Poisson variance requires mu > 0")
  }
  mu
}

///|
pub impl @spec.Family for PoissonFamily with fn deviance_res(_self, y, mu) {
  let m = @cmp.maximum(1.0e-12, mu)
  if y <= 0.0 {
    2.0 * m
  } else {
    2.0 * (y * @math.ln(y / m) - (y - m))
  }
}

///|
pub impl @spec.Family for PoissonFamily with fn init_mu(_self, ys) {
  let out = Array::make(ys.length(), 0.5)
  for i in 0..<ys.length() {
    if ys[i] < 0.0 {
      raise @spec.InvalidParam("Poisson response must be >= 0")
    }
    out[i] = if ys[i] <= 0.0 { 0.5 } else { ys[i] }
  }
  out
}

///|
pub(all) struct GammaFamily {}

///|
pub fn GammaFamily::new() -> GammaFamily {
  GammaFamily::{ }
}

///|
pub impl @spec.Family for GammaFamily with fn name(_self) {
  "Gamma"
}

///|
pub impl @spec.Family for GammaFamily with fn variance(_self, mu) {
  if mu <= 0.0 {
    raise @spec.InvalidParam("GammaFamily variance requires mu > 0")
  }
  mu * mu
}

///|
pub impl @spec.Family for GammaFamily with fn deviance_res(_self, y, mu) {
  if y <= 0.0 || mu <= 0.0 {
    raise @spec.InvalidParam("GammaFamily requires y > 0 and mu > 0")
  }
  2.0 * (-@math.ln(y / mu) + (y - mu) / mu)
}

///|
pub impl @spec.Family for GammaFamily with fn init_mu(_self, ys) {
  let out = Array::make(ys.length(), 1.0)
  for i in 0..<ys.length() {
    if ys[i] <= 0.0 {
      raise @spec.InvalidParam("GammaFamily response must be > 0")
    }
    out[i] = ys[i]
  }
  out
}

///|
/// Power link function `g(mu) = mu^power` (log link when `power == 0.0`).
pub(all) struct PowerLink {
  power : Double
}

///|
/// Construct a `TweedieFamily` with variance power `var_power` outside `(0, 1)`.
pub fn TweedieFamily::new(
  var_power~ : Double = 1.5,
) -> TweedieFamily raise @spec.Refused {
  if var_power.is_nan() || var_power.is_inf() {
    raise @spec.InvalidParam("TweedieFamily var_power must be finite")
  }
  if var_power > 0.0 && var_power < 1.0 {
    raise @spec.InvalidParam("TweedieFamily var_power is undefined in (0, 1)")
  }
  { var_power, }
}

///|
pub impl @spec.Family for TweedieFamily with fn name(self) {
  "Tweedie(p=\{self.var_power})"
}

///|
pub impl @spec.Family for TweedieFamily with fn variance(self, mu) {
  let p = self.var_power
  if p == 0.0 {
    1.0
  } else if mu <= 0.0 {
    raise @spec.InvalidParam("TweedieFamily variance requires mu > 0")
  } else {
    @math.pow(mu, p)
  }
}

///|
pub impl @spec.Family for TweedieFamily with fn deviance_res(self, y, mu) {
  let p = self.var_power
  let m = @cmp.maximum(1.0e-12, mu)
  if p == 0.0 {
    let d = y - m
    d * d
  } else if p == 1.0 {
    if y <= 0.0 {
      2.0 * m
    } else {
      2.0 * (y * @math.ln(y / m) - (y - m))
    }
  } else if p == 2.0 {
    let y_safe = @cmp.maximum(1.0e-12, y)
    2.0 * (-@math.ln(y_safe / m) + (y - m) / m)
  } else {
    let y_safe = @cmp.maximum(0.0, y)
    let t1 = if y_safe == 0.0 {
      0.0
    } else {
      @math.pow(y_safe, 2.0 - p) / ((1.0 - p) * (2.0 - p))
    }
    let t2 = y_safe * @math.pow(m, 1.0 - p) / (1.0 - p)
    let t3 = @math.pow(m, 2.0 - p) / (2.0 - p)
    2.0 * (t1 - t2 + t3)
  }
}

///|
pub impl @spec.Family for TweedieFamily with fn init_mu(self, ys) {
  let p = self.var_power
  let out = Array::make(ys.length(), 1.0)
  for i in 0..<ys.length() {
    if p >= 2.0 && ys[i] <= 0.0 {
      raise @spec.InvalidParam("TweedieFamily (p >= 2) requires y > 0")
    }
    if p >= 1.0 && p < 2.0 && ys[i] < 0.0 {
      raise @spec.InvalidParam("TweedieFamily (1 <= p < 2) requires y >= 0")
    }
    out[i] = if p == 0.0 { ys[i] } else if ys[i] <= 0.0 { 0.5 } else { ys[i] }
  }
  out
}

///|
/// Negative binomial family for overdispersed count data with dispersion `alpha > 0`.
#derive(Eq, @debug.Debug)
pub struct NegBinomialFamily {
  alpha : Double
}

///|
pub fn NegBinomialFamily::new(
  alpha~ : Double = 1.0,
) -> NegBinomialFamily raise @spec.Refused {
  if alpha <= 0.0 || alpha.is_nan() || alpha.is_inf() {
    raise @spec.InvalidParam("NegBinomialFamily alpha must be > 0")
  }
  { alpha, }
}

///|
pub impl @spec.Family for NegBinomialFamily with fn name(_self) {
  "neg_binomial"
}

///|
pub impl @spec.Family for NegBinomialFamily with fn variance(self, mu) {
  if mu <= 0.0 {
    raise @spec.InvalidParam("NegBinomialFamily requires mu > 0")
  }
  mu + self.alpha * mu * mu
}

///|
pub impl @spec.Family for NegBinomialFamily with fn deviance_res(self, y, mu) {
  if y < 0.0 || mu <= 0.0 {
    raise @spec.InvalidParam("NegBinomialFamily requires y >= 0 and mu > 0")
  }
  let term1 = if y <= 0.0 { 0.0 } else { y * @math.ln(y / mu) }
  let inv_a = 1.0 / self.alpha
  let term2 = (y + inv_a) * @math.ln((y + inv_a) / (mu + inv_a))
  let d = 2.0 * (term1 - term2)
  if d < 0.0 {
    0.0
  } else {
    d
  }
}

///|
pub impl @spec.Family for NegBinomialFamily with fn init_mu(_self, ys) {
  Array::makei(ys.length(), fn(i) { if ys[i] <= 0.0 { 0.1 } else { ys[i] } })
}

///|
/// Inverse-Gaussian family with cubic variance function `V(mu) = mu^3`.
#derive(Eq, @debug.Debug)
pub struct InvGaussianFamily {}

///|
pub fn InvGaussianFamily::new() -> InvGaussianFamily {
  InvGaussianFamily::{ }
}

///|
pub impl @spec.Family for InvGaussianFamily with fn name(_self) {
  "inverse_gaussian"
}

///|
pub impl @spec.Family for InvGaussianFamily with fn variance(_self, mu) {
  if mu <= 0.0 {
    raise @spec.InvalidParam("InvGaussianFamily requires mu > 0")
  }
  mu * mu * mu
}

///|
pub impl @spec.Family for InvGaussianFamily with fn deviance_res(_self, y, mu) {
  if y <= 0.0 || mu <= 0.0 {
    raise @spec.InvalidParam("InvGaussianFamily requires y > 0 and mu > 0")
  }
  let d = y - mu
  d * d / (mu * mu * y)
}

///|
pub impl @spec.Family for InvGaussianFamily with fn init_mu(_self, ys) {
  Array::makei(ys.length(), fn(i) { if ys[i] <= 0.0 { 0.1 } else { ys[i] } })
}
