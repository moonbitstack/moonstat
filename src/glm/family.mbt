///|
#derive(Eq, @debug.Debug)
pub(all) enum CovType {
  NonRobust
  HC0
  HC1
  HC3
}

///|
pub(all) struct IdentityLink {}

///|
pub fn IdentityLink::new() -> IdentityLink {
  IdentityLink::{ }
}

///|
pub impl @spec.Link for IdentityLink with fn link(_self, mu) {
  mu
}

///|
pub impl @spec.Link for IdentityLink with fn inv_link(_self, eta) {
  eta
}

///|
pub impl @spec.Link for IdentityLink with fn deriv(_self, _mu) {
  1.0
}

///|
pub(all) struct LogLink {}

///|
pub fn LogLink::new() -> LogLink {
  LogLink::{ }
}

///|
pub impl @spec.Link for LogLink with fn link(_self, mu) {
  if mu <= 0.0 {
    raise @spec.InvalidParam("LogLink requires mu > 0")
  }
  @math.ln(mu)
}

///|
pub impl @spec.Link for LogLink with fn inv_link(_self, eta) {
  @math.exp(eta)
}

///|
pub impl @spec.Link for LogLink with fn deriv(_self, mu) {
  if mu <= 0.0 {
    raise @spec.InvalidParam("LogLink deriv requires mu > 0")
  }
  1.0 / mu
}

///|
pub(all) struct LogitLink {}

///|
pub fn LogitLink::new() -> LogitLink {
  LogitLink::{ }
}

///|
pub impl @spec.Link for LogitLink with fn link(_self, mu) {
  if mu <= 0.0 || mu >= 1.0 {
    raise @spec.InvalidParam("LogitLink requires mu in (0, 1)")
  }
  @math.ln(mu / (1.0 - mu))
}

///|
pub impl @spec.Link for LogitLink with fn inv_link(_self, eta) {
  if eta >= 0.0 {
    1.0 / (1.0 + @math.exp(-eta))
  } else {
    let e = @math.exp(eta)
    e / (1.0 + e)
  }
}

///|
pub impl @spec.Link for LogitLink with fn deriv(_self, mu) {
  if mu <= 0.0 || mu >= 1.0 {
    raise @spec.InvalidParam("LogitLink deriv requires mu in (0, 1)")
  }
  1.0 / (mu * (1.0 - mu))
}

///|
pub(all) struct InverseLink {}

///|
pub fn InverseLink::new() -> InverseLink {
  InverseLink::{ }
}

///|
pub impl @spec.Link for InverseLink with fn link(_self, mu) {
  if mu == 0.0 {
    raise @spec.InvalidParam("InverseLink requires mu != 0")
  }
  1.0 / mu
}

///|
pub impl @spec.Link for InverseLink with fn inv_link(_self, eta) {
  1.0 / eta
}

///|
pub impl @spec.Link for InverseLink with fn deriv(_self, mu) {
  if mu == 0.0 {
    raise @spec.InvalidParam("InverseLink deriv requires mu != 0")
  }
  -1.0 / (mu * mu)
}

///|
pub(all) struct ProbitLink {}

///|
pub fn ProbitLink::new() -> ProbitLink {
  ProbitLink::{ }
}

///|
pub impl @spec.Link for ProbitLink with fn link(_self, mu) {
  @dist.Normal::new().ppf(mu)
}

///|
pub impl @spec.Link for ProbitLink with fn inv_link(_self, eta) {
  @dist.Normal::new().cdf(eta) catch {
    _ => 0.5
  }
}

///|
pub impl @spec.Link for ProbitLink with fn deriv(_self, mu) {
  let norm = @dist.Normal::new()
  let z = norm.ppf(mu)
  let p = norm.pdf(z)
  if p <= 0.0 {
    raise @spec.InvalidParam("ProbitLink derivative underflow")
  }
  1.0 / p
}

///|
pub(all) struct Gaussian {}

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
/// Construct a `PowerLink` with exponent `power`.
pub fn PowerLink::new(power : Double) -> PowerLink raise @spec.Refused {
  if power.is_nan() || power.is_inf() {
    raise @spec.InvalidParam("PowerLink power must be finite")
  }
  { power, }
}

///|
pub impl @spec.Link for PowerLink with fn link(self, mu) {
  if mu <= 0.0 {
    raise @spec.InvalidParam("PowerLink requires mu > 0")
  }
  if self.power == 0.0 {
    @math.ln(mu)
  } else {
    @math.pow(mu, self.power)
  }
}

///|
pub impl @spec.Link for PowerLink with fn inv_link(self, eta) {
  if self.power == 0.0 {
    @math.exp(eta)
  } else {
    @math.pow(@cmp.maximum(1.0e-12, eta), 1.0 / self.power)
  }
}

///|
pub impl @spec.Link for PowerLink with fn deriv(self, mu) {
  if mu <= 0.0 {
    raise @spec.InvalidParam("PowerLink deriv requires mu > 0")
  }
  if self.power == 0.0 {
    1.0 / mu
  } else {
    self.power * @math.pow(mu, self.power - 1.0)
  }
}

///|
/// Tweedie exponential dispersion family with variance function `V(mu) = mu^var_power`.
/// Supports Gaussian (`0`), Poisson (`1`), compound Poisson-Gamma (`1 < p < 2`), Gamma (`2`),
/// and Inverse-Gaussian (`3`).
pub(all) struct TweedieFamily {
  var_power : Double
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
