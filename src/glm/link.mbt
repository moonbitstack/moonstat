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
/// Complementary log-log link `g(mu) = ln(-ln(1 - mu))` for asymmetric binary and survival models.
#derive(Eq, @debug.Debug)
pub struct CloglogLink {}

///|
pub fn CloglogLink::new() -> CloglogLink {
  CloglogLink::{ }
}

///|
pub impl @spec.Link for CloglogLink with fn link(_self, mu) {
  if mu <= 0.0 || mu >= 1.0 {
    raise @spec.InvalidParam("cloglog link requires mu in (0, 1)")
  }
  @math.ln(-@math.ln(1.0 - mu))
}

///|
pub impl @spec.Link for CloglogLink with fn inv_link(_self, eta) {
  let e = @math.exp(eta.clamp(min=-30.0, max=30.0))
  (1.0 - @math.exp(-e)).clamp(min=1.0e-12, max=1.0 - 1.0e-12)
}

///|
pub impl @spec.Link for CloglogLink with fn deriv(_self, mu) {
  if mu <= 0.0 || mu >= 1.0 {
    raise @spec.InvalidParam("cloglog link derivative requires mu in (0, 1)")
  }
  -1.0 / ((1.0 - mu) * @math.ln(1.0 - mu))
}
