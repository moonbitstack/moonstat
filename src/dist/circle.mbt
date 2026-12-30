///|
/// Von Mises circular distribution on `[loc - pi, loc + pi]` with concentration `kappa >= 0`.
#derive(Eq, @debug.Debug)
pub struct VonMises {
  loc : Double
  kappa : Double
  log_norm : Double
}

///|
/// Constructs a `VonMises` distribution with `kappa >= 0`.
pub fn VonMises::new(
  kappa : Double,
  loc~ : Double = 0.0,
) -> VonMises raise @spec.Refused {
  if kappa < 0.0 || kappa.is_nan() || kappa.is_inf() {
    raise @spec.InvalidParam("kappa must be finite and >= 0")
  }
  if loc.is_nan() || loc.is_inf() {
    raise @spec.InvalidParam("loc must be finite")
  }
  let i0 = @special.bessel_i(0.0, kappa)
  { loc, kappa, log_norm: @math.ln(2.0 * @math.PI * i0), }
}

///|
pub fn VonMises::log_pdf(self : VonMises, x : Double) -> Double {
  self.kappa * @math.cos(x - self.loc) - self.log_norm
}

///|
pub fn VonMises::pdf(self : VonMises, x : Double) -> Double {
  @math.exp(self.log_pdf(x))
}

///|
pub fn VonMises::cdf(self : VonMises, x : Double) -> Double {
  let lo = self.loc - @math.PI
  let hi = self.loc + @math.PI
  if x <= lo {
    return 0.0
  }
  if x >= hi {
    return 1.0
  }
  let n = 128
  let h = (x - lo) / n.to_double()
  let mut sum = 0.0
  for i = 0; i <= n; i = i + 1 {
    let w = if i == 0 || i == n { 1.0 } else if i % 2 == 1 { 4.0 } else { 2.0 }
    sum += w * self.pdf(lo + i.to_double() * h)
  }
  (sum * h / 3.0).clamp(min=0.0, max=1.0)
}

///|
pub fn VonMises::sf(self : VonMises, x : Double) -> Double {
  1.0 - self.cdf(x)
}

///|
pub fn VonMises::ppf(self : VonMises, q : Double) -> Double raise @spec.Refused {
  invert_cdf(
    fn(x) { self.cdf(x) },
    q,
    self.loc - @math.PI,
    self.loc + @math.PI,
    false,
    false,
  )
}

///|
pub fn VonMises::mean(self : VonMises) -> Double? {
  Some(self.loc)
}

///|
pub fn VonMises::variance(self : VonMises) -> Double? {
  if self.kappa == 0.0 {
    Some(1.0)
  } else {
    Some(
      1.0 -
      @special.bessel_i(1.0, self.kappa) / @special.bessel_i(0.0, self.kappa),
    )
  }
}

///|
pub impl @spec.ContinuousDist for VonMises with fn pdf(self, x) {
  self.pdf(x)
}

///|
pub impl @spec.ContinuousDist for VonMises with fn log_pdf(self, x) {
  self.log_pdf(x)
}

///|
pub impl @spec.ContinuousDist for VonMises with fn cdf(self, x) {
  self.cdf(x)
}

///|
pub impl @spec.ContinuousDist for VonMises with fn sf(self, x) {
  self.sf(x)
}

///|
pub impl @spec.ContinuousDist for VonMises with fn ppf(self, q) {
  self.ppf(q)
}

///|
pub impl @spec.ContinuousDist for VonMises with fn mean(self) {
  self.mean()
}

///|
pub impl @spec.ContinuousDist for VonMises with fn variance(self) {
  self.variance()
}
