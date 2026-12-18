///|
const CURVE_STEPS : Int32 = 180

///|
fn sample_curve(
  lo : Double,
  hi : Double,
  density : (Double) -> Double,
) -> Array[Double] {
  let ys : Array[Double] = Array(capacity=CURVE_STEPS)
  let span = hi - lo
  for i in 0..<CURVE_STEPS {
    let t = (i.to_double() + 0.5) / CURVE_STEPS.to_double()
    ys.push(density(lo + span * t))
  }
  ys
}

///|
fn grid(lo : Double, hi : Double) -> Array[Double] {
  let xs : Array[Double] = Array(capacity=CURVE_STEPS)
  let span = hi - lo
  for i in 0..<CURVE_STEPS {
    let t = (i.to_double() + 0.5) / CURVE_STEPS.to_double()
    xs.push(lo + span * t)
  }
  xs
}

///|
fn curve_json(
  kind : String,
  p1 : Double,
  p2 : Double,
  lo : Double,
  hi : Double,
  density : (Double) -> Double,
) -> Json {
  obj([
    ("ok", Json::boolean(true)),
    ("kind", Json::string(kind)),
    ("p1", Json::number(p1)),
    ("p2", Json::number(p2)),
    ("xmin", Json::number(lo)),
    ("xmax", Json::number(hi)),
    ("xs", jarr(grid(lo, hi))),
    ("ys", jarr(sample_curve(lo, hi, density))),
  ])
}

///|
fn build_curve(kind : String, p1 : Double, p2 : Double) -> Json raise {
  match kind {
    "normal" => {
      let d = @moonstat.Normal::new(mu=p1, sigma=p2)
      curve_json(kind, p1, p2, p1 - 4.2 * p2, p1 + 4.2 * p2, fn(x) { d.pdf(x) })
    }
    "student_t" => {
      let d = @moonstat.StudentT::new(p1)
      curve_json(kind, p1, p2, -6.0, 6.0, fn(x) { d.pdf(x) })
    }
    "chi_squared" => {
      let d = @moonstat.ChiSquared::new(p1)
      let hi = (p1 + 6.0 * (2.0 * p1).sqrt()).max(8.0)
      curve_json(kind, p1, p2, 0.0, hi, fn(x) { d.pdf(x) })
    }
    "exponential" => {
      let d = @moonstat.Exponential::new(rate=p1)
      curve_json(kind, p1, p2, 0.0, 6.0 / p1, fn(x) { d.pdf(x) })
    }
    "lognormal" => {
      let d = @moonstat.LogNormal::new(mu=p1, sigma=p2)
      curve_json(
        kind,
        p1,
        p2,
        @math.exp(p1 - 3.6 * p2),
        @math.exp(p1 + 3.2 * p2),
        fn(x) { d.pdf(x) },
      )
    }
    "gamma" => {
      let d = @moonstat.Gamma::new(p1, rate=p2)
      let mean = p1 / p2
      let sd = p1.sqrt() / p2
      curve_json(kind, p1, p2, 0.0, (mean + 5.0 * sd).max(mean * 3.0), fn(x) {
        d.pdf(x)
      })
    }
    "beta" => {
      let d = @moonstat.Beta::new(p1, p2)
      curve_json(kind, p1, p2, 0.0, 1.0, fn(x) { d.pdf(x) })
    }
    "uniform" => {
      let d = @moonstat.Uniform::new(a=p1, b=p2)
      let pad = (p2 - p1) * 0.08
      curve_json(kind, p1, p2, p1 - pad, p2 + pad, fn(x) { d.pdf(x) })
    }
    "cauchy" => {
      let d = @moonstat.Cauchy::new(loc=p1, scale=p2)
      curve_json(kind, p1, p2, p1 - 10.0 * p2, p1 + 10.0 * p2, fn(x) {
        d.pdf(x)
      })
    }
    "weibull" => {
      let d = @moonstat.Weibull::new(p1, scale=p2)
      curve_json(kind, p1, p2, 0.0, 5.0 * p2, fn(x) { d.pdf(x) })
    }
    _ => raise BadInput("unknown distribution family `" + kind + "`")
  }
}
