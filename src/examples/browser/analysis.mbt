///|
fn capture_test(
  id : String,
  label : String,
  f : () -> @moonstat.TestResult raise,
) -> Json {
  let outcome : Result[Json, String] = Ok(test_json(id, label, f())) catch {
    e => Err(error_message(e))
  }
  match outcome {
    Ok(j) => j
    Err(message) => failed_test_json(id, label, message)
  }
}

///|
fn capture_conf(f : () -> @moonstat.ConfInt raise) -> Json {
  let outcome : Result[@moonstat.ConfInt, String] = Ok(f()) catch {
    e => Err(error_message(e))
  }
  match outcome {
    Ok(c) =>
      obj([
        ("ok", Json::boolean(true)),
        ("lower", Json::number(c.lower)),
        ("upper", Json::number(c.upper)),
        ("level", Json::number(c.level)),
        ("estimate", Json::number(c.estimate)),
      ])
    Err(message) =>
      obj([("ok", Json::boolean(false)), ("error", Json::string(message))])
  }
}

///|
fn chi2_normality(xs : Array[Double]) -> @moonstat.TestResult raise {
  if xs.length() < 8 {
    raise BadInput("chi-square normality check needs at least 8 observations")
  }
  let mu = @moonstat.mean(xs)
  let sigma = @moonstat.std(xs, ddof=0)
  if sigma <= 0.0 {
    raise BadInput("chi-square normality check needs non-constant data")
  }
  let model = @moonstat.Normal::new(mu~, sigma~)
  let q1 = model.ppf(0.25)
  let q2 = model.ppf(0.5)
  let q3 = model.ppf(0.75)
  let counts : Array[Double] = [0.0, 0.0, 0.0, 0.0]
  for x in xs {
    if x <= q1 {
      counts[0] += 1.0
    } else if x <= q2 {
      counts[1] += 1.0
    } else if x <= q3 {
      counts[2] += 1.0
    } else {
      counts[3] += 1.0
    }
  }
  let n = xs.length().to_double()
  let expected : Array[Double] = [n / 4.0, n / 4.0, n / 4.0, n / 4.0]
  @moonstat.chi2_gof(counts, expected~)
}

///|
fn fit_json(fit : @moonstat.LinearFit, xs : Array[Double]) -> Json {
  obj([
    ("ok", Json::boolean(true)),
    ("params", jarr(fit.params)),
    ("se", jarr(fit.se)),
    ("t_stats", jarr(fit.t_stats)),
    ("p_values", jarr(fit.p_values)),
    ("fitted", jarr(fit.fitted)),
    ("residuals", jarr(fit.residuals)),
    ("x", jarr(xs)),
    ("r2", Json::number(fit.r2)),
    ("r2_adj", Json::number(fit.r2_adj)),
    ("aic", Json::number(fit.aic)),
    ("bic", Json::number(fit.bic)),
    ("df_resid", Json::number(fit.df_resid.to_double())),
  ])
}

///|
fn run_analysis(request : String) -> Json raise {
  let root = @json.parse(request)
  let a = field_doubles(root, "a")
  let b = field_doubles(root, "b")
  let alpha = field_double(root, "alpha", 0.05)
  if alpha <= 0.0 || alpha >= 1.0 {
    raise BadInput("alpha must lie strictly between 0 and 1")
  }
  let level = 1.0 - alpha
  let popmean = field_double(root, "popmean", 0.0)
  let dist_kind = field_string(root, "dist", "normal")
  let dist_p1 = field_double(root, "p1", 0.0)
  let dist_p2 = field_double(root, "p2", 1.0)
  let summary = obj([
    ("n_a", Json::number(a.length().to_double())),
    ("n_b", Json::number(b.length().to_double())),
    ("mean_a", Json::number(@moonstat.mean(a))),
    ("sd_a", Json::number(@moonstat.std(a, ddof=1))),
    ("median_a", Json::number(@moonstat.median(a))),
    ("mean_b", Json::number(@moonstat.mean(b))),
    ("sd_b", Json::number(@moonstat.std(b, ddof=1))),
    ("median_b", Json::number(@moonstat.median(b))),
  ])
  let ci = obj([
    ("mean_a", capture_conf(() => @moonstat.mean_ci(a, level~))),
    ("mean_diff", capture_conf(() => @moonstat.mean_diff_ci(a, b, level~))),
  ])
  let tests : Array[Json] = [
    capture_test("t_ind", "Welch two-sample t", () => {
      @moonstat.t_test_ind(a, b, level~)
    }),
    capture_test("t_1samp", "One-sample t", () => {
      @moonstat.t_test_1samp(a, popmean~, level~)
    }),
    capture_test("chi2_gof", "Chi-square normality (4 bins)", () => {
      chi2_normality(a)
    }),
    capture_test("mann_whitney", "Mann-Whitney U", () => {
      @moonstat.mann_whitney_u(a, b)
    }),
  ]
  let glm : Json = try {
    let x : Array[Array[Double]] = Array::makei(a.length(), fn(i) {
      [1.0, (i + 1).to_double()]
    })
    let index : Array[Double] = Array::makei(a.length(), fn(i) {
      (i + 1).to_double()
    })
    let fit = @moonstat.ols(x, a)
    fit_json(fit, index)
  } catch {
    e =>
      obj([
        ("ok", Json::boolean(false)),
        ("error", Json::string(error_message(e))),
      ])
  }
  let dist : Json = build_curve(dist_kind, dist_p1, dist_p2) catch {
    e =>
      obj([
        ("ok", Json::boolean(false)),
        ("error", Json::string(error_message(e))),
      ])
  }
  obj([
    ("ok", Json::boolean(true)),
    ("alpha", Json::number(alpha)),
    ("level", Json::number(level)),
    ("samples", summary),
    ("ci", ci),
    ("tests", Json::array(tests)),
    ("glm", glm),
    ("dist", dist),
  ])
}
