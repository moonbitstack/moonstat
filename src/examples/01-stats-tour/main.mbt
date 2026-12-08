///|
fn main {
  try {
    let norm = @moonstat.Normal::new(mu=10.0, sigma=2.0)
    let p95 = norm.ppf(0.95)
    println("Normal(10, 2) 95th percentile: " + p95.to_string())

    let grp_a : Array[Double] = [10.2, 11.1, 9.8, 10.7, 11.4, 10.5]
    let grp_b : Array[Double] = [8.4, 8.9, 9.1, 8.2, 8.7, 9.0]
    let ci = @moonstat.mean_ci(grp_a)
    let t_res = @moonstat.t_test_ind(grp_a, grp_b)
    println(
      "Group A 95% CI: [" +
      ci.lower.to_string() +
      ", " +
      ci.upper.to_string() +
      "]",
    )
    println(
      "Welch t = " +
      t_res.stat.to_string() +
      ", p = " +
      t_res.p_value.to_string(),
    )

    let rng = @moonrand.seeded(b"moonstat-tour-01")
    let boot = @moonstat.bootstrap_ci(
      grp_a,
      fn(a) raise @moonstat.Refused { @moonstat.mean(a) },
      rng,
      n_resamples=200,
    )
    println(
      "Bootstrap CI: [" +
      boot.lower.to_string() +
      ", " +
      boot.upper.to_string() +
      "]",
    )

    let sx = @col.Series::from_f64("dose", [1.0, 2.0, 3.0, 4.0, 5.0])
    let sy = @col.Series::from_f64("response", [2.1, 3.9, 6.2, 7.8, 10.1])
    let df = @col.DataFrame::new([sx, sy]) catch { _ => abort("df error") }
    let fit = @moonstat.ols_df(
      df,
      y_col="response",
      x_cols=["dose"],
      cov_type=HC0,
    )
    println(
      "OLS b0=" +
      fit.params[0].to_string() +
      ", b1=" +
      fit.params[1].to_string() +
      ", R2=" +
      fit.r2.to_string(),
    )

    let series : Array[Double] = [
      10.0, 12.0, 14.0, 11.0, 14.0, 16.0, 18.0, 15.0, 18.0, 20.0,
    ]
    let arima = @moonstat.fit_arima(series, p=1, d=1)
    let fc = arima.forecast(3)
    println("ARIMA(1,1) h=1 forecast: " + fc[0].to_string())
  } catch {
    e => println("error: " + e.message())
  }
}
