///|
/// Pairwise post-hoc comparison entry from `tukey_hsd` or `dunn_test`.
#derive(Eq, @debug.Debug)
pub(all) struct PairwiseResult {
  group_a : Int32
  group_b : Int32
  stat : Double
  p_value : Double
  p_adjusted : Double
  diff : Double
}

///|
/// Result of a balanced two-way ANOVA with main effects A, B, and interaction A:B.
#derive(Eq, @debug.Debug)
pub(all) struct AnovaTwoWayResult {
  effect_a : @spec.TestResult
  effect_b : @spec.TestResult
  interaction : @spec.TestResult
}

///|
/// Dunn's non-parametric pairwise post-hoc test after a Kruskal-Wallis test.
pub fn dunn_test(
  groups : Array[Array[Double]],
  adjust~ : PAdjustMethod = BhFdr,
) -> Array[PairwiseResult] raise @spec.Refused {
  let k = groups.length()
  if k < 2 {
    raise @spec.InvalidParam("dunn_test requires at least 2 groups")
  }
  let pooled : Array[Double] = []
  let offsets : Array[Int32] = []
  let sizes : Array[Int32] = []
  for g in groups {
    @spec.check_finite_array(g[:], 1)
    offsets.push(pooled.length())
    sizes.push(g.length())
    for v in g {
      pooled.push(v)
    }
  }
  let n = pooled.length()
  let nf = n.to_double()
  let r = @spec.ranks(pooled[:])
  let sorted = @spec.sorted_copy(pooled[:])
  let tie_sum = tie_correction_sum(sorted)
  let factor = nf * (nf + 1.0) / 12.0 - tie_sum / (12.0 * (nf - 1.0))
  let mean_ranks = Array::makei(k, fn(gi) {
    let mut s = 0.0
    for j = 0; j < sizes[gi]; j = j + 1 {
      s += r[offsets[gi] + j]
    }
    s / sizes[gi].to_double()
  })
  let norm = @dist.Normal::new()
  let pairs : Array[(Int32, Int32, Double, Double, Double)] = []
  let raw_p : Array[Double] = []
  for i = 0; i < k; i = i + 1 {
    for j = i + 1; j < k; j = j + 1 {
      let diff = mean_ranks[i] - mean_ranks[j]
      let se = (factor *
      (1.0 / sizes[i].to_double() + 1.0 / sizes[j].to_double())).sqrt()
      let z = if se <= 0.0 { 0.0 } else { diff / se }
      let p = 2.0 * norm.sf(z.abs())
      pairs.push((i, j, z, p, diff))
      raw_p.push(p)
    }
  }
  let adj = adjust_pvalues(raw_p[:], method_=adjust)
  Array::makei(pairs.length(), fn(idx) {
    let (a, b, stat, p_value, diff) = pairs[idx]
    { group_a: a, group_b: b, stat, p_value, p_adjusted: adj[idx], diff, }
  })
}

///|
/// Tukey-Kramer HSD pairwise post-hoc test using Bonferroni-Holm adjusted Student-t p-values.
pub fn tukey_hsd(
  groups : Array[Array[Double]],
) -> Array[PairwiseResult] raise @spec.Refused {
  let k = groups.length()
  if k < 2 {
    raise @spec.InvalidParam("tukey_hsd requires at least 2 groups")
  }
  let mut total_n = 0
  let means : Array[Double] = []
  let sizes : Array[Int32] = []
  let mut sse = 0.0
  for g in groups {
    @spec.check_finite_array(g[:], 1)
    let m = @spec.mean(g[:])
    means.push(m)
    sizes.push(g.length())
    total_n += g.length()
    for v in g {
      let d = v - m
      sse += d * d
    }
  }
  let df_resid = total_n - k
  if df_resid <= 0 {
    raise @spec.InsufficientData(need=k + 1, got=total_n)
  }
  let mse = sse / df_resid.to_double()
  let tdist = @dist.StudentT::new(df_resid.to_double())
  let pairs : Array[(Int32, Int32, Double, Double, Double)] = []
  let raw_p : Array[Double] = []
  for i = 0; i < k; i = i + 1 {
    for j = i + 1; j < k; j = j + 1 {
      let diff = means[i] - means[j]
      let se = (mse * (1.0 / sizes[i].to_double() + 1.0 / sizes[j].to_double())).sqrt()
      let t_stat = if se <= 0.0 { 0.0 } else { diff / se }
      let p = 2.0 * tdist.sf(t_stat.abs())
      pairs.push((i, j, t_stat, p, diff))
      raw_p.push(p)
    }
  }
  let adj = adjust_pvalues(raw_p[:], method_=Holm)
  Array::makei(pairs.length(), fn(idx) {
    let (a, b, stat, p_value, diff) = pairs[idx]
    { group_a: a, group_b: b, stat, p_value, p_adjusted: adj[idx], diff, }
  })
}

///|
/// Balanced two-way ANOVA on a 3D cell array `cells[level_a][level_b][rep]`.
pub fn anova_twoway(
  cells : Array[Array[Array[Double]]],
) -> AnovaTwoWayResult raise @spec.Refused {
  let a = cells.length()
  if a < 2 {
    raise @spec.InvalidParam("factor A requires at least 2 levels")
  }
  let b = cells[0].length()
  if b < 2 {
    raise @spec.InvalidParam("factor B requires at least 2 levels")
  }
  let r = cells[0][0].length()
  if r < 1 {
    raise @spec.InvalidParam("each cell requires at least 1 observation")
  }
  let mut grand = 0.0
  let total_n = a * b * r
  let mean_a = Array::make(a, 0.0)
  let mean_b = Array::make(b, 0.0)
  let mean_ab = Array::makei(a, fn(_) { Array::make(b, 0.0) })
  for i = 0; i < a; i = i + 1 {
    if cells[i].length() != b {
      raise @spec.ShapeMismatch("two-way ANOVA cells must be balanced")
    }
    for j = 0; j < b; j = j + 1 {
      if cells[i][j].length() != r {
        raise @spec.ShapeMismatch("two-way ANOVA replicates must be balanced")
      }
      @spec.check_finite_array(cells[i][j][:], 1)
      let mut s = 0.0
      for v in cells[i][j] {
        s += v
      }
      mean_ab[i][j] = s / r.to_double()
      mean_a[i] += s
      mean_b[j] += s
      grand += s
    }
  }
  grand /= total_n.to_double()
  for i = 0; i < a; i = i + 1 {
    mean_a[i] /= (b * r).to_double()
  }
  for j = 0; j < b; j = j + 1 {
    mean_b[j] /= (a * r).to_double()
  }
  let mut ssa = 0.0
  let mut ssb = 0.0
  let mut ssab = 0.0
  let mut sse = 0.0
  for i = 0; i < a; i = i + 1 {
    let da = mean_a[i] - grand
    ssa += (b * r).to_double() * da * da
  }
  for j = 0; j < b; j = j + 1 {
    let db = mean_b[j] - grand
    ssb += (a * r).to_double() * db * db
  }
  for i = 0; i < a; i = i + 1 {
    for j = 0; j < b; j = j + 1 {
      let dab = mean_ab[i][j] - mean_a[i] - mean_b[j] + grand
      ssab += r.to_double() * dab * dab
      for v in cells[i][j] {
        let e = v - mean_ab[i][j]
        sse += e * e
      }
    }
  }
  let dfa = (a - 1).to_double()
  let dfb = (b - 1).to_double()
  let dfab = ((a - 1) * (b - 1)).to_double()
  let dfe = (a * b * (r - 1)).to_double()
  if dfe <= 0.0 {
    raise @spec.InsufficientData(need=2, got=r)
  }
  let mse = sse / dfe
  let sst = ssa + ssb + ssab + sse
  let mk = fn(
    name : String,
    ss : Double,
    df : Double,
  ) -> @spec.TestResult raise @spec.Refused {
    let f = if mse <= 0.0 { 0.0 } else { ss / df / mse }
    let p = @dist.FDist::new(df, dfe).sf(f)
    {
      test_name: name,
      stat: f,
      p_value: p,
      df: Some(df),
      ci: None,
      effect: Some(if sst <= 0.0 { 0.0 } else { ss / sst }),
    }
  }
  {
    effect_a: mk("anova_twoway_A", ssa, dfa),
    effect_b: mk("anova_twoway_B", ssb, dfb),
    interaction: mk("anova_twoway_AxB", ssab, dfab),
  }
}

///|
/// One-way repeated-measures ANOVA on `data[subject][condition]`.
pub fn anova_rm(
  data : Array[Array[Double]],
) -> @spec.TestResult raise @spec.Refused {
  let n = data.length()
  if n < 2 {
    raise @spec.InsufficientData(need=2, got=n)
  }
  let k = data[0].length()
  if k < 2 {
    raise @spec.InvalidParam("anova_rm requires at least 2 conditions")
  }
  let row_mean = Array::make(n, 0.0)
  let col_mean = Array::make(k, 0.0)
  let mut grand = 0.0
  for i = 0; i < n; i = i + 1 {
    if data[i].length() != k {
      raise @spec.ShapeMismatch(
        "all subjects must have the same condition count",
      )
    }
    @spec.check_finite_array(data[i][:], k)
    for j = 0; j < k; j = j + 1 {
      let v = data[i][j]
      row_mean[i] += v
      col_mean[j] += v
      grand += v
    }
  }
  grand /= (n * k).to_double()
  for i = 0; i < n; i = i + 1 {
    row_mean[i] /= k.to_double()
  }
  for j = 0; j < k; j = j + 1 {
    col_mean[j] /= n.to_double()
  }
  let mut ss_cond = 0.0
  let mut ss_err = 0.0
  for j = 0; j < k; j = j + 1 {
    let d = col_mean[j] - grand
    ss_cond += n.to_double() * d * d
  }
  for i = 0; i < n; i = i + 1 {
    for j = 0; j < k; j = j + 1 {
      let e = data[i][j] - row_mean[i] - col_mean[j] + grand
      ss_err += e * e
    }
  }
  let df1 = (k - 1).to_double()
  let df2 = ((n - 1) * (k - 1)).to_double()
  let ms_cond = ss_cond / df1
  let ms_err = ss_err / df2
  let f = if ms_err <= 0.0 { 0.0 } else { ms_cond / ms_err }
  let p = @dist.FDist::new(df1, df2).sf(f)
  let eta_p = if ss_cond + ss_err <= 0.0 {
    0.0
  } else {
    ss_cond / (ss_cond + ss_err)
  }
  {
    test_name: "anova_rm",
    stat: f,
    p_value: p,
    df: Some(df1),
    ci: None,
    effect: Some(eta_p),
  }
}
