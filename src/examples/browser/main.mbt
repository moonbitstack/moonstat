///|
#export_name("moonstat_dist_curve")
pub fn dist_curve(kind : String, p1 : Double, p2 : Double) -> String {
  let result : Result[Json, String] = Ok(build_curve(kind, p1, p2)) catch {
    e => Err(e.to_string())
  }
  match result {
    Ok(j) => j.stringify()
    Err(msg) => error_json(msg).stringify()
  }
}

///|
#export_name("moonstat_analyze")
pub fn analyze(request : String) -> String {
  let result : Result[Json, String] = Ok(run_analysis(request)) catch {
    e => Err(e.to_string())
  }
  match result {
    Ok(j) => j.stringify()
    Err(msg) => error_json(msg).stringify()
  }
}
