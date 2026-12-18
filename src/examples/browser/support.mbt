///|
priv suberror BadInput {
  BadInput(String)
}

///|
fn obj(pairs : Array[(String, Json)]) -> Json {
  Json::object(Map(pairs))
}

///|
fn jarr(xs : Array[Double]) -> Json {
  Json::array(xs.map(fn(x) { Json::number(x) }))
}

///|
fn jnull() -> Json {
  Json::null()
}

///|
fn jopt_double(x : Double?) -> Json {
  match x {
    Some(v) => Json::number(v)
    None => jnull()
  }
}

///|
fn field_double(
  j : Json,
  key : String,
  fallback : Double,
) -> Double raise BadInput {
  match j {
    Object(m) =>
      match m.get(key) {
        None => fallback
        Some(Number(v, ..)) => v
        Some(_) => raise BadInput("field `" + key + "` must be a number")
      }
    _ => raise BadInput("request must be a JSON object")
  }
}

///|
fn field_string(
  j : Json,
  key : String,
  fallback : String,
) -> String raise BadInput {
  match j {
    Object(m) =>
      match m.get(key) {
        None => fallback
        Some(String(s)) => s
        Some(_) => raise BadInput("field `" + key + "` must be a string")
      }
    _ => raise BadInput("request must be a JSON object")
  }
}

///|
fn field_doubles(j : Json, key : String) -> Array[Double] raise BadInput {
  match j {
    Object(m) =>
      match m.get(key) {
        None => raise BadInput("missing array `" + key + "`")
        Some(Array(items)) => {
          let out : Array[Double] = []
          for i, item in items {
            match item {
              Number(v, ..) => out.push(v)
              _ =>
                raise BadInput(
                  "`" + key + "` element " + i.to_string() + " is not a number",
                )
            }
          }
          out
        }
        Some(_) => raise BadInput("field `" + key + "` must be an array")
      }
    _ => raise BadInput("request must be a JSON object")
  }
}

///|
fn error_json(message : String) -> Json {
  obj([("ok", Json::boolean(false)), ("error", Json::string(message))])
}

///|
fn error_message(e : Error) -> String {
  e.to_string()
}

///|
fn conf_json(c : @moonstat.ConfInt) -> Json {
  obj([
    ("lower", Json::number(c.lower)),
    ("upper", Json::number(c.upper)),
    ("level", Json::number(c.level)),
    ("estimate", Json::number(c.estimate)),
  ])
}

///|
fn test_json(id : String, label : String, r : @moonstat.TestResult) -> Json {
  obj([
    ("id", Json::string(id)),
    ("label", Json::string(label)),
    ("ok", Json::boolean(true)),
    ("test_name", Json::string(r.test_name)),
    ("stat", Json::number(r.stat)),
    ("df", jopt_double(r.df)),
    ("p_value", Json::number(r.p_value)),
    (
      "ci",
      match r.ci {
        Some(c) => conf_json(c)
        None => jnull()
      },
    ),
    ("effect", jopt_double(r.effect)),
  ])
}

///|
fn failed_test_json(id : String, label : String, message : String) -> Json {
  obj([
    ("id", Json::string(id)),
    ("label", Json::string(label)),
    ("ok", Json::boolean(false)),
    ("error", Json::string(message)),
  ])
}
