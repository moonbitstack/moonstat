const NS = "http://www.w3.org/2000/svg";

const FAMILIES = {
  normal: { label: "Normal", params: [{ key: "p1", label: "μ", value: "0" }, { key: "p2", label: "σ", value: "1" }] },
  student_t: { label: "Student t", params: [{ key: "p1", label: "df", value: "8" }] },
  chi_squared: { label: "χ²", params: [{ key: "p1", label: "df", value: "5" }] },
  exponential: { label: "Exponential", params: [{ key: "p1", label: "rate λ", value: "1" }] },
  lognormal: { label: "Log-normal", params: [{ key: "p1", label: "μ", value: "0" }, { key: "p2", label: "σ", value: "0.6" }] },
  gamma: { label: "Gamma", params: [{ key: "p1", label: "shape k", value: "2.5" }, { key: "p2", label: "rate β", value: "1" }] },
  beta: { label: "Beta", params: [{ key: "p1", label: "α", value: "2" }, { key: "p2", label: "β", value: "5" }] },
  uniform: { label: "Uniform", params: [{ key: "p1", label: "a", value: "0" }, { key: "p2", label: "b", value: "1" }] },
  cauchy: { label: "Cauchy", params: [{ key: "p1", label: "loc", value: "0" }, { key: "p2", label: "scale", value: "1" }] },
  weibull: { label: "Weibull", params: [{ key: "p1", label: "shape k", value: "1.5" }, { key: "p2", label: "scale λ", value: "1" }] },
};

const state = {
  engine: null,
  family: "normal",
  lastData: null,
  lastRequest: null,
  timer: 0,
  seq: 0,
};

const $ = (id) => document.getElementById(id);
const isZh = () => (document.documentElement.lang || "en").toLowerCase().startsWith("zh");
const t = (en, zh) => (isZh() ? zh : en);
const fmt = (value, digits = 4) => {
  if (typeof value !== "number" || !Number.isFinite(value)) return "—";
  const a = Math.abs(value);
  if (a !== 0 && (a < 1e-4 || a >= 1e6)) return value.toExponential(2).replace(/^-/, "\u2212");
  const fixed = value.toFixed(digits);
  const trimmed = fixed.indexOf(".") === -1 ? fixed : fixed.replace(/\.?0+$/, "");
  return trimmed.replace(/^-/, "\u2212");
};
const fmtP = (p) => {
  if (typeof p !== "number" || !Number.isFinite(p)) return "—";
  if (p < 0.001) return p.toExponential(2);
  return p.toFixed(4);
};
const fmtSigned = (value, digits = 4) => {
  if (typeof value !== "number" || !Number.isFinite(value)) return "—";
  const s = fmt(value, digits);
  return value > 0 ? "+" + s : s;
};

/* Choose clean tick positions covering [lo, hi]. */
const niceAxis = (lo, hi, target, options) => {
  const span = hi - lo;
  if (!(span > 0)) return { min: lo, max: hi === lo ? lo + 1 : hi, step: 1, ticks: [lo] };
  const raw = span / target;
  const mag = Math.pow(10, Math.floor(Math.log10(raw) + 1e-9));
  const norm = raw / mag;
  let nice = options[options.length - 1];
  for (const option of options) {
    if (norm <= option + 1e-9) { nice = option; break; }
  }
  const step = nice * mag;
  const min = Math.floor(lo / step + 1e-9) * step;
  const max = Math.ceil(hi / step - 1e-9) * step;
  const ticks = [];
  const count = Math.round((max - min) / step);
  for (let i = 0; i <= count; i++) ticks.push(Number((min + i * step).toFixed(10)));
  return { min, max, step, ticks };
};

const tickDigits = (step) => {
  if (step >= 1) return 0;
  const digits = step.toPrecision(12).replace(/^0\./, "").replace(/0+$/, "");
  return Math.min(6, digits.length);
};

const el = (tag, attrs, parent) => {
  const node = document.createElementNS(NS, tag);
  if (attrs) {
    Object.keys(attrs).forEach((key) => {
      if (attrs[key] !== null && attrs[key] !== undefined) node.setAttribute(key, attrs[key]);
    });
  }
  if (parent) parent.appendChild(node);
  return node;
};
const htmlEl = (tag, attrs, parent) => {
  const node = document.createElement(tag);
  if (attrs) {
    Object.keys(attrs).forEach((key) => {
      if (key === "text") node.textContent = attrs[key];
      else if (key === "class") node.className = attrs[key];
      else node.setAttribute(key, attrs[key]);
    });
  }
  if (parent) parent.appendChild(node);
  return node;
};

const parseNumbers = (text) => {
  const tokens = text.split(/[\s,;]+/).filter(Boolean);
  const values = [];
  for (const token of tokens) {
    const n = Number(token);
    if (!Number.isFinite(n)) return { ok: false, bad: token };
    values.push(n);
  }
  return { ok: true, values };
};

const setStatus = (kind, text) => {
  const box = $("lab-status");
  if (!box) return;
  box.dataset.state = kind;
  const label = $("lab-status-text");
  if (label) label.textContent = text;
};

const renderFamTabs = () => {
  const wrap = $("fam-tabs");
  if (!wrap) return;
  wrap.innerHTML = "";
  Object.keys(FAMILIES).forEach((key) => {
    const btn = htmlEl("button", { type: "button", class: "famtab", "aria-pressed": String(key === state.family), text: FAMILIES[key].label }, wrap);
    btn.addEventListener("click", () => {
      if (state.family === key) return;
      state.family = key;
      renderFamTabs();
      applyFamilyParams(true);
      schedule();
    });
  });
};

const applyFamilyParams = (useDefaults) => {
  const config = FAMILIES[state.family];
  const p1 = config.params[0];
  const p2 = config.params[1];
  $("label-p1").textContent = p1 ? p1.label : "p1";
  if (p1 && (useDefaults || !$("param-1").value)) $("param-1").value = p1.value;
  const field2 = $("field-p2");
  if (p2) {
    field2.hidden = false;
    $("label-p2").textContent = p2.label;
    if (useDefaults || !$("param-2").value) $("param-2").value = p2.value;
  } else {
    field2.hidden = true;
    $("param-2").value = "0";
  }
};

const buildRequest = () => {
  const a = parseNumbers($("sample-a").value);
  if (!a.ok) return { ok: false, error: t("Specimen A contains a non-number: ", "样本 A 含非数字：") + a.bad };
  const b = parseNumbers($("sample-b").value);
  if (!b.ok) return { ok: false, error: t("Specimen B contains a non-number: ", "样本 B 含非数字：") + b.bad };
  const alpha = Number($("alpha").value);
  const popmean = Number($("popmean").value);
  const p1 = Number($("param-1").value);
  const p2 = Number($("param-2").value);
  if (!Number.isFinite(popmean)) return { ok: false, error: t("Null mean must be a number.", "原假设均值必须是数字。") };
  if (!Number.isFinite(p1) || !Number.isFinite(p2)) return { ok: false, error: t("Distribution parameters must be numbers.", "分布参数必须是数字。") };
  return {
    ok: true,
    request: {
      a: a.values,
      b: b.values,
      alpha,
      popmean,
      dist: state.family,
      p1,
      p2,
    },
  };
};

const drawDistribution = (dist, request) => {
  const svg = $("chart-dist");
  svg.innerHTML = "";
  const W = 620, H = 320;
  const m = { l: 56, r: 20, t: 22, b: 46 };
  const pw = W - m.l - m.r, ph = H - m.t - m.b;
  if (!dist || !dist.ok) {
    const msg = el("text", { x: W / 2, y: H / 2, "text-anchor": "middle", class: "tick" }, svg);
    msg.textContent = (dist && dist.error) || t("Distribution unavailable", "分布不可用");
    $("panel-a-meta").textContent = "—";
    return;
  }
  const xs = dist.xs, ys = dist.ys;
  const n = xs.length;
  const xmin = dist.xmin, xmax = dist.xmax;
  let ymax = 0;
  ys.forEach((v) => { if (Number.isFinite(v) && v > ymax) ymax = v; });
  if (!(ymax > 0)) ymax = 1;
  ymax *= 1.12;
  const x = (v) => m.l + ((v - xmin) / (xmax - xmin)) * pw;
  const y = (v) => m.t + ph - (Math.max(0, v) / ymax) * ph;

  for (let i = 0; i <= 4; i++) {
    const gy = m.t + (ph * i) / 4;
    el("line", { x1: m.l, y1: gy, x2: m.l + pw, y2: gy, class: "gridline" }, svg);
    const lab = el("text", { x: m.l - 8, y: gy + 3.5, "text-anchor": "end", class: "tick-num" }, svg);
    lab.textContent = fmt(ymax * (1 - i / 4), 2);
  }
  for (let i = 0; i <= 5; i++) {
    const gx = m.l + (pw * i) / 5;
    el("line", { x1: gx, y1: m.t, x2: gx, y2: m.t + ph, class: "gridline" }, svg);
    const lab = el("text", { x: gx, y: m.t + ph + 20, "text-anchor": "middle", class: "tick-num" }, svg);
    lab.textContent = fmt(xmin + ((xmax - xmin) * i) / 5, Math.abs(xmax - xmin) > 20 ? 0 : 2);
  }
  el("line", { x1: m.l, y1: m.t + ph, x2: m.l + pw, y2: m.t + ph, class: "axis" }, svg);
  el("line", { x1: m.l, y1: m.t, x2: m.l, y2: m.t + ph, class: "axis" }, svg);

  let d = "";
  ys.forEach((v, i) => {
    const px = x(xs[i]), py = y(Number.isFinite(v) ? v : 0);
    d += (i === 0 ? "M" : "L") + px.toFixed(2) + " " + py.toFixed(2);
  });
  el("path", { d: d + "L" + (m.l + pw) + " " + (m.t + ph) + "L" + m.l + " " + (m.t + ph) + "Z", class: "curve-fill" }, svg);
  el("path", { d, class: "curve" }, svg);

  let peak = 0;
  ys.forEach((v, i) => { if (v > ys[peak]) peak = i; });
  el("circle", { cx: x(xs[peak]), cy: y(ys[peak]), r: 3.2, class: "pt" }, svg);
  const peakLabel = el("text", { x: Math.min(x(xs[peak]) + 13, W - 96), y: Math.max(y(ys[peak]) - 9, 14), class: "tick-strong" }, svg);
  peakLabel.textContent = "x = " + fmt(xs[peak], 2) + "  ·  f = " + fmt(ys[peak], 3);
  const axisLabel = el("text", { x: W - m.r, y: H - 10, "text-anchor": "end", class: "tick" }, svg);
  const paramText = FAMILIES[state.family].params.map((p) => p.label + " = " + fmt(Number(p.key === "p1" ? request.p1 : request.p2), 3)).join(", ");
  axisLabel.textContent = "x  ·  " + FAMILIES[state.family].label + "(" + paramText + ")";

  const meta = $("panel-a-meta");
  meta.textContent = "n = " + n + " · peak f = " + fmt(ys[peak], 3);
  svg.setAttribute("aria-label", t("Probability density curve of ", "概率密度曲线：") + FAMILIES[state.family].label);
};

const drawIntervals = (data) => {
  const svg = $("chart-ci");
  svg.innerHTML = "";
  const W = 340, H = 196;
  const rows = [];
  if (data.ci.mean_a && data.ci.mean_a.ok) {
    rows.push({ label: t("Mean A", "A 均值"), ...data.ci.mean_a, color: "navy" });
  }
  if (data.ci.mean_diff && data.ci.mean_diff.ok) {
    rows.push({ label: t("A − B", "A − B"), ...data.ci.mean_diff, color: "salmon" });
  }
  if (!rows.length) {
    const msg = el("text", { x: W / 2, y: H / 2, "text-anchor": "middle", class: "tick" }, svg);
    msg.textContent = t("Intervals unavailable", "区间不可用");
    return;
  }
  const m = { l: 14, r: 12, t: 8, b: 34 };
  const pw = W - m.l - m.r, ph = H - m.t - m.b;
  let lo = Math.min(...rows.map((r) => r.lower), 0);
  let hi = Math.max(...rows.map((r) => r.upper), 0);
  if (lo === hi) { lo -= 1; hi += 1; }
  const pad = (hi - lo) * 0.1;
  lo -= pad; hi += pad;
  const axis = niceAxis(lo, hi, 3, [1, 2, 2.5, 5, 10]);
  const x = (v) => m.l + ((v - axis.min) / (axis.max - axis.min)) * pw;
  axis.ticks.forEach((tick) => {
    const gx = x(tick);
    el("line", { x1: gx, y1: m.t, x2: gx, y2: m.t + ph, class: "gridline" }, svg);
    const lab = el("text", { x: gx, y: m.t + ph + 19, "text-anchor": "middle", class: "tick-num" }, svg);
    lab.textContent = fmt(tick, tickDigits(axis.step));
  });
  if (axis.min < 0 && axis.max > 0) {
    el("line", { x1: x(0), y1: m.t, x2: x(0), y2: m.t + ph, class: "zero" }, svg);
  }
  el("line", { x1: m.l, y1: m.t + ph, x2: m.l + pw, y2: m.t + ph, class: "axis" }, svg);
  const rowH = ph / rows.length;
  rows.forEach((row, index) => {
    const top = m.t + rowH * index;
    const cy = top + rowH * 0.68;
    const label = el("text", { x: m.l, y: top + 15, class: "tick-strong" }, svg);
    label.textContent = row.label;
    const value = el("text", { x: W - m.r, y: top + 15, "text-anchor": "end", class: "tick-strong" }, svg);
    const ciDigits = (v) => (Math.abs(v) >= 100 ? 1 : 3);
    value.textContent = fmt(row.estimate, ciDigits(row.estimate)) + "  [" + fmt(row.lower, ciDigits(row.lower)) + ", " + fmt(row.upper, ciDigits(row.upper)) + "]";
    const salmon = row.color === "salmon";
    el("rect", {
      x: x(row.lower),
      y: cy - 6,
      width: Math.max(1.5, x(row.upper) - x(row.lower)),
      height: 12,
      class: salmon ? "ci-band ci-band--salmon" : "ci-band",
    }, svg);
    const stroke = salmon ? "var(--salmon)" : "var(--cyan-deep)";
    el("line", { x1: x(row.lower), y1: cy, x2: x(row.upper), y2: cy, class: "ci-line", stroke }, svg);
    el("line", { x1: x(row.lower), y1: cy - 8, x2: x(row.lower), y2: cy + 8, class: "ci-cap", stroke }, svg);
    el("line", { x1: x(row.upper), y1: cy - 8, x2: x(row.upper), y2: cy + 8, class: "ci-cap", stroke }, svg);
    el("circle", { cx: x(row.estimate), cy, r: 4, class: "ci-dot", fill: salmon ? "var(--salmon)" : "var(--navy)" }, svg);
  });
};

const renderSummary = (data) => {
  const body = $("summary-body");
  body.innerHTML = "";
  const s = data.samples;
  const rows = [
    ["n", fmt(s.n_a, 0), fmt(s.n_b, 0)],
    [t("mean", "均值"), fmt(s.mean_a, 4), fmt(s.mean_b, 4)],
    [t("sd", "标准差"), fmt(s.sd_a, 4), fmt(s.sd_b, 4)],
    [t("median", "中位数"), fmt(s.median_a, 4), fmt(s.median_b, 4)],
  ];
  rows.forEach((r) => {
    const tr = htmlEl("tr", null, body);
    htmlEl("td", { text: r[0] }, tr);
    htmlEl("td", { class: "num", text: r[1] }, tr);
    htmlEl("td", { class: "num", text: r[2] }, tr);
  });
  const meta = $("panel-b-meta");
  meta.textContent = "n = " + fmt(s.n_a, 0) + " / " + fmt(s.n_b, 0) + " · level " + fmt(1 - data.alpha, 2);
};

const SHORT_TEST = {
  t_ind: { en: "Welch t", zh: "Welch t" },
  t_1samp: { en: "One-sample t", zh: "单样本 t" },
  chi2_gof: { en: "χ² normality", zh: "χ² 正态性" },
  mann_whitney: { en: "Mann-Whitney U", zh: "Mann-Whitney U" },
};

const renderTests = (data) => {
  const body = $("table-tests");
  body.innerHTML = "";
  const alpha = data.alpha;
  let rejected = 0;
  let total = 0;
  data.tests.forEach((test) => {
    const tr = htmlEl("tr", null, body);
    const short = SHORT_TEST[test.id] || { en: test.label || test.id, zh: test.label || test.id };
    htmlEl("td", { text: isZh() ? short.zh : short.en }, tr);
    if (!test.ok) {
      const td = htmlEl("td", { class: "num", colspan: "4", text: test.error || "error" }, tr);
      td.style.textAlign = "left";
      return;
    }
    total += 1;
    const reject = test.p_value < alpha;
    if (reject) rejected += 1;
    const statCell = htmlEl("td", { class: "num" }, tr);
    statCell.textContent = fmt(test.stat, 3);
    if (test.df !== null && test.df !== undefined) {
      htmlEl("span", { class: "mini-sub", text: "df " + fmt(test.df, 2) }, statCell);
    }
    htmlEl("td", { class: "num", text: fmtP(test.p_value) }, tr);
    htmlEl("td", { class: "num", text: test.effect === null || test.effect === undefined ? "—" : fmt(test.effect, 3) }, tr);
    htmlEl("td", { class: reject ? "sig" : "ns", text: reject ? t("reject", "拒绝") : t("retain", "保留") }, tr);
  });
  $("panel-c-meta").textContent = "α = " + fmt(alpha, 3);
  const note = $("tests-note");
  note.innerHTML = "";
  const strong = htmlEl("strong", { text: String(rejected) + " / " + String(total) }, note);
  note.appendChild(document.createTextNode(" " + t("tests reject H₀ at α = ", "项检验在 α = ") + fmt(alpha, 3) + t(". Small p-values are evidence against the null.", " 下拒绝原假设；p 值越小，反对原假设的证据越强。")));
};

const drawGlm = (data) => {
  const svg = $("chart-glm");
  svg.innerHTML = "";
  const body = $("table-glm");
  body.innerHTML = "";
  const glm = data.glm;
  const W = 620, H = 300;
  if (!glm || !glm.ok) {
    const msg = el("text", { x: W / 2, y: H / 2, "text-anchor": "middle", class: "tick" }, svg);
    msg.textContent = (glm && glm.error) || t("Regression fit unavailable", "回归拟合不可用");
    $("panel-d-meta").textContent = "—";
    return;
  }
  const xs = glm.x;
  const obs = xs.map((x, i) => glm.fitted[i] + glm.residuals[i]);
  const fitted = glm.fitted;
  const m = { l: 56, r: 24, t: 22, b: 44 };
  const pw = W - m.l - m.r, ph = H - m.t - m.b;
  let xmin = Math.min(...xs), xmax = Math.max(...xs);
  let ymin = Math.min(...obs, ...fitted), ymax = Math.max(...obs, ...fitted);
  if (xmin === xmax) { xmin -= 1; xmax += 1; }
  if (ymin === ymax) { ymin -= 1; ymax += 1; }
  const xpad = (xmax - xmin) * 0.06, ypad = (ymax - ymin) * 0.14;
  const yAxis = niceAxis(ymin - ypad, ymax + ypad, 5, [1, 2, 2.5, 5, 10]);
  const xAxis = niceAxis(xmin - xpad, xmax + xpad, 8, [1, 2, 5, 10]);
  const x = (v) => m.l + ((v - xAxis.min) / (xAxis.max - xAxis.min)) * pw;
  const y = (v) => m.t + ph - ((v - yAxis.min) / (yAxis.max - yAxis.min)) * ph;
  const yDigits = tickDigits(yAxis.step);
  yAxis.ticks.forEach((tick) => {
    const gy = y(tick);
    el("line", { x1: m.l, y1: gy, x2: m.l + pw, y2: gy, class: "gridline" }, svg);
    const lab = el("text", { x: m.l - 8, y: gy + 3.5, "text-anchor": "end", class: "tick-num" }, svg);
    lab.textContent = fmt(tick, yDigits);
  });
  xAxis.ticks.forEach((tick) => {
    const gx = x(tick);
    el("line", { x1: gx, y1: m.t, x2: gx, y2: m.t + ph, class: "gridline" }, svg);
    const lab = el("text", { x: gx, y: m.t + ph + 19, "text-anchor": "middle", class: "tick-num" }, svg);
    lab.textContent = fmt(tick, 0);
  });
  el("line", { x1: m.l, y1: m.t + ph, x2: m.l + pw, y2: m.t + ph, class: "axis" }, svg);
  el("line", { x1: m.l, y1: m.t, x2: m.l, y2: m.t + ph, class: "axis" }, svg);
  xs.forEach((v, i) => {
    el("line", { x1: x(v), y1: y(obs[i]), x2: x(v), y2: y(fitted[i]), class: "resid" }, svg);
  });
  let line = "";
  xs.forEach((v, i) => {
    line += (i === 0 ? "M" : "L") + x(v).toFixed(2) + " " + y(fitted[i]).toFixed(2);
  });
  el("path", { d: line, class: "fit-line" }, svg);
  xs.forEach((v, i) => {
    el("circle", { cx: x(v), cy: y(obs[i]), r: 3.6, class: "pt" }, svg);
  });
  const axisNote = el("text", { x: W - m.r, y: H - 9, "text-anchor": "end", class: "tick" }, svg);
  axisNote.textContent = t("y = Specimen A  ·  x = row index 1…n", "y = 样本 A  ·  x = 行号 1…n");
  $("panel-d-meta").textContent = "R² = " + fmt(glm.r2, 3) + " · adj " + fmt(glm.r2_adj, 3);

  const names = [t("Intercept", "截距"), t("Slope", "斜率")];
  glm.params.forEach((param, i) => {
    const tr = htmlEl("tr", null, body);
    htmlEl("td", { text: names[i] || "β" + i }, tr);
    htmlEl("td", { class: "num", text: fmt(param, 4) }, tr);
    htmlEl("td", { class: "num", text: fmt(glm.se[i], 4) }, tr);
    htmlEl("td", { class: "num", text: fmt(glm.t_stats[i], 2) }, tr);
    const p = fmtP(glm.p_values[i]);
    htmlEl("td", { class: "num " + (glm.p_values[i] < data.alpha ? "sig" : "ns"), text: p }, tr);
  });
  const note = $("glm-note");
  note.innerHTML = "";
  const strong = htmlEl("strong", { text: "R² = " + fmt(glm.r2, 4) + " · adj R² = " + fmt(glm.r2_adj, 4) }, note);
  note.appendChild(document.createTextNode(" · AIC " + fmt(glm.aic, 2) + " · BIC " + fmt(glm.bic, 2) + " · df " + fmt(glm.df_resid, 0)));
};

const renderReadout = (data) => {
  const mean = data.samples.mean_a;
  const ci = data.ci.mean_a && data.ci.mean_a.ok ? data.ci.mean_a : null;
  const glm = data.glm && data.glm.ok ? data.glm : null;
  const set = (id, value) => { const node = $(id); if (node) node.textContent = value; };
  set("ro-mean", fmt(mean, 4));
  set("ro-ci", ci ? "[" + fmt(ci.lower, 3) + ", " + fmt(ci.upper, 3) + "]" : "—");
  set("ro-slope", glm ? fmt(glm.params[1], 4) : "—");
  set("ro-r2", glm ? fmt(glm.r2, 4) : "—");
};

const renderAll = (data, request) => {
  drawDistribution(data.dist, request);
  renderSummary(data);
  drawIntervals(data);
  renderTests(data);
  drawGlm(data);
  renderReadout(data);
  const raw = $("raw-json");
  if (raw) raw.textContent = JSON.stringify(data, null, 2);
};

const readyStatus = (data) => {
  const points = data && data.dist && data.dist.xs ? data.dist.xs.length : 0;
  return t("Live engine · ", "实时引擎 · ") + String(points) + t(" curve points", " 个曲线采样点");
};

const execute = () => {
  if (!state.engine) return;
  const built = buildRequest();
  if (!built.ok) {
    setStatus("error", built.error);
    return;
  }
  const token = ++state.seq;
  try {
    const output = state.engine.moonstat_analyze(JSON.stringify(built.request));
    if (token !== state.seq) return;
    const data = JSON.parse(output);
    if (!data.ok) {
      setStatus("error", t("Engine refused the input: ", "引擎拒绝了该输入：") + (data.error || "unknown"));
      return;
    }
    state.lastData = data;
    state.lastRequest = built.request;
    renderAll(data, built.request);
    setStatus("ready", readyStatus(data));
  } catch (err) {
    setStatus("error", t("Engine call failed: ", "引擎调用失败：") + (err && err.message ? err.message : String(err)));
  }
};

const schedule = () => {
  window.clearTimeout(state.timer);
  state.timer = window.setTimeout(execute, 90);
};

const initLab = async () => {
  renderFamTabs();
  applyFamilyParams(true);
  $("alpha").addEventListener("input", () => {
    $("alpha-val").textContent = Number($("alpha").value).toFixed(3);
    schedule();
  });
  ["sample-a", "sample-b", "param-1", "param-2", "popmean"].forEach((id) => {
    $(id).addEventListener("input", schedule);
  });
  document.addEventListener("moonstat:lang", () => {
    if (state.lastData) renderAll(state.lastData, state.lastRequest);
    if (state.engine && state.lastData) {
      setStatus("ready", readyStatus(state.lastData));
    }
  });
  setStatus("loading", t("Loading compiled engine…", "正在加载编译引擎…"));
  try {
    const mod = await import(new URL("../engine/moonstat.js", import.meta.url).href);
    if (typeof mod.moonstat_analyze !== "function") throw new Error("missing moonstat_analyze export");
    state.engine = mod;
    execute();
  } catch (err) {
    setStatus("error", t("Compiled engine unavailable. Build docs/engine/moonstat.js from src/examples/browser/.", "编译引擎尚不可用：请从 src/examples/browser/ 构建 docs/engine/moonstat.js。"));
    const svg = $("chart-dist");
    if (svg) {
      svg.innerHTML = "";
      const msg = document.createElementNS(NS, "text");
      msg.setAttribute("x", "310");
      msg.setAttribute("y", "160");
      msg.setAttribute("text-anchor", "middle");
      msg.setAttribute("class", "tick");
      msg.textContent = t("Engine not built yet", "引擎尚未构建");
      svg.appendChild(msg);
    }
  }
};

if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", initLab);
else initLab();
