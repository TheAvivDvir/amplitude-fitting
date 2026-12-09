// Amplitude Fitting Lab - front end. Reads the JSON API of dashboard/server.py.
"use strict";

const $ = (s) => document.querySelector(s);
const $$ = (s) => Array.from(document.querySelectorAll(s));
const css = (v) => getComputedStyle(document.documentElement).getPropertyValue(v).trim();
const SLOTS = ["--s1", "--s2", "--s3", "--s4", "--s5", "--s6", "--s7", "--s8"];

const state = {
  runs: [], runsSig: "", primary: null, compare: new Set(), colorOf: {},
  data: {}, ampCol: "amplitude", units: "adc", tab: "spectrum", trace: 0, dataset: null,
};

// ------------------------------------------------------------------ helpers
async function api(path) {
  const r = await fetch(path, { cache: "no-store" });
  if (!r.ok) throw new Error(`${path}: ${r.status}`);
  return path.endsWith("/log") || path.endsWith("/notes") ? r.text() : r.json();
}
const fin = (x) => x !== null && x !== undefined && Number.isFinite(x);
function median(a) {
  const v = a.filter(fin).sort((x, y) => x - y);
  if (!v.length) return NaN;
  const m = v.length >> 1;
  return v.length % 2 ? v[m] : 0.5 * (v[m - 1] + v[m]);
}
function robustSigma(a) { const m = median(a); return 1.4826 * median(a.map((x) => Math.abs(x - m))); }
function mean(a) { const v = a.filter(fin); return v.reduce((s, x) => s + x, 0) / v.length; }
function std(a) { const v = a.filter(fin), m = mean(v); return Math.sqrt(v.reduce((s, x) => s + (x - m) ** 2, 0) / v.length); }
function quantile(a, q) { const v = a.filter(fin).sort((x, y) => x - y); return v[Math.min(v.length - 1, Math.floor(q * v.length))]; }
function fmt(x, d = 2) { return fin(x) ? Number(x).toFixed(d) : "–"; }
function fmtG(x) { return fin(x) ? (Math.abs(x) >= 1e4 || Math.abs(x) < 1e-2 ? Number(x).toExponential(3) : Number(x).toPrecision(5)) : "–"; }
function esc(s) { return String(s).replace(/[&<>"]/g, (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;" }[c])); }

function histogram(values, edges) {
  const n = edges.length - 1, lo = edges[0], bw = edges[1] - edges[0], counts = new Array(n).fill(0);
  for (const x of values) {
    if (!fin(x)) continue;
    const k = Math.floor((x - lo) / bw);
    if (k >= 0 && k < n) counts[k]++;
  }
  return counts;
}
// FWHM read directly off a histogram (same algorithm as ampfit.common.histogram_fwhm)
function histFwhm(counts, edges) {
  const c = edges.slice(0, -1).map((e, i) => 0.5 * (e + edges[i + 1]));
  let iMax = 0;
  counts.forEach((v, i) => { if (v > counts[iMax]) iMax = i; });
  const half = counts[iMax] / 2;
  let l = iMax, r = iMax;
  while (l > 0 && counts[l] > half) l--;
  while (r < counts.length - 1 && counts[r] > half) r++;
  const interp = (y, y0, y1, x0, x1) => (y1 === y0 ? x0 : x0 + (y - y0) * (x1 - x0) / (y1 - y0));
  const xl = interp(half, counts[l], counts[Math.min(l + 1, counts.length - 1)], c[l], c[Math.min(l + 1, c.length - 1)]);
  const xr = interp(half, counts[r], counts[Math.max(r - 1, 0)], c[r], c[Math.max(r - 1, 0)]);
  return { fwhm: xr - xl, peak: c[iMax], half, xl, xr };
}
// Gaussian fit to histogram counts (same as ampfit.common.gaussian_fit_fwhm): A exp(-(x-mu)^2/2s^2), Poisson weights,
// fitted within mu +- k*s, window re-centred 3 times. Levenberg-Marquardt on 3 parameters.
const FWHM_PER_SIGMA = 2 * Math.sqrt(2 * Math.log(2));
function solve3(M, b) {
  const a = M.map((r, i) => [...r, b[i]]);
  for (let c = 0; c < 3; c++) {
    let p = c; for (let r = c + 1; r < 3; r++) if (Math.abs(a[r][c]) > Math.abs(a[p][c])) p = r;
    [a[c], a[p]] = [a[p], a[c]];
    if (Math.abs(a[c][c]) < 1e-300) return null;
    for (let r = 0; r < 3; r++) if (r !== c) { const f = a[r][c] / a[c][c]; for (let k = c; k < 4; k++) a[r][k] -= f * a[c][k]; }
  }
  return a.map((r, i) => r[3] / r[i]);
}
function inv3(M) { const cols = [0, 1, 2].map((j) => solve3(M, [0, 1, 2].map((i) => (i === j ? 1 : 0)))); return cols.some((c) => !c) ? null : [0, 1, 2].map((i) => cols.map((c) => c[i])); }
// erfc with fractional error < 1.2e-7 everywhere (Numerical Recipes erfcc)
function erfc(x) {
  const z = Math.abs(x), t = 1 / (1 + 0.5 * z);
  const r = t * Math.exp(-z * z - 1.26551223 + t * (1.00002368 + t * (0.37409196 + t * (0.09678418 + t * (-0.18628806 +
    t * (0.27886807 + t * (-1.13520398 + t * (1.48851587 + t * (-0.82215223 + t * 0.17087277)))))))));
  return x >= 0 ? r : 2 - r;
}
// Bin-integrated Gaussian fit (identical to common.gaussian_fit_fwhm): expected counts in a bin = A/bw * integral of
// A exp(-(x-mu)^2/2s^2) over the bin, so the fitted width does not grow with the bin width. Poisson weights,
// bins with centres in mu +- k*sigma, window re-centred 3 times.
function gaussFit(counts, edges, k = 2.5) {
  const c = edges.slice(0, -1).map((e, i) => 0.5 * (e + edges[i + 1])), bw = edges[1] - edges[0];
  const h = histFwhm(counts, edges);
  if (!fin(h.fwhm)) return {};
  let p = [Math.max(...counts), h.peak, Math.max(h.fwhm / FWHM_PER_SIGMA, bw)], JtJ = null, idx = [];
  const peakModel = (x, q) => q[0] * Math.exp(-0.5 * ((x - q[1]) / q[2]) ** 2);
  // expected counts in bin i and its derivatives w.r.t. (A, mu, sigma)
  const binModel = (i, q) => {
    const lo = edges[i], hi = edges[i + 1], s = Math.abs(q[2]), w = hi - lo, r2 = Math.SQRT2 * s;
    const I = s * Math.sqrt(Math.PI / 2) * (erfc((lo - q[1]) / r2) - erfc((hi - q[1]) / r2));
    const el = Math.exp(-0.5 * ((lo - q[1]) / s) ** 2), eh = Math.exp(-0.5 * ((hi - q[1]) / s) ** 2);
    const dI_dmu = el - eh, dI_ds = (I - ((hi - q[1]) * eh - (lo - q[1]) * el)) / s;
    return { f: q[0] * I / w, J: [I / w, q[0] * dI_dmu / w, q[0] * dI_ds / w * Math.sign(q[2] || 1)] };
  };
  const chi2 = (q) => idx.reduce((s, i) => s + (counts[i] - binModel(i, q).f) ** 2 / Math.max(counts[i], 1), 0);
  for (let outer = 0; outer < 3; outer++) {
    idx = c.map((x, i) => i).filter((i) => Math.abs(c[i] - p[1]) <= k * Math.abs(p[2]));
    if (idx.length < 4) break;
    let lam = 1e-3, cur = chi2(p);
    for (let it = 0; it < 100; it++) {
      const A = [[0, 0, 0], [0, 0, 0], [0, 0, 0]], g = [0, 0, 0];
      for (const i of idx) {
        const { f, J } = binModel(i, p), w = 1 / Math.max(counts[i], 1), r = counts[i] - f;
        for (let a = 0; a < 3; a++) { g[a] += w * J[a] * r; for (let b = 0; b < 3; b++) A[a][b] += w * J[a] * J[b]; }
      }
      JtJ = A;
      const dp = solve3(A.map((row, a) => row.map((v, b) => (a === b ? v * (1 + lam) : v))), g);
      if (!dp) break;
      const q = p.map((v, a) => v + dp[a]), nw = chi2(q);
      if (nw < cur) { const conv = cur - nw < 1e-9 * cur; p = q; cur = nw; lam /= 10; if (conv) break; } else { lam *= 10; if (lam > 1e10) break; }
    }
  }
  const s = Math.abs(p[2]), cov = JtJ ? inv3(JtJ) : null;
  return { fwhm: FWHM_PER_SIGMA * s, fwhmErr: cov ? FWHM_PER_SIGMA * Math.sqrt(Math.abs(cov[2][2])) : NaN,
    A: p[0], mu: p[1], sigma: s, half: p[0] / 2, xl: p[1] - FWHM_PER_SIGMA * s / 2, xr: p[1] + FWHM_PER_SIGMA * s / 2,
    chi2ndf: chi2(p) / Math.max(idx.length - 3, 1), lo: p[1] - k * s, hi: p[1] + k * s, model: (x) => peakModel(x, p) };
}
function gaussCurve(g, lo, hi, n = 300) {
  const x = [], y = [];
  for (let j = 0; j <= n; j++) { const xx = lo + (hi - lo) * j / n; x.push(xx); y.push(g.model(xx)); }
  return { x, y };
}

function makeEdges(lo, hi, bw, maxBins = 3000) {
  if ((hi - lo) / bw > maxBins) bw = (hi - lo) / maxBins;
  const e = [];
  for (let x = lo; x <= hi + bw * 0.5; x += bw) e.push(x);
  return e;
}

function baseLayout(extra = {}) {
  const ink = css("--ink-2"), grid = css("--grid"), axis = css("--axis");
  const ax = { gridcolor: grid, linecolor: axis, zerolinecolor: axis, tickfont: { color: ink, size: 11 },
               title: { font: { color: ink, size: 12 } }, automargin: true };
  const lay = {
    paper_bgcolor: css("--surface"), plot_bgcolor: css("--surface"),
    font: { family: 'system-ui, -apple-system, "Segoe UI", sans-serif', color: css("--ink"), size: 12 },
    margin: { l: 60, r: 16, t: 62, b: 44 },
    legend: { orientation: "h", y: 1.0, yanchor: "bottom", x: 0, xanchor: "left", font: { size: 11, color: ink } },
    hoverlabel: { bgcolor: css("--surface"), bordercolor: axis, font: { color: css("--ink") } },
    xaxis: { ...ax }, yaxis: { ...ax },
    title: { font: { size: 13, color: css("--ink") }, x: 0.01, xanchor: "left", y: 0.98, yanchor: "top", yref: "container" },
  };
  for (const [k, v] of Object.entries(extra)) {
    if ((k === "xaxis" || k === "yaxis" || k === "xaxis2" || k === "yaxis2") && typeof v === "object") lay[k] = { ...ax, ...v };
    else if ((k === "title" || k === "margin" || k === "legend") && typeof v === "object") lay[k] = { ...lay[k], ...v };
    else if (k === "title") lay[k] = { ...lay.title, text: v };
    else lay[k] = v;
  }
  return lay;
}
const PCONF = { responsive: true, displaylogo: false, modeBarButtonsToRemove: ["lasso2d", "select2d"] };
function plot(id, data, layout) { return Plotly.react(id, data, baseLayout(layout), PCONF); }
function noData(id, msg) {
  Plotly.react(id, [], baseLayout({ xaxis: { visible: false }, yaxis: { visible: false },
    annotations: [{ text: msg, showarrow: false, font: { color: css("--muted"), size: 13 }, xref: "paper", yref: "paper", x: 0.5, y: 0.5 }] }), PCONF);
}
function toast(msg, onClick) {
  const t = $("#toast");
  t.textContent = msg; t.classList.remove("hidden");
  t.onclick = () => { t.classList.add("hidden"); if (onClick) onClick(); };
  clearTimeout(t._h); t._h = setTimeout(() => t.classList.add("hidden"), 8000);
}

// ------------------------------------------------------------------ runs
function color(id) {
  if (!state.colorOf[id]) {
    const used = new Set(Object.values(state.colorOf));
    const free = SLOTS.find((s) => !used.has(s)) || SLOTS[Object.keys(state.colorOf).length % SLOTS.length];
    state.colorOf[id] = free;
  }
  return css(state.colorOf[id]);
}
function releaseColor(id) { if (id !== state.primary && !state.compare.has(id)) delete state.colorOf[id]; }
function runName(s) { return s.method + (s.label ? ` · ${s.label}` : ""); }
function fwhmEvOf(s, col = "amplitude") { return s?.stats?.fwhm_adc?.[col]?.all?.fwhm_eV; }
// amplitude column of a run; "T + gain drift" falls back to temperature-corrected for runs that do not have it
function colOf(c, col) { return c[col] || (col === "amplitude_final" ? c.amplitude_temp : null) || c.amplitude; }
function fwhmOf(s, col = "amplitude", set = "all") { return s?.stats?.fwhm_adc?.[col]?.[set]?.fwhm; }
function shownRuns() {
  const f = $("#run-filter").value.toLowerCase(), hide = $("#hide-test").checked;
  return state.runs.filter((s) => (!f || JSON.stringify([s.id, s.method, s.label]).toLowerCase().includes(f))
    && (!hide || !s.params?.n_max));
}
function when(id) { const m = id.match(/^(\d{4})(\d{2})(\d{2})-(\d{2})(\d{2})/); return m ? `${m[3]}.${m[2]} ${m[4]}:${m[5]}` : ""; }

function renderRunList() {
  const ul = $("#run-list");
  ul.innerHTML = "";
  for (const s of shownRuns()) {
    const li = document.createElement("li");
    if (s.id === state.primary) li.classList.add("active");
    const inSet = s.id === state.primary || state.compare.has(s.id);
    const sw = inSet ? `<span class="swatch" style="background:${color(s.id)}"></span>` : "";
    const badge = s.status !== "done" ? `<span class="badge ${s.status}">${s.status}</span>` : "";
    const note = s.has_notes ? `<span class="badge note" title="Has notes">notes</span>` : "";
    const test = s.params?.n_max ? `<span class="badge" title="Only the first ${s.params.n_max} traces">n=${s.params.n_max}</span>` : "";
    const fw = s.status === "done" && s.stats?.fwhm_adc
      ? `FWHM @${LINE_KEV} keV: ${fmt(fwhmEvOf(s), 0)} · drift ${fmt(fwhmEvOf(s, "amplitude_drift"), 0)} · T ${fmt(fwhmEvOf(s, "amplitude_temp"), 0)}`
        + (fin(fwhmEvOf(s, "amplitude_final")) ? ` · T+drift ${fmt(fwhmEvOf(s, "amplitude_final"), 0)}` : "") + " eV" : "";
    li.innerHTML = `<input type="checkbox" ${state.compare.has(s.id) ? "checked" : ""} ${s.id === state.primary ? "disabled" : ""} title="Compare with the open run">
      <div><div class="run-title">${sw}${esc(runName(s))} ${badge}${test}${note}</div>
      <div class="run-sub">${when(s.id)}${s.N ? ` · ${s.params?.n_max || s.N} traces` : ""}${s.runtime_s ? ` · ${Math.round(s.runtime_s)} s` : ""}</div>
      <div class="run-fwhm">${fw}</div></div>`;
    li.querySelector("input").onclick = (e) => {
      e.stopPropagation();
      if (e.target.checked) state.compare.add(s.id); else { state.compare.delete(s.id); releaseColor(s.id); }
      renderRunList(); refresh();
    };
    li.onclick = () => selectPrimary(s.id);
    ul.appendChild(li);
  }
}

async function loadRun(id, force = false) {
  if (!force && state.data[id]) return state.data[id];
  const d = await api(`/api/run/${id}`);
  state.data[id] = d;
  return d;
}

async function selectPrimary(id) {
  const old = state.primary;
  state.primary = id;
  state.compare.delete(id);
  if (old) releaseColor(old);
  color(id);
  try { localStorage.setItem("ampfit.primary", id); } catch (e) { /* ignore */ }
  renderRunList();
  await refresh();
}

async function pollRuns() {
  try {
    const runs = await api("/api/runs");
    $("#live").classList.remove("off");
    const sig = JSON.stringify(runs.map((r) => [r.id, r.status, r.mtime]));
    if (sig === state.runsSig) return;
    const before = Object.fromEntries(state.runs.map((r) => [r.id, r]));
    const first = !state.runsSig;
    state.runs = runs; state.runsSig = sig;
    for (const r of runs) {
      const b = before[r.id];
      if (b && b.status !== r.status) delete state.data[r.id];
      if (b && b.mtime !== r.mtime) delete state.data[r.id];
      if (!first && (!b || b.status !== r.status) && r.status !== "running")
        toast(`${r.status === "failed" ? "Run failed" : r.status === "stopped" ? "Run stopped" : "New result"}: ${runName(r)} — click to open`, () => selectPrimary(r.id));
      else if (!first && !b) toast(`Run started: ${runName(r)}`, () => selectPrimary(r.id));
    }
    $("#empty").classList.toggle("hidden", runs.length > 0);
    const fresh = runs.find((r) => !before[r.id]);
    if (!first && state.selectNext && fresh) { state.selectNext = false; await selectPrimary(fresh.id); setTab("notes"); return; }
    if (!state.primary || !runs.find((r) => r.id === state.primary)) {
      let saved = null;
      try { saved = localStorage.getItem("ampfit.primary"); } catch (e) { /* ignore */ }
      const pick = runs.find((r) => r.id === saved) || runs.find((r) => r.status === "done") || runs[0];
      if (pick) { await selectPrimary(pick.id); return; }
    }
    renderRunList();
    if (state.primary && !state.data[state.primary]) await refresh();
    else if (state.tab === "notes") renderNotes();
  } catch (e) {
    $("#live").classList.add("off");
  }
}

// ------------------------------------------------------------------ run header
function renderHeader(d) {
  const s = d.summary;
  const live = state.runs.find((r) => r.id === s.id) || s;
  const params = Object.entries(s.params || {}).filter(([, v]) => v !== null)
    .map(([k, v]) => `<span>${esc(k)}=${esc(JSON.stringify(v))}</span>`).join("");
  const canRerun = s.kind !== "analysis";
  const canStop = live.status === "running" && live.pid;
  $("#run-header").innerHTML = `<h1><span class="swatch" style="background:${color(s.id)};width:12px;height:12px"></span> ${esc(runName(s))}</h1>
    <div class="meta">${esc(s.id)} · ${esc(live.status)}${live.runtime_s ? ` · ${live.runtime_s} s` : ""} · ${esc(s.data_file || "")}${live.error ? ` · <span class="flag-on">${esc(live.error)}</span>` : ""}</div>
    <div class="params">${params}</div>
    <div class="run-actions">
      ${canRerun ? `<button id="btn-rerun" title="Open the run dialog with this run's method and parameters">↻ Rerun with changes…</button>` : ""}
      ${canStop ? `<button id="btn-stop" class="danger">■ Stop run</button>` : ""}
      ${live.status !== "running" ? `<button id="btn-delete" class="danger" title="Moves the run to results/_trash">🗑 Delete run</button>` : ""}
    </div>`;
  if (live.status !== "running") $("#btn-delete").onclick = () => deleteRun(s);
  if (canRerun) $("#btn-rerun").onclick = () => openRunDialog({ method: s.method, params: s.params, label: s.label });
  if (canStop) $("#btn-stop").onclick = async () => {
    if (!(await askConfirm(`Stop “${runName(s)}”?`, "The run is ended now; its partial results are not saved.", "■ Stop run"))) return;
    try { await post(`/api/run/${s.id}/stop`, {}); toast("Run stopped"); await pollRuns(); refresh(); }
    catch (e) { toast(`Could not stop: ${e.message}`); }
  };
}

// In-page confirmation (native confirm() is blocked in some embedded browsers, e.g. the Claude app's browser pane).
function askConfirm(title, text, okLabel = "OK") {
  return new Promise((resolve) => {
    const dlg = $("#confirm-dialog");
    $("#cd-title").textContent = title;
    $("#cd-text").textContent = text;
    $("#cd-ok").textContent = okLabel;
    dlg.returnValue = "cancel";
    dlg.onclose = () => resolve(dlg.returnValue === "ok");
    dlg.showModal();
    $("#cd-cancel").focus();
  });
}

async function deleteRun(s) {
  const ok = await askConfirm(`Delete “${runName(s)}”?`,
    `${s.id}\n\nThe run disappears from the dashboard. Its folder is moved to results/_trash, so it can still be recovered from there.`,
    "🗑 Delete");
  if (!ok) return;
  try {
    await post(`/api/run/${s.id}/delete`, {});
    delete state.data[s.id];
    state.compare.delete(s.id);
    if (state.primary === s.id) state.primary = null;
    releaseColor(s.id);
    try { if (localStorage.getItem("ampfit.primary") === s.id) localStorage.removeItem("ampfit.primary"); } catch (e) { /* ignore */ }
    toast(`Deleted ${runName(s)} (moved to results/_trash)`);
    state.runsSig = "x";  // force a re-read of the run list
    await pollRuns();
  } catch (e) { toast(`Could not delete: ${e.message}`); }
}

// ------------------------------------------------------------------ starting runs from the page
async function post(path, body) {
  const r = await fetch(path, { method: "POST", headers: { "Content-Type": "application/json" }, body: JSON.stringify(body) });
  const j = await r.json().catch(() => ({}));
  if (!r.ok) throw new Error(j.error || `${r.status}`);
  return j;
}
const showVal = (v) => (typeof v === "string" ? v : JSON.stringify(v));
function renderParamFields(method, values = {}) {
  const m = state.methods.find((x) => x.name === method);
  $("#rf-desc").textContent = m.description;
  const box = $("#rf-params");
  box.innerHTML = "";
  for (const [k, def] of Object.entries(m.params)) {
    const lab = document.createElement("label");
    lab.className = "field";
    const cur = k in values ? values[k] : def;
    lab.innerHTML = `${esc(k)} <input data-param="${esc(k)}" type="text" value="${esc(showVal(cur))}"><span class="hint">default: ${esc(showVal(def))}</span>`;
    const inp = lab.querySelector("input");
    const mark = () => inp.classList.toggle("changed", inp.value.trim() !== showVal(def));
    inp.oninput = mark; mark();
    box.appendChild(lab);
  }
  if (!Object.keys(m.params).length) box.innerHTML = `<p class="muted small">This method has no parameters.</p>`;
}
async function openRunDialog(prefill = {}) {
  if (!state.methods) {
    try { state.methods = await api("/api/methods"); } catch (e) { toast("Could not load the method list — restart the dashboard server"); return; }
  }
  const sel = $("#rf-method");
  sel.innerHTML = state.methods.map((m) => `<option value="${m.name}">${m.name}</option>`).join("");
  sel.value = prefill.method && state.methods.find((m) => m.name === prefill.method) ? prefill.method : state.methods[0].name;
  sel.onchange = () => renderParamFields(sel.value);
  renderParamFields(sel.value, prefill.params || {});
  $("#rf-label").value = prefill.label || "";
  $("#rf-nmax").value = prefill.params?.n_max || "";
  $("#rf-error").classList.add("hidden");
  $("#run-dialog").showModal();
}
async function submitRun(e) {
  e.preventDefault();
  const params = {};
  $$("#rf-params input[data-param]").forEach((i) => { params[i.dataset.param] = i.value; });
  const body = { method: $("#rf-method").value, params, label: $("#rf-label").value, n_max: $("#rf-nmax").value || null };
  const btn = $("#rf-start");
  btn.disabled = true; btn.textContent = "Starting…";
  try {
    await post("/api/run", body);
    $("#run-dialog").close();
    state.selectNext = true;
    toast(`Started ${body.method}${body.label ? ` · ${body.label}` : ""} — it will open when it appears`);
    setTimeout(pollRuns, 1500);
  } catch (err) {
    const box = $("#rf-error");
    box.textContent = err.message; box.classList.remove("hidden");
  } finally { btn.disabled = false; btn.textContent = "▶ Start"; }
}

// ------------------------------------------------------------------ amplitude selection shared by tabs
// Energy calibration: one point through zero, E = amplitude * LINE_KEV / (fitted line position in ADC).
const LINE_KEV = 122;
function lineFitAdc(vals) {
  const med = median(vals), rs = robustSigma(vals) || 1;
  const edges = makeEdges(med - 10 * rs, med + 10 * rs, 2);
  return gaussFit(histogram(vals, edges), edges, 2.5);
}
function ampInfo(d, col = state.ampCol) {
  const c = d.columns;
  const a = colOf(c, col);
  if (!a) return null;
  const vals = a.filter(fin);
  let scale = 1, unit = "ADC counts", short = "ADC", lineAdc = NaN;
  if (state.units === "rel") { scale = median(vals); unit = "÷ median"; short = ""; }
  if (state.units === "kev") {
    lineAdc = lineFitAdc(vals).mu;
    scale = lineAdc / LINE_KEV; unit = `keV, calibrated to the ${LINE_KEV} keV line`; short = "keV";
  }
  return { a, vals, scale, unit, short, lineAdc, kev: state.units === "kev" };
}
function rangeFor(info) {
  const n = +$("#n-sigma").value || 10, med = median(info.vals), rs = robustSigma(info.vals) || 1;
  return [(med - n * rs) / info.scale, (med + n * rs) / info.scale];
}
// bin width typed by the user: eV in energy mode, ADC counts otherwise -> width in display units.
// With "auto" ticked: Shimazaki-Shinomoto optimal width of the line region (identical to common.optimal_bin_width).
// The Gaussian fit is bin-integrated, so the FWHM does not depend on this choice; it only sets how the histogram looks.
const AUTO_BIN_ADC = Array.from({ length: 32 }, (_, i) => 0.25 * (i + 1));   // 0.25 ... 8 ADC counts
const _autoBin = new WeakMap();
function optimalBinAdc(vals, nSigma = 6) {
  const med = median(vals), rs = robustSigma(vals), lo = med - nSigma * rs, hi = med + nSigma * rs;
  const v = vals.filter((x) => x >= lo && x < hi);
  let best = AUTO_BIN_ADC[0], bestCost = Infinity;
  for (const bw of AUTO_BIN_ADC) {
    const nb = Math.ceil((hi - lo) / bw);
    if (nb < 4) continue;
    const k = new Float64Array(nb);
    for (const x of v) k[Math.min(Math.floor((x - lo) / bw), nb - 1)]++;
    let m = 0; for (const x of k) m += x; m /= nb;
    let va = 0; for (const x of k) va += (x - m) ** 2; va /= nb;
    const cost = (2 * m - va) / bw ** 2;
    if (cost < bestCost) { best = bw; bestCost = cost; }
  }
  return best;
}
function autoBin(info) {
  let adc = _autoBin.get(info.a);
  if (adc === undefined) { adc = optimalBinAdc(info.vals); _autoBin.set(info.a, adc); }
  return { adc };
}
function binWidth(info) {
  if ($("#bin-auto").checked) {
    const { adc } = autoBin(info);
    $("#bin-width").value = info.kev ? +((adc / info.scale) * 1000).toFixed(1) : adc;
    return adc / info.scale;
  }
  const v = +$("#bin-width").value || (info.kev ? 20 : 2);
  return info.kev ? v / 1000 : v / info.scale;
}

// ------------------------------------------------------------------ Spectrum (always all traces)
function renderSpectrum(d) {
  const info = ampInfo(d);
  if (!info) { noData("plot-hist", "This run has no per-trace amplitudes"); $("#spectrum-tiles").innerHTML = ""; return; }
  const { a, vals, scale } = info;
  const [lo, hi] = rangeFor(info);
  const bw = binWidth(info);
  const edges = makeEdges(lo, hi, bw);
  const centers = edges.slice(0, -1).map((e, i) => 0.5 * (e + edges[i + 1]));
  const v = vals.map((x) => x / scale);
  const k = +$("#fit-k").value || 2.5;
  const counts = histogram(v, edges);
  const nIn = counts.reduce((s, x) => s + x, 0);
  const g = nIn > 5 ? gaussFit(counts, edges, k) : {};
  const col = color(d.summary.id), ink = css("--ink");
  const toAdc = (x) => (fin(x) ? x * scale : NaN);
  // energy resolution at the line: FWHM / line position * 122 keV (independent of display units)
  const fwhmEv = fin(g.fwhm) ? (g.fwhm / g.mu) * LINE_KEV * 1000 : NaN;
  const fwhmEvErr = fin(g.fwhmErr) ? (g.fwhmErr / g.mu) * LINE_KEV * 1000 : NaN;
  const fwhmTxt = info.kev ? `${fmt(fwhmEv, 1)} eV` : `${fmt(toAdc(g.fwhm))} ADC`;
  const traces = [{ type: "bar", x: centers, y: counts, name: `All traces (${v.length})`, marker: { color: col, opacity: 0.75 },
    width: bw, hovertemplate: `%{x:.${info.kev ? 3 : 6}${info.kev ? "f" : "g"}} ${info.short}: %{y} traces<extra></extra>` }];
  const shapes = [];
  if (fin(g.fwhm)) {
    traces.push({ type: "scatter", mode: "lines", ...gaussCurve(g, Math.max(lo, g.mu - 4 * g.sigma), Math.min(hi, g.mu + 4 * g.sigma)),
      showlegend: false, line: { color: ink, width: 1, dash: "dot" }, hoverinfo: "skip" });
    traces.push({ type: "scatter", mode: "lines", ...gaussCurve(g, g.lo, g.hi), name: `Gauss fit, FWHM ${fwhmTxt}`,
      line: { color: ink, width: 2 }, hovertemplate: "fit: %{y:.1f}<extra></extra>" });
    shapes.push({ type: "line", x0: g.xl, x1: g.xr, y0: g.half, y1: g.half, line: { color: ink, width: 1.5, dash: "dash" } });
  }
  const binTxt = (info.kev ? `${fmt(bw * 1000, 1)} eV` : `${fmt(bw * scale, 2)} ADC`) + ($("#bin-auto").checked ? " (auto)" : "");
  plot("plot-hist", traces, {
    bargap: 0, shapes,
    title: { text: `${info.kev ? "Energy" : "Amplitude"} spectrum · all traces · ${colName(state.ampCol)} · bin ${binTxt} · Gaussian fit within ±${k}σ, dashed = FWHM` },
    xaxis: { title: { text: info.kev ? `Energy (${info.unit})` : `Amplitude (${info.unit})` }, range: [lo, hi] },
    yaxis: { title: { text: "Traces per bin" } },
  });
  const st = d.summary.stats || {};
  const evPerAdc = LINE_KEV * 1000 / toAdc(g.mu);
  const tiles = [
    ["Energy resolution (FWHM)", `${fmt(fwhmEv, 1)}<span class="pm"> ± ${fmt(fwhmEvErr, 1)} eV</span>`,
      `at ${LINE_KEV} keV · ${fmt(fwhmEv / (LINE_KEV * 10), 3)} % · fit χ²/ndf ${fmt(g.chi2ndf)}`],
    ["FWHM in ADC", `${fmt(toAdc(g.fwhm))}<span class="pm"> ± ${fmt(toAdc(g.fwhmErr))}</span>`, "ADC counts (Gaussian fit)"],
    ["Calibration", `${fmt(evPerAdc, 3)}`, `eV per ADC count · ${LINE_KEV} keV line at ${fmt(toAdc(g.mu), 1)} ADC`],
    ["Traces", `${v.length}`, `${v.length - nIn} outside the plotted range${a.length - v.length ? ` · ${a.length - v.length} without a value` : ""}`],
  ];
  if (st.fwhm_expected_adc) tiles.push(["Expected FWHM", `${fmt(st.fwhm_expected_adc * evPerAdc, 1)}<span class="pm"> eV</span>`,
    `${fmt(st.fwhm_expected_adc)} ADC, from noise spectrum (eq. 5.27)`]);
  if (st.median_reduced_chi2) tiles.push(["Median χ²/ndf", fmt(st.median_reduced_chi2, 3), `pulse fit, ndf = ${st.ndf}`]);
  $("#spectrum-tiles").innerHTML = tiles.map(([kk, vv, s]) => `<div class="tile"><div class="k">${kk}</div><div class="v">${vv}</div><div class="s">${s}</div></div>`).join("");
}
function colName(c) { return { amplitude: "raw", amplitude_drift: "drift-corrected", amplitude_temp: "temperature-corrected", amplitude_final: "T + gain drift" }[c] || c; }

// ------------------------------------------------------------------ Traces
function traceRuns() { return [state.primary, ...state.compare].filter((id) => state.runs.find((r) => r.id === id && r.status === "done")); }

async function renderTrace() {
  const i = Math.max(0, Math.round(+$("#tr-index").value || 0));
  state.trace = i;
  const runs = traceRuns();
  let p;
  try { p = await api(`/api/trace/${i}?runs=${runs.join(",")}`); }
  catch (e) { noData("plot-trace", `Could not load trace ${i}`); return; }
  if (i >= p.N) { $("#tr-index").value = p.N - 1; return renderTrace(); }
  const x = p.y.map((_, k) => k);
  const dataTr = { type: "scattergl", mode: "markers", x, y: p.y, name: "samples",
    marker: { size: 3, color: css("--muted"), opacity: 0.55 }, hovertemplate: "sample %{x}: %{y}<extra></extra>" };
  const fits = [], resid = [], markers = [];
  for (const id of runs) {
    const f = p.fits[id];
    if (!f) continue;
    const s = state.runs.find((r) => r.id === id);
    const col = color(id), nm = runName(s);
    if (f.fit) {
      fits.push({ type: "scattergl", mode: "lines", x, y: f.fit, name: nm, line: { color: col, width: 2 }, hovertemplate: `%{y:.1f}<extra>${esc(nm)}</extra>` });
      resid.push({ type: "scattergl", mode: "markers", x, y: p.y.map((v, k) => (fin(f.fit[k]) ? v - f.fit[k] : null)), name: nm,
        marker: { size: 2.5, color: col, opacity: 0.6 }, hovertemplate: `%{y:.1f}<extra>${esc(nm)}</extra>` });
    }
    for (const [mx, my, lab] of f.markers || []) markers.push({ type: "scatter", mode: "markers", x: [mx], y: [my], name: `${nm} ${lab}`,
      marker: { size: 10, color: col, symbol: "x" } });
  }
  const vline = (xx, txt) => ({ type: "line", x0: xx, x1: xx, yref: "paper", y0: 0, y1: 1, line: { color: css("--axis"), dash: "dot", width: 1 } });
  const prim = p.fits[state.primary];
  const row = prim?.row || {};
  const pSum = state.runs.find((r) => r.id === state.primary);
  const aSel = row[state.ampCol] ?? row.amplitude;
  const title = `Trace ${i}` + (fin(aSel) ? ` · ${colName(state.ampCol)} amplitude ${fmtAmp(pSum, state.ampCol, aSel)}` : "");
  plot("plot-trace", [dataTr, ...fits, ...markers], {
    title: { text: title }, shapes: [vline(p.baseline_end), vline(p.trigger_sample)],
    annotations: [{ x: p.baseline_end, yref: "paper", y: 1, text: "baseline end", showarrow: false, font: { size: 10, color: css("--muted") }, xanchor: "right" },
                  { x: p.trigger_sample, yref: "paper", y: 1, text: "trigger", showarrow: false, font: { size: 10, color: css("--muted") }, xanchor: "left" }],
    xaxis: { title: { text: "Sample index" } }, yaxis: { title: { text: "ADC counts" } },
  });
  if (resid.length) plot("plot-resid", resid, {
    title: { text: `Residuals (data − fit) · noise σ ${fmt(p.noise_sigma)} ADC` }, showlegend: resid.length > 1,
    xaxis: { title: { text: "Sample index" } }, yaxis: { title: { text: "ADC counts" } },
    shapes: [{ type: "line", xref: "paper", x0: 0, x1: 1, y0: 0, y1: 0, line: { color: css("--ink-2"), width: 1 } }],
  }); else noData("plot-resid", "No fit curve for this run");

  // zooms around onset and peak (from the primary fit if available, else the data)
  const ref = prim?.fit && prim.fit.some(fin) ? prim.fit : p.y;
  let kPeak = p.trigger_sample;
  for (let k = p.baseline_end; k < ref.length; k++) if (fin(ref[k]) && ref[k] > (ref[kPeak] ?? -Infinity)) kPeak = k;
  const base = p.baseline, h = (ref[kPeak] ?? base) - base;
  let kOn = p.baseline_end;
  for (let k = p.baseline_end; k < kPeak; k++) if (fin(ref[k]) && ref[k] - base > 0.02 * h) { kOn = k; break; }
  const zoom = (id, a, b, ttl) => {
    const sl = (arr) => arr.slice(a, b);
    plot(id, [{ ...dataTr, type: "scatter", x: sl(x), y: sl(p.y), marker: { size: 5, color: css("--muted"), opacity: 0.8, line: { width: 0 } } },
      ...fits.map((t) => ({ ...t, type: "scatter", x: sl(x), y: sl(t.y) }))],
      { title: { text: ttl }, showlegend: false, xaxis: { title: { text: "Sample index" } }, yaxis: { title: { text: "ADC" } } });
  };
  zoom("plot-onset", Math.max(0, kOn - 150), kOn + 450, "Zoom: pulse onset");
  zoom("plot-peak", Math.max(0, kPeak - 150), kPeak + 150, "Zoom: pulse peak");

  // info panel
  let html = `<table><tr><td>T4</td><td>${fmtG(p.T4)}</td></tr><tr><td>Baseline</td><td>${fmt(p.baseline, 1)}</td></tr><tr><td>Noise σ</td><td>${fmt(p.noise_sigma)}</td></tr></table>`;
  for (const id of runs) {
    const f = p.fits[id]; if (!f) continue;
    const s = state.runs.find((r) => r.id === id), r = f.row;
    const keys = ["chi2", "shift", "A", "c"].filter((k) => k in r);
    const ndf = s.stats?.ndf;
    const amps = ["amplitude", "amplitude_drift", "amplitude_temp", "amplitude_final"].filter((k) => k in r);
    html += `<div class="runhead"><span class="swatch" style="background:${color(id)}"></span>${esc(runName(s))}</div><table>
      ${amps.map((k) => `<tr class="${k === state.ampCol ? "sel" : ""}"><td>${colName(k)}</td><td>${fmtAmp(s, k, r[k])}</td></tr>`).join("")}
      ${keys.map((k) => `<tr><td>${k}</td><td>${fmtG(r[k])}</td></tr>`).join("")}
      ${ndf && fin(r.chi2) ? `<tr><td>χ²/ndf</td><td>${fmt(r.chi2 / ndf, 3)}</td></tr>` : ""}
      ${f.error ? `<tr><td colspan="2" class="flag-on">${esc(f.error)}</td></tr>` : ""}</table>`;
  }
  $("#trace-info").innerHTML = html;
}
// one trace's amplitude in the units chosen in the bar (calibration = the run's stored line fit for that column)
function fmtAmp(s, col, v) {
  if (!fin(v)) return "–";
  const f = s?.stats?.fwhm_adc?.[col]?.all || {};
  if (state.units === "kev" && f.ev_per_adc) return `${(v * f.ev_per_adc / 1000).toFixed(3)} keV`;
  if (state.units === "rel" && f.peak) return (v / f.peak).toFixed(5);
  return `${v.toFixed(1)} ADC`;
}
function gotoTrace(i) { $("#tr-index").value = i; setTab("traces"); }

// ------------------------------------------------------------------ Diagnostics
function clickToTrace(id) {
  const el = document.getElementById(id);
  el.removeAllListeners?.("plotly_click");
  el.on("plotly_click", (ev) => { const pt = ev.points?.[0]; if (pt && pt.customdata != null) gotoTrace(pt.customdata); });
}
function renderDiagnostics(d) {
  const info = ampInfo(d);
  const c = d.columns;
  if (!info) { ["plot-chi2", "plot-event", "plot-temp", "plot-temp-resid", "plot-temp-time", "plot-noise"].forEach((p) => noData(p, "No per-trace data")); return; }
  const { a, scale } = info;
  const [lo, hi] = rangeFor(info);
  const all = a.map((_, i) => i);
  const col = color(d.summary.id);
  const pts = (I, xs, ys, size = 3) => ({ type: "scattergl", mode: "markers", name: `traces (${I.length})`, showlegend: false,
    x: I.map(xs), y: I.map(ys), customdata: I, marker: { size, color: col, opacity: 0.55 },
    hovertemplate: "trace %{customdata}<br>x %{x:.6g}<br>y %{y:.6g}<extra></extra>" });
  const A = (i) => (fin(a[i]) ? a[i] / scale : null);

  if (c.chi2) {
    const ndf = d.summary.stats?.ndf || 1;
    const r = (i) => c.chi2[i] / ndf;
    const rv = c.chi2.map((x) => x / ndf).filter((x) => fin(x) && x > 0);
    plot("plot-chi2", [pts(all, A, r, 4)], {
      title: { text: "χ²/ndf vs. amplitude · all traces" }, xaxis: { title: { text: `Amplitude (${info.unit})` }, range: [lo, hi] },
      yaxis: { title: { text: "χ² / ndf" }, type: "log", range: [Math.log10(0.8 * Math.min(...rv)), Math.log10(2 * quantile(rv, 0.995))] },
    });
    clickToTrace("plot-chi2");
  } else noData("plot-chi2", "This run has no χ²");

  const ev = (i) => i;
  plot("plot-event", [pts(all, ev, A)], {
    title: { text: `Amplitude vs. event · ${colName(state.ampCol)}` },
    xaxis: { title: { text: "Event number" } }, yaxis: { title: { text: `Amplitude (${info.unit})` }, range: [lo, hi] },
  });
  clickToTrace("plot-event");

  if (c.T4) {
    const T = c.T4, Tmed = median(T.filter(fin)), st = d.summary.stats || {};
    // T_valid (stored by finalize) also drops stale readings; older runs: plausibility cut only
    const ok = c.T_valid ? (i) => !!c.T_valid[i] : (i) => fin(T[i]) && T[i] !== 44 && Math.abs(T[i] / Tmed - 1) < 0.25;
    const rawInfo = ampInfo(d, "amplitude"); const [rlo, rhi] = rangeFor(rawInfo);
    const Araw = (i) => (fin(c.amplitude[i]) ? c.amplitude[i] / rawInfo.scale : null);
    const I = all.filter(ok);
    const W = c.T_fit_weight;
    const isOut = (i) => W && fin(W[i]) && W[i] === 0;
    // three groups: used in the fit (weight > 0), rejected by the robust fit (weight 0), not in the fit (not clean)
    const inFit = (i) => (W ? fin(W[i]) : !!c.clean?.[i]);
    const Iused = I.filter((i) => inFit(i) && !isOut(i)), Iout = I.filter(isOut), Inot = I.filter((i) => !inFit(i));
    const wtxt = (i) => (W && fin(W[i]) ? `<br>fit weight ${W[i].toFixed(2)}` : "<br>not in the fit");
    const grp = (Ig, name, marker) => ({ ...pts(Ig, (i) => T[i], Araw), name: `${name} (${Ig.length})`, showlegend: true, marker,
      text: Ig.map(wtxt), hovertemplate: "trace %{customdata}<br>T4 %{x:.6g}<br>A %{y:.6g}%{text}<extra></extra>" });
    const traces = [];
    if (Inot.length) traces.push(grp(Inot, "not used in the fit (not clean)", { size: 4, color: "#9aa0a6", opacity: 0.45 }));
    traces.push(grp(Iused, "used in the fit", { size: 3, color: col, opacity: 0.6 }));
    if (Iout.length) traces.push(grp(Iout, "rejected by the robust fit (weight 0)", { size: 7, color: "#d62728", symbol: "x", opacity: 0.9 }));
    const hasFit = fin(st.T_slope_adc_per_unit) && fin(st.T_ref) && fin(st.T_intercept_adc);
    const line = (t) => st.T_intercept_adc + st.T_slope_adc_per_unit * (t - st.T_ref);
    if (hasFit) {
      const Ts = I.map((i) => T[i]), t0 = Math.min(...Ts), t1 = Math.max(...Ts);
      traces.push({ type: "scatter", mode: "lines", x: [t0, t1], y: [line(t0) / rawInfo.scale, line(t1) / rawInfo.scale],
        name: `trend: ${st.T_fit_method || "least squares"} fit, ${fmt(st.T_slope_adc_per_unit * 1000, 2)} ADC per 1000 T4`, line: { color: "#ff9f1c", width: 3 } });
    }
    plot("plot-temp", traces, {
      title: { text: `Raw amplitude vs. temperature reading T4 · ${I.length} traces with a valid reading` },
      xaxis: { title: { text: "T4 (as stored in the file)" } }, yaxis: { title: { text: `Raw amplitude (${rawInfo.unit})` }, range: [rlo, rhi] },
      legend: { orientation: "v", x: 0.99, xanchor: "right", y: 0.99, yanchor: "top", bgcolor: "rgba(0,0,0,0)", font: { size: 12, color: css("--ink-2") } },
    });
    clickToTrace("plot-temp");
    if (hasFit) {
      // residuals of the temperature fit (ADC counts) for the traces the fit used; medians per 5% of traces in T
      const IF = W ? I.filter((i) => fin(W[i])) : I.filter((i) => c.clean?.[i]);
      const res = (i) => c.amplitude[i] - line(T[i]);
      const R = IF.map(res).filter(fin), rs = robustSigma(R);
      const sorted = [...IF].sort((x, y) => T[x] - T[y]), nb = 20, bx = [], by = [];
      for (let b = 0; b < nb; b++) {
        const seg = sorted.slice(Math.floor(b * sorted.length / nb), Math.floor((b + 1) * sorted.length / nb));
        if (seg.length < 5) continue;
        bx.push(seg.reduce((s, i) => s + T[i], 0) / seg.length); by.push(median(seg.map(res)));
      }
      const rin = IF.filter((i) => !isOut(i)), rout = IF.filter(isOut);
      const rt = [pts(rin, (i) => T[i], res)];
      if (rout.length) rt.push({ ...pts(rout, (i) => T[i], res, 7), name: "zero weight", showlegend: false,
        marker: { size: 7, color: "#d62728", symbol: "x", opacity: 0.9 } });
      rt.push({ type: "scatter", mode: "lines+markers", x: bx, y: by, name: "median per 5% of traces",
        line: { color: "#ff9f1c", width: 2 }, marker: { size: 6, color: "#ff9f1c" } });
      plot("plot-temp-resid", rt, {
        title: { text: `Temperature-fit residuals · ${st.T_fit_method || "least squares"} · robust σ ${fmt(rs, 2)} ADC · ${IF.length} traces used in the fit` },
        xaxis: { title: { text: "T4 (as stored in the file)" } }, yaxis: { title: { text: "Raw amplitude − fit (ADC)" }, range: [-10 * rs, 10 * rs], zeroline: true },
        shapes: [{ type: "line", xref: "paper", x0: 0, x1: 1, y0: 0, y1: 0, line: { color: "#d62728", width: 1 } }],
        legend: { x: 0.99, xanchor: "right", y: 0.99 },
      });
      clickToTrace("plot-temp-resid");
    } else noData("plot-temp-resid", "No temperature fit stored for this run");
  } else { noData("plot-temp", "No T4 column"); noData("plot-temp-resid", "No T4 column"); }

  // temperature-corrected amplitude of the clean traces vs. the time the trace was triggered
  if (c.time_s && c.amplitude_temp) {
    const tInfo = ampInfo(d, "amplitude_temp"), [tlo, thi] = rangeFor(tInfo);
    const At = (i) => c.amplitude_temp[i] / tInfo.scale, tm = (i) => c.time_s[i] / 60;
    const I = all.filter((i) => c.clean?.[i] && fin(c.amplitude_temp[i]) && fin(c.time_s[i])).sort((x, y) => c.time_s[x] - c.time_s[y]);
    const bx = [], by = [];  // median per minute
    for (let s = 0; s < I.length;) {
      const m0 = Math.floor(tm(I[s])); let e = s;
      while (e < I.length && Math.floor(tm(I[e])) === m0) e++;
      if (e - s >= 5) { bx.push(m0 + 0.5); by.push(median(I.slice(s, e).map(At))); }
      s = e;
    }
    plot("plot-temp-time", [
      { ...pts(I, tm, At), name: `clean traces (${I.length})`, showlegend: true,
        hovertemplate: "trace %{customdata}<br>t %{x:.2f} min<br>A %{y:.6g}<extra></extra>" },
      { type: "scatter", mode: "lines", x: bx, y: by, name: "median per minute", line: { color: "#ff9f1c", width: 2 } }], {
      title: { text: `Temperature-corrected amplitude vs. trigger time · clean traces with a temperature correction (${I.length})` },
      xaxis: { title: { text: "Time since the start of the file (min)" } },
      yaxis: { title: { text: `Temperature-corrected amplitude (${tInfo.unit})` }, range: [tlo, thi] },
      legend: { x: 0.99, xanchor: "right", y: 0.99, bgcolor: "rgba(0,0,0,0)" },
    });
    clickToTrace("plot-temp-time");
  } else noData("plot-temp-time", c.amplitude_temp ? "No trigger time stored for this run" : "No temperature-corrected amplitudes");

  if (c.noise_sigma) {
    plot("plot-noise", [pts(all, ev, (i) => c.noise_sigma[i])], {
      title: { text: "Baseline noise σ vs. event" }, xaxis: { title: { text: "Event number" } },
      yaxis: { title: { text: "Noise σ (ADC)" }, range: [0, 2.5 * quantile(c.noise_sigma, 0.99)] },
    });
    clickToTrace("plot-noise");
  }
}

// ------------------------------------------------------------------ Compare (all traces)
async function renderCompare() {
  const ids = [state.primary, ...state.compare].filter((id) => state.runs.find((r) => r.id === id && r.status === "done"));
  const datas = await Promise.all(ids.map((id) => loadRun(id)));
  const rows = [], hist = [], shapes = [];
  const kev = state.units === "kev", u = kev ? "eV" : "ADC";
  const k = +$("#fit-k").value || 2.5, nSig = +$("#n-sigma").value || 10;
  // regular axis: every run in the display units of the bar (ADC / ÷ its own median / keV with its own 122 keV calibration)
  const prepared = datas.map((d) => {
    const inf = ampInfo(d);
    if (!inf) return null;
    const evPerAdc = LINE_KEV * 1000 / lineFitAdc(inf.vals).mu;
    const x = inf.vals.map((a) => a / inf.scale);
    const med = median(x), rs = robustSigma(x);
    return { inf, x, evPerAdc, lo: med - nSig * rs, hi: med + nSig * rs };
  });
  const ok = prepared.filter(Boolean);
  if (!ok.length) { noData("plot-cmp-hist", "No per-trace amplitudes"); return; }
  const lo = Math.min(...ok.map((p) => p.lo)), hi = Math.max(...ok.map((p) => p.hi));
  const bw = binWidth(ok[0].inf);
  const edges = makeEdges(lo, hi, bw);
  const centers = edges.slice(0, -1).map((e, i) => 0.5 * (e + edges[i + 1]));
  datas.forEach((d, j) => {
    const p = prepared[j], s = d.summary, st = s.stats || {};
    if (!p) return;
    const counts = histogram(p.x, edges);
    const fw = gaussFit(counts, edges, k);
    const toU = kev ? 1000 : p.inf.scale;            // display units -> eV (keV mode) or ADC
    const toEv = kev ? 1000 : p.inf.scale * p.evPerAdc;
    hist.push({ type: "scatter", mode: "lines", line: { shape: "hvh", color: color(s.id), width: 1.5 }, x: centers, y: counts,
      name: `${runName(s)} · FWHM ${fmt(fw.fwhm * toU, 1)} ± ${fmt(fw.fwhmErr * toU, 1)} ${u}`,
      hovertemplate: `%{x:.${kev ? 3 : state.units === "rel" ? 5 : 1}f} ${p.inf.short}: %{y}<extra>${esc(runName(s))}</extra>` });
    if (fin(fw.fwhm)) {
      hist.push({ type: "scatter", mode: "lines", ...gaussCurve(fw, fw.lo, fw.hi), showlegend: false, hoverinfo: "skip",
        line: { color: color(s.id), width: 2.5 } });
      shapes.push({ type: "line", x0: fw.xl, x1: fw.xr, y0: fw.half, y1: fw.half, line: { color: color(s.id), width: 1.5, dash: "dash" } });
    }
    rows.push({ s, n: p.x.length, centre: fw.mu * p.inf.scale, fwhmNow: fw.fwhm * toU, fwhmErr: fw.fwhmErr * toU, ev: fw.fwhm * toEv, evErr: fw.fwhmErr * toEv,
      raw: fwhmEvOf(s), drift: fwhmEvOf(s, "amplitude_drift"), temp: fwhmEvOf(s, "amplitude_temp"), fin: fwhmEvOf(s, "amplitude_final"),
      exp: st.fwhm_expected_adc ? st.fwhm_expected_adc * p.evPerAdc : NaN });
  });
  const best = (key) => Math.min(...rows.map((r) => r[key]).filter(fin));
  const cell = (r, key, d = 1, extra = "") => `<td class="${fin(r[key]) && r[key] === best(key) && rows.length > 1 ? "best" : ""}">${fmt(r[key], d)}${extra}</td>`;
  const c0 = rows[0]?.centre;
  $("#compare-table").innerHTML = `<tr><th>Run</th><th>Traces</th><th title="Fitted line position in ADC counts and its difference to the open (first) run">Line centre (ADC)</th><th>FWHM (${colName(state.ampCol)}, bin ${kev ? fmt(bw * 1000, 1) + " eV" : fmt(bw * ok[0].inf.scale, 2) + " ADC"})</th>
    <th>Resolution at ${LINE_KEV} keV</th><th>raw*</th><th>drift-corr.*</th><th>temp-corr.*</th><th title="Temperature + gain drift (thesis; katherina runs only)">T + gain drift*</th><th>Expected (noise)</th></tr>` +
    rows.map((r) => `<tr><td><span class="swatch" style="background:${color(r.s.id)}"></span> ${esc(runName(r.s))} <span class="muted small">${when(r.s.id)}</span></td>
      <td>${r.n}</td><td>${fmt(r.centre, 1)} <span class="muted small">${r === rows[0] ? "" : `(${r.centre - c0 >= 0 ? "+" : ""}${fmt(r.centre - c0, 1)})`}</span></td>${cell(r, "fwhmNow", kev ? 1 : 2, ` <span class="muted small">± ${fmt(r.fwhmErr, kev ? 1 : 2)} ${u}</span>`)}
      ${cell(r, "ev", 1, ` <span class="muted small">± ${fmt(r.evErr, 1)} eV</span>`)}${cell(r, "raw")}${cell(r, "drift")}${cell(r, "temp")}${cell(r, "fin")}<td>${fmt(r.exp, 1)}</td></tr>`).join("") +
    `<tr><td colspan="10" class="muted small" style="text-align:left">All traces. Line centres differ by how each method defines the amplitude (e.g. baseline = highest sample, biased up by noise; exponent_fit = peak of a free double-exponential, which sits lower); the temperature correction refers every run to the same T4 (median of all valid readings). FWHM = 2.355 σ of a Gaussian fitted to the line. Energies: each run calibrated with its own fitted line position = ${LINE_KEV} keV.
      Resolution and the * columns in eV (* stored with the run: bin-integrated fit, automatic bin, fit ±2.5σ). Bold = best. Tick runs in the sidebar to add them.</td></tr>`;
  plot("plot-cmp-hist", hist, { shapes,
    title: { text: `${kev ? "Energy" : "Amplitude"} spectra, all traces, ${colName(state.ampCol)}` },
    xaxis: { title: { text: kev ? `Energy (${ok[0].inf.unit})` : `Amplitude (${ok[0].inf.unit})` }, range: [lo, hi] },
    yaxis: { title: { text: "Traces per bin" } } });

  if (datas.length < 2) { noData("plot-cmp-diff", "Tick another run in the sidebar to compare trace by trace"); return; }
  const a0 = colOf(datas[0].columns, state.ampCol);
  const diffs = [];
  datas.slice(1).forEach((d) => {
    const a1 = colOf(d.columns, state.ampCol);
    const I = a1.map((x, i) => (fin(x) && fin(a0[i]) ? i : -1)).filter((i) => i >= 0);
    const dv = I.map((i) => a1[i] - a0[i]), m = median(dv), rs = robustSigma(dv) || 1;
    diffs.push({ type: "scattergl", mode: "markers", x: I, y: dv.map((x) => x - m), customdata: I,
      name: `${runName(d.summary)} − ${runName(datas[0].summary)} (σ ${fmt(rs)})`, marker: { size: 3, color: color(d.summary.id), opacity: 0.5 },
      hovertemplate: "trace %{customdata}: %{y:.2f} ADC<extra></extra>", _rs: rs });
  });
  const lim = 8 * Math.max(...diffs.map((t) => t._rs));
  diffs.forEach((t) => delete t._rs);
  plot("plot-cmp-diff", diffs, { title: { text: "Per-trace amplitude difference vs. the open run (median removed)" },
    xaxis: { title: { text: "Event number" } }, yaxis: { title: { text: "Δ amplitude (ADC)" }, range: [-lim, lim] } });
  clickToTrace("plot-cmp-diff");
}

// ------------------------------------------------------------------ Method plots, notes
async function renderMethod(d) {
  $("#method-desc").innerHTML = `<b>${esc(d.summary.method)}</b> — ${esc(d.summary.description || "")}`;
  const box = $("#method-figs");
  box.innerHTML = "";
  const figs = await api(`/api/run/${d.summary.id}/figures`);
  if (!figs.length) { box.innerHTML = `<div class="muted">No extra figures for this run.</div>`; return; }
  for (const f of figs) {
    const card = document.createElement("div");
    card.className = f.figure.wide ? "card span2" : "card";   // figure(..., wide=True): full width
    const div = document.createElement("div");
    div.className = "plot";
    if ((f.figure.layout || {}).height) div.style.height = `${f.figure.layout.height}px`;
    card.appendChild(div);
    if (f.figure.note) { const n = document.createElement("div"); n.className = "fig-note"; n.textContent = f.figure.note; card.appendChild(n); }
    box.appendChild(card);
    const lay = f.figure.layout || {};
    const data = (f.figure.data || []).map((t, k) => {
      const c = css(SLOTS[k % 8]), out = { ...t };
      if (t.line) out.line = { color: c, ...t.line };
      if (t.marker) out.marker = { color: c, ...t.marker };
      return out;
    });
    Plotly.react(div, data, baseLayout(lay), PCONF);
  }
}
// Markdown with LaTeX: $$...$$ (display) and $...$ (inline) are rendered with KaTeX. The math is cut out before
// marked runs (so marked does not touch _ * \ inside it) and put back afterwards.
function renderMarkdownMath(md) {
  const math = [];
  const keep = (tex, display) => {
    let html;
    try { html = katex.renderToString(tex, { displayMode: display, throwOnError: false }); }
    catch (e) { html = `<code>${esc(tex)}</code>`; }
    math.push(html);
    return `@@MATH${math.length - 1}@@`;
  };
  const src = md.replace(/\$\$([\s\S]+?)\$\$/g, (_, t) => keep(t, true))
                .replace(/(^|[^\\$])\$([^$\n]+?)\$/g, (_, pre, t) => pre + keep(t, false));
  return marked.parse(src).replace(/@@MATH(\d+)@@/g, (_, k) => math[+k]);
}
const _algoCache = {};
async function renderAlgorithm(d) {
  const box = $("#algorithm");
  const m = d.summary.method;
  if (d.summary.kind === "analysis") {
    box.innerHTML = `<p class="muted">This is an analysis entry, not a method run. Its description is in the Notes &amp; log tab.</p>`;
    return;
  }
  if (!(m in _algoCache)) {
    const r = await fetch(`/api/algorithm/${encodeURIComponent(m)}`, { cache: "no-store" });
    _algoCache[m] = r.ok ? await r.text() : "";
  }
  const md = _algoCache[m];
  if (!md) { box.innerHTML = `<p class="muted">No algorithm description for method <code>${esc(m)}</code> yet.</p>`; return; }
  box.innerHTML = window.katex ? renderMarkdownMath(md) : marked.parse(md);
  foldSteps(box, m);
}
// Every "## Step ..." section becomes a foldable block (heading = the always-visible title). Which steps are open
// is remembered per method while the page is open, so switching tabs does not collapse them again.
const _openSteps = {};
function foldSteps(box, method) {
  const open = _openSteps[method] || (_openSteps[method] = new Set());
  for (const h of [...box.querySelectorAll(":scope > h2")]) {
    if (!/^Step\s/i.test(h.textContent.trim())) continue;
    const det = document.createElement("details");
    det.className = "step";
    const key = h.textContent.trim();
    det.open = open.has(key);
    const sum = document.createElement("summary");
    sum.innerHTML = h.innerHTML;
    det.appendChild(sum);
    // drop a horizontal rule directly before the step (the fold box is its own separator)
    if (h.previousElementSibling && h.previousElementSibling.tagName === "HR") h.previousElementSibling.remove();
    let el = h.nextSibling;
    while (el && !(el.nodeType === 1 && (el.tagName === "H2" || el.tagName === "HR"))) {
      const next = el.nextSibling; det.appendChild(el); el = next;
    }
    if (el && el.tagName === "HR") el.remove();
    h.replaceWith(det);
    det.addEventListener("toggle", () => { det.open ? open.add(key) : open.delete(key); });
  }
}
async function renderNotes() {
  const id = state.primary; if (!id) return;
  const [notes, log] = await Promise.all([api(`/api/run/${id}/notes`), api(`/api/run/${id}/log`)]);
  $("#notes").innerHTML = notes ? marked.parse(notes)
    : `<p class="muted">No notes for this run yet. Ask Claude to interpret it — notes are written to <code>results/${esc(id)}/notes.md</code>.</p>`;
  const pre = $("#log"), atBottom = pre.scrollTop + pre.clientHeight >= pre.scrollHeight - 20;
  pre.textContent = log;
  if (atBottom) pre.scrollTop = pre.scrollHeight;
}

// ------------------------------------------------------------------ orchestration
function setTab(t) {
  state.tab = t;
  $$("#tabs button").forEach((b) => b.classList.toggle("active", b.dataset.tab === t));
  $$(".tab").forEach((s) => s.classList.toggle("active", s.id === `tab-${t}`));
  // free the plots of hidden tabs: browsers allow only ~16 WebGL contexts, older plots go blank beyond that
  $$(".tab:not(.active) .js-plotly-plot").forEach((el) => Plotly.purge(el));
  try { localStorage.setItem("ampfit.tab", t); } catch (e) { /* ignore */ }
  refresh();
}
let refreshing = null;
async function refresh() {
  if (!state.primary) return;
  const my = (refreshing = Symbol());
  let d;
  try { d = await loadRun(state.primary); } catch (e) { return; }
  if (my !== refreshing) return;
  renderHeader(d);
  const t = state.tab;
  if (t === "spectrum") renderSpectrum(d);
  else if (t === "traces") await renderTrace();
  else if (t === "diagnostics") renderDiagnostics(d);
  else if (t === "compare") await renderCompare();
  else if (t === "method") await renderMethod(d);
  else if (t === "notes") await renderNotes();
  else if (t === "algorithm") await renderAlgorithm(d);
  window.dispatchEvent(new Event("resize"));
}

// the bin width is typed in eV in energy mode and in ADC counts otherwise
function syncBinUnit() {
  const unit = state.units === "kev" ? "eV" : "ADC";
  if (unit !== state.binUnit) {
    $("#bin-width").value = unit === "eV" ? 20 : 2;
    $("#bin-width").step = unit === "eV" ? 5 : 0.5;
  }
  state.binUnit = unit;
  $("#bin-unit").textContent = unit;
}
function wire() {
  $$("#tabs button").forEach((b) => (b.onclick = () => setTab(b.dataset.tab)));
  const seg = (id, key) => $$(`#${id} button`).forEach((b) => (b.onclick = () => {
    $$(`#${id} button`).forEach((x) => x.classList.toggle("on", x === b)); state[key] = b.dataset.v;
    if (key === "units") syncBinUnit();
    refresh();
  }));
  seg("amp-col", "ampCol"); seg("units", "units");
  ["#bin-width", "#n-sigma", "#fit-k"].forEach((s) => ($(s).onchange = refresh));
  $("#bin-auto").onchange = () => { $("#bin-width").disabled = $("#bin-auto").checked; refresh(); };
  $("#run-filter").oninput = renderRunList;
  $("#new-run").onclick = () => openRunDialog();
  $("#rf-cancel").onclick = () => $("#run-dialog").close();
  $("#run-form").onsubmit = submitRun;
  $("#hide-test").onchange = renderRunList;
  $("#tr-index").onchange = renderTrace;
  $("#tr-prev").onclick = () => { $("#tr-index").value = Math.max(0, state.trace - 1); renderTrace(); };
  $("#tr-next").onclick = () => { $("#tr-index").value = state.trace + 1; renderTrace(); };
  $("#tr-random").onclick = () => { const n = state.data[state.primary]?.columns.amplitude?.length || state.dataset?.N || 1; $("#tr-index").value = Math.floor(Math.random() * n); renderTrace(); };
  $("#tr-worst").onclick = () => {
    const c = state.data[state.primary]?.columns; if (!c?.chi2) return;
    const order = c.chi2.map((x, i) => [x, i]).filter(([x]) => fin(x)).sort((p, q) => q[0] - p[0]);
    const pos = order.findIndex(([, i]) => i === state.trace);
    $("#tr-index").value = order[(pos + 1) % order.length][1]; renderTrace();
  };
  document.addEventListener("keydown", (e) => {
    if (state.tab !== "traces" || e.target.tagName === "INPUT") return;
    if (e.key === "ArrowRight") $("#tr-next").click();
    if (e.key === "ArrowLeft") $("#tr-prev").click();
  });
  window.matchMedia("(prefers-color-scheme: dark)").addEventListener("change", refresh);
}

async function init() {
  wire();
  try {
    const ds = await api("/api/dataset");
    state.dataset = ds;
    $("#dataset-info").textContent = `${ds.file} · ${ds.N} traces × ${ds.n_samples} samples · trigger ${ds.trigger_sample}`;
  } catch (e) { /* server will report */ }
  let tab = "spectrum";
  try { tab = localStorage.getItem("ampfit.tab") || tab; } catch (e) { /* ignore */ }
  state.tab = tab;
  $$("#tabs button").forEach((b) => b.classList.toggle("active", b.dataset.tab === tab));
  $$(".tab").forEach((s) => s.classList.toggle("active", s.id === `tab-${tab}`));
  await pollRuns();
  setInterval(async () => {
    await pollRuns();
    const r = state.runs.find((x) => x.id === state.primary);
    if (r?.status === "running" && state.tab === "notes") renderNotes();
  }, 3000);
}
init();
