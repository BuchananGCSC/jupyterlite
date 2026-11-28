/* My Star. Static, no network requests. Data: data/tracks.js (window.MYSTAR_DATA). */
(function () {
  "use strict";

  // ---- Constants (change here) ----
  var SOURCE_LETTER = "G";          // packet letter; confirm with the teacher before release
  var DIFFER_FACTOR = 1.5;          // values "differ" when outside this factor of each other
  var SIG = 3;                      // significant figures shown
  var UNIVERSE_NOTE_MASS = 0.8;     // teacher-approved plain note, this mass only
  var UNIVERSE_NOTE = "Model age is longer than the age of the universe (13.8 billion years).";
  var DIFFER_MSG = "Your value and the model's are different. In your phase table, write which one you will use and why.";
  var FULL_REF = "MIST v1.2 stellar evolution tracks ([Fe/H] = 0, rotating v/v_crit = 0.4), " +
    "Choi et al. 2016, ApJ 823, 102; Dotter 2016, ApJS 222, 8; computed with MESA (Paxton et al. 2011 and later).";
  var STORE_KEY = "mystar.v1";

  var DATA = window.MYSTAR_DATA;
  var byMass = {};
  DATA.stars.forEach(function (s) { byMass[String(s.mass)] = s; });

  var $ = function (id) { return document.getElementById(id); };

  // ---- Storage (optional; app works without it) ----
  var store = { mass: "", mass2: "", per: {} };
  try {
    var raw = window.localStorage.getItem(STORE_KEY);
    if (raw) { var p = JSON.parse(raw); if (p && typeof p === "object" && p.per) store = p; }
  } catch (e) { /* storage unavailable */ }
  function save() {
    try { window.localStorage.setItem(STORE_KEY, JSON.stringify(store)); } catch (e) { /* ignore */ }
  }
  function st() {
    var k = store.mass;
    if (!store.per[k]) store.per[k] = { L: "", T: "", life: "", revealed: false, track: false, zone: "", stages: false };
    return store.per[k];
  }

  // ---- Formatting ----
  function sig(x, n) {
    n = n || SIG;
    if (!isFinite(x)) return "";
    var v = Number(x.toPrecision(n));
    var abs = Math.abs(v);
    if (abs >= 1000) return Math.round(v).toLocaleString("en-US");
    var decimals = Math.max(0, n - 1 - Math.floor(Math.log10(abs || 1)));
    return v.toFixed(Math.min(decimals, 8));
  }
  // Ages use the fewest significant figures (3 to 6) that keep every stage boundary
  // of the current star distinct, so subtracting never gives a false zero.
  var AGE_SIG = 3;
  function fmtAge(yr, n) {
    n = n || AGE_SIG;
    if (yr >= 1e9) return sig(yr / 1e9, n) + " billion years";
    if (yr >= 1e6) return sig(yr / 1e6, n) + " million years";
    return sig(yr, n) + " years";
  }
  function agePrecision(s) {
    var ages = [];
    s.stages.forEach(function (g) { ages.push(g.start.age, g.end.age); });
    ages = ages.filter(function (a, i) { return ages.indexOf(a) === i; });
    for (var n = 3; n < 6; n++) {
      var f = ages.map(function (a) { return fmtAge(a, n); });
      if (f.every(function (x, i) { return f.indexOf(x) === i; })) return n;
    }
    return 6;
  }
  function fmtL(l) { return sig(l) + " L☉"; }
  function fmtT(t) { return sig(t) + " K"; }
  function massText(s) { return s.mass + " M☉" + (s.interpolated ? " (interpolated)" : ""); }

  function parseNum(str) {
    if (str == null) return NaN;
    var s = String(str).trim().replace(/,/g, "").replace(/\s+/g, "")
      .replace(/[×xX*]10\^?/, "e").replace(/·10\^?/, "e");
    s = s.replace(/^10\^/, "1e");
    if (!/^[+-]?(\d+\.?\d*|\.\d+)(e[+-]?\d+)?$/i.test(s)) return NaN;
    return Number(s);
  }
  function differ(a, b) {
    if (!(a > 0) || !(b > 0)) return true;
    var r = a / b;
    return r > DIFFER_FACTOR || r < 1 / DIFFER_FACTOR;
  }

  function el(tag, attrs, kids) {
    var e = document.createElement(tag);
    if (attrs) Object.keys(attrs).forEach(function (k) {
      if (k === "text") e.textContent = attrs[k];
      else if (k === "class") e.className = attrs[k];
      else e.setAttribute(k, attrs[k]);
    });
    (kids || []).forEach(function (c) { if (c) e.appendChild(typeof c === "string" ? document.createTextNode(c) : c); });
    return e;
  }

  // ---- Copy ----
  function toast(msg) {
    var t = $("toast"); t.textContent = msg; t.classList.add("on");
    clearTimeout(toast._t); toast._t = setTimeout(function () { t.classList.remove("on"); }, 2200);
  }
  function copyText(text) {
    function fallback() {
      var ta = el("textarea"); ta.value = text; ta.style.position = "fixed"; ta.style.opacity = "0";
      document.body.appendChild(ta); ta.select();
      var ok = false; try { ok = document.execCommand("copy"); } catch (e) { ok = false; }
      document.body.removeChild(ta);
      toast(ok ? "Copied: " + text : "Select and copy this line: " + text);
    }
    if (navigator.clipboard && window.isSecureContext) {
      navigator.clipboard.writeText(text).then(function () { toast("Copied: " + text); }, fallback);
    } else fallback();
  }
  function citeLine(s, what) { return "Source " + SOURCE_LETTER + ": MIST model track, " + massText(s) + ", " + what; }
  function copyBtn(line) {
    var b = el("button", { class: "copy", type: "button", title: line, "aria-label": "Copy citation: " + line, text: "Copy" });
    b.addEventListener("click", function () { copyText(line); });
    return b;
  }

  // ---- H-R diagram (SVG) ----
  // Same orientation as stars.ipynb: temperature on a log scale, hotter on the left.
  // y is luminosity (log scale) instead of absolute magnitude, brighter at the top.
  var HR = { W: 640, H: 470, ml: 70, mr: 26, mt: 14, mb: 58,
    Tmax: 400000, Tmin: 2000, Lmin: 1e-4, Lmax: 1e7 };
  function hx(T) { var a = Math.log10(HR.Tmax), b = Math.log10(HR.Tmin);
    return HR.ml + (a - Math.log10(T)) / (a - b) * (HR.W - HR.ml - HR.mr); }
  function hy(L) { var a = Math.log10(HR.Lmax), b = Math.log10(HR.Lmin);
    return HR.mt + (a - Math.log10(L)) / (a - b) * (HR.H - HR.mt - HR.mb); }
  var NS = "http://www.w3.org/2000/svg";
  function sv(tag, attrs, text) {
    var e = document.createElementNS(NS, tag);
    Object.keys(attrs || {}).forEach(function (k) { e.setAttribute(k, attrs[k]); });
    if (text != null) e.textContent = text;
    return e;
  }
  // Zones: approximate regions, drawn as shaded shapes in (T, L).
  var MS_LINE = [[60000, 1e6], [45000, 4e5], [30000, 5e4], [15000, 1e3], [10000, 40], [7000, 5],
    [5800, 1], [4500, 0.2], [3500, 0.03], [2600, 0.001]];
  function band(line, dex) {
    var up = line.map(function (p) { return [p[0], p[1] * Math.pow(10, dex)]; });
    var dn = line.map(function (p) { return [p[0], p[1] / Math.pow(10, dex)]; }).reverse();
    return up.concat(dn);
  }
  function rect(T1, T2, L1, L2) { return [[T1, L1], [T2, L1], [T2, L2], [T1, L2]]; }
  var ZONES = [
    { name: "Supergiants", poly: rect(25000, 2600, 2e4, 2e6), lab: [6000, 6e5] },
    { name: "Giants", poly: rect(6500, 2800, 8, 2000), lab: [4300, 120] },
    { name: "Main sequence", poly: band(MS_LINE, 0.55), lab: [11000, 1.5], rot: true },
    { name: "White dwarfs", poly: rect(50000, 5000, 1e-4, 1e-2), lab: [16000, 1.1e-3] },
  ];
  function polyPts(pts) { return pts.map(function (p) { return hx(p[0]).toFixed(1) + "," + hy(p[1]).toFixed(1); }).join(" "); }

  function drawHR(container, opts) {
    container.innerHTML = "";
    var svg = sv("svg", { viewBox: "0 0 " + HR.W + " " + HR.H, role: "img",
      "aria-label": "H-R diagram: luminosity against surface temperature, hotter stars on the left" });
    var defs = sv("defs"); var cp = sv("clipPath", { id: container.id + "-clip" });
    cp.appendChild(sv("rect", { x: HR.ml, y: HR.mt, width: HR.W - HR.ml - HR.mr, height: HR.H - HR.mt - HR.mb }));
    defs.appendChild(cp); svg.appendChild(defs);
    var plot = sv("g", { "clip-path": "url(#" + container.id + "-clip)" });
    svg.appendChild(sv("rect", { x: HR.ml, y: HR.mt, width: HR.W - HR.ml - HR.mr, height: HR.H - HR.mt - HR.mb, fill: "#fff", stroke: "#333" }));
    // grid + ticks
    var tT = [200000, 100000, 50000, 20000, 10000, 5000, 3000, 2000];
    tT.forEach(function (T) {
      var x = hx(T);
      plot.appendChild(sv("line", { class: "grid", x1: x, x2: x, y1: HR.mt, y2: HR.H - HR.mb, stroke: "#e3e7ec" }));
      svg.appendChild(sv("text", { x: x, y: HR.H - HR.mb + 16, "text-anchor": "middle", "font-size": 12, fill: "#222" }, T.toLocaleString("en-US")));
    });
    for (var e = -4; e <= 7; e++) {
      var y = hy(Math.pow(10, e));
      plot.appendChild(sv("line", { class: "grid", x1: HR.ml, x2: HR.W - HR.mr, y1: y, y2: y, stroke: "#e3e7ec" }));
      if (e % 2 === 0) svg.appendChild(sv("text", { x: HR.ml - 6, y: y + 4, "text-anchor": "end", "font-size": 12, fill: "#222" },
        e < 0 ? String(Math.pow(10, e).toFixed(-e)) : Math.pow(10, e).toLocaleString("en-US")));
    }
    // zones
    ZONES.forEach(function (z) {
      plot.appendChild(sv("polygon", { class: "zone", points: polyPts(z.poly), fill: "#dfe8f4", "fill-opacity": 0.75, stroke: "#9fb3cc", "stroke-width": 1 }));
    });
    ZONES.forEach(function (z) {
      var x = hx(z.lab[0]), y = hy(z.lab[1]);
      var t = sv("text", { class: "zonelabel", x: x, y: y, "text-anchor": "middle", "font-size": 13, "font-weight": 700, fill: "#2c4a72" }, z.name);
      if (z.rot) t.setAttribute("transform", "rotate(29 " + x + " " + y + ")");
      plot.appendChild(t);
    });
    // tracks
    (opts.tracks || []).forEach(function (tr) {
      var d = tr.star.points.map(function (p) { return hx(p[2]).toFixed(1) + "," + hy(p[1]).toFixed(1); }).join(" ");
      plot.appendChild(sv("polyline", { class: "track", points: d, fill: "none", stroke: tr.color || "#c0392b",
        "stroke-width": 2, "stroke-dasharray": tr.dash || "none", "stroke-linejoin": "round" }));
    });
    // points
    if (opts.model) plot.appendChild(sv("circle", { class: "pt-model", cx: hx(opts.model.T), cy: hy(opts.model.L), r: 5.5, fill: "#1f4e8c" }));
    if (opts.you && opts.you.T > 0 && opts.you.L > 0)
      plot.appendChild(sv("circle", { class: "pt-you", cx: hx(opts.you.T), cy: hy(opts.you.L), r: 6.5, fill: "none", stroke: "#e67e22", "stroke-width": 2.5 }));
    svg.appendChild(plot);
    // axis titles
    svg.appendChild(sv("text", { x: (HR.ml + HR.W - HR.mr) / 2, y: HR.H - 14, "text-anchor": "middle", "font-size": 13, "font-weight": 600 }, "Surface temperature (K)"));
    svg.appendChild(sv("text", { x: HR.ml, y: HR.H - 14, "font-size": 12, fill: "#444" }, "← hotter"));
    svg.appendChild(sv("text", { x: HR.W - HR.mr, y: HR.H - 14, "text-anchor": "end", "font-size": 12, fill: "#444" }, "cooler →"));
    var yt = sv("text", { x: 16, y: (HR.mt + HR.H - HR.mb) / 2, "text-anchor": "middle", "font-size": 13, "font-weight": 600,
      transform: "rotate(-90 16 " + (HR.mt + HR.H - HR.mb) / 2 + ")" }, "Luminosity (L☉)");
    svg.appendChild(yt);
    container.appendChild(svg);
    // legend (HTML, below)
    var items = [];
    if (opts.you) items.push("◯ your main-sequence values");
    if (opts.model) items.push("● model main-sequence values");
    (opts.tracks || []).forEach(function (tr) { if (tr.legend) items.push(tr.legend); });
    if (items.length) container.appendChild(el("p", { class: "legend", text: items.join("     ") }));
  }

  // ---- Stage table ----
  function stageTable(s) {
    AGE_SIG = agePrecision(s);
    var wrap = el("div", { class: "stagewrap" });
    var t = el("table", { class: "stages" });
    t.appendChild(el("thead", null, [el("tr", null, [
      el("th", { text: "Stage" }), el("th", { text: "What the model is doing" }),
      el("th", { text: "Age at start (years)" }), el("th", { text: "Age at end (years)" }),
      el("th", { text: "Luminosity at start" }), el("th", { text: "Surface temperature at start" }),
      el("th", { text: "Luminosity at end" }), el("th", { text: "Surface temperature at end" })])]));
    var tb = el("tbody");
    s.stages.forEach(function (g) {
      var tag = "stage " + g.letter + " (" + g.name.toLowerCase() + ")";
      function cell(text, cite) { return el("td", { class: "v" }, [text, el("br"), copyBtn(citeLine(s, tag + ", " + cite))]); }
      var endAge = fmtAge(g.end.age);
      tb.appendChild(el("tr", null, [
        el("td", { text: g.letter }), el("td", { text: g.name }),
        cell(fmtAge(g.start.age), "age at start " + fmtAge(g.start.age)),
        g.endOfModel
          ? el("td", { class: "v" }, ["End of model: " + endAge, el("br"), copyBtn(citeLine(s, tag + ", age at end of model " + endAge))])
          : cell(endAge, "age at end " + endAge),
        cell(fmtL(g.start.L), "luminosity at start " + fmtL(g.start.L)),
        cell(fmtT(g.start.T), "surface temperature at start " + fmtT(g.start.T)),
        cell(fmtL(g.end.L), "luminosity at end " + fmtL(g.end.L)),
        cell(fmtT(g.end.T), "surface temperature at end " + fmtT(g.end.T)),
      ]));
    });
    t.appendChild(tb); wrap.appendChild(t);
    AGE_SIG = 3;
    wrap.appendChild(el("p", { class: "cite", text: "Source " + SOURCE_LETTER + ": " + FULL_REF }));
    return wrap;
  }

  // ---- Render ----
  function current() { return byMass[store.mass]; }

  function render() {
    var s = current();
    $("after-choose").hidden = !s;
    if (!s) return;
    var x = st();
    $("printmass").textContent = "Starting mass: " + massText(s);
    // inputs
    [["L", "in-L"], ["T", "in-T"], ["life", "in-life"]].forEach(function (p) {
      var inp = $(p[1]); if (inp.value !== x[p[0]]) inp.value = x[p[0]];
      inp.readOnly = x.revealed;
    });
    var filled = [x.L, x.T, x.life].every(function (v) { return parseNum(v) > 0; });
    $("reveal").disabled = !filled || x.revealed;
    $("reveal").textContent = x.revealed ? "Model values revealed" : "Reveal model values";
    // interpolation note
    var msgs = $("ms-msgs"); msgs.innerHTML = "";
    if (s.interpolated) msgs.appendChild(el("p", { class: "note small",
      text: "This mass is between two masses in the MIST grid (" + s.interpolated.between.join(" and ") +
        " M☉). Its track was interpolated from those two tracks." }));
    // model values
    var rows = [
      ["L", "m-L", s.ms.L, fmtL(s.ms.L), "main-sequence luminosity"],
      ["T", "m-T", s.ms.T, fmtT(s.ms.T), "main-sequence surface temperature"],
      ["life", "m-life", s.ms.lifetime, fmtAge(s.ms.lifetime, agePrecision(s)), "main-sequence lifetime"],
    ];
    rows.forEach(function (r) {
      var td = $(r[1]); td.innerHTML = "";
      if (!x.revealed) { td.textContent = "—"; return; }
      var label = r[4].replace("main-sequence ", "Main-sequence ");
      td.appendChild(document.createTextNode(label.charAt(0).toUpperCase() + label.slice(1) + " " + r[3]));
      td.appendChild(copyBtn(citeLine(s, r[4] + " " + r[3])));
      if (differ(parseNum(x[r[0]]), r[2])) td.appendChild(el("div", { class: "msg", text: DIFFER_MSG }));
      if (r[0] === "life" && s.mass === UNIVERSE_NOTE_MASS) td.appendChild(el("div", { class: "note", text: UNIVERSE_NOTE }));
    });
    if (x.revealed) msgs.appendChild(el("p", { class: "cite", text: "Source " + SOURCE_LETTER + ": " + FULL_REF }));
    // H-R
    $("showtrack").disabled = !x.revealed;
    $("showtrack").checked = x.revealed && x.track;
    $("trackhint").hidden = x.revealed;
    drawHR($("hr1"), {
      model: x.revealed ? { L: s.ms.L, T: s.ms.T } : null,
      you: x.revealed ? { L: parseNum(x.L), T: parseNum(x.T) } : null,
      tracks: x.revealed && x.track ? [{ star: s, legend: "— model track, " + massText(s) }] : [],
    });
    // stages
    $("zoneguess").disabled = !x.revealed || x.stages;
    if ($("zoneguess").value !== x.zone) $("zoneguess").value = x.zone;
    $("showstages").disabled = !x.revealed || x.stages || !x.zone.trim();
    $("zonehint").hidden = x.revealed;
    $("zone-step").hidden = x.stages;
    $("yourzone").hidden = !x.stages;
    $("yourzone").textContent = "Your prediction for the zone after the main sequence: " + x.zone;
    $("stagetable").innerHTML = "";
    if (x.stages) $("stagetable").appendChild(stageTable(s));
    // compare
    $("s-compare").hidden = !x.stages;
    renderCompare();
  }

  function renderCompare() {
    var a = current(), b = byMass[store.mass2];
    var show = !!(a && b && st().stages);
    $("compare-body").hidden = !show;
    if ($("mass2").value !== store.mass2) $("mass2").value = store.mass2;
    if (!show) return;
    drawHR($("hr2"), { tracks: [
      { star: a, color: "#c0392b", legend: "—— " + a.mass + " M☉" },
      { star: b, color: "#1f4e8c", dash: "7 5", legend: "- - - " + b.mass + " M☉" },
    ] });
    var box = $("compare-tables"); box.innerHTML = "";
    [a, b].forEach(function (s) {
      box.appendChild(el("div", null, [el("h3", { text: massText(s) }), stageTable(s)]));
    });
  }

  // ---- Wire up ----
  [$("mass"), $("mass2")].forEach(function (sel) {
    DATA.stars.forEach(function (s) { sel.appendChild(el("option", { value: String(s.mass), text: s.label })); });
  });
  if (!byMass[store.mass]) store.mass = "";
  if (!byMass[store.mass2]) store.mass2 = "";
  $("mass").value = store.mass;
  $("mass").addEventListener("change", function () { store.mass = this.value; save(); render(); });
  $("mass2").addEventListener("change", function () { store.mass2 = this.value; save(); renderCompare(); });
  [["L", "in-L"], ["T", "in-T"], ["life", "in-life"]].forEach(function (p) {
    $(p[1]).addEventListener("input", function () {
      var x = st(); if (x.revealed) return; x[p[0]] = this.value; save();
      $("reveal").disabled = ![x.L, x.T, x.life].every(function (v) { return parseNum(v) > 0; });
    });
  });
  $("reveal").addEventListener("click", function () {
    var x = st(); if (![x.L, x.T, x.life].every(function (v) { return parseNum(v) > 0; })) return;
    x.revealed = true; save(); render();
  });
  $("showtrack").addEventListener("change", function () { st().track = this.checked; save(); render(); });
  $("zoneguess").addEventListener("input", function () {
    var x = st(); x.zone = this.value; save(); $("showstages").disabled = !x.zone.trim();
  });
  $("showstages").addEventListener("click", function () { var x = st(); if (!x.zone.trim()) return; x.stages = true; save(); render(); });
  $("printbtn").addEventListener("click", function () { window.print(); });
  $("fullref").textContent = "Source " + SOURCE_LETTER + ": " + FULL_REF;
  document.querySelector(".srcname").textContent = "Source " + SOURCE_LETTER + " in your source packet.";
  render();

  // exposed for the test scripts only
  window.MYSTAR_TEST = { fmtAge: fmtAge, fmtL: fmtL, fmtT: fmtT, parseNum: parseNum, differ: differ };
})();
