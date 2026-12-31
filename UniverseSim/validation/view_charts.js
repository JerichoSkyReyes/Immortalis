const NS = "http://www.w3.org/2000/svg";
const MINUS = "\u2212", SUP = { "-": "⁻", 0: "⁰", 1: "¹", 2: "²", 3: "³", 4: "⁴", 5: "⁵", 6: "⁶", 7: "⁷", 8: "⁸", 9: "⁹" };

// ---- numbers ----
const sup = n => String(n).replace(/./g, c => SUP[c]);
const group = (v, d = 0) => v.toLocaleString("en-US", { minimumFractionDigits: d, maximumFractionDigits: d }).replace("-", MINUS);
const sig = (v, n = 3) => {
  if (v === 0) return "0";
  const e = Math.floor(Math.log10(Math.abs(v)) + 1e-12);
  if (e < -3 || e > 6) {
    const m = v / 10 ** e;
    return `${m.toFixed(n - 1).replace("-", MINUS)} × 10${sup(e)}`;
  }
  return group(Number(v.toPrecision(n)), Math.max(0, n - 1 - e));
};
const power = e => e === 0 ? "1" : `10${sup(e)}`;
const kelvin = v => `${v >= 1e6 ? sig(v) : group(Number(v.toPrecision(3)), v < 10 ? 2 : v < 100 ? 1 : 0)} K`;
const percent = v => `${group(100 * v, v < .1 && v > 0 ? 1 : 0)}%`;
const span = s => {
  const y = s / 31557600;
  return s < 120 ? `${sig(s, 2)} seconds` : s < 7200 ? `${sig(s / 60, 2)} minutes` : s < 172800 ? `${sig(s / 3600, 2)} hours`
    : y < 2 ? `${sig(s / 86400, 3)} days` : y < 1e6 ? `${group(Number(y.toPrecision(3)))} years`
    : y < 1e9 ? `${sig(y / 1e6, 3)} million years` : `${sig(y / 1e9, 3)} billion years`;
};

// ---- drawing helpers ----
const make = (tag, attrs = {}, parent, text) => {
  const el = document.createElementNS(NS, tag);
  for (const k in attrs) if (attrs[k] != null) el.setAttribute(k, attrs[k]);
  if (text != null) el.textContent = text;
  if (parent) parent.append(el);
  return el;
};
const html = (tag, cls, parent, text) => {
  const el = document.createElement(tag);
  if (cls) el.className = cls;
  if (text != null) el.textContent = text;
  if (parent) parent.append(el);
  return el;
};
const C = name => `var(--${name})`;
const SHAPES = {
  circle: r => `M${-r} 0a${r} ${r} 0 1 0 ${2 * r} 0a${r} ${r} 0 1 0 ${-2 * r} 0z`,
  square: r => `M${-r * .9} ${-r * .9}h${r * 1.8}v${r * 1.8}h${-r * 1.8}z`,
  triangle: r => `M0 ${-r * 1.15}L${r * 1.1} ${r * .85}H${-r * 1.1}z`,
  diamond: r => `M0 ${-r * 1.25}L${r * 1.25} 0L0 ${r * 1.25}L${-r * 1.25} 0z`,
  flip: r => `M0 ${r * 1.15}L${r * 1.1} ${-r * .85}H${-r * 1.1}z`
};
const marker = (parent, x, y, shape, open, r = 4.5) => {
  const g = make("g", { transform: `translate(${x} ${y})` }, parent);
  make("path", { d: SHAPES[shape](r), fill: C("surface"), stroke: C("surface"), "stroke-width": open ? 6 : 4 }, g);
  make("path", { d: SHAPES[shape](open ? r - .4 : r), fill: open ? C("surface") : C("ink"), stroke: C("ink"), "stroke-width": open ? 1.7 : 0 }, g);
  return g;
};
const scale = (domain, range, log) => {
  const f = log ? Math.log10 : v => v, a = f(domain[0]), b = f(domain[1]);
  const s = v => range[0] + (f(v) - a) / (b - a) * (range[1] - range[0]);
  s.invert = p => { const v = a + (p - range[0]) / (range[1] - range[0]) * (b - a); return log ? 10 ** v : v; };
  return s;
};
const at = (xs, ys, x, log, logX) => {
  // xs is monotonic, in either direction
  const up = xs[xs.length - 1] > xs[0];
  if (up ? x < xs[0] || x > xs[xs.length - 1] : x > xs[0] || x < xs[xs.length - 1]) return null;
  let lo = 0, hi = xs.length - 1;
  while (hi - lo > 1) { const m = (lo + hi) >> 1; (up ? xs[m] <= x : xs[m] >= x) ? lo = m : hi = m; }
  const a = ys[lo], b = ys[hi];
  if (a == null || b == null) return null;
  const f = logX ? Math.log : v => v, w = xs[hi] === xs[lo] ? 0 : (f(x) - f(xs[lo])) / (f(xs[hi]) - f(xs[lo]));
  return log && a > 0 && b > 0 ? a * (b / a) ** w : a + w * (b - a);
};
const key = (o) => {
  const s = make("svg", { width: o.band ? 22 : 18, height: 14, viewBox: `0 0 ${o.band ? 22 : 18} 14`, "aria-hidden": "true" });
  if (o.band) make("rect", { x: 0, y: 1, width: 22, height: 12, fill: C("band") }, s);
  if (o.shape) marker(s, 9, 7, o.shape, o.open, 4.2);
  else make("path", { d: `M0 7H${o.band ? 22 : 18}`, stroke: o.color, "stroke-width": 2.4, "stroke-dasharray": o.dash }, s);
  return s;
};

// ---- line chart with measured points ----
function chart(id, o) {
  const fig = document.getElementById(id), title = fig.querySelector("h3").textContent;
  const items = [...(o.lines || []), ...(o.points || [])].filter(s => s.legend !== false);
  if (items.length > 1) {
    const ul = html("ul", "legend", fig);
    for (const s of items) { const li = html("li", "", ul); li.append(key(s)); li.append(s.label); }
  }
  const box = html("div", "plot", fig), svg = make("svg", { tabindex: 0, role: "img" }, box), tip = html("div", "tip", box);
  svg.setAttribute("aria-label", `${title}. Use the left and right arrow keys to read values, or open the table below.`);
  const live = html("div", "sr", box);
  live.setAttribute("role", "status");
  tip.hidden = true;
  const value = (s, x) => at(s.x, s.y, x, o.y.log, o.x.log);
  let X, Y, W, H, M, hair, dots = [], probe = null;

  const clip = (lines) => lines.map(s => s.x.map((x, i) => [x, s.y[i]]).filter(p => p[1] != null));
  function draw() {
    W = Math.round(box.clientWidth);
    if (!W) return;
    const narrow = W < 520;
    H = o.height ? (narrow ? Math.min(o.height, 300) : o.height) : narrow ? 290 : 360;
    M = { l: o.left || 46, r: o.ends ? (narrow ? 70 : 92) : 12, t: o.marks ? 34 : o.y.title ? 22 : 10, b: o.x.sub ? 48 : 34 };
    svg.replaceChildren();
    svg.setAttribute("viewBox", `0 0 ${W} ${H}`);
    svg.style.height = H + "px";
    X = scale(o.x.domain, [M.l, W - M.r], o.x.log);
    Y = scale(o.y.domain, [H - M.b, M.t], o.y.log);
    const cp = `${id}-clip`;
    make("rect", { x: M.l, y: M.t, width: W - M.l - M.r, height: H - M.t - M.b }, make("clipPath", { id: cp }, svg));
    for (const [v, label] of o.y.ticks) {
      const y = Y(v);
      make("path", { d: `M${M.l} ${y}H${W - M.r}`, stroke: C("grid") }, svg);
      if (label) make("text", { x: M.l - 8, y: y + 4, "text-anchor": "end" }, svg, label);
    }
    make("path", { d: `M${M.l} ${H - M.b}H${W - M.r}`, stroke: C("axis") }, svg);
    make("text", { x: o.marks ? M.l : 0, y: o.marks ? H - M.b - 8 : 11, ...(o.marks ? { dx: 6 } : {}) }, svg, o.y.title);
    const ticks = narrow && o.x.narrow ? o.x.ticks.filter(t => o.x.narrow.includes(t[0])) : o.x.ticks;
    let used = -Infinity;
    for (const [v, label, sub] of ticks) {
      const x = X(v), texts = [make("text", { x, y: H - M.b + 19, "text-anchor": "middle" }, svg, label)];
      if (sub) texts.push(make("text", { x, y: H - M.b + 34, "text-anchor": "middle", opacity: .8 }, svg, sub));
      const half = Math.max(...texts.map(t => t.getComputedTextLength())) / 2;
      make("path", { d: `M${x} ${H - M.b}v5`, stroke: C("axis") }, svg);
      // leave out a label that would touch the one before it
      if (x - half < used + 7) texts.forEach(t => t.remove());
      else used = x + half;
    }
    const pins = (o.marks || []).map(([v, label]) => ({ x: X(v), pin: X(v), label }));
    for (let i = 1; i < pins.length; i++) {
      // keep neighbouring numbers apart on narrow screens
      const push = Math.max(0, 23 - (pins[i].pin - pins[i - 1].pin)) / 2;
      pins[i - 1].pin -= push;
      pins[i].pin += push;
    }
    for (const p of pins) {
      make("path", { d: `M${p.pin} ${M.t - 8}L${p.x} ${M.t}V${H - M.b}`, stroke: C("axis"), fill: "none", "stroke-dasharray": "2 3" }, svg);
      make("circle", { cx: p.pin, cy: M.t - 18, r: 10, fill: C("surface"), stroke: C("axis") }, svg);
      make("text", { x: p.pin, y: M.t - 14, "text-anchor": "middle", class: "name" }, svg, p.label);
    }
    const g = make("g", { "clip-path": `url(#${cp})` }, svg);
    for (const b of o.bands || []) {
      const top = b.x.map((x, i) => `${X(x)} ${Y(b.hi[i])}`), low = b.x.map((x, i) => `${X(x)} ${Y(b.lo[i])}`).reverse();
      make("path", { d: `M${top.join("L")}L${low.join("L")}z`, fill: C("band") }, g);
    }
    for (const h of o.refs || []) {
      make("path", { d: `M${M.l} ${Y(h.y)}H${W - M.r}`, stroke: C("sub"), "stroke-width": 1.5, "stroke-dasharray": "6 4" }, g);
    }
    for (const [i, pts] of clip(o.lines || []).entries()) {
      const s = o.lines[i], floor = o.y.log ? o.y.domain[0] * 1e-3 : -Infinity;
      make("path", {
        d: "M" + pts.map(p => `${X(p[0]).toFixed(1)} ${Y(Math.max(p[1], floor)).toFixed(1)}`).join("L"), fill: "none",
        stroke: s.color, "stroke-width": 2, "stroke-linejoin": "round", "stroke-linecap": "round", "stroke-dasharray": s.dash
      }, g);
    }
    dots = [];
    for (const s of o.points || []) for (const p of s.rows) {
      if (p.x < Math.min(...o.x.domain) || p.x > Math.max(...o.x.domain)) continue;
      const x = X(p.x) + (p.shift || 0) * (narrow ? .5 : 1), y = Y(p.y), e = make("g", { opacity: .8, "clip-path": `url(#${cp})` }, svg);
      const ink = { stroke: C("ink"), "stroke-width": 1.3, fill: "none" };
      if (p.limit) make("path", { d: `M${x - 5} ${Y(p.y + p.up)}h10M${x} ${Y(p.y + p.up)}V${y + 2}`, ...ink }, e);
      else if (p.least) make("path", { d: `M${x - 5} ${Y(p.y - p.down)}h10M${x} ${Y(p.y - p.down)}V${y - 2}`, ...ink }, e);
      else make("path", { d: `M${x} ${Y(Math.max(p.y - p.down, o.y.log ? o.y.domain[0] * .5 : -1e9))}V${Y(p.y + p.up)}`, ...ink }, e);
      dots.push({ x, y, s, p, el: marker(svg, x, y, p.limit ? "flip" : p.least ? "triangle" : s.shape, s.open, s.r) });
    }
    if (o.ends) {
      const ends = o.lines.map(s => {
        const pts = s.x.map((x, i) => [x, s.y[i]]).filter(p => p[1] != null && X(p[0]) <= W - M.r + 1);
        const last = pts[pts.length - 1];
        return { s, y0: Y(last[1]), y: Y(last[1]) };
      }).filter(e => e.y0 < H - M.b + 4).sort((a, b) => a.y - b.y);
      for (let i = 1; i < ends.length; i++) ends[i].y = Math.max(ends[i].y, ends[i - 1].y + 15);
      for (const e of ends) {
        const x = W - M.r;
        make("path", { d: `M${x + 1} ${e.y0}L${x + 10} ${e.y}`, stroke: e.s.color, fill: "none", "stroke-width": 1.5 }, svg);
        make("text", { x: x + 14, y: e.y + 4, class: "name" }, svg, narrow ? e.s.short || e.s.label : e.s.label);
      }
    }
    hair = make("g", { visibility: "hidden" }, svg);
    if (probe != null) show(probe);
  }

  const read = (s, x, v) => {
    const u = o.y.format, edge = k => u(at(s.x, s.range[k], x));
    return s.range ? `${u(v)} (${edge(0)} to ${edge(1)})` : u(v);
  };
  function rows(x) {
    return o.lines.map(s => ({ s, v: value(s, x) })).filter(r => r.v != null && (!o.y.log || r.v > 0));
  }
  function show(x, px, py) {
    probe = x;
    const cx = X(x), near = px == null ? [] : dots.filter(d => Math.hypot(d.x - px, d.y - py) < 24)
      .sort((a, b) => Math.hypot(a.x - px, a.y - py) - Math.hypot(b.x - px, b.y - py)).slice(0, 2);
    hair.replaceChildren();
    hair.setAttribute("visibility", "visible");
    make("path", { d: `M${cx} ${M.t}V${H - M.b}`, stroke: C("sub"), "stroke-width": 1 }, hair);
    tip.replaceChildren();
    html("div", "at", tip, o.heading(x));
    for (const r of rows(x)) {
      const y = Y(r.v);
      if (y >= M.t - 1 && y <= H - M.b + 1) make("circle", { cx, cy: y, r: 4, fill: r.s.color, stroke: C("surface"), "stroke-width": 2 }, hair);
      const div = html("div", "row", tip);
      div.append(key(r.s));
      const t = html("span", "", div);
      html("b", "", t, read(r.s, x, r.v));
      html("i", "", t, "  " + (r.s.name || r.s.label));
    }
    for (const d of near) {
      make("circle", { cx: d.x, cy: d.y, r: 10, fill: "none", stroke: C("ink"), "stroke-width": 1.2 }, hair);
      const div = html("div", "row", tip);
      div.style.marginTop = "4px";
      div.append(key(d.s));
      const t = html("span", "", div), u = o.y.format;
      html("b", "", t, d.p.limit || d.p.least ? `${d.p.limit ? "≤" : "≥"} ${u(d.p.y)}${d.p.up || d.p.down ? `, error ${u(d.p.up || d.p.down)}` : ""}` : `${u(d.p.y)} (+${u(d.p.up)}, ${MINUS}${u(d.p.down)})`);
      html("i", "", t, `  ${d.p.name || d.s.label}, ${o.x.point ? o.x.point(d.p.x) : `z = ${d.p.x}`}`);
    }
    tip.hidden = false;
    if (px == null) live.textContent = [...tip.children].map(e => e.textContent.trim().replace(/\s+/g, " ")).join("; ");
    const w = tip.offsetWidth, h = tip.offsetHeight, left = cx + 14 + w <= W ? cx + 14 : Math.max(0, cx - 14 - w);
    const top = py == null ? M.t : Math.min(Math.max(0, py - h / 2), Math.max(0, H - h));
    tip.style.transform = `translate(${Math.round(Math.min(left, Math.max(0, W - w)))}px,${Math.round(top)}px)`;
  }
  const hide = () => { probe = null; tip.hidden = true; if (hair) hair.setAttribute("visibility", "hidden"); };
  svg.addEventListener("pointermove", e => {
    const r = svg.getBoundingClientRect(), px = e.clientX - r.left, py = e.clientY - r.top;
    if (px < M.l - 4 || px > W - M.r + 4) return hide();
    show(X.invert(Math.min(Math.max(px, M.l), W - M.r)), px, py);
  });
  svg.addEventListener("pointerdown", e => svg.dispatchEvent(new PointerEvent("pointermove", e)));
  // after a tap the values stay until the next tap elsewhere
  svg.addEventListener("pointerleave", e => { if (e.pointerType !== "touch") hide(); });
  document.addEventListener("pointerdown", e => { if (!box.contains(e.target)) hide(); });
  svg.addEventListener("blur", hide);
  svg.addEventListener("keydown", e => {
    const move = { ArrowLeft: -1, ArrowRight: 1 }[e.key];
    if (e.key === "Escape") hide();
    if (!move) return;
    e.preventDefault();
    const px = probe == null ? (M.l + W - M.r) / 2 : X(probe) + move * (W - M.l - M.r) / 50;
    show(X.invert(Math.min(Math.max(px, M.l), W - M.r)));
  });
  details(fig, o, value, read);
  new ResizeObserver(draw).observe(box);
  draw();
}

// ---- table twin of each chart ----
function details(fig, o, value, read) {
  const d = html("details", "", fig);
  html("summary", "", d, "Show as a table");
  d.addEventListener("toggle", () => {
    if (!d.open || d.childElementCount > 1) return;
    const wrap = html("div", "scroll", d), t = html("table", "", wrap);
    if (o.lines && o.lines.length) {
      const head = html("tr", "", html("thead", "", t));
      html("th", "", head, o.x.name);
      for (const s of o.lines) html("th", "", head, s.name || s.label);
      const body = html("tbody", "", t);
      for (const x of o.x.rows) {
        const tr = html("tr", "", body);
        html("td", "", tr, o.heading(x));
        for (const s of o.lines) { const v = value(s, x); html("td", "", tr, v == null ? "" : read(s, x, v)); }
      }
    }
    if (o.points) {
      const t2 = html("table", "", html("div", "scroll", d)), head = html("tr", "", html("thead", "", t2));
      for (const h of ["Measurement", o.x.point ? o.x.name : "z", "Value", "One sigma"]) html("th", "", head, h);
      const body = html("tbody", "", t2);
      for (const s of o.points) for (const p of s.rows) {
        const tr = html("tr", "", body), u = o.y.format;
        for (const v of [p.name || s.label, o.x.point ? o.x.point(p.x) : p.x, (p.limit ? "≤ " : p.least ? "≥ " : "") + u(p.y), p.limit ? (p.up ? `+${u(p.up)}` : "") : p.least ? (p.down ? `${MINUS}${u(p.down)}` : "") : `+${u(p.up)}, ${MINUS}${u(p.down)}`]) html("td", "", tr, v);
      }
    }
  });
}

// ---- one row per item, with an error bar ----
function rowsChart(id, o) {
  const fig = document.getElementById(id), box = html("div", "plot", fig), svg = make("svg", { role: "img" }, box);
  svg.setAttribute("aria-label", fig.querySelector("h3").textContent + ": " + o.rows.map(r => `${r.label} ${r.text}`).join("; "));
  const draw = () => {
    const W = Math.round(box.clientWidth);
    if (!W) return;
    const narrow = W < 560, step = narrow ? 48 : 36, left = narrow ? 8 : 280, right = 8, top = 10, H = top + step * o.rows.length + 32;
    svg.replaceChildren();
    svg.setAttribute("viewBox", `0 0 ${W} ${H}`);
    svg.style.height = H + "px";
    const X = scale(o.domain, [left, W - right], o.log), base = H - 30;
    if (o.band) make("rect", { x: X(o.band[0]), y: top - 4, width: X(o.band[1]) - X(o.band[0]), height: base - top + 4, fill: C("band") }, svg);
    for (const [v, label] of o.ticks) {
      make("path", { d: `M${X(v)} ${top - 4}V${base}`, stroke: C("grid") }, svg);
      make("text", { x: X(v), y: base + 18, "text-anchor": "middle" }, svg, label);
    }
    make("path", { d: `M${X(o.ref)} ${top - 4}V${base}`, stroke: C("sub"), "stroke-width": 1.5, "stroke-dasharray": "6 4" }, svg);
    o.rows.forEach((r, i) => {
      const y = top + step * i + (narrow ? 32 : 18);
      const t = make("text", { x: 0, y: narrow ? y - 15 : y + 4, class: "name halo" }, svg, r.label);
      make("tspan", { fill: C("sub"), dx: 8 }, t, r.text);
      const color = r.color || C("ink");
      if (r.lo != null) make("path", { d: `M${X(Math.max(r.lo, o.domain[0]))} ${y}H${X(Math.min(r.hi, o.domain[1]))}`, stroke: color, "stroke-width": 2, "stroke-linecap": "round" }, svg);
      make("circle", { cx: X(r.v), cy: y, r: 4.5, fill: color }, svg);
      if (r.arrow) make("path", { d: `M${X(r.v) + 9} ${y}h16m-5 -4l5 4l-5 4`, stroke: color, fill: "none", "stroke-width": 1.5 }, svg);
    });
  };
  new ResizeObserver(draw).observe(box);
  draw();
}

