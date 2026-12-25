// FLAre's trace viewer: one sample at a time, all of it or one marker.
//
// Python sends what to draw (payload.py). Zoom, peak height, dyes and chosen peaks
// stay in the browser, so they are instant. Anything that changes the project is
// sent back with `send`, as one of the actions in actions.py.

const PREFS_KEY = "flare.viewer";
// Matches the padding that streamlit_app.py leaves under the last element.
const FILL_GAP = 12;
const MIN_HEIGHT = 560;
const AXIS = 26; // px under the trace
const HEADROOM = 40; // px above the tallest peak, for its label
const LANE = 18; // px per row of marker bars
const PRIMER_END = 50; // bp; leftover primers below this don't set the scale
const MIN_SPAN = 4; // bp
const DRAG_PX = 4;
const STANDARD_VIEW = " standard"; // no marker name starts with a space

const prefs = {
  off: ["LIZ"],
  otherDyes: false,
  open: true,
  bottom: null,
  auto: true,
};
try {
  Object.assign(
    prefs,
    JSON.parse(window.localStorage.getItem(PREFS_KEY)) || {},
  );
} catch {
  // Private windows may refuse storage: the defaults are fine.
}
function savePrefs() {
  try {
    window.localStorage.setItem(PREFS_KEY, JSON.stringify(prefs));
  } catch {
    // As above.
  }
}

// Kept outside the viewer, so that visiting another page doesn't lose the place.
const memory = { view: null, scope: null, tab: {} };

const KEYS = [
  ["← →", "Previous or next sample, at the same marker"],
  ["F", "Next call to check"],
  ["A", "Accept or save the chosen alleles"],
  ["N", "Save as no call"],
  ["U", "Undo the last decision"],
  ["Drag", "Select a range (whole trace) or move along (one marker)"],
  ["Z", "Zoom to the selected range"],
  ["Scroll", "Move along the trace. With Ctrl or Alt, zoom"],
  ["Ctrl + C", "Copy the peaks in the selected range"],
  ["Esc", "Clear the selection, or go back to the whole trace"],
];

const TEMPLATE = `
  <div class="fl-toolbar">
    <div class="fl-who">
      <div class="fl-sample">
        <input type="text" role="combobox" aria-label="Sample" aria-expanded="false" aria-controls="fl-samples" aria-autocomplete="list" autocomplete="off" spellcheck="false" title="Choose a sample, or type to search">
        <div class="fl-options" id="fl-samples" role="listbox" aria-label="Samples" hidden></div>
      </div>
      <button type="button" class="fl-icon" data-do="previous" aria-label="Previous sample" title="Previous sample (←)">‹</button>
      <button type="button" class="fl-icon" data-do="following" aria-label="Next sample" title="Next sample (→)">›</button>
    </div>
    <span class="fl-place fl-muted fl-num"></span>
    <select class="fl-marker" aria-label="Marker"></select>
    <input type="text" inputmode="decimal" class="fl-size" placeholder="Go to size (bp)" aria-label="Go to a size in bp">
    <span class="fl-spacer"></span>
    <span class="fl-dyes" style="display: contents"></span>
    <button type="button" class="fl-btn" data-do="exportFigure" title="Save what the trace shows as a PNG">Export figure</button>
    <button type="button" class="fl-btn" data-do="toggleKeys" aria-expanded="false">Shortcuts</button>
  </div>
  <div class="fl-keys" hidden><dl></dl></div>
  <div class="fl-trace">
    <div class="fl-stage">
      <canvas class="fl-canvas" tabindex="0"></canvas>
      <div class="fl-peaks"></div>
      <div class="fl-tip" hidden></div>
    </div>
    <div class="fl-rail" title="Peak height">
      <button type="button" class="fl-auto" data-do="toggleAuto" title="On: fit the height to the peaks in view. Off: one scale for the whole trace.">Auto</button>
      <input type="range" class="fl-gain" min="-2" max="6" step="0.05" aria-label="Peak height" aria-orientation="vertical">
      <span class="fl-gain-out"></span>
    </div>
  </div>
  <div class="fl-overview-row">
    <div class="fl-overview"><canvas aria-label="Overview of the whole trace. Drag the box to move."></canvas></div>
    <button type="button" class="fl-btn" data-do="zoomOut" aria-label="Zoom out">−</button>
    <button type="button" class="fl-btn" data-do="zoomIn" aria-label="Zoom in">+</button>
    <button type="button" class="fl-btn" data-do="fit"></button>
  </div>
  <div class="fl-status"></div>
  <div class="fl-divider" role="separator" aria-orientation="horizontal" tabindex="0" aria-label="Resize the bottom pane" title="Drag to resize. Double-click to hide or show."><i></i></div>
  <div class="fl-bottom">
    <div class="fl-tabs" role="tablist"></div>
    <div class="fl-panel" role="tabpanel"></div>
  </div>
  <div class="fl-menu" role="menu" hidden></div>
  <form class="fl-form" role="dialog" aria-label="Genotype this range" hidden></form>
`;

// ---- small helpers ------------------------------------------------------------

/** An element with text set as text, never as HTML: names come from file names. */
function make(tag, attributes = {}, ...children) {
  const element = document.createElement(tag);
  for (const [name, value] of Object.entries(attributes)) {
    if (name === "onclick") element.addEventListener("click", value);
    else if (value === true) element.setAttribute(name, "");
    else if (value !== false && value != null)
      element.setAttribute(name, value);
  }
  element.append(...children.filter((child) => child != null));
  return element;
}

const whole = (n) => Math.round(n).toLocaleString("en-US");
const clamp = (n, low, high) => Math.min(high, Math.max(low, n));
const same = (a, b) => a.length === b.length && a.every((x, i) => x === b[i]);

const rgb = (hex) => [1, 3, 5].map((i) => parseInt(hex.slice(i, i + 2), 16));
const lighten = (hex) =>
  `rgb(${rgb(hex)
    .map((n) => Math.round(n + (255 - n) * 0.35))
    .join(" ")})`;

/** Whether a hex color is dark. Other formats count as light. */
const isDark = (color) =>
  /^#[0-9a-f]{6}/i.test(color) && Math.max(...rgb(color)) < 110;

/** Index of the first value that is at least `target` in an ascending list. */
function firstAt(list, target) {
  let low = 0;
  let high = list.length;
  while (low < high) {
    const middle = (low + high) >> 1;
    if (list[middle] < target) low = middle + 1;
    else high = middle;
  }
  return low;
}

/** Round steps for an axis, so that labels are 1, 2 or 5 times a power of ten. */
function niceStep(span, most) {
  const rough = span / most;
  const power = 10 ** Math.floor(Math.log10(rough));
  return power * ([1, 2, 5].find((n) => n * power >= rough) ?? 10);
}

/** The usual gap between neighboring peaks of a sample: stutter is one repeat. */
export function suggestRepeat(pool, dye, low, high) {
  const votes = new Map();
  for (const sample of pool) {
    const sizes = (sample[dye] || []).filter((s) => s >= low && s <= high);
    sizes.sort((a, b) => a - b);
    for (let i = 1; i < sizes.length; i++) {
      const gap = Math.round(sizes[i] - sizes[i - 1]);
      if (gap >= 2 && gap <= 10) votes.set(gap, (votes.get(gap) || 0) + 1);
    }
  }
  // Prefer the smaller of two equally common gaps: larger ones can be multiples.
  const best = [...votes].sort((a, b) => b[1] - a[1] || a[0] - b[0])[0];
  return best ? best[0] : null;
}

// ---- the viewer -----------------------------------------------------------------

class Viewer {
  constructor(parent) {
    this.root = make("div", { class: "fl-tv" });
    this.root.innerHTML = TEMPLATE;
    parent.appendChild(this.root);
    const $ = (selector) => this.root.querySelector(selector);
    this.el = {
      sample: $(".fl-sample input"),
      options: $(".fl-options"),
      place: $(".fl-place"),
      marker: $(".fl-marker"),
      size: $(".fl-size"),
      dyes: $(".fl-dyes"),
      keys: $(".fl-keys"),
      stage: $(".fl-stage"),
      canvas: $(".fl-canvas"),
      peaks: $(".fl-peaks"),
      tip: $(".fl-tip"),
      auto: $(".fl-auto"),
      gain: $(".fl-gain"),
      gainOut: $(".fl-gain-out"),
      overview: $(".fl-overview canvas"),
      fit: $('[data-do="fit"]'),
      status: $(".fl-status"),
      divider: $(".fl-divider"),
      bottom: $(".fl-bottom"),
      tabs: $(".fl-tabs"),
      panel: $(".fl-panel"),
      menu: $(".fl-menu"),
      form: $(".fl-form"),
    };
    this.data = null;
    this.gain = 1;
    this.view = null;
    this.range = null;
    this.drag = null;
    this.picks = [];
    this.pending = false;
    this.frame = 0;
    this.stops = [];
    this.bind();
  }

  // ---- data from Python -----------------------------------------------------

  update(data, trigger) {
    const before = this.data;
    this.data = data;
    this.trigger = trigger;
    this.pending = false;
    const { call, trace, sample } = data;
    this.dark = isDark(this.ink("--st-background-color", "#ffffff"));
    this.calling = Boolean(call && trace);
    this.root.classList.toggle("fl-calling", this.calling);
    const x = trace ? trace.x : [];
    this.full = x.length > 1 ? [x[0], x[x.length - 1]] : [0, 1];

    // Another sample keeps the same place; another marker does not.
    const scope = call
      ? `${call.marker} ${call.from} ${call.to}`
      : data.standard
        ? "standard"
        : "whole";
    if (!data.standard) this.placing = this.askSizes = null;
    if (memory.scope !== scope || !memory.view) {
      memory.scope = scope;
      this.gain = 1;
      memory.view = this.home();
    }
    this.setView(...memory.view);
    if (!before || before.sample.id !== sample.id || this.calling)
      this.clearRange();
    this.picks = call ? [...new Set(call.alleles)] : [];
    this.note = "";

    this.renderToolbar();
    this.renderStatus();
    this.renderBottom();
    this.fitWindow();
    this.draw();
  }

  /** Send an action to Python, once: the next payload allows another. */
  send(type, values = {}) {
    if (this.pending || !this.trigger) return;
    this.pending = true;
    window.clearTimeout(this.release);
    this.release = window.setTimeout(() => (this.pending = false), 4000);
    this.trigger("action", { type, ...values });
  }

  home() {
    const { call } = this.data;
    if (this.data.standard) return this.standardHome();
    return call && this.calling ? [call.from, call.to] : [...this.full];
  }

  dye(name) {
    const found = this.data.dyes.find((d) => d.name === name);
    if (!found || !found.color) return this.ink();
    // The dye colors are chosen for white, so lighten them on a dark background.
    return this.dark ? lighten(found.color) : found.color;
  }

  ink(variable = "--st-text-color", fallback = "#31333f") {
    return (
      getComputedStyle(this.root).getPropertyValue(variable).trim() || fallback
    );
  }

  shownDyes() {
    const all = Object.keys(this.data.trace ? this.data.trace.y : {});
    if (this.data.standard) return all;
    if (!this.calling) return all.filter((dye) => !prefs.off.includes(dye));
    const mine = this.data.call.dye;
    // The marker's own dye is drawn last, on top.
    return [...(prefs.otherDyes ? all.filter((d) => d !== mine) : []), mine];
  }

  // ---- view -----------------------------------------------------------------

  setView(from, to) {
    const [first, last] = this.full;
    const span = clamp(
      to - from,
      Math.min(MIN_SPAN, last - first),
      last - first,
    );
    let start = (from + to) / 2 - span / 2;
    start = clamp(start, first, last - span);
    this.view = [start, start + span];
    memory.view = this.view;
    this.closePopups(false);
    this.draw();
  }

  zoom(factor, center) {
    const [from, to] = this.view;
    const middle =
      center ??
      (this.range ? (this.range[0] + this.range[1]) / 2 : (from + to) / 2);
    this.setView(
      middle - (middle - from) * factor,
      middle + (to - middle) * factor,
    );
  }

  zoomIn() {
    this.zoom(0.6);
  }
  zoomOut() {
    this.zoom(1.7);
  }
  fit() {
    this.setView(...this.home());
  }

  zoomToRange() {
    if (!this.range) return;
    const pad = (this.range[1] - this.range[0]) * 0.1;
    this.setView(this.range[0] - pad, this.range[1] + pad);
  }

  place(size) {
    return ((size - this.view[0]) / (this.view[1] - this.view[0])) * this.width;
  }

  sizeAt(px) {
    return this.view[0] + (px / this.width) * (this.view[1] - this.view[0]);
  }

  /** Markers in view, each in the first row where it overlaps no other. */
  lanes() {
    const ends = [];
    return this.data.markers
      .filter(
        (m) =>
          m.high >= this.view[0] &&
          m.low <= this.view[1] &&
          !prefs.off.includes(m.dye),
      )
      .sort((a, b) => a.low - b.low)
      .map((marker) => {
        let lane = ends.findIndex((end) => end < marker.low);
        if (lane < 0) lane = ends.length;
        ends[lane] = marker.high;
        return { marker, lane };
      });
  }

  /** Signal height at the top of the trace, before the gain. */
  scaleTop() {
    const { trace, call } = this.data;
    if (this.data.standard) return this.standardTop();
    // A spike that calling left out must not squash the real peaks.
    if (this.calling && prefs.auto && !prefs.otherDyes) {
      const real = call.candidates.filter((c) => !c.isSpike);
      if (real.length)
        return Math.max(this.data.minHeight, ...real.map((c) => c.height));
    }
    const dyes = this.calling ? [call.dye] : this.shownDyes();
    let [from, to] = prefs.auto ? this.view : this.full;
    if (to > PRIMER_END * 1.2) from = Math.max(from, PRIMER_END);
    const start = firstAt(trace.x, from);
    const end = firstAt(trace.x, to);
    let top = 100;
    for (const dye of dyes) {
      const y = trace.y[dye] || [];
      for (let i = start; i < end; i++) if (y[i] > top) top = y[i];
    }
    if (this.calling)
      for (const c of call.candidates) top = Math.max(top, c.height);
    return top;
  }

  // ---- drawing --------------------------------------------------------------

  draw() {
    if (this.frame) return;
    this.frame = requestAnimationFrame(() => {
      this.frame = 0;
      if (!this.data || !this.root.isConnected) return;
      this.drawMain();
      this.drawOverview();
      this.drawOthers();
    });
  }

  /** Match a canvas to its size on screen. Returns its context, in CSS pixels. */
  prepare(canvas) {
    const width = canvas.clientWidth;
    const height = canvas.clientHeight;
    const ratio = window.devicePixelRatio || 1;
    canvas.width = Math.round(width * ratio);
    canvas.height = Math.round(height * ratio);
    const ctx = canvas.getContext("2d");
    ctx.scale(ratio, ratio);
    return { ctx, width, height };
  }

  /** One trace. Where scans are closer than pixels, draws each pixel's extremes. */
  drawLine(ctx, x, y, toX, toY, from, to, width) {
    const start = Math.max(0, firstAt(x, from) - 1);
    const end = Math.min(x.length, y.length, firstAt(x, to) + 1);
    ctx.beginPath();
    if (end - start < width * 2) {
      for (let i = start; i < end; i++) ctx.lineTo(toX(x[i]), toY(y[i]));
    } else {
      let column = null;
      let low = 0;
      let high = 0;
      for (let i = start; i < end; i++) {
        const px = Math.round(toX(x[i]));
        if (px !== column) {
          if (column !== null) {
            ctx.lineTo(column, toY(low));
            ctx.lineTo(column, toY(high));
          }
          column = px;
          low = high = y[i];
        } else {
          low = Math.min(low, y[i]);
          high = Math.max(high, y[i]);
        }
      }
      if (column !== null) {
        ctx.lineTo(column, toY(low));
        ctx.lineTo(column, toY(high));
      }
    }
    ctx.stroke();
  }

  drawMain() {
    const { ctx, width, height } = this.prepare(this.el.canvas);
    this.width = width;
    this.height = height;
    this.paint(ctx, width, height);
    if (this.data.standard) this.placeLabels();
    else this.placePeakButtons();
  }

  /** Everything in the trace area, also used for the exported figure. */
  paint(ctx, width, height) {
    const { trace, call, minHeight } = this.data;
    const font = getComputedStyle(this.root).fontFamily;
    const text = this.ink();
    const back = this.ink("--st-background-color", "#ffffff");
    const accent = this.ink("--st-primary-color", "#d63636");
    ctx.fillStyle = back;
    ctx.fillRect(0, 0, width, height);
    ctx.font = `13px ${font}`;
    if (!trace) {
      ctx.fillStyle = text;
      ctx.fillText("This sample has no trace data.", 16, 28);
      return;
    }
    const base = height - AXIS;
    const top = this.scaleTop() / this.gain;
    const toX = (size) => this.place(size);
    const rows =
      this.calling || !trace.sized
        ? []
        : this.lanes().map(({ lane }) => lane + 1);
    this.roof = this.data.standard ? 52 : Math.max(0, ...rows) * LANE;
    const room = Math.max(20, base - HEADROOM - this.roof);
    const toY = (signal) => base - 1 - (signal / top) * room;
    this.toY = toY;
    const [from, to] = this.view;

    ctx.save();
    ctx.beginPath();
    ctx.rect(0, 0, width, base);
    ctx.clip();

    if (this.calling) {
      // Shade what lies outside the marker, and draw its bins.
      ctx.globalAlpha = 0.05;
      ctx.fillStyle = text;
      ctx.fillRect(0, 0, toX(call.low), base);
      ctx.fillRect(toX(call.high), 0, width, base);
      ctx.globalAlpha = 0.14;
      ctx.strokeStyle = text;
      ctx.lineWidth = 1;
      for (const bin of call.bins) {
        ctx.beginPath();
        ctx.moveTo(Math.round(toX(bin.x)) + 0.5, 0);
        ctx.lineTo(Math.round(toX(bin.x)) + 0.5, base);
        ctx.stroke();
      }
    } else if (trace.sized) {
      // A bar for each marker, in lanes, because ranges of different dyes overlap.
      ctx.font = `600 12px ${font}`;
      for (const { marker, lane } of this.lanes()) {
        const left = Math.max(toX(marker.low), 0);
        const wide = Math.min(toX(marker.high), width) - left;
        ctx.fillStyle = this.dye(marker.dye);
        ctx.globalAlpha = 0.14;
        ctx.fillRect(left, lane * LANE + 2, wide, LANE - 3);
        ctx.globalAlpha = 1;
        ctx.fillRect(left, lane * LANE + 2, 2, LANE - 3);
        ctx.save();
        ctx.beginPath();
        ctx.rect(left, 0, wide, base);
        ctx.clip();
        ctx.fillText(marker.name, left + 6, lane * LANE + 14);
        ctx.restore();
      }
    }
    if (this.range) {
      const left = toX(this.range[0]);
      const right = toX(this.range[1]);
      ctx.globalAlpha = 0.1;
      ctx.fillStyle = accent;
      ctx.fillRect(left, 0, right - left, base);
      ctx.globalAlpha = 1;
      ctx.fillRect(left, 0, 1, base);
      ctx.fillRect(right, 0, 1, base);
    }

    if (this.data.standard) this.paintLabelLines(ctx, base);

    // Height lines, and the minimum height.
    ctx.font = `12px ${font}`;
    const step = niceStep(toHeight(0), Math.max(2, Math.floor(base / 90)));
    function toHeight(px) {
      return ((base - 1 - px) / room) * top;
    }
    for (let h = step; toY(h) > this.roof + 18; h += step) {
      ctx.globalAlpha = 0.1;
      ctx.fillStyle = text;
      ctx.fillRect(0, Math.round(toY(h)), width, 1);
      ctx.globalAlpha = 0.7;
      ctx.fillText(whole(h), 8, toY(h) - 4);
    }
    ctx.globalAlpha = 0.6;
    ctx.strokeStyle = text;
    ctx.setLineDash([4, 4]);
    ctx.beginPath();
    ctx.moveTo(0, Math.round(toY(minHeight)) + 0.5);
    ctx.lineTo(width, Math.round(toY(minHeight)) + 0.5);
    ctx.stroke();
    ctx.setLineDash([]);
    ctx.globalAlpha = 1;

    ctx.lineJoin = "round";
    for (const dye of this.shownDyes()) {
      if (!trace.y[dye]) continue;
      const faint = this.calling && dye !== call.dye;
      ctx.globalAlpha = faint ? 0.55 : 1;
      ctx.setLineDash(faint ? [3, 3] : []);
      ctx.lineWidth = faint ? 1 : 1.5;
      ctx.strokeStyle = this.dye(dye);
      this.drawLine(ctx, trace.x, trace.y[dye], toX, toY, from, to, width);
    }
    ctx.setLineDash([]);
    ctx.globalAlpha = 1;
    if (this.calling) this.paintCandidates(ctx, toX, toY, back, font);
    else this.paintLabels(ctx, toX, toY, font);
    ctx.restore();
    this.paintAxis(ctx, width, base, toX, font);
  }

  /** Dots to choose from. Peaks taller than the view stay at its top edge. */
  paintCandidates(ctx, toX, toY, back, font) {
    const { call } = this.data;
    ctx.textAlign = "center";
    for (const candidate of call.candidates) {
      const picked = this.picks.includes(candidate.allele);
      const x = toX(candidate.size);
      const y = Math.max(toY(candidate.height), 26);
      const color = candidate.ignored ? "#858994" : this.dye(call.dye);
      ctx.beginPath();
      ctx.arc(x, y, picked ? 6.5 : 5, 0, Math.PI * 2);
      ctx.fillStyle = picked ? color : back;
      ctx.fill();
      ctx.lineWidth = 2;
      ctx.strokeStyle = color;
      ctx.stroke();
      ctx.font = `${picked ? 700 : 400} 14px ${font}`;
      ctx.fillStyle = this.ink();
      ctx.fillText(candidate.allele, x, y - 11);
    }
    ctx.textAlign = "start";
  }

  /** Sizes above the peaks, tallest first, leaving out those that would overlap. */
  paintLabels(ctx, toX, toY, font) {
    const boxes = [];
    ctx.font = `600 13px ${font}`;
    ctx.textAlign = "center";
    const peaks = this.data.peaks
      .filter(
        (p) =>
          !prefs.off.includes(p.dye) &&
          p.size >= this.view[0] &&
          p.size <= this.view[1],
      )
      .sort((a, b) => b.height - a.height);
    for (const peak of peaks) {
      const label = peak.size.toFixed(1);
      const half = ctx.measureText(label).width / 2 + 3;
      const x = toX(peak.size);
      const y = Math.max(toY(peak.height) - 6, this.roof + 14);
      const free = boxes.every(
        (b) =>
          x + half < b.left ||
          x - half > b.right ||
          y < b.y - 14 ||
          y > b.y + 14,
      );
      if (!free) continue;
      boxes.push({ left: x - half, right: x + half, y });
      ctx.fillStyle = this.dye(peak.dye);
      ctx.fillText(label, x, y);
    }
    ctx.textAlign = "start";
  }

  paintAxis(ctx, width, base, toX, font) {
    const { call, trace } = this.data;
    ctx.fillStyle = this.ink();
    ctx.globalAlpha = 0.05;
    ctx.fillRect(0, base, width, AXIS);
    ctx.globalAlpha = 0.25;
    ctx.fillRect(0, base, width, 1);
    ctx.globalAlpha = 0.8;
    ctx.font = `13px ${font}`;
    ctx.textAlign = "center";
    const marks = [];
    if (this.calling && call.bins.length) {
      for (const bin of call.bins) marks.push([toX(bin.x), String(bin.name)]);
    } else {
      const step = niceStep(this.view[1] - this.view[0], width / 90);
      for (
        let s = Math.ceil(this.view[0] / step) * step;
        s <= this.view[1];
        s += step
      ) {
        marks.push([toX(s), String(Number(s.toFixed(2)))]);
      }
    }
    let free = 0;
    for (const [x, label] of marks) {
      const half = ctx.measureText(label).width / 2;
      if (x - half < free || x + half > width) continue;
      ctx.fillText(label, x, base + 17);
      free = x + half + 14;
    }
    ctx.textAlign = "end";
    if (free < width - 70) {
      ctx.globalAlpha = 0.6;
      const unit = !trace.sized
        ? "scan"
        : this.calling && call.bins.length
          ? "allele"
          : "bp";
      ctx.fillText(unit, width - 8, base + 17);
    }
    ctx.textAlign = "start";
    ctx.globalAlpha = 1;
  }

  placePeakButtons() {
    const { call } = this.data;
    const candidates = this.calling ? call.candidates : [];
    const box = this.el.peaks;
    while (box.children.length > candidates.length) box.lastChild.remove();
    while (box.children.length < candidates.length) {
      const button = make("button", { type: "button", class: "fl-peak" });
      button.addEventListener("click", () =>
        this.togglePick(Number(button.dataset.allele)),
      );
      box.append(button);
    }
    candidates.forEach((candidate, i) => {
      const button = box.children[i];
      const x = this.place(candidate.size);
      button.hidden = x < 0 || x > this.width;
      button.style.left = `${x}px`;
      button.style.top = `${Math.max(this.toY(candidate.height), 26)}px`;
      button.dataset.allele = candidate.allele;
      button.setAttribute(
        "aria-pressed",
        String(this.picks.includes(candidate.allele)),
      );
      const about =
        `${candidate.allele}: measured ${candidate.size.toFixed(2)} bp, height ${whole(candidate.height)}` +
        (candidate.ignored ? `. Not used: ${candidate.ignored}` : "");
      button.setAttribute("aria-label", about);
      button.title = about;
    });
  }

  drawOverview() {
    const { ctx, width, height } = this.prepare(this.el.overview);
    const { trace, call } = this.data;
    if (!trace) return;
    const [first, last] = this.full;
    const toX = (size) => ((size - first) / (last - first)) * width;
    const dyes = this.calling ? [call.dye] : this.shownDyes();
    let top = this.data.standard ? this.standardTop() : 100;
    const start = last > PRIMER_END * 1.2 ? firstAt(trace.x, PRIMER_END) : 0;
    // The leftover primer would hide the peaks of a size standard.
    for (const dye of this.data.standard ? [] : dyes) {
      const y = trace.y[dye] || [];
      for (let i = start; i < y.length; i++) if (y[i] > top) top = y[i];
    }
    ctx.lineWidth = 1;
    for (const dye of dyes) {
      if (!trace.y[dye]) continue;
      ctx.strokeStyle = this.dye(dye);
      const toY = (signal) =>
        height - 2 - (Math.min(signal, top) / top) * (height - 8);
      this.drawLine(ctx, trace.x, trace.y[dye], toX, toY, first, last, width);
    }
    ctx.strokeStyle = this.ink("--st-primary-color", "#d63636");
    ctx.lineWidth = 2;
    const left = toX(this.view[0]);
    const box = Math.max(6, toX(this.view[1]) - left);
    ctx.strokeRect(
      clamp(left, 1, width - 7),
      1,
      Math.min(box, width - 2),
      height - 2,
    );
  }

  drawOthers() {
    this.el.panel.querySelectorAll(".fl-other canvas").forEach((canvas, i) => {
      const other = this.data.others[i];
      const { ctx, width, height } = this.prepare(canvas);
      const toX = (size) =>
        ((size - this.view[0]) / (this.view[1] - this.view[0])) * width;
      ctx.fillStyle = this.ink();
      ctx.globalAlpha = 0.12;
      for (const bin of this.data.call.bins)
        ctx.fillRect(Math.round(toX(bin.x)), 0, 1, height);
      ctx.globalAlpha = 0.9;
      ctx.strokeStyle = this.dye(this.data.call.dye);
      ctx.lineWidth = 1.25;
      const top = Math.max(100, other.top || Math.max(...other.y));
      const toY = (signal) => height - 3 - (signal / top) * (height - 14);
      this.drawLine(ctx, other.x, other.y, toX, toY, ...this.view, width);
    });
  }

  // ---- toolbar and status -----------------------------------------------------

  renderToolbar() {
    const { sample, markers, call, trace } = this.data;
    const { el } = this;
    this.closeSamples();
    el.place.textContent = sample.place;
    el.marker.hidden = !trace;
    el.marker.replaceChildren(
      make("option", { value: "" }, "Whole trace"),
      ...markers.map((m) =>
        make(
          "option",
          { value: m.name, selected: call?.marker === m.name },
          m.name,
        ),
      ),
    );
    el.marker.append(make("option", { value: STANDARD_VIEW }, "Size standard"));
    const { standard } = this.data;
    el.marker.value = call ? call.marker : standard ? STANDARD_VIEW : "";
    el.size.hidden = Boolean(standard);
    el.fit.textContent = call
      ? "Fit marker"
      : standard
        ? "Fit standard"
        : "Fit trace";
    el.canvas.setAttribute(
      "aria-label",
      call
        ? `${sample.name}, ${call.marker}. Peaks can be chosen with the buttons that follow.`
        : `Trace of ${sample.name}. Its peaks are listed in the table below.`,
    );

    const check = (label, on, change, color) => {
      const input = make("input", { type: "checkbox" });
      input.checked = on;
      if (color) input.style.accentColor = color;
      input.addEventListener("change", () => {
        change(input.checked);
        savePrefs();
        this.renderBottom();
        this.draw();
      });
      return make("label", { class: "fl-check" }, input, label);
    };
    if (standard) {
      el.dyes.replaceChildren();
    } else if (this.calling) {
      el.dyes.replaceChildren(
        check("Other dyes", prefs.otherDyes, (on) => (prefs.otherDyes = on)),
      );
    } else {
      const present = this.data.dyes.filter((d) => trace && d.name in trace.y);
      el.dyes.replaceChildren(
        ...present.map((dye) =>
          check(
            dye.name,
            !prefs.off.includes(dye.name),
            (on) => {
              prefs.off = prefs.off.filter((name) => name !== dye.name);
              if (!on) prefs.off.push(dye.name);
            },
            this.dye(dye.name),
          ),
        ),
      );
    }
    this.renderGain();
  }

  renderGain() {
    this.el.auto.setAttribute("aria-pressed", String(prefs.auto));
    this.el.gain.value = Math.log2(this.gain);
    this.el.gainOut.textContent = `${this.gain.toFixed(this.gain < 10 ? 1 : 0)}×`;
  }

  button(label, onclick, extra = {}) {
    return make(
      "button",
      { type: "button", class: "fl-btn", onclick, ...extra },
      label,
    );
  }

  /** How many alleles can be chosen. */
  most() {
    const { call, ploidy } = this.data;
    return call && call.isList ? Infinity : ploidy;
  }

  /** The genotype that Accept would save. One peak in a diploid is homozygous. */
  chosen() {
    const ploidy = this.most();
    const alleles =
      this.picks.length === 1 && ploidy === 2
        ? [...this.picks, ...this.picks]
        : this.picks;
    return [...alleles].sort((a, b) => a - b);
  }

  renderStatus() {
    const { call, markers, minHeight, toCheck, canUndo, trace } = this.data;
    if (this.data.standard) {
      this.el.status.replaceChildren(...this.standardStatus());
      return;
    }
    const next = toCheck
      ? this.button(`Next to check · ${toCheck}`, () => this.send("next"), {
          title: "Next call to check (F)",
        })
      : null;
    const parts = [];
    if (this.calling || call) {
      const alleles = this.chosen();
      const tone = call.toCheck ? "fl-warn" : "fl-ok";
      const labels = {
        Check: "To check",
        Failed: "No peaks",
        "No call": "Reviewed: no call",
      };
      parts.push(
        make(
          "span",
          { class: `fl-badge ${tone}` },
          labels[call.status] || call.status,
        ),
      );
      parts.push(
        make(
          "span",
          { class: "fl-reason" },
          (call.toCheck && call.reasons[0]) ||
            (call.isList ? alleles.join(" / ") : ""),
        ),
      );
      if (canUndo)
        parts.push(
          this.button("Undo", () => this.send("undo"), {
            title: "Undo the last decision (U)",
          }),
        );
      parts.push(
        this.button("No call", () => this.review([]), {
          title: "Save as no call (N)",
        }),
      );
      const changed = !same(alleles, call.alleles);
      const label = alleles.length
        ? `${changed ? "Save" : "Accept"} ${call.isList ? `${alleles.length} peak${alleles.length > 1 ? "s" : ""}` : alleles.join("/")}`
        : "Choose a peak";
      const accept = this.button(label, () => this.review(alleles), {
        class: "fl-btn fl-main fl-accept",
        title: "Save this genotype (A)",
        disabled: !alleles.length,
      });
      parts.push(accept, next);
    } else {
      parts.push(
        make(
          "span",
          { class: "fl-badge" },
          markers.length
            ? `${markers.length} marker${markers.length > 1 ? "s" : ""}`
            : "No markers",
        ),
      );
      const slider = make("input", {
        type: "range",
        min: 50,
        max: Math.max(5000, minHeight),
        step: 50,
        "aria-label": "Minimum peak height",
      });
      slider.value = minHeight;
      const out = make("span", { class: "fl-num" }, whole(minHeight));
      slider.addEventListener("input", () => {
        out.textContent = whole(slider.value);
        this.data.minHeight = Number(slider.value);
        this.draw();
      });
      slider.addEventListener("change", () =>
        this.send("minimum", { value: Number(slider.value) }),
      );
      parts.push(
        make(
          "label",
          { class: "fl-min", title: "Lower peaks are not listed or called" },
          "Minimum height",
          slider,
          out,
        ),
      );
      parts.push(make("span", { class: "fl-spacer" }));
      const { sizingProblem } = this.data.sample;
      if (trace && (sizingProblem || !trace.sized)) {
        parts.push(
          make(
            "span",
            { class: "fl-badge fl-warn" },
            sizingProblem || "This sample has no sizes yet.",
          ),
          this.button("Check sizing", () => this.openStandard(), {
            class: "fl-btn fl-main",
          }),
        );
      } else {
        parts.push(
          make(
            "span",
            { class: "fl-muted" },
            "Drag across the trace to select a range",
          ),
        );
      }
      parts.push(next);
    }
    if (call && call.offer) parts.push(this.offer(call));
    this.el.status.replaceChildren(...parts.filter(Boolean));
  }

  /** For a marker that shows too many peaks in most samples. */
  offer(call) {
    return make(
      "div",
      { class: "fl-offer" },
      make(
        "span",
        { class: "fl-reason" },
        make(
          "strong",
          {},
          `${call.offer.count} of ${call.offer.of} samples have too many peaks. `,
        ),
        "This is probably not one diploid locus. List its peaks instead, and compare samples by the peaks they share.",
      ),
      this.button(
        "Switch to a peak list",
        () => this.send("list_peaks", { marker: call.marker }),
        { class: "fl-btn fl-main" },
      ),
    );
  }

  openStandard() {
    this.send("go", { sample: this.data.sample.id, standard: true });
  }

  review(alleles) {
    const { sample, call } = this.data;
    if (call)
      this.send("review", {
        sample: sample.id,
        marker: call.marker,
        alleles,
        note: this.note,
      });
  }

  togglePick(allele) {
    this.picks = this.picks.includes(allele)
      ? this.picks.filter((a) => a !== allele)
      : [...this.picks, allele].slice(-this.most());
    this.renderStatus();
    this.renderBottom();
    this.draw();
  }

  // ---- bottom pane ------------------------------------------------------------

  tabList() {
    const { call, markers } = this.data;
    if (this.data.standard) return this.standardTabs();
    if (call) {
      return [
        ["others", "Other samples", () => this.othersPanel()],
        [
          "candidates",
          `Peaks · ${call.candidates.length}`,
          () => this.candidatesPanel(),
        ],
        ["why", "Why and history", () => this.whyPanel()],
      ];
    }
    return [
      [
        "peaks",
        `Peaks · ${this.visiblePeaks().length}`,
        () => this.peaksPanel(),
      ],
      ["markers", `Markers · ${markers.length}`, () => this.markersPanel()],
      ["file", "File details", () => this.filePanel()],
    ];
  }

  renderBottom() {
    const mode = this.data.call
      ? "call"
      : this.data.standard
        ? "standard"
        : "whole";
    const list = this.tabList();
    const current = list.find(([id]) => id === memory.tab[mode]) || list[0];
    const tabs = list.map(([id, label]) =>
      make(
        "button",
        {
          type: "button",
          role: "tab",
          class: "fl-tab",
          "aria-selected": String(id === current[0]),
          onclick: () => {
            memory.tab[mode] = id;
            prefs.open = true;
            this.renderBottom();
            this.fitWindow();
            this.draw();
          },
        },
        label,
      ),
    );
    const tools =
      current[0] === "peaks"
        ? [
            this.button("Copy", () => this.copyPeaks(this.visiblePeaks())),
            this.button("Download CSV", () => this.downloadPeaks()),
          ]
        : [];
    const toggle = this.button(
      prefs.open ? "▾" : "▴",
      () => this.togglePane(),
      {
        "aria-label": prefs.open
          ? "Hide the bottom pane"
          : "Show the bottom pane",
        "aria-expanded": String(prefs.open),
      },
    );
    this.el.tabs.replaceChildren(
      ...tabs,
      make("span", { class: "fl-spacer" }),
      ...(prefs.open ? tools : []),
      toggle,
    );
    const scroll = this.el.panel.scrollTop;
    this.el.panel.replaceChildren(...[current[2]()].flat());
    this.el.panel.scrollTop = scroll;
  }

  table(columns, rows) {
    const cell = (tag, column, content) =>
      make(tag, { class: column.number ? "fl-num" : null }, content);
    return make(
      "table",
      { class: "fl-table" },
      make(
        "thead",
        {},
        make("tr", {}, ...columns.map((c) => cell("th", c, c.name))),
      ),
      make(
        "tbody",
        {},
        ...rows.map(({ cells, go, inside }) => {
          const row = make("tr", {
            "data-go": Boolean(go),
            class: inside ? "fl-in" : null,
          });
          row.append(
            ...cells.map((content, i) => cell("td", columns[i], content)),
          );
          if (go) row.addEventListener("click", go);
          return row;
        }),
      ),
    );
  }

  swatch(dye) {
    const line = make("span", { class: "fl-swatch" });
    line.style.background = this.dye(dye);
    return make("span", {}, line, ` ${dye}`);
  }

  visiblePeaks() {
    return this.data.peaks
      .filter((p) => !prefs.off.includes(p.dye))
      .sort((a, b) => a.size - b.size);
  }

  inRange(peak) {
    return (
      this.range && peak.size >= this.range[0] && peak.size <= this.range[1]
    );
  }

  peaksPanel() {
    const peaks = this.visiblePeaks();
    if (!peaks.length) {
      return make(
        "p",
        { class: "fl-text" },
        "No peaks above the minimum height in the dyes that are shown.",
      );
    }
    return this.table(
      [
        { name: "Dye" },
        { name: "Size (bp)", number: true },
        { name: "Height", number: true },
        { name: "Marker" },
      ],
      peaks.map((p) => ({
        cells: [
          this.swatch(p.dye),
          p.size.toFixed(2),
          whole(p.height) + (p.saturated ? " (saturated)" : ""),
          p.marker || "–",
        ],
        inside: this.inRange(p),
        go: () => this.setView(p.size - 12, p.size + 12),
      })),
    );
  }

  markersPanel() {
    const { markers, sample } = this.data;
    if (!markers.length) {
      return make(
        "p",
        { class: "fl-text" },
        "No markers yet. You don't need any to look at peaks. To call genotypes, select a range in the trace, or add a marker list with +.",
      );
    }
    return this.table(
      [
        { name: "Marker" },
        { name: "Dye" },
        { name: "Range (bp)" },
        { name: "Genotype" },
        { name: "Status" },
      ],
      markers.map((m) => ({
        cells: [
          m.name,
          this.swatch(m.dye),
          `${m.low}–${m.high}`,
          m.genotype || "–",
          m.toCheck
            ? make("span", { class: "fl-badge fl-warn" }, "To check")
            : m.status,
        ],
        go: m.status
          ? () => this.send("go", { sample: sample.id, marker: m.name })
          : null,
      })),
    );
  }

  filePanel() {
    const { sample, trace } = this.data;
    const sizes = !trace
      ? "No trace data"
      : trace.sized
        ? `Sized from ${this.full[0].toFixed(0)} to ${this.full[1].toFixed(0)} bp`
        : "No sizes";
    const shift = sample.sizeShift;
    return make(
      "div",
      { class: "fl-text" },
      make("p", {}, `File: ${sample.file}`),
      make("p", {}, `Population: ${sample.population}`),
      sample.pool ? make("p", {}, `Pool: ${sample.pool}`) : null,
      sample.well
        ? make(
            "p",
            {},
            `Well: ${sample.well}${sample.plate ? `, ${sample.plate}` : ""}`,
          )
        : null,
      make("p", {}, sizes),
      sample.sizing ? make("p", {}, `Size standard: ${sample.sizing}`) : null,
      shift
        ? make(
            "p",
            {},
            `Moved by ${shift > 0 ? "+" : ""}${shift.toFixed(2)} bp to line up with the other samples`,
          )
        : null,
      trace
        ? this.button("Open the size standard", () => this.openStandard())
        : null,
    );
  }

  othersPanel() {
    const { others, call } = this.data;
    if (!others.length) {
      return make(
        "p",
        { class: "fl-text" },
        "No other sample has a clear call here to compare with yet.",
      );
    }
    return others.map((other) =>
      make(
        "div",
        { class: "fl-other" },
        make("canvas", { "aria-hidden": "true" }),
        make(
          "button",
          {
            type: "button",
            title: "Open this sample",
            onclick: () =>
              this.send("go", { sample: other.id, marker: call.marker }),
          },
          `${other.name} `,
          make("span", { class: "fl-num" }, other.genotype),
        ),
      ),
    );
  }

  candidatesPanel() {
    const { call } = this.data;
    const ploidy = this.most();
    const example =
      ploidy === 1 ? "98" : ploidy === 2 ? "98/100" : "98/100/104";
    const tallest = Math.max(1, ...call.candidates.map((c) => c.height));
    const typed = make("input", {
      class: "fl-field",
      placeholder: example,
      "aria-label": "Type allele sizes",
    });
    const problem = make(
      "span",
      { class: "fl-muted" },
      "Press Enter to choose them.",
    );
    typed.addEventListener("keydown", (event) => {
      if (event.key !== "Enter") return;
      const parts = typed.value.split(/[\s/,;]+/).filter(Boolean);
      const alleles = [...new Set(parts.map(Number))];
      if (
        !parts.length ||
        parts.length > ploidy ||
        !alleles.every((n) => Number.isInteger(n) && n > 0)
      ) {
        const number = { 1: "one whole size", 2: "one or two whole sizes" };
        problem.textContent = `Type ${number[ploidy] || "whole sizes"}, such as ${example}.`;
        return;
      }
      this.picks = alleles;
      this.renderStatus();
      this.renderBottom();
      this.draw();
    });
    return [
      this.table(
        [
          { name: "Allele" },
          { name: "Measured (bp)", number: true },
          { name: "Height", number: true },
          { name: "Of tallest", number: true },
          { name: "" },
        ],
        call.candidates.map((c) => ({
          cells: [
            (this.picks.includes(c.allele) ? "● " : "○ ") + c.allele,
            c.size.toFixed(2),
            whole(c.height),
            `${Math.round((c.height / tallest) * 100)}%`,
            c.ignored ? `Not used: ${c.ignored}` : "",
          ],
          inside: this.picks.includes(c.allele),
          go: () => this.togglePick(c.allele),
        })),
      ),
      make(
        "div",
        { class: "fl-row" },
        make("span", {}, "Or type sizes"),
        typed,
        problem,
      ),
    ];
  }

  whyPanel() {
    const { call, sample } = this.data;
    const note = make("input", {
      class: "fl-field fl-note",
      placeholder: "Optional",
      value: this.note,
    });
    note.addEventListener("input", () => (this.note = note.value));
    const row = make(
      "div",
      { class: "fl-row" },
      make("label", {}, "Reason for your decision ", note),
    );
    if (call.reviewed) {
      row.append(
        this.button("Reset to automatic", () =>
          this.send("reset", { sample: sample.id, marker: call.marker }),
        ),
      );
    }
    const text = (alleles) => alleles.join("/") || "no call";
    const history = [...call.history]
      .reverse()
      .map((entry) =>
        make(
          "li",
          {},
          `${entry.time.slice(0, 16).replace("T", " ")} UTC, ${entry.reviewer || "unnamed reviewer"}: ${entry.action}, ` +
            `${text(entry.from)} to ${text(entry.to)}${entry.note ? `. ${entry.note}` : ""}`,
        ),
      );
    return [
      row,
      make(
        "div",
        { class: "fl-text", style: "padding-top: 4px" },
        make(
          "p",
          {},
          `Called automatically as ${call.automatic}, confidence ${call.confidence.toFixed(2)}.`,
        ),
        make("ul", {}, ...call.reasons.map((reason) => make("li", {}, reason))),
        history.length ? make("p", {}, "History") : null,
        history.length ? make("ul", {}, ...history) : null,
      ),
    ];
  }

  // ---- selection, menu and form -------------------------------------------------

  clearRange() {
    this.range = null;
    this.closePopups(false);
  }

  closePopups(redraw = true) {
    this.el.menu.hidden = true;
    this.el.form.hidden = true;
    if (redraw) this.draw();
  }

  /** The dye with the tallest shown peak in the range, and its peaks there. */
  selected() {
    const peaks = this.visiblePeaks().filter((p) => this.inRange(p));
    const tallest = [...peaks].sort((a, b) => b.height - a.height)[0];
    return { peaks, dye: tallest ? tallest.dye : null };
  }

  /** Beside the selection, or over it where there is no room. */
  position(popup) {
    const trace = this.el.stage.getBoundingClientRect();
    const root = this.root.getBoundingClientRect();
    const room = trace.width - popup.offsetWidth - 8;
    let left = this.place(this.range[1]) + 10;
    if (left > room) left = this.place(this.range[0]) - popup.offsetWidth - 10;
    popup.style.left = `${trace.left - root.left + clamp(left, 8, Math.max(8, room))}px`;
    popup.style.top = `${trace.top - root.top + 24}px`;
  }

  openMenu() {
    const { peaks, dye } = this.selected();
    const { samples } = this.data;
    const [low, high] = this.range.map((n) => Math.round(n));
    const count = `${peaks.length} peak${peaks.length === 1 ? "" : "s"}`;
    const item = (label, key, run, about) =>
      make(
        "button",
        { type: "button", role: "menuitem", class: "fl-item", onclick: run },
        make("span", {}, label, about ? make("small", {}, about) : null),
        make("span", { class: "fl-muted" }, key),
      );
    const { menu } = this.el;
    menu.replaceChildren(
      make(
        "div",
        { class: "fl-menu-head fl-num" },
        `${low}–${high} bp · ${count}`,
      ),
      item(
        "Genotype this range…",
        "",
        () => this.openForm(),
        `Call the alleles here in ${samples.length === 1 ? "this sample" : `all ${samples.length} samples`}`,
      ),
      item("Zoom to range", "Z", () => this.zoomToRange()),
      item("Copy these peaks", "Ctrl+C", () => this.copyPeaks(peaks)),
      item("Clear selection", "Esc", () => {
        this.clearRange();
        this.renderBottom();
        this.draw();
      }),
    );
    menu.dataset.dye = dye || "";
    menu.hidden = false;
    this.position(menu);
  }

  openForm() {
    const { dyes, markers, pool, samples } = this.data;
    const { form, menu } = this.el;
    const first = menu.dataset.dye;
    menu.hidden = true;
    const field = (name, attributes = {}) =>
      make("input", { class: "fl-field", name, required: true, ...attributes });
    let number = markers.length + 1;
    while (markers.some((m) => m.name === `Marker${number}`)) number++;
    const name = field("name", { value: `Marker${number}` });
    const dye = make(
      "select",
      { class: "fl-field", name: "dye" },
      ...dyes
        .filter((d) => d.name !== "LIZ")
        .map((d) => make("option", { value: d.name }, d.name)),
    );
    if (first) dye.value = first;
    const low = field("low", {
      type: "number",
      min: 0,
      value: Math.round(this.range[0]),
    });
    const high = field("high", {
      type: "number",
      min: 0,
      value: Math.round(this.range[1]),
    });
    const repeat = field("repeat", { type: "number", min: 1, max: 20 });
    const readAs = make(
      "select",
      { class: "fl-field", name: "readAs" },
      make("option", { value: "genotype" }, "A genotype, one or two alleles"),
      make("option", { value: "peaks" }, "A peak list, any number of peaks"),
    );
    const hint = make("p", {});
    const suggest = () => {
      const found = suggestRepeat(
        pool,
        dye.value,
        Number(low.value),
        Number(high.value),
      );
      repeat.value = found ?? "";
      hint.textContent = found
        ? "The repeat length is a guess from the gaps between peaks. Check it."
        : "Type the repeat length, such as 2 for (CA)n. It could not be guessed from these peaks.";
    };
    dye.addEventListener("change", suggest);
    suggest();
    const error = make("p", { class: "fl-error", role: "alert", hidden: true });
    const label = (text, input) => make("label", {}, text, input);
    form.replaceChildren(
      make("h3", {}, "Genotype this range"),
      make(
        "p",
        {},
        `Saves it as a marker, then calls its alleles in ${samples.length === 1 ? "this sample" : `all ${samples.length} samples`}.`,
      ),
      label("Marker name", name),
      make(
        "div",
        { class: "fl-grid" },
        label("Dye", dye),
        label("From (bp)", low),
        label("To (bp)", high),
        label("Repeat (bp)", repeat),
      ),
      hint,
      label("Read as", readAs),
      error,
      make(
        "div",
        { class: "fl-end" },
        this.button("Cancel", () => this.closePopups()),
        make("button", { type: "submit", class: "fl-btn fl-main" }, "Genotype"),
      ),
    );
    form.onsubmit = (event) => {
      event.preventDefault();
      const values = {
        name: name.value.trim(),
        dye: dye.value,
        low: Number(low.value),
        high: Number(high.value),
        repeat: Number(repeat.value),
        readAs: readAs.value,
      };
      const problem = !values.name
        ? "Give the marker a name."
        : markers.some((m) => m.name === values.name)
          ? `Another marker is already called ${values.name}.`
          : values.low >= values.high
            ? "The range must go from a smaller to a larger size."
            : "";
      error.textContent = problem;
      error.hidden = !problem;
      if (!problem) this.send("genotype", values);
    };
    form.hidden = false;
    this.position(form);
    name.select();
  }

  // ---- copy and export ------------------------------------------------------------

  copyPeaks(peaks) {
    const rows = [
      ["Dye", "Size (bp)", "Height"],
      ...peaks.map((p) => [p.dye, p.size.toFixed(2), p.height]),
    ];
    const text = rows.map((row) => row.join("\t")).join("\n");
    const done = (message) => this.say(message);
    if (!navigator.clipboard) {
      done("This browser does not allow copying here. Use Download CSV.");
      return;
    }
    navigator.clipboard.writeText(text).then(
      () => done(`${peaks.length} peak${peaks.length === 1 ? "" : "s"} copied`),
      () => done("The browser did not allow copying. Use Download CSV."),
    );
  }

  /** A short message over the trace. */
  say(message) {
    const { tip } = this.el;
    tip.textContent = message;
    tip.style.left = "8px";
    tip.style.top = "8px";
    tip.hidden = false;
    window.clearTimeout(this.quiet);
    this.quiet = window.setTimeout(() => (tip.hidden = true), 2500);
  }

  save(blob, name) {
    const link = make("a", {
      href: URL.createObjectURL(blob),
      download: name.replace(/[^\w.-]+/g, "_"),
    });
    link.click();
    window.setTimeout(() => URL.revokeObjectURL(link.href), 10000);
  }

  downloadPeaks() {
    const { sample } = this.data;
    const quote = (value) =>
      /[",\n]/.test(value) ? `"${value.replaceAll('"', '""')}"` : value;
    const rows = [["Sample", "Dye", "Size (bp)", "Height", "Marker"]];
    for (const p of this.visiblePeaks())
      rows.push([
        sample.name,
        p.dye,
        p.size.toFixed(2),
        String(p.height),
        p.marker,
      ]);
    const text = rows.map((row) => row.map(quote).join(",")).join("\r\n");
    this.save(
      new Blob([text], { type: "text/csv" }),
      `${sample.name}_peaks.csv`,
    );
  }

  exportFigure() {
    const { sample, call } = this.data;
    const scale = 3;
    const title = 30;
    const canvas = make("canvas");
    canvas.width = this.width * scale;
    canvas.height = (this.height + title) * scale;
    const ctx = canvas.getContext("2d");
    ctx.scale(scale, scale);
    ctx.fillStyle = this.ink("--st-background-color", "#ffffff");
    ctx.fillRect(0, 0, this.width, title);
    ctx.translate(0, title);
    this.paint(ctx, this.width, this.height);
    ctx.fillStyle = this.ink();
    ctx.font = `600 15px ${getComputedStyle(this.root).fontFamily}`;
    const name = call
      ? `${sample.name} ${call.marker} ${this.chosen().join("/") || "no call"}`
      : sample.name;
    ctx.fillText(name, 8, -10);
    canvas.toBlob((blob) => blob && this.save(blob, `${name}.png`));
    this.draw();
  }

  // ---- layout -----------------------------------------------------------------------

  /** Fill the window from the viewer's top down, so the page itself doesn't scroll. */
  fitWindow() {
    if (!this.root.isConnected) return;
    const scroller = this.root.closest('[data-testid="stMain"]');
    const top =
      this.root.getBoundingClientRect().top +
      (scroller ? scroller.scrollTop : window.scrollY);
    const height = Math.max(
      MIN_HEIGHT,
      Math.floor(window.innerHeight - top - FILL_GAP),
    );
    this.root.style.height = `${height}px`;
    this.root.classList.toggle("fl-closed", !prefs.open);
    const wanted = prefs.bottom ?? height * 0.3;
    this.el.bottom.style.height = prefs.open
      ? `${clamp(wanted, 96, height - 380)}px`
      : "";
  }

  togglePane() {
    prefs.open = !prefs.open;
    savePrefs();
    this.renderBottom();
    this.fitWindow();
    this.draw();
  }

  toggleAuto() {
    prefs.auto = !prefs.auto;
    savePrefs();
    this.gain = 1;
    this.renderGain();
    this.draw();
  }

  toggleKeys() {
    this.el.keys.hidden = !this.el.keys.hidden;
    this.root
      .querySelector('[data-do="toggleKeys"]')
      .setAttribute("aria-expanded", String(!this.el.keys.hidden));
  }

  previous() {
    this.send("step", { by: -1 });
  }
  following() {
    this.send("step", { by: 1 });
  }

  goToSize(value) {
    const size = Number(value.trim().replace(",", "."));
    if (!value.trim()) return;
    if (!(size >= this.full[0] && size <= this.full[1])) {
      this.say(
        `Type a size from ${Math.ceil(this.full[0])} to ${Math.floor(this.full[1])} bp`,
      );
      return;
    }
    const half = Math.min(15, (this.view[1] - this.view[0]) / 2);
    this.setView(size - half, size + half);
  }

  // ---- sample dropdown ------------------------------------------------------------

  /** Show the samples whose name or file contains the text, all of them if empty. */
  openSamples(text = "") {
    const { sample, samples } = this.data;
    const wanted = text.trim().toLowerCase();
    const found = samples.filter((s) =>
      `${s.name}\n${s.id}`.toLowerCase().includes(wanted),
    );
    const names = samples.map((s) => s.name);
    const { options } = this.el;
    options.replaceChildren(
      ...found.map((s, i) => {
        // Samples can share a name; their files can't.
        const twin = names.indexOf(s.name) !== names.lastIndexOf(s.name);
        const row = make(
          "div",
          {
            role: "option",
            id: `fl-option-${i}`,
            class: "fl-option",
            "aria-selected": String(s.id === sample.id),
            "data-id": s.id,
            title: `${s.id}.fsa`,
          },
          make("span", {}, twin ? `${s.name} (${s.id})` : s.name),
          make(
            "span",
            { class: s.toCheck ? "fl-badge fl-warn" : "fl-muted fl-num" },
            s.note,
          ),
        );
        // Not click: the text box would lose focus, and close the list, before it.
        row.addEventListener("pointerdown", (event) => {
          event.preventDefault();
          if (event.button === 0) this.chooseSample(s.id);
        });
        row.addEventListener("pointermove", () => this.activate(i, false));
        return row;
      }),
    );
    if (!found.length)
      options.append(
        make(
          "div",
          { class: "fl-option" },
          make("span", {}, "No sample matches"),
        ),
      );
    options.hidden = false;
    this.el.sample.setAttribute("aria-expanded", "true");
    this.active = -1;
    if (found.length)
      this.activate(
        wanted
          ? 0
          : Math.max(
              0,
              found.findIndex((s) => s.id === sample.id),
            ),
      );
  }

  /** Mark one row as the one that Enter chooses. */
  activate(index, scroll = true) {
    const rows = this.el.options.querySelectorAll("[data-id]");
    if (!rows.length || index === this.active) return;
    this.active = (index + rows.length) % rows.length;
    rows.forEach((row, i) =>
      row.classList.toggle("fl-active", i === this.active),
    );
    this.el.sample.setAttribute("aria-activedescendant", rows[this.active].id);
    if (scroll) rows[this.active].scrollIntoView({ block: "nearest" });
  }

  chooseSample(id) {
    const { sample, call } = this.data;
    this.el.sample.blur(); // so that the shortcuts work again
    this.closeSamples();
    if (id !== sample.id)
      this.send("go", {
        sample: id,
        marker: call ? call.marker : null,
        standard: Boolean(this.data.standard),
      });
  }

  closeSamples() {
    this.el.options.hidden = true;
    this.el.sample.value = this.data.sample.name;
    this.el.sample.setAttribute("aria-expanded", "false");
    this.el.sample.removeAttribute("aria-activedescendant");
  }

  bindSamples() {
    const { sample, options } = this.el;
    this.listen(sample, "click", () => {
      if (!this.data || !options.hidden) return;
      sample.select();
      this.openSamples();
    });
    this.listen(sample, "input", () => this.openSamples(sample.value));
    this.listen(sample, "blur", () => this.data && this.closeSamples());
    // Dragging the list's scrollbar must not take focus from the text box.
    this.listen(options, "pointerdown", (event) => event.preventDefault());
    this.listen(options, "mousedown", (event) => event.preventDefault());
    this.listen(sample, "keydown", (event) => {
      const open = !options.hidden;
      const step = { ArrowDown: 1, ArrowUp: -1 }[event.key];
      if (step) {
        if (open) this.activate(this.active + step);
        else this.openSamples();
      } else if (event.key === "Enter" && open) {
        const row = options.querySelector(".fl-active");
        if (row) this.chooseSample(row.dataset.id);
      } else if (event.key === "Enter") this.openSamples();
      else if (event.key === "Escape" && open) {
        this.closeSamples();
        sample.blur();
      } else return;
      event.preventDefault();
      event.stopPropagation();
    });
  }

  // ---- events -------------------------------------------------------------------------

  listen(target, type, run, options) {
    target.addEventListener(type, run, options);
    this.stops.push(() => target.removeEventListener(type, run, options));
  }

  bind() {
    const { el } = this;
    el.keys
      .querySelector("dl")
      .append(
        ...KEYS.flatMap(([key, about]) => [
          make("dt", {}, key),
          make("dd", {}, about),
        ]),
      );
    for (const button of this.root.querySelectorAll("[data-do]")) {
      this.listen(
        button,
        "click",
        () => this.data && this[button.dataset.do](),
      );
    }
    this.listen(el.marker, "change", () =>
      this.send("go", {
        sample: this.data.sample.id,
        marker:
          el.marker.value === STANDARD_VIEW ? null : el.marker.value || null,
        standard: el.marker.value === STANDARD_VIEW,
      }),
    );
    this.listen(el.size, "change", () => {
      this.goToSize(el.size.value);
      el.size.value = "";
    });
    this.bindSamples();
    this.bindLabels();
    this.listen(el.gain, "input", () => {
      this.gain = 2 ** Number(el.gain.value);
      this.renderGain();
      this.draw();
    });
    this.listen(el.gain, "dblclick", () => {
      this.gain = 1;
      this.renderGain();
      this.draw();
    });

    this.bindTrace();
    this.bindOverview();
    this.bindDivider();
    this.listen(document, "keydown", (event) => this.onKey(event));
    this.listen(document, "copy", (event) => {
      if (!this.range || String(window.getSelection()).trim()) return;
      event.preventDefault();
      this.copyPeaks(this.selected().peaks);
    });
    this.listen(window, "resize", () => {
      this.fitWindow();
      this.draw();
    });
    this.observer = new ResizeObserver(() => {
      this.fitWindow();
      this.draw();
    });
    this.observer.observe(this.root);
    // Anything above the viewer changing height moves its top.
    const block = this.root.closest('[data-testid="stMainBlockContainer"]');
    if (block) this.observer.observe(block);
  }

  bindTrace() {
    const { canvas, tip } = this.el;
    const at = (event) => event.clientX - canvas.getBoundingClientRect().left;
    this.listen(canvas, "pointerdown", (event) => {
      if (event.button !== 0 || !this.data?.trace) return;
      canvas.setPointerCapture(event.pointerId);
      this.drag = { x: at(event), view: [...this.view], moved: false };
      tip.hidden = true;
    });
    this.listen(canvas, "pointermove", (event) => {
      if (!this.data?.trace) return;
      const x = at(event);
      if (!this.drag) {
        this.hover(x, event);
        return;
      }
      if (Math.abs(x - this.drag.x) > DRAG_PX) this.drag.moved = true;
      if (!this.drag.moved) return;
      if (this.calling || !this.data.trace.sized) {
        const shift =
          ((this.drag.x - x) / this.width) * (this.view[1] - this.view[0]);
        this.setView(this.drag.view[0] + shift, this.drag.view[1] + shift);
      } else {
        this.closePopups(false);
        const ends = [
          this.sizeAt(clamp(this.drag.x, 0, this.width)),
          this.sizeAt(clamp(x, 0, this.width)),
        ];
        this.range = ends.sort((a, b) => a - b);
        this.draw();
      }
    });
    const finish = (event) => {
      const { drag } = this;
      this.drag = null;
      if (drag && !drag.moved && this.placing) {
        const scan = this.nearestPeak(drag.x);
        if (scan !== null) this.placeLabel(this.placing, scan);
        return;
      }
      if (!drag || this.calling || !this.data.trace.sized) return;
      if (drag.moved && this.range) {
        this.renderBottom();
        this.openMenu();
        return;
      }
      // A click: on a marker's name, open it; anywhere else, clear the selection.
      const size = this.sizeAt(drag.x);
      const lane = Math.floor(
        (event.clientY - canvas.getBoundingClientRect().top) / LANE,
      );
      const hit = this.lanes().find(
        ({ marker: m, lane: at }) =>
          at === lane && m.status && size >= m.low && size <= m.high,
      );
      if (hit)
        this.send("go", {
          sample: this.data.sample.id,
          marker: hit.marker.name,
        });
      else if (this.range) {
        this.clearRange();
        this.renderBottom();
        this.draw();
      }
    };
    this.listen(canvas, "pointerup", finish);
    this.listen(canvas, "pointercancel", () => (this.drag = null));
    this.listen(canvas, "pointerleave", () => (tip.hidden = true));
    this.listen(canvas, "dblclick", () => this.fit());
    this.listen(
      canvas,
      "wheel",
      (event) => {
        if (!this.data?.trace) return;
        event.preventDefault();
        const amount = event.deltaY || event.deltaX;
        if (event.ctrlKey || event.altKey || event.metaKey) {
          this.zoom(
            2 ** (clamp(amount, -120, 120) / 240),
            this.sizeAt(at(event)),
          );
        } else {
          const shift =
            (amount / this.width) * (this.view[1] - this.view[0]) * 0.6;
          this.setView(this.view[0] + shift, this.view[1] + shift);
        }
      },
      { passive: false },
    );
  }

  /** The nearest peak's size and height, beside the pointer. */
  hover(x, event) {
    const { tip, stage } = this.el;
    if (this.calling) return;
    const near = this.visiblePeaks()
      .map((p) => ({ p, gap: Math.abs(this.place(p.size) - x) }))
      .filter(({ gap }) => gap < 10)
      .sort((a, b) => a.gap - b.gap)[0];
    tip.hidden = !near;
    if (!near) return;
    const { p } = near;
    tip.textContent = `${p.dye} · ${p.size.toFixed(2)} bp · ${whole(p.height)}`;
    const y = event.clientY - stage.getBoundingClientRect().top;
    tip.style.left = `${clamp(x + 14, 0, this.width - tip.offsetWidth - 4)}px`;
    tip.style.top = `${clamp(y - 28, 4, this.height - 30)}px`;
  }

  bindOverview() {
    const canvas = this.el.overview;
    let grab = null;
    const at = (event) => {
      const box = canvas.getBoundingClientRect();
      return (
        this.full[0] +
        ((event.clientX - box.left) / box.width) * (this.full[1] - this.full[0])
      );
    };
    this.listen(canvas, "pointerdown", (event) => {
      if (!this.data?.trace) return;
      canvas.setPointerCapture(event.pointerId);
      const size = at(event);
      const [from, to] = this.view;
      // Outside the box, jump there first.
      grab = size >= from && size <= to ? size - from : (to - from) / 2;
      this.setView(size - grab, size - grab + to - from);
    });
    this.listen(canvas, "pointermove", (event) => {
      if (grab === null) return;
      const from = at(event) - grab;
      this.setView(from, from + this.view[1] - this.view[0]);
    });
    this.listen(canvas, "pointerup", () => (grab = null));
    this.listen(canvas, "pointercancel", () => (grab = null));
  }

  bindDivider() {
    const { divider, bottom } = this.el;
    let start = null;
    const resize = (height) => {
      prefs.open = true;
      prefs.bottom = Math.max(96, height);
      this.fitWindow();
      this.draw();
    };
    this.listen(divider, "pointerdown", (event) => {
      if (!prefs.open) return;
      divider.setPointerCapture(event.pointerId);
      start = { y: event.clientY, height: bottom.offsetHeight };
    });
    this.listen(divider, "pointermove", (event) => {
      if (start) resize(start.height + start.y - event.clientY);
    });
    this.listen(divider, "pointerup", () => {
      start = null;
      savePrefs();
    });
    this.listen(divider, "dblclick", () => this.togglePane());
    this.listen(divider, "keydown", (event) => {
      const step = { ArrowUp: 24, ArrowDown: -24 }[event.key];
      if (step) resize(bottom.offsetHeight + step);
      else if (event.key === "Enter") this.togglePane();
      else return;
      event.preventDefault();
      event.stopPropagation();
      savePrefs();
    });
  }

  onKey(event) {
    const typing = event.target.closest?.(
      "input:not([type=range]):not([type=checkbox]), textarea, select, [contenteditable=true]",
    );
    if (event.key === "Escape" && this.root.contains(event.target)) {
      if (!this.el.form.hidden) {
        this.closePopups();
        return;
      }
    }
    if (typing || event.ctrlKey || event.metaKey || event.altKey || !this.data)
      return;
    // Streamlit's own dialogs and range inputs keep their keys.
    if (document.querySelector('[data-testid="stDialog"]')) return;
    const arrow = event.key === "ArrowLeft" || event.key === "ArrowRight";
    if (arrow && event.target.closest?.("input, [role=tab], [role=radiogroup]"))
      return;

    const { call, toCheck, canUndo } = this.data;
    const actions = {
      ArrowLeft: () => this.previous(),
      ArrowRight: () => this.following(),
      f: toCheck ? () => this.send("next") : null,
      a: call && this.picks.length ? () => this.review(this.chosen()) : null,
      n: call ? () => this.review([]) : null,
      u: canUndo ? () => this.send("undo") : null,
      z: this.range ? () => this.zoomToRange() : null,
      Escape: () => this.escape(),
    };
    const run =
      actions[event.key.length === 1 ? event.key.toLowerCase() : event.key];
    if (!run || event.repeat) return;
    event.preventDefault();
    run();
  }

  escape() {
    const { sample, call } = this.data;
    if (!this.el.keys.hidden) this.toggleKeys();
    else if (this.range) {
      this.clearRange();
      this.renderBottom();
      this.draw();
    } else if (this.placing) {
      this.placing = null;
      this.renderStatus();
    } else if (call || this.data.standard)
      this.send("go", { sample: sample.id, marker: null });
  }

  destroy() {
    this.stops.forEach((stop) => stop());
    this.observer.disconnect();
    cancelAnimationFrame(this.frame);
    window.clearTimeout(this.release);
    window.clearTimeout(this.quiet);
    this.root.remove();
  }
}

const viewers = new Map();

export default function (component) {
  const { data, parentElement, setTriggerValue } = component;
  let viewer = viewers.get(parentElement);
  if (!viewer) {
    viewer = new Viewer(parentElement);
    viewers.set(parentElement, viewer);
  }
  viewer.update(data, setTriggerValue);
  return () => {
    viewer.destroy();
    viewers.delete(parentElement);
  };
}
