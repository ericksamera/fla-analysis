// What the trace viewer and the gallery have in common.
//
// component.py puts this file before viewer.js or gallery.js, as one module.

// Matches the padding that streamlit_app.py leaves under the last element.
const FILL_GAP = 12;
const MIN_HEIGHT = 560;
const PEAK_REACH = 0.6; // bp from an allele's size to look for the top of its peak
const PEAK_HALF = 1.6; // bp, the most from the top of a peak to its foot
const PEAK_FILL = 0.22; // opacity of the area under a called peak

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

/**
 * One peak of a trace, as points from its foot to its foot on the baseline.
 *
 * It ends where the signal is nearly gone, or rises again to a neighbor.
 */
function peakPoints(x, y, size) {
  let top = firstAt(x, size - PEAK_REACH);
  const last = Math.min(firstAt(x, size + PEAK_REACH), y.length - 1);
  for (let i = top; i <= last; i++) if (y[i] > y[top]) top = i;
  const foot = (step) => {
    let lowest = top;
    for (let i = top; i >= 0 && i < y.length; i += step) {
      if (Math.abs(x[i] - x[top]) > PEAK_HALF) break;
      if (y[i] < y[lowest]) lowest = i;
      if (y[i] > y[lowest] + y[top] * 0.03 || y[i] < y[top] * 0.01) break;
    }
    return lowest;
  };
  const start = foot(-1);
  const end = foot(1);
  const points = [[x[start], 0]];
  for (let i = start; i <= end; i++) points.push([x[i], Math.max(0, y[i])]);
  return [...points, [x[end], 0]];
}

// ---- a part of the page ---------------------------------------------------------

/** Draws what Python sends, and sends back what a person asks for. */
class Screen {
  constructor(parent, template) {
    this.root = make("div", { class: "fl-tv" });
    this.root.innerHTML = template;
    parent.appendChild(this.root);
    this.data = null;
    this.pending = false;
    this.frame = 0;
    this.stops = [];
  }

  /** Call this first with every update from Python. */
  receive(trigger) {
    this.trigger = trigger;
    this.pending = false;
    this.dark = isDark(this.ink("--st-background-color", "#ffffff"));
  }

  /** Send an action to Python, once: the next payload allows another. */
  send(type, values = {}) {
    if (this.pending || !this.trigger) return;
    this.pending = true;
    window.clearTimeout(this.release);
    this.release = window.setTimeout(() => (this.pending = false), 4000);
    this.trigger("action", { type, ...values });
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

  button(label, onclick, extra = {}) {
    return make(
      "button",
      { type: "button", class: "fl-btn", onclick, ...extra },
      label,
    );
  }

  listen(target, type, run, options) {
    target.addEventListener(type, run, options);
    this.stops.push(() => target.removeEventListener(type, run, options));
  }

  /** Fill the window again when it, or anything above, changes size. */
  watchSize() {
    const resized = () => {
      this.fitWindow();
      this.draw();
    };
    this.listen(window, "resize", resized);
    this.observer = new ResizeObserver(resized);
    this.observer.observe(this.root);
    // Anything above changing height moves its top.
    const block = this.root.closest('[data-testid="stMainBlockContainer"]');
    if (block) this.observer.observe(block);
  }

  /** The height that fills the window. */
  roomBelow() {
    const scroller = this.root.closest('[data-testid="stMain"]');
    const top =
      this.root.getBoundingClientRect().top +
      (scroller ? scroller.scrollTop : window.scrollY);
    return Math.max(
      MIN_HEIGHT,
      Math.floor(window.innerHeight - top - FILL_GAP),
    );
  }

  /** Draw once in the next frame, however often this is called. */
  draw() {
    if (this.frame) return;
    this.frame = requestAnimationFrame(() => {
      this.frame = 0;
      if (this.data && this.root.isConnected) this.paintAll();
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

  /** Color the area under a called peak, so that it is seen first. */
  fillPeak(ctx, x, y, size, toX, toY) {
    if (!x.length) return;
    ctx.beginPath();
    for (const [at, signal] of peakPoints(x, y, size))
      ctx.lineTo(toX(at), toY(signal));
    const before = ctx.globalAlpha;
    ctx.globalAlpha = before * PEAK_FILL;
    ctx.fill();
    ctx.globalAlpha = before;
  }

  destroy() {
    this.stops.forEach((stop) => stop());
    this.observer.disconnect();
    cancelAnimationFrame(this.frame);
    window.clearTimeout(this.release);
    this.root.remove();
  }
}

/** What Streamlit calls with every update: one View for each place on the page. */
function mount(View) {
  const views = new Map();
  return function (component) {
    const { data, parentElement, setTriggerValue } = component;
    let view = views.get(parentElement);
    if (!view) {
      view = new View(parentElement);
      views.set(parentElement, view);
    }
    view.update(data, setTriggerValue);
    return () => {
      view.destroy();
      views.delete(parentElement);
    };
  };
}
