// FLAre's trace viewer: one sample at a time, all of it or one marker.
//
// Python sends what to draw (payload.py). Zoom, peak height, dyes and chosen peaks
// stay in the browser, so they are instant. Anything that changes the project is
// sent back with `send`, as one of the actions in actions.py.
//
// component.py joins several files into one module. shared.js comes first, with the
// helpers and `Screen`. The files after this one add methods to `Viewer`: drawing.js,
// figure.js, panels.js, selection.js, export.js, samples.js and standard.js.

const PREFS_KEY = "flare.viewer";
const LANE = 18; // px per row of marker bars
const PRIMER_END = 50; // bp; leftover primers below this don't set the scale
const MIN_SPAN = 4; // bp
const STRAY = 0.01; // share of the peaks at each end that don't decide where to look
const WORTH_FITTING = 0.8; // of the trace; if the peaks take more, show all of it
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
    <span class="fl-seg" role="group" aria-label="View">
      <button type="button" aria-pressed="true">One sample</button>
      <button type="button" data-do="openGallery" aria-pressed="false" title="See one marker in every sample">Gallery</button>
    </span>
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
    <span class="fl-anchor">
      <button type="button" class="fl-btn fl-export" aria-haspopup="menu" title="Save what the trace shows, dark on white">Export figure</button>
      <div class="fl-menu fl-save" role="menu" hidden></div>
    </span>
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

// ---- the viewer -----------------------------------------------------------------

class Viewer extends Screen {
  constructor(parent) {
    super(parent, TEMPLATE);
    const $ = (selector) => this.root.querySelector(selector);
    this.el = {
      views: $(".fl-seg"),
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
      export: $(".fl-export"),
      saveMenu: $(".fl-save"),
      menu: $(".fl-menu:not(.fl-save)"),
      form: $(".fl-form"),
    };
    this.gain = 1;
    this.view = null;
    this.range = null;
    this.drag = null;
    this.picks = [];
    this.bind();
  }

  // ---- data from Python -----------------------------------------------------

  update(data, trigger) {
    const before = this.data;
    this.data = data;
    this.receive(trigger);
    const { call, trace, sample } = data;
    this.calling = Boolean(call && trace);
    this.root.classList.toggle("fl-calling", this.calling);
    const x = trace ? trace.x : [];
    this.full = x.length > 1 ? [x[0], x[x.length - 1]] : [0, 1];
    this.busy = this.busyPart();

    // Another sample keeps the same place; another marker does not.
    const scope = call
      ? `${call.marker} ${this.home()}`
      : data.standard
        ? "standard"
        : `whole ${data.samples[0]?.id}`; // another plate starts over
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

  home() {
    const { call } = this.data;
    if (this.data.standard) return this.standardHome();
    if (!call || !this.calling) return [...this.busy];
    return call.look ?? [call.from, call.to];
  }

  /** All there is to see: the marker's range, or the trace. */
  widest() {
    const { call } = this.data;
    return this.calling ? [call.from, call.to] : [...this.full];
  }

  /** The part of the trace with the markers, and the peaks of any sample in this pool. */
  busyPart() {
    const { trace, markers, pool, standard } = this.data;
    if (standard || !trace?.sized) return [...this.full];
    const sizes = pool
      .flatMap((peaks) =>
        Object.entries(peaks).flatMap(([dye, found]) =>
          dye === "LIZ" ? [] : found,
        ),
      )
      .filter((size) => size > PRIMER_END)
      .sort((a, b) => a - b);
    const strays = Math.floor(sizes.length * STRAY);
    const edges = [
      ...sizes.slice(strays, sizes.length - strays),
      ...markers.flatMap((marker) => [marker.low, marker.high]),
    ];
    if (!edges.length) return [...this.full];
    const low = edges.reduce((a, b) => Math.min(a, b));
    const high = edges.reduce((a, b) => Math.max(a, b));
    const pad = Math.max(8, (high - low) * 0.05);
    const [first, last] = this.full;
    const part = [Math.max(first, low - pad), Math.min(last, high + pad)];
    const share = (part[1] - part[0]) / (last - first);
    return share > 0 && share < WORTH_FITTING ? part : [...this.full];
  }

  /** Whether the place to look first fills the view, but there is more beside it. */
  atHome() {
    const near = (a, b) => a.every((edge, i) => Math.abs(edge - b[i]) < 0.1);
    const home = this.home();
    return near(this.view, home) && !near(home, this.widest());
  }

  /** Go to the place to look first, or if that is shown already, show everything. */
  fit() {
    this.setView(...(this.atHome() ? this.widest() : this.home()));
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
    this.nameFit();
    this.closePopups(false);
    this.draw();
  }

  nameFit() {
    const { call, standard } = this.data;
    const all = this.busy[0] === this.full[0] && this.busy[1] === this.full[1];
    let label = all || this.atHome() ? "Fit trace" : "Fit peaks";
    if (call) label = this.atHome() ? "Whole range" : "Fit marker";
    if (standard) label = "Fit standard";
    this.el.fit.textContent = label;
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

  /** Never closer than the minimum height, or noise would look like peaks. */
  lowestTop() {
    return Math.max(100, this.data.minHeight);
  }

  /** Signal height at the top of the trace, before the gain. */
  scaleTop() {
    const { trace, call } = this.data;
    if (this.data.standard) return this.standardTop();
    // A spike that calling left out must not squash the real peaks.
    if (this.calling && prefs.auto && !prefs.otherDyes) {
      const real = call.candidates.filter(
        (c) => !c.isSpike && c.size >= this.view[0] && c.size <= this.view[1],
      );
      return Math.max(this.lowestTop(), ...real.map((c) => c.height));
    }
    const dyes = this.calling ? [call.dye] : this.shownDyes();
    let [from, to] = prefs.auto ? this.view : this.full;
    if (to > PRIMER_END * 1.2) from = Math.max(from, PRIMER_END);
    const start = firstAt(trace.x, from);
    const end = firstAt(trace.x, to);
    let top = this.lowestTop();
    for (const dye of dyes) {
      const y = trace.y[dye] || [];
      for (let i = start; i < end; i++) if (y[i] > top) top = y[i];
    }
    if (this.calling)
      for (const c of call.candidates) top = Math.max(top, c.height);
    return top;
  }

  // ---- toolbar and status -----------------------------------------------------

  renderToolbar() {
    const { sample, markers, call, trace } = this.data;
    const { el } = this;
    this.closeSamples();
    el.views.hidden = !this.data.hasGallery;
    el.place.textContent = sample.place;
    el.marker.hidden = !trace;
    el.export.hidden = !trace;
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
    this.nameFit();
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

  openGallery() {
    this.send("gallery", { marker: this.data.call?.marker ?? null });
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

  // ---- layout -----------------------------------------------------------------------

  /** Fill the window from the viewer's top down, so the page itself doesn't scroll. */
  fitWindow() {
    if (!this.root.isConnected) return;
    const height = this.roomBelow();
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

  // ---- events -------------------------------------------------------------------------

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
    this.stops.push(figureMenu(el.export, el.saveMenu, () => this.figure()));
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
    this.watchSize();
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
    window.clearTimeout(this.quiet);
    super.destroy();
  }
}

export default mount(Viewer);
