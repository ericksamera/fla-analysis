// The gallery: one marker in every sample, grouped by genotype.
//
// Python sends the traces and groups (gallery.py). Which samples are chosen, and how
// they are drawn, stays in the browser. Accepting calls or setting a genotype is sent
// back as the action `decide` in actions.py.

const PREFS_KEY = "flare.gallery";
const AXIS = 22; // px under the compared traces
const LANE = 44; // px, the least for each trace when they are stacked
const MOST_NAMED = 40; // samples named on top of each other in the comparison
// For traces drawn on top of each other. Dye colors would all be the same.
const COLORS = [
  "#2f6fe0",
  "#d9780f",
  "#1f9d62",
  "#b94fc4",
  "#d63636",
  "#0a93a6",
  "#7d6a4f",
];

const prefs = { same: false, large: false, over: false, all: false };
try {
  Object.assign(
    prefs,
    JSON.parse(window.localStorage.getItem(PREFS_KEY)) || {},
  );
} catch {
  // Private windows may refuse storage: the defaults are fine.
}

// Kept outside the gallery, so that opening a trace doesn't lose the place.
const memory = { marker: null, picked: [], scroll: 0, asked: null };

const TEMPLATE = `
  <div class="fl-toolbar">
    <span class="fl-seg" role="group" aria-label="View">
      <button type="button" data-do="openOne" aria-pressed="false">One sample</button>
      <button type="button" aria-pressed="true">Gallery</button>
    </span>
    <select class="fl-marker" aria-label="Marker"></select>
    <span class="fl-count fl-muted fl-num"></span>
    <span class="fl-spacer"></span>
    <button type="button" class="fl-btn" data-do="undo" title="Undo the last decision (U)">Undo</button>
    <span class="fl-seg" role="group" aria-label="Range" data-pref="all">
      <button type="button" value="" title="Zoom to where most alleles are">Usual alleles</button>
      <button type="button" value="1" title="Show the whole range of the marker">Whole range</button>
    </span>
    <span class="fl-seg" role="group" aria-label="Height" data-pref="same">
      <button type="button" value="" title="Fit each trace to its own tallest peak">Each fitted</button>
      <button type="button" value="1" title="Draw every trace on one scale, to see which are weak">Same height</button>
    </span>
    <span class="fl-seg" role="group" aria-label="Trace size" data-pref="large">
      <button type="button" value="">Small</button>
      <button type="button" value="1">Large</button>
    </span>
  </div>
  <div class="fl-problem" role="status" hidden></div>
  <div class="fl-groups"></div>
  <div class="fl-compare" hidden>
    <div class="fl-toolbar">
      <strong class="fl-picked fl-num"></strong>
      <span class="fl-spacer"></span>
      <span class="fl-seg" role="group" aria-label="Comparison" data-pref="over">
        <button type="button" value="">Stacked</button>
        <button type="button" value="1">On top</button>
      </span>
      <button type="button" class="fl-btn" data-do="unselect" title="Esc">Unselect</button>
      <button type="button" class="fl-btn fl-set" data-do="openForm">Set genotype…</button>
      <form class="fl-row-form" hidden>
        <input type="text" class="fl-field" list="fl-genotypes" autocomplete="off" aria-label="Genotype for the selected samples">
        <datalist id="fl-genotypes"></datalist>
        <button type="submit" class="fl-btn fl-main">Set</button>
        <button type="button" class="fl-btn" data-do="closeForm">Cancel</button>
      </form>
      <button type="button" class="fl-btn" data-do="noCall" title="Save as no call (N)">No call</button>
      <button type="button" class="fl-btn fl-main fl-accept" data-do="accept" title="Keep the genotype each one has (A)"></button>
    </div>
    <div class="fl-lanes"><div class="fl-names"></div><canvas aria-hidden="true"></canvas></div>
    <canvas class="fl-axis" aria-hidden="true"></canvas>
  </div>
`;

class Gallery extends Screen {
  constructor(parent) {
    super(parent, TEMPLATE);
    const $ = (selector) => this.root.querySelector(selector);
    this.el = {
      marker: $(".fl-marker"),
      count: $(".fl-count"),
      undo: $('[data-do="undo"]'),
      problem: $(".fl-problem"),
      groups: $(".fl-groups"),
      compare: $(".fl-compare"),
      picked: $(".fl-picked"),
      set: $(".fl-set"),
      form: $(".fl-row-form"),
      genotype: $(".fl-row-form input"),
      genotypes: $("datalist"),
      accept: $(".fl-accept"),
      lanes: $(".fl-lanes"),
      names: $(".fl-names"),
      traces: $(".fl-lanes canvas"),
      axis: $(".fl-axis"),
    };
    this.bind();
  }

  // ---- data from Python -----------------------------------------------------

  update(data, trigger) {
    this.receive(trigger);
    this.data = data;
    this.samples = data.groups.flatMap((group) => group.samples);
    this.byId = new Map(this.samples.map((s) => [s.id, s]));
    if (memory.marker !== data.marker)
      Object.assign(memory, { marker: data.marker, picked: [], scroll: 0 });
    // Samples to compare, chosen on another page. Only once: this comes again.
    const asked = data.pick && data.pick.id !== memory.asked;
    if (asked)
      Object.assign(memory, { picked: data.pick.samples, asked: data.pick.id });
    memory.picked = memory.picked.filter((id) => this.byId.has(id));
    const longest = Math.max(0, ...this.samples.map((s) => s.y.length));
    this.x = Array.from(
      { length: longest },
      (_, i) => data.from + i * data.step,
    );
    this.renderToolbar();
    this.renderGroups();
    this.renderCompare();
    this.fitWindow();
    this.el.groups.scrollTop = memory.scroll;
    if (asked)
      this.tileOf(memory.picked[0])?.scrollIntoView({ block: "nearest" });
    this.draw();
  }

  /** The sizes that are drawn. */
  get view() {
    const { from, to, usual } = this.data;
    return usual && !prefs.all ? usual : [from, to];
  }

  /** The tallest peak that is drawn. Noise alone must not look like a peak. */
  top(sample) {
    const [from, to] = this.view;
    const heights = sample.peaks
      .filter(([size]) => size >= from && size <= to)
      .map(([, height]) => height);
    // A saturated peak is drawn lower than its estimated height.
    let drawn = 0;
    const end = firstAt(this.x, to);
    for (let i = firstAt(this.x, from); i < end; i++)
      drawn = Math.max(drawn, sample.y[i] ?? 0);
    return Math.max(
      this.data.minHeight,
      Math.min(drawn, Math.max(0, ...heights)),
    );
  }

  // ---- toolbar and groups -----------------------------------------------------

  renderToolbar() {
    const { el, data } = this;
    el.marker.replaceChildren(
      ...data.markers.map(({ name, toCheck }) =>
        make(
          "option",
          { value: name },
          toCheck ? `${name} · ${toCheck} to check` : name,
        ),
      ),
    );
    el.marker.value = data.marker;
    const { length } = this.samples;
    const done = this.samples.filter((s) => s.reviewed).length;
    el.count.textContent =
      `${length} sample${length === 1 ? "" : "s"}` +
      (done ? ` · ${done} reviewed` : "");
    el.problem.hidden = !data.problem;
    el.problem.replaceChildren(
      make("strong", {}, "Check this marker's settings first. "),
      `${data.problem} Change it on the Markers page, and the genotypes are called again.`,
    );
    el.undo.hidden = !data.canUndo;
    for (const group of this.root.querySelectorAll("[data-pref]")) {
      group.hidden = group.dataset.pref === "all" && !data.usual;
      for (const button of group.children)
        button.setAttribute(
          "aria-pressed",
          String(prefs[group.dataset.pref] === Boolean(button.value)),
        );
    }
    this.root.classList.toggle("fl-large", prefs.large);
  }

  renderGroups() {
    this.el.groups.replaceChildren(
      ...this.data.groups.map((group) => this.group(group)),
    );
    this.renderPicked();
  }

  group({ title, odd, samples }) {
    const ids = samples.map((s) => s.id);
    const open = samples.filter((s) => s.open).map((s) => s.id);
    const accept =
      open.length === ids.length && ids.length > 1
        ? `Accept all ${ids.length}`
        : `Accept ${open.length}`;
    const count = `${ids.length} sample${ids.length === 1 ? "" : "s"}`;
    return make(
      "section",
      { class: odd ? "fl-odd" : null, "aria-label": title },
      make(
        "div",
        { class: "fl-group-head" },
        make("h2", {}, title),
        make(
          "span",
          { class: "fl-muted" },
          odd ? `${count} to look at first` : count,
        ),
        make("span", { class: "fl-spacer" }),
        this.button("Select", () => this.pick(ids), {
          "aria-label": `Select ${title}`,
        }),
        odd
          ? null
          : open.length
            ? this.button(accept, () => this.decide(open), {
                "aria-label": `${accept}: ${title}`,
              })
            : make("span", { class: "fl-done" }, "✓ Reviewed"),
      ),
      make(
        "div",
        { class: "fl-tiles" },
        ...samples.map((sample) => this.tile(sample, odd)),
      ),
    );
  }

  tile(sample, odd) {
    const [from, to] = this.view;
    const before = sample.alleles.filter((a) => a < from);
    const after = sample.alleles.filter((a) => a > to);
    const mark = [
      before.length ? `← ${[...new Set(before)].join(" ")}` : "",
      after.length ? `${[...new Set(after)].join(" ")} →` : "",
      sample.reviewed ? "✓" : "",
    ].filter(Boolean);
    const about = [
      sample.name,
      sample.genotype,
      sample.role,
      sample.why,
      sample.reviewed ? "Reviewed" : "",
    ].filter(Boolean);
    const tile = make(
      "button",
      {
        type: "button",
        class: "fl-tile",
        "data-id": sample.id,
        "aria-label": about.join(". "),
        title: `${about.join("\n")}\n\nClick to compare, double-click to open`,
      },
      make(
        "span",
        { class: "fl-tile-head" },
        make("strong", {}, sample.name),
        make(
          "span",
          { class: sample.reviewed ? "fl-done" : "" },
          mark.join(" "),
        ),
      ),
      sample.y.length
        ? make("canvas", { "aria-hidden": "true" })
        : make("span", { class: "fl-muted fl-none" }, "No trace"),
      odd
        ? make(
            "span",
            { class: "fl-why" },
            make("strong", {}, sample.genotype),
            make("span", {}, sample.why),
          )
        : null,
      !odd && sample.role
        ? make("span", { class: "fl-role fl-muted" }, sample.role)
        : null,
    );
    return tile;
  }

  // ---- choosing samples ---------------------------------------------------------

  pick(ids) {
    memory.picked = [...ids];
    this.closeForm();
    this.renderPicked();
    window.clearTimeout(this.opening);
    const show = () => {
      this.renderCompare();
      this.fitWindow();
      this.draw();
    };
    // Opening at once could put the panel under the second click of a double-click.
    if (this.el.compare.hidden && memory.picked.length)
      this.opening = window.setTimeout(() => {
        show();
        this.tileOf(memory.picked.at(-1))?.scrollIntoView({ block: "nearest" });
      }, 250);
    else show();
  }

  tileOf(id) {
    return [...this.el.groups.querySelectorAll(".fl-tile")].find(
      (tile) => tile.dataset.id === id,
    );
  }

  toggle(id, upTo) {
    const { picked } = memory;
    if (upTo && picked.length) {
      const ids = this.samples.map((s) => s.id);
      const ends = [ids.indexOf(picked[picked.length - 1]), ids.indexOf(id)];
      const run = ids.slice(Math.min(...ends), Math.max(...ends) + 1);
      this.pick(new Set([...picked, ...run]));
    } else if (picked.includes(id)) this.pick(picked.filter((p) => p !== id));
    else this.pick([...picked, id]);
  }

  unselect() {
    this.pick([]);
  }

  renderPicked() {
    for (const tile of this.el.groups.querySelectorAll(".fl-tile"))
      tile.setAttribute(
        "aria-pressed",
        String(memory.picked.includes(tile.dataset.id)),
      );
  }

  // ---- decisions ------------------------------------------------------------------

  /** Without alleles, every sample keeps the genotype it has. */
  decide(samples, alleles) {
    if (!samples.length) return;
    this.send("decide", {
      samples,
      marker: this.data.marker,
      ...(alleles ? { alleles } : {}),
    });
    this.unselect();
  }

  accept() {
    this.decide(memory.picked.filter((id) => this.byId.get(id).open));
  }

  noCall() {
    this.decide(memory.picked, []);
  }

  undo() {
    if (this.data.canUndo) this.send("undo");
  }

  openForm() {
    this.el.form.hidden = false;
    this.el.set.hidden = true;
    this.el.genotype.focus();
  }

  closeForm() {
    this.el.form.hidden = true;
    this.el.set.hidden = false;
    this.el.genotype.value = "";
    this.el.genotype.setCustomValidity("");
  }

  /** Typed as 202/205. One allele in a diploid is homozygous. */
  setGenotype() {
    const { ploidy, isList } = this.data;
    const { genotype } = this.el;
    const text = genotype.value.trim();
    let alleles = text.split(/[\s,/]+/).map(Number);
    if (alleles.length === 1 && ploidy === 2 && !isList)
      alleles = [...alleles, ...alleles];
    const fits = isList || alleles.length === ploidy;
    if (!fits || !alleles.every((a) => Number.isInteger(a) && a > 0)) {
      genotype.setCustomValidity(
        ploidy === 1 ? "Type one allele, such as 205" : "Type it like 202/205",
      );
      genotype.reportValidity();
      return;
    }
    this.decide(memory.picked, alleles);
  }

  // ---- comparing --------------------------------------------------------------------

  renderCompare() {
    const { el } = this;
    const chosen = memory.picked.map((id) => this.byId.get(id));
    el.compare.hidden = !chosen.length;
    if (!chosen.length) return;
    el.compare.classList.toggle("fl-over", prefs.over);
    el.picked.textContent = `${chosen.length} selected`;
    const open = chosen.filter((s) => s.open).length;
    el.accept.disabled = !open;
    el.accept.textContent = open
      ? open === 1
        ? `Accept ${chosen.find((s) => s.open).genotype}`
        : `Accept ${open}`
      : "Reviewed";
    el.genotype.placeholder = this.data.ploidy === 1 ? "205" : "202/205";
    el.genotypes.replaceChildren(
      ...this.data.groups
        .filter(
          (g) => !g.odd && g.samples[0].alleles.length && !this.data.isList,
        )
        .map((g) => make("option", { value: g.title })),
    );
    const named = prefs.over ? chosen.slice(0, MOST_NAMED) : chosen;
    el.names.replaceChildren(
      ...named.map((sample, i) => {
        const name = this.button(
          make("strong", {}, sample.name),
          () => this.open(sample.id),
          {
            class: "fl-name",
            title: `Open the trace of ${sample.name}`,
          },
        );
        name.append(` ${sample.genotype}`);
        name.style.color = this.color(i);
        return name;
      }),
      ...(chosen.length > named.length
        ? [make("span", {}, `and ${chosen.length - named.length} more`)]
        : []),
    );
  }

  color(i) {
    const color = COLORS[i % COLORS.length];
    return this.dark ? lighten(color) : color;
  }

  /** Go to one sample, at this marker. */
  open(sample) {
    this.send("go", { sample, marker: this.data.marker });
  }

  openOne() {
    this.open(memory.picked[0] ?? this.data.sample);
  }

  // ---- drawing ------------------------------------------------------------------------

  paintAll() {
    // Only what is on screen is drawn, the rest when it is scrolled to.
    this.watcher?.disconnect();
    this.tallest = Math.max(
      this.data.minHeight,
      ...this.samples.map((s) => this.top(s)),
    );
    this.watcher = new IntersectionObserver(
      (entries) => {
        for (const { target, isIntersecting } of entries) {
          if (!isIntersecting) continue;
          this.watcher.unobserve(target);
          this.paintTile(target);
        }
      },
      { root: this.el.groups, rootMargin: "200px" },
    );
    for (const canvas of this.el.groups.querySelectorAll("canvas"))
      this.watcher.observe(canvas);
    if (memory.picked.length) this.paintCompared();
  }

  paintTile(canvas) {
    const sample = this.byId.get(canvas.closest(".fl-tile").dataset.id);
    const { ctx, width, height } = this.prepare(canvas);
    this.paintBins(ctx, width, height);
    ctx.strokeStyle = this.dye(this.data.dye);
    ctx.lineWidth = 1.25;
    this.paintTrace(ctx, sample, width, 5, height - 2);
  }

  /** A trace between two heights in px. Anything taller is cut off at the top. */
  paintTrace(ctx, sample, width, roof, base) {
    const [from, to] = this.view;
    const top = prefs.same ? this.tallest : this.top(sample);
    const toX = (size) => ((size - from) / (to - from)) * width;
    const toY = (signal) =>
      base - (Math.min(signal, top * 1.03) / top) * (base - roof);
    ctx.lineJoin = "round";
    ctx.fillStyle = ctx.strokeStyle;
    for (const { name, x } of this.data.bins)
      if (sample.alleles.includes(name) && x >= from && x <= to)
        this.fillPeak(ctx, this.x, sample.y, x, toX, toY);
    this.drawLine(ctx, this.x, sample.y, toX, toY, from, to, width);
  }

  paintBins(ctx, width, height) {
    const [from, to] = this.view;
    const gap =
      this.data.bins.length > 1
        ? ((this.data.bins[1].x - this.data.bins[0].x) / (to - from)) * width
        : width;
    if (gap < 4) return; // they would be a gray area
    ctx.fillStyle = this.ink();
    ctx.globalAlpha = 0.09;
    for (const { x } of this.data.bins)
      if (x >= from && x <= to)
        ctx.fillRect(
          Math.round(((x - from) / (to - from)) * width),
          0,
          1,
          height,
        );
    ctx.globalAlpha = 1;
  }

  paintCompared() {
    const chosen = memory.picked.map((id) => this.byId.get(id));
    const { lanes, names, traces, axis } = this.el;
    const room = lanes.clientHeight;
    const lane = prefs.over ? room : Math.max(LANE, room / chosen.length);
    traces.style.height = `${prefs.over ? room : Math.floor(lane * chosen.length)}px`;
    for (const name of names.children)
      name.style.height = prefs.over ? "" : `${lane}px`;

    const { ctx, width, height } = this.prepare(traces);
    this.paintBins(ctx, width, height);
    ctx.lineWidth = 1.5;
    chosen.forEach((sample, i) => {
      const above = prefs.over ? 0 : i * lane;
      ctx.strokeStyle = this.color(i);
      this.paintTrace(ctx, sample, width, above + 8, above + lane - 3);
    });
    this.paintAxis(axis);
  }

  paintAxis(canvas) {
    const { ctx, width } = this.prepare(canvas);
    const [from, to] = this.view;
    let marks = this.data.bins.map(({ name, x }) => [x, String(name)]);
    if (!marks.length) {
      const step = niceStep(to - from, width / 90);
      marks = [];
      for (let s = Math.ceil(from / step) * step; s <= to; s += step)
        marks.push([s, String(Number(s.toFixed(2)))]);
    }
    ctx.font = `13px ${getComputedStyle(this.root).fontFamily}`;
    ctx.fillStyle = this.ink();
    ctx.globalAlpha = 0.8;
    ctx.textAlign = "center";
    let free = 0;
    for (const [size, label] of marks) {
      const x = ((size - from) / (to - from)) * width;
      const half = ctx.measureText(label).width / 2;
      if (x - half < free || x + half > width) continue;
      ctx.fillText(label, x, AXIS - 7);
      free = x + half + 12;
    }
  }

  // ---- events ---------------------------------------------------------------------------

  bind() {
    const { el } = this;
    for (const button of this.root.querySelectorAll("[data-do]"))
      this.listen(
        button,
        "click",
        () => this.data && this[button.dataset.do](),
      );
    for (const group of this.root.querySelectorAll("[data-pref]"))
      this.listen(group, "click", (event) => {
        const button = event.target.closest("button");
        if (button) this.prefer(group.dataset.pref, Boolean(button.value));
      });
    this.listen(el.marker, "change", () =>
      this.send("gallery", { marker: el.marker.value }),
    );
    this.listen(el.groups, "click", (event) => {
      const tile = event.target.closest(".fl-tile");
      if (tile) this.toggle(tile.dataset.id, event.shiftKey);
    });
    this.listen(el.groups, "dblclick", (event) => {
      const tile = event.target.closest(".fl-tile");
      if (tile) this.open(tile.dataset.id);
    });
    this.listen(el.groups, "scroll", () => {
      memory.scroll = el.groups.scrollTop;
    });
    this.listen(el.form, "submit", (event) => {
      event.preventDefault();
      this.setGenotype();
    });
    this.listen(el.genotype, "input", () => el.genotype.setCustomValidity(""));
    this.listen(document, "keydown", (event) => this.onKey(event));
    this.watchSize();
  }

  prefer(name, value) {
    prefs[name] = value;
    try {
      window.localStorage.setItem(PREFS_KEY, JSON.stringify(prefs));
    } catch {
      // Private windows may refuse storage.
    }
    this.renderToolbar();
    this.renderCompare();
    this.draw();
    if (name === "over") return;
    if (name === "all") this.renderGroups(); // the arrows depend on the range
    this.el.groups.scrollTop = memory.scroll;
  }

  fitWindow() {
    if (!this.root.isConnected) return;
    const height = this.roomBelow();
    this.root.style.height = `${height}px`;
    this.el.compare.style.height = `${clamp(height * 0.34, 220, 340)}px`;
  }

  onKey(event) {
    if (!this.data || event.repeat) return;
    if (event.ctrlKey || event.metaKey || event.altKey) return;
    if (document.querySelector('[data-testid="stDialog"]')) return;
    const key = event.key.toLowerCase();
    if (key === "escape" && !this.el.form.hidden) this.closeForm();
    else if (event.target.closest?.("input, textarea, select")) return;
    else if (key === "escape" && memory.picked.length) this.unselect();
    else if (key === "a" && memory.picked.length) this.accept();
    else if (key === "n" && memory.picked.length) this.noCall();
    else if (key === "u") this.undo();
    else return;
    event.preventDefault();
  }

  destroy() {
    this.watcher?.disconnect();
    window.clearTimeout(this.opening);
    super.destroy();
  }
}

export default mount(Gallery);
