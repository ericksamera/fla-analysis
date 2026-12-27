// What all plots have in common: the legend, what is chosen, the card, and saving.
//
// component.py puts this file after shared.js, save.js and svg.js of the viewer, and
// the other files of this folder after it, as one module. A plot of its own kind has
//   build(look, width)  its shapes and height, in the colors of `look`
//   mark()              what stands out now, on the shapes from the last `build`
//   find(x, y)          the item there, or null
//   click(item)         what a click on it does; null is a click beside everything

const PAPER_WIDTH = 900;
const LEGEND_ROW = 26;
const REACH = 14; // px from an item that still count as on it
const DRAG = 6; // px, less is a click
const MOST_NAMES = 6;
const FADED = 0.22;
const NO_BREAK = "\u00a0";

const measure = document.createElement("canvas").getContext("2d");

/** The width of a text in px. */
function wide(text, size, font = PAPER.font) {
  measure.font = `${size}px ${font}`;
  return measure.measureText(text).width;
}

/** A name that fits, with dots if it had to be cut. */
function fitted(text, size, room, font) {
  if (wide(text, size, font) <= room) return text;
  let end = text.length;
  while (end > 1 && wide(`${text.slice(0, end)}…`, size, font) > room) end--;
  return `${text.slice(0, end)}…`;
}

/** Round values from low to high: about as many as wanted, and three if possible. */
function ticks(low, high, most) {
  let found = [];
  for (
    let wanted = most;
    found.length < 3 && wanted <= 3 * most;
    wanted *= 1.4
  ) {
    const step = niceStep(high - low, wanted);
    found = [];
    for (
      let i = Math.ceil(low / step - 1e-9);
      i * step <= high + step * 1e-9;
      i++
    )
      found.push(Number((i * step).toPrecision(10)));
  }
  return found;
}

/** A group's symbol around a point, about as large as a circle of this radius. */
function symbolPath(kind, x, y, r) {
  const through = (...points) =>
    `M${points.map(([dx, dy]) => `${(x + dx * r).toFixed(1)} ${(y + dy * r).toFixed(1)}`).join("L")}Z`;
  if (kind === "square")
    return through([-0.9, -0.9], [0.9, -0.9], [0.9, 0.9], [-0.9, 0.9]);
  if (kind === "diamond")
    return through([0, -1.3], [1.3, 0], [0, 1.3], [-1.3, 0]);
  if (kind === "triangle") return through([0, -1.25], [1.2, 0.9], [-1.2, 0.9]);
  if (kind === "cross") {
    const corners = [
      [0, -0.45],
      [0.75, -1.2],
      [1.2, -0.75],
    ];
    const turned = [0, 1, 2, 3].flatMap((quarter) =>
      corners.map((corner) => {
        let [dx, dy] = corner;
        for (let i = 0; i < quarter; i++) [dx, dy] = [-dy, dx];
        return [dx, dy];
      }),
    );
    return through(...turned);
  }
  const across = (2 * r).toFixed(1);
  return `M${(x - r).toFixed(1)} ${y.toFixed(1)}a${r} ${r} 0 1 0 ${across} 0a${r} ${r} 0 1 0 -${across} 0Z`;
}

class Plot extends Screen {
  constructor(parent) {
    super(
      parent,
      `<div class="fl-top">
        <div class="fl-legend"></div>
        <div class="fl-anchor">
          <button type="button" class="fl-btn" data-export aria-haspopup="menu"
            >Export figure</button>
          <div class="fl-menu fl-save" role="menu"></div>
        </div>
      </div>
      <div class="fl-plot">
        <div class="fl-picture" tabindex="0" role="img"></div>
        <div class="fl-card" role="status" hidden></div>
      </div>
      <div class="fl-chosen" aria-live="polite" hidden></div>`,
    );
    const part = (name) => this.root.querySelector(name);
    this.legend = part(".fl-legend");
    this.saving = part(".fl-anchor");
    this.picture = part(".fl-picture");
    this.card = part(".fl-card");
    this.bar = part(".fl-chosen");
    this.items = [];
    this.hover = null; // the item under the pointer
    this.group = ""; // the one chosen in the legend
    this.picked = []; // ids of samples
    this.from = null; // where dragging started
    this.stops.push(
      figureMenu(part("[data-export]"), part(".fl-menu"), () => ({
        svg: this.figure(),
        name: this.data.file,
      })),
    );
    const on = (type, run) => this.listen(this.picture, type, run);
    on("pointermove", (event) => this.move(event));
    on("pointerdown", (event) => this.press(event));
    on("pointerup", (event) => this.lift(event));
    on("pointercancel", () => this.leave());
    on("pointerleave", () => this.leave());
    on("keydown", (event) => this.key(event));
    this.observer = new ResizeObserver(() => {
      if (this.root.clientWidth !== this.width) this.draw();
    });
    this.observer.observe(this.root);
  }

  update(data, trigger) {
    this.receive(trigger);
    this.data = data;
    this.hover = null;
    this.from = null;
    const known = new Set((data.samples ?? []).map((sample) => sample.id));
    this.picked = this.picked.filter((id) => known.has(id));
    if (!(data.groups ?? []).some(({ name }) => name === this.group))
      this.group = "";
    this.saving.hidden = !data.file;
    this.legend.replaceChildren(...this.legendParts());
    this.root.querySelector(".fl-top").hidden =
      this.saving.hidden && !this.legend.childElementCount;
    this.paintAll();
  }

  // ---- drawing ------------------------------------------------------------------

  /** The colors on screen. `PAPER` has the same names. */
  look() {
    const dark = this.dark;
    return {
      ink: this.ink(),
      faint: dark ? "#a8a49a" : PAPER.faint,
      grid: dark ? "#35332e" : PAPER.grid,
      line: dark ? "#8f8b81" : PAPER.line,
      back: this.ink("--st-background-color", "#ffffff"),
      font: this.ink("--st-font", PAPER.font),
      dark,
    };
  }

  paintAll() {
    this.width = this.root.clientWidth;
    if (!this.width) return;
    const { nodes, height } = this.build(this.look(), this.width);
    this.picture.replaceChildren(
      shape("svg", { width: this.width, height }, ...nodes),
    );
    this.picture.setAttribute("aria-label", this.about());
    this.refresh();
  }

  /** Show what is under the pointer and what is chosen, without drawing again. */
  refresh() {
    this.mark();
    this.showCard();
    this.showChosen();
  }

  /** The same plot for a paper. */
  figure() {
    const rows = this.paperLegend();
    const top = rows.length * LEGEND_ROW + (rows.length ? 14 : 0);
    const { nodes, height } = this.build(PAPER, PAPER_WIDTH);
    const svg = wholeFigure(
      PAPER_WIDTH,
      height + top,
      ...rows.flat(),
      shape("g", { transform: `translate(0 ${top})` }, ...nodes),
    );
    this.paintAll(); // `mark` needs the shapes on screen
    return svg;
  }

  /** Each group's symbol and name, in as many rows as they need. */
  paperLegend() {
    const rows = [];
    let x = PAPER_WIDTH;
    for (const { name, color, symbol } of this.shownGroups()) {
      const room = 40 + wide(name, 14);
      if (x + room > PAPER_WIDTH - 10) {
        rows.push([]);
        x = 24;
      }
      const y = 20 + (rows.length - 1) * LEGEND_ROW;
      rows
        .at(-1)
        .push(
          shape("path", { d: symbolPath(symbol, x, y, 5), fill: color }),
          label(x + 11, y + 5, name, { anchor: "start" }),
        );
      x += room;
    }
    return rows;
  }

  // ---- groups and samples -------------------------------------------------------

  /** Those in the legend: none if there is nothing to tell apart. */
  shownGroups() {
    const { groups = [], samples = [], ofSamples } = this.data;
    return ofSamples && groups.length > 1 && groups.length < samples.length
      ? groups
      : [];
  }

  groupLook(name, look) {
    const group = this.data.groups.find((g) => g.name === name);
    return { ...group, color: look.dark ? group.onDark : group.color };
  }

  legendParts() {
    return this.shownGroups().map((group) => {
      const { color, symbol, name } = this.groupLook(group.name, {
        dark: this.dark,
      });
      return make(
        "button",
        {
          type: "button",
          class: "fl-group",
          "aria-pressed": String(name === this.group),
          title: `Show only ${name}`,
          onclick: () => this.showGroup(name),
        },
        this.swatch(symbol, color),
        name,
      );
    });
  }

  swatch(symbol, color) {
    return shape(
      "svg",
      { width: 14, height: 14, "aria-hidden": "true" },
      shape("path", { d: symbolPath(symbol, 7, 7, 5), fill: color }),
    );
  }

  showGroup(name) {
    this.group = this.group === name ? "" : name;
    this.picked = [];
    this.pressLegend();
    this.refresh();
  }

  pressLegend() {
    for (const button of this.legend.querySelectorAll(".fl-group"))
      button.setAttribute(
        "aria-pressed",
        String(button.textContent === this.group),
      );
  }

  /** Choose these samples, or none. */
  pick(ids) {
    this.group = "";
    this.picked = ids;
    this.pressLegend();
    this.refresh();
  }

  /** The samples that stand out now, by id. Empty if all look the same. */
  chosen() {
    const { samples = [] } = this.data;
    if (this.group)
      return samples.filter((s) => s.group === this.group).map((s) => s.id);
    return this.picked;
  }

  showChosen() {
    this.bar.hidden = !this.data.ofSamples;
    if (this.bar.hidden) return;
    const ids = this.chosen();
    const now = ids.join("\n") + this.note(ids);
    if (this.bar.childElementCount && now === this.bar.now) return;
    this.bar.now = now;
    if (!ids.length) {
      this.bar.replaceChildren(
        make("span", { class: "fl-muted" }, this.hint()),
      );
      return;
    }
    const names = new Map(this.data.samples.map((s) => [s.id, s.name]));
    const more = ids.length - MOST_NAMES;
    const listed = ids.slice(0, MOST_NAMES).map((id) => names.get(id));
    const compare = this.button(
      ids.length > 1 ? "Compare traces" : "Open traces",
      () =>
        ids.length > 1
          ? this.send("compare", { samples: ids })
          : this.send("open", { sample: ids[0] }),
    );
    this.bar.replaceChildren(
      make(
        "strong",
        {},
        `${ids.length} sample${ids.length > 1 ? "s" : ""}${this.note(ids)}`,
      ),
      make(
        "span",
        { class: "fl-names" },
        listed.join(", ") + (more > 0 ? ` and ${more} more` : ""),
      ),
      compare,
      this.button("Clear", () => this.pick([])),
    );
  }

  /** More about the chosen samples, after how many there are. */
  note() {
    return "";
  }

  // ---- the card -----------------------------------------------------------------

  /** What a card says about an item, or nothing. */
  cardParts(item) {
    if (!this.data.ofSamples || !item?.samples) return null;
    const { samples, markers } = this.data;
    const here = item.samples.map((i) => samples[i]);
    const look = { dark: this.dark };
    const groups = [...new Set(here.map((s) => s.group))].sort();
    const parts = groups.flatMap((name) => {
      const own = here.filter((s) => s.group === name).map((s) => s.name);
      const more = own.length - MOST_NAMES;
      const { color, symbol } = this.groupLook(name, look);
      const about = make("div", { class: "fl-of" }, this.swatch(symbol, color));
      about.style.color = color;
      about.append(own.length > 1 ? `${name}, ${own.length} samples` : name);
      return [
        make(
          "strong",
          {},
          own.slice(0, MOST_NAMES).join(", ") +
            (more > 0 ? ` and ${more} more` : ""),
        ),
        this.data.groups.length > 1 ? about : null,
      ];
    });
    const [first, ...others] = here;
    if (others.every((s) => same(s.genotype, first.genotype)))
      parts.push(
        make(
          "div",
          { class: "fl-genotype" },
          ...markers.flatMap((marker, i) => [
            make("span", { class: "fl-muted" }, marker),
            make("span", { class: "fl-num" }, first.genotype[i] || "no call"),
          ]),
        ),
      );
    return parts.filter(Boolean);
  }

  showCard() {
    const item = this.from ? null : this.hover;
    const parts = item && this.cardParts(item);
    this.card.hidden = !parts;
    if (!parts) return;
    if (this.card.item !== item || !this.card.childElementCount) {
      this.card.replaceChildren(...parts);
      this.card.item = item;
    }
    // Beside the item, on the side with more room, and never outside the plot.
    const { offsetWidth: w, offsetHeight: h } = this.card;
    const right = item.x < this.width - w - 22 || item.x < w + 22;
    const left = right ? item.x + 16 : item.x - w - 16;
    const top = clamp(
      item.y - h / 2,
      0,
      Math.max(0, this.picture.clientHeight - h),
    );
    this.card.style.left = `${clamp(left, 0, Math.max(0, this.width - w))}px`;
    this.card.style.top = `${top}px`;
  }

  // ---- pointer and keys ---------------------------------------------------------

  /** The item closest to a point, if any is close enough. */
  nearest(items, x, y, reach = REACH) {
    let found = null;
    let least = reach;
    for (const item of items) {
      const far = Math.hypot(item.x - x, item.y - y) - (item.r ?? 0);
      if (far < least) {
        least = far;
        found = item;
      }
    }
    return found;
  }

  at(event) {
    const box = this.picture.getBoundingClientRect();
    return [event.clientX - box.left, event.clientY - box.top];
  }

  point(item) {
    if (item === this.hover) return;
    this.hover = item;
    this.picture.style.cursor = item && this.opens(item) ? "pointer" : "";
    this.refresh();
  }

  /** Whether a click on this item does something. */
  opens() {
    return Boolean(this.data.ofSamples);
  }

  move(event) {
    const at = this.at(event);
    if (
      this.from &&
      Math.hypot(at[0] - this.from[0], at[1] - this.from[1]) > DRAG
    )
      this.drag(this.from, at);
    if (!this.from) this.point(this.find(...at));
  }

  press(event) {
    if (event.button) return;
    this.from = this.at(event);
    this.dragged = false;
    this.picture.setPointerCapture(event.pointerId);
  }

  lift(event) {
    if (!this.from) return;
    this.from = null;
    const at = this.at(event);
    if (this.dragged) this.drop();
    else this.click(this.find(...at));
    if (this.trigger) this.point(this.find(...at));
  }

  leave() {
    if (this.from && this.dragged) this.drop();
    this.from = null;
    this.point(null);
  }

  drag() {}
  drop() {}
  click() {}

  key(event) {
    const by = { ArrowRight: 1, ArrowDown: 1, ArrowLeft: -1, ArrowUp: -1 };
    const items = this.items;
    if (event.key in by && items.length) {
      const now = items.indexOf(this.hover);
      const next = now < 0 ? 0 : now + by[event.key] + items.length;
      this.point(items[next % items.length]);
    } else if (event.key === "Enter" && this.hover) this.click(this.hover);
    else if (event.key === "Escape") {
      this.point(null);
      this.pick([]);
    } else return;
    event.preventDefault();
  }
}
