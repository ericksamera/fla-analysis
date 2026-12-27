// Every peak of a marker in all samples, over its bins.

const BINS = { height: 372, left: 74, right: 10, top: 34, bottom: 52 };
const STATES = [
  ["called", "circle", "Called"],
  ["check", "diamond", "To check"],
  ["other", "circle", "Not called"],
];
const NOT_CALLED = "#8b877d";
const SMALL = { width: 214, height: 84, base: 80 };

class BinsPlot extends Plot {
  constructor(parent) {
    super(parent);
    this.whole = false;
  }

  about() {
    return `Heights of ${this.data.peaks.length} peaks by size. Use the arrow keys to go through them.`;
  }

  view() {
    const { usual, range } = this.data;
    return usual && !this.whole ? usual : range;
  }

  colorOf(state, look) {
    if (state === "other") return NOT_CALLED;
    if (state === "check") return this.data.unsure;
    return look.dark ? this.data.onDark : this.data.color;
  }

  legendParts() {
    const look = { dark: this.dark };
    const parts = STATES.map(([state, symbol, text]) =>
      make(
        "span",
        { class: "fl-group" },
        this.swatch(symbol, this.colorOf(state, look)),
        text,
      ),
    );
    if (!this.data.usual) return parts;
    parts.push(make("span", { class: "fl-spacer" }));
    const far = this.outside();
    if (far.length && !this.whole)
      parts.push(
        make(
          "button",
          {
            type: "button",
            class: "fl-outside",
            title: "Show the whole range",
            onclick: () => this.show(true),
          },
          `${this.outsideText(far)} →`,
        ),
      );
    const choice = (text, whole) =>
      make(
        "button",
        {
          type: "button",
          "aria-pressed": String(this.whole === whole),
          onclick: () => this.show(whole),
        },
        text,
      );
    parts.push(
      make(
        "div",
        { class: "fl-seg", role: "group", "aria-label": "Sizes shown" },
        choice("Usual alleles", false),
        choice("Whole range", true),
      ),
    );
    return parts;
  }

  show(whole) {
    this.whole = whole;
    this.hover = null;
    this.legend.replaceChildren(...this.legendParts());
    this.paintAll();
  }

  /** Called alleles that the usual view leaves out. */
  outside() {
    const [low, high] = this.data.usual;
    return this.data.peaks.filter(
      (p) => p.state !== "other" && (p.x < low || p.x > high),
    );
  }

  outsideText(far) {
    const alleles = [...new Set(far.map((p) => p.allele))].sort(
      (a, b) => a - b,
    );
    const who = new Set(far.map((p) => p.sample));
    const where =
      who.size === 1
        ? this.data.samples[far[0].sample].name
        : `${who.size} samples`;
    const more = alleles.length - 3;
    const named = alleles.slice(0, 3).join(", ");
    return `${named}${more > 0 ? ` and ${more} more` : ""} in ${where}`;
  }

  build(look, width) {
    const { peaks, bins, reach } = this.data;
    const { height, left, right, top, bottom } = BINS;
    const base = height - bottom;
    const [low, high] = this.view();
    const shown = peaks.filter((p) => p.x >= low && p.x <= high);
    const tallest = Math.max(1, ...shown.map((p) => p.height)) * 1.06;
    const toX = (size) =>
      left + ((size - low) / (high - low)) * (width - left - right);
    const toY = (h) => base - (h / tallest) * (base - top);
    const faint = { color: look.faint, size: 13 };
    const nodes = [];
    for (const h of ticks(0, tallest, 5))
      nodes.push(
        shape("line", {
          x1: left,
          y1: toY(h),
          x2: width - right,
          y2: toY(h),
          stroke: look.grid,
        }),
        label(left - 8, toY(h) + 4.5, whole(h), { ...faint, anchor: "end" }),
      );
    this.bands = [];
    let named = -Infinity; // where the last label under the plot ends
    let counted = -Infinity;
    for (const { name, x, samples } of bins) {
      const from = Math.max(left, toX(x - reach));
      const to = Math.min(width - right, toX(x + reach));
      const middle = toX(x);
      if (to <= from || middle < left || middle > width - right) continue;
      const node = shape("rect", {
        x: from,
        y: top,
        width: to - from,
        height: base - top,
        rx: 2,
        fill: samples ? this.colorOf("called", look) : NOT_CALLED,
        "fill-opacity": samples ? 0.13 : 0.08,
      });
      nodes.push(node);
      this.bands.push({ node, name, samples });
      const half = wide(name, 13, look.font) / 2;
      if (middle - half > named + 7) {
        nodes.push(label(middle, base + 18, name, faint));
        named = middle + half;
      }
      const room = wide(samples, 13, look.font) / 2;
      if (samples && middle - room > counted + 2) {
        nodes.push(
          label(middle, top - 9, samples, { ...faint, color: look.ink }),
        );
        counted = middle + room;
      }
    }
    if (bins.length)
      nodes.push(label(4, top - 9, "Samples", { ...faint, anchor: "start" }));
    else
      for (const size of ticks(low, high, width / 90))
        nodes.push(label(toX(size), base + 18, size, faint));
    nodes.push(
      shape("line", {
        x1: left,
        y1: base,
        x2: width - right,
        y2: base,
        stroke: look.line,
      }),
      label(
        (left + width - right) / 2,
        height - 8,
        bins.length ? "Allele" : "Size (bp)",
        { color: look.ink },
      ),
      shape(
        "g",
        { transform: `translate(14 ${(top + base) / 2}) rotate(-90)` },
        label(0, 0, "Height", { color: look.ink }),
      ),
    );
    // Those not called first, so that they never cover an allele.
    const order = ["other", "called", "check"];
    this.items = [...shown]
      .sort((a, b) => order.indexOf(a.state) - order.indexOf(b.state))
      .map((peak) => {
        const x = toX(peak.x);
        const y = toY(peak.height);
        const symbol = peak.state === "check" ? "diamond" : "circle";
        const r = peak.state === "other" ? 3 : 5;
        const node = shape("path", {
          d: symbolPath(symbol, x, y, r),
          fill: this.colorOf(peak.state, look),
          stroke: look.back,
        });
        nodes.push(node);
        return { peak, node, x, y };
      });
    return { nodes, height };
  }

  mark() {
    const now = this.hover?.peak;
    const { ink, back } = this.look();
    for (const { peak, node } of this.items) {
      const own = now && peak.sample === now.sample;
      const called = peak.state !== "other";
      const alpha = !now ? (called ? 0.85 : 0.6) : own ? 1 : FADED;
      node.setAttribute("opacity", alpha);
      node.setAttribute("stroke", own && (called || peak === now) ? ink : back);
      node.setAttribute("stroke-width", peak === now ? 2 : 1);
    }
    for (const { node, name, samples } of this.bands) {
      const own = now && now.allele === name;
      node.setAttribute("fill-opacity", own ? 0.28 : samples ? 0.13 : 0.08);
    }
  }

  find(x, y) {
    return this.nearest(this.items, x, y);
  }

  opens() {
    return true;
  }

  click(item) {
    if (item)
      this.send("open", { sample: this.data.samples[item.peak.sample].id });
  }

  cardParts({ peak }) {
    const sample = this.data.samples[peak.sample];
    const what =
      peak.state === "other"
        ? `Not called, ${peak.x.toFixed(1)} bp`
        : `Allele ${peak.allele}, ${peak.x.toFixed(1)} bp`;
    return [
      make("strong", {}, sample.name),
      make("div", { class: "fl-num" }, sample.genotype),
      ...(sample.y.length ? [this.smallTrace(sample, peak)] : []),
      make(
        "div",
        { class: "fl-muted fl-num" },
        `${what}, height ${whole(peak.height)}`,
      ),
    ];
  }

  /** The sample's trace, with a dot on each called peak and on this one. */
  smallTrace(sample, now) {
    const { width, height, base } = SMALL;
    const { y, from, to } = sample;
    const own = this.data.peaks.filter(
      (p) =>
        this.data.samples[p.sample] === sample &&
        (p.state !== "other" || p === now) &&
        p.x >= from &&
        p.x <= to,
    );
    const top = Math.max(1, ...y, ...own.map((p) => p.height));
    const toX = (size) => ((size - from) / (to - from || 1)) * width;
    const toY = (h) => base - (h / top) * (base - 8);
    const step = width / Math.max(1, y.length - 1);
    const points = y.map(
      (h, i) => `${(i * step).toFixed(1)} ${toY(h).toFixed(1)}`,
    );
    const color = this.colorOf("called", { dark: this.dark });
    return shape(
      "svg",
      { width, height, "aria-hidden": "true" },
      shape("path", {
        d: `M0 ${base}L${points.join("L")}L${width} ${base}Z`,
        fill: color,
        "fill-opacity": 0.18,
        stroke: color,
        "stroke-width": 1.4,
        "stroke-linejoin": "round",
      }),
      ...own.map((p) =>
        shape("circle", {
          cx: clamp(toX(p.x), 4, width - 4),
          cy: toY(p.height),
          r: p === now ? 4.5 : 3,
          fill: this.colorOf(p.state, { dark: this.dark }),
          stroke: p === now ? this.ink() : "none",
          "stroke-width": 1.5,
        }),
      ),
    );
  }
}
