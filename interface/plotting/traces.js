// One marker in a few samples, one above the other, drawn like the trace viewer.

const TRACES = { left: 62, right: 10, row: 182, gap: 16, top: 48, axis: 44 };

class TracesPlot extends Plot {
  about() {
    return `Traces of ${this.data.rows.map((row) => row.title).join(" and ")}`;
  }

  build(look, width) {
    const { rows, bins, range, minHeight } = this.data;
    const { left, right, row, gap, top, axis } = TRACES;
    const [low, high] = range;
    const color = look.dark ? this.data.onDark : this.data.color;
    const toX = (size) =>
      left + ((size - low) / (high - low)) * (width - left - right);
    const faint = { color: look.faint, size: 13 };
    const nodes = [];
    const last = rows.length * row - gap;
    this.rows = rows.map(({ title, x, y, peaks }, i) => {
      const roof = i * row + top;
      const base = (i + 1) * row - gap;
      const tallest = Math.max(minHeight, ...y);
      const toY = (h) => base - (Math.max(0, h) / tallest) * (base - roof);
      nodes.push(
        label(0, i * row + 18, fitted(title, 14, width, look.font), {
          anchor: "start",
          bold: true,
          color: look.ink,
        }),
      );
      for (const bin of bins)
        nodes.push(
          shape("line", {
            x1: toX(bin.x),
            y1: roof - 6,
            x2: toX(bin.x),
            y2: base,
            stroke: look.grid,
          }),
        );
      for (const h of ticks(0, tallest, 3))
        nodes.push(
          label(left - 8, toY(h) + 4.5, whole(h), { ...faint, anchor: "end" }),
        );
      for (const peak of peaks)
        if (x.length)
          nodes.push(
            shape("path", {
              d: `${pathOf(peakPoints(x, y, peak.x), toX, toY)}Z`,
              fill: color,
              "fill-opacity": PEAK_FILL,
            }),
          );
      if (x.length)
        nodes.push(
          shape("path", {
            d: pathOf(
              x.map((size, j) => [size, y[j]]),
              toX,
              toY,
            ),
            fill: "none",
            stroke: color,
            "stroke-width": 1.5,
            "stroke-linejoin": "round",
          }),
        );
      nodes.push(
        shape("line", {
          x1: left,
          y1: base,
          x2: width - right,
          y2: base,
          stroke: look.line,
        }),
        ...peaks.map((peak, j) => {
          // Two names side by side lean away from each other.
          const close = (other) =>
            other && Math.abs(toX(other.x) - toX(peak.x)) < 30;
          const anchor = close(peaks[j + 1])
            ? "end"
            : close(peaks[j - 1])
              ? "start"
              : "middle";
          const by = { end: 3, start: -3, middle: 0 }[anchor];
          return label(toX(peak.x) + by, toY(peak.height) - 7, peak.name, {
            anchor,
            bold: true,
            color: look.ink,
          });
        }),
      );
      return { x, y, base, roof, toY };
    });
    let named = -Infinity;
    const marks = bins.length
      ? bins.map(({ name, x }) => [toX(x), name])
      : ticks(low, high, width / 90).map((size) => [toX(size), size]);
    for (const [x, name] of marks) {
      const half = wide(name, 13, look.font) / 2;
      if (x < left || x > width - right || x - half < named + 7) continue;
      nodes.push(label(x, last + 18, name, faint));
      named = x + half;
    }
    nodes.push(
      label(
        (left + width - right) / 2,
        last + 37,
        bins.length ? "Allele (bp)" : "Size (bp)",
        { color: look.ink },
      ),
    );
    this.toX = toX;
    this.guide = shape("line", {
      y1: top - 6,
      y2: last,
      stroke: look.faint,
      "stroke-dasharray": "3 3",
      visibility: "hidden",
    });
    nodes.push(this.guide);
    return { nodes, height: last + axis };
  }

  /** A line at the same size in every trace. */
  mark() {
    const { guide, hover } = this;
    guide.setAttribute("visibility", hover ? "visible" : "hidden");
    if (!hover) return;
    guide.setAttribute("x1", hover.x);
    guide.setAttribute("x2", hover.x);
  }

  find(x, y) {
    const row = this.rows.find((r) => y <= r.base) ?? this.rows.at(-1);
    const [low, high] = this.data.range;
    const { left, right } = TRACES;
    if (x < left || x > this.width - right || !row?.x.length) return null;
    const size =
      low + ((x - left) / (this.width - left - right)) * (high - low);
    const i = Math.min(firstAt(row.x, size), row.x.length - 1);
    return { x: this.toX(row.x[i]), y: row.toY(row.y[i]), size, row, i };
  }

  opens() {
    return false;
  }

  cardParts({ row, i }) {
    return [
      make(
        "span",
        { class: "fl-num" },
        `${row.x[i].toFixed(1)}${NO_BREAK}bp, height${NO_BREAK}${whole(Math.max(0, row.y[i]))}`,
      ),
    ];
  }
}
