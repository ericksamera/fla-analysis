// A trace as a figure for a paper: dark on white, whatever colors the app has.
//
// component.py puts this file after viewer.js, as one module. It adds to Viewer.

const FIGURE = { width: 900, height: 380, left: 78, right: 16, bottom: 58 };
const FIGURE_INK = "#1c1b19";
const FIGURE_FAINT = "#6b675e";
const FIGURE_DETAIL = 4; // points for each px, so that an SVG can be enlarged

Object.assign(Viewer.prototype, {
  /** What the trace shows now, as an SVG, and a name for the file. */
  figure() {
    const { sample, call, trace, markers, standard } = this.data;
    const { width, height, left, right, bottom } = FIGURE;
    const alleles = call ? this.chosen().join("/") || "no call" : "";
    const base = height - bottom;
    const lanes = call || standard || !trace.sized ? [] : this.lanes();
    const above = Math.max(0, ...lanes.map(({ lane }) => lane + 1)) * LANE;
    const roof = 62 + above; // for the name, the markers and a peak's label
    const [from, to] = this.view;
    const top = this.scaleTop() / this.gain;
    const toX = (size) =>
      left + ((size - from) / (to - from)) * (width - left - right);
    const toY = (signal) => base - (signal / top) * (base - roof);
    const color = (dye) =>
      this.data.dyes.find((d) => d.name === dye)?.color || FIGURE_INK;

    const lines = [];
    const marks = [];
    for (const dye of this.shownDyes()) {
      const y = trace.y[dye];
      if (!y) continue;
      const other = call && dye !== call.dye;
      if (call && !other)
        for (const { size } of this.pickedPeaks())
          lines.push(
            shape("path", {
              d: `${pathOf(peakPoints(trace.x, y, size), toX, toY)}Z`,
              fill: color(dye),
              "fill-opacity": 0.16,
            }),
          );
      lines.push(
        shape("path", {
          d: this.figureLine(trace.x, y, toX, toY),
          fill: "none",
          stroke: color(dye),
          "stroke-width": other ? 1 : 1.6,
          "stroke-opacity": other ? 0.5 : 1,
          "stroke-linejoin": "round",
        }),
      );
    }
    if (call) {
      for (const { allele, size, height: peak } of this.pickedPeaks()) {
        const y = Math.max(toY(peak), 58);
        if (size < from || size > to) continue;
        marks.push(
          shape("circle", {
            cx: toX(size),
            cy: y,
            r: 4,
            fill: color(call.dye),
          }),
          label(toX(size), y - 11, allele, { bold: true, size: 17 }),
        );
      }
    } else if (!standard) {
      const wide = (text) => text.length * 7.5;
      for (const peak of this.labeledPeaks(toX, toY, wide, roof - 6))
        marks.push(
          shape("rect", {
            x: peak.x - peak.half,
            y: peak.y - 12,
            width: peak.half * 2,
            height: 15,
            fill: "#ffffff",
            "fill-opacity": 0.88,
          }),
          label(peak.x, peak.y, peak.label, {
            color: color(peak.dye),
            size: 13,
          }),
        );
      for (const { marker, lane } of lanes) {
        const start = Math.max(toX(marker.low), left);
        const wide = Math.min(toX(marker.high), width - right) - start;
        const y = 38 + lane * LANE;
        marks.push(
          shape("rect", {
            x: start,
            y,
            width: wide,
            height: LANE - 3,
            fill: color(marker.dye),
            "fill-opacity": 0.16,
          }),
        );
        if (wide > marker.name.length * 7 + 5)
          marks.push(
            label(start + 5, y + 12, marker.name, {
              anchor: "start",
              color: color(marker.dye),
              size: 12,
            }),
          );
      }
    } else {
      let taken = 0; // where the last label in the lower row ends
      for (const { size, scan } of standard.labels) {
        if (scan === null || scan < from || scan > to) continue;
        const x = toX(scan);
        const lower = x - 13 > taken;
        if (lower) taken = x + 13;
        marks.push(label(x, lower ? 58 : 44, size, { size: 12 }));
      }
    }

    const step = niceStep(top, 5);
    const axes = [
      rule(left, base, width - right, base),
      rule(left, roof - 14, left, base),
    ];
    for (let h = 0; toY(h) >= roof - 14; h += step)
      axes.push(
        rule(left - 5, toY(h), left, toY(h)),
        label(left - 9, toY(h) + 5, whole(h), { anchor: "end" }),
      );
    let free = left - 20;
    for (const [size, text] of this.axisMarks(toX, (width - left) / 90)) {
      if (size < left || size > width - right) continue;
      axes.push(rule(size, base, size, base + 5));
      if (size - text.length * 4 < free + 8) continue;
      axes.push(label(size, base + 21, text));
      free = size + text.length * 4;
    }
    const unit = !trace.sized
      ? "Scan"
      : call && call.bins.length
        ? "Allele (bp)"
        : "Size (bp)";
    axes.push(
      label((left + width - right) / 2, height - 12, unit, { size: 15 }),
      shape(
        "g",
        { transform: `translate(18 ${(roof + base) / 2}) rotate(-90)` },
        label(0, 0, "Height (RFU)", { size: 15 }),
      ),
    );

    const area = { x: left, y: 0, width: width - left - right, height };
    const title = call
      ? `${sample.name}, ${call.marker}: ${alleles}`
      : standard
        ? `${sample.name}, ${standard.name}`
        : sample.name;
    const svg = shape(
      "svg",
      {
        width,
        height,
        viewBox: `0 0 ${width} ${height}`,
        "font-family": "Arial, Helvetica, sans-serif",
      },
      shape("rect", { width, height, fill: "#ffffff" }),
      shape("clipPath", { id: "area" }, shape("rect", area)),
      shape("g", { "clip-path": "url(#area)" }, ...lines),
      ...marks,
      ...axes,
      label(left, 24, title, { anchor: "start", bold: true, size: 17 }),
    );
    return {
      svg: new XMLSerializer().serializeToString(svg),
      name: [sample.name, call?.marker, alleles].filter(Boolean).join(" "),
    };
  },

  /** The line of a trace, for which drawLine only needs a place to put its points. */
  figureLine(x, y, toX, toY) {
    const points = [];
    const paper = {
      beginPath() {},
      lineTo: (px, py) => points.push(`${px / FIGURE_DETAIL} ${py.toFixed(1)}`),
      stroke() {},
    };
    const fine = (size) => Math.round(toX(size) * FIGURE_DETAIL);
    const width = FIGURE.width * FIGURE_DETAIL;
    this.drawLine(paper, x, y, fine, toY, ...this.view, width);
    return points.length ? `M${points.join("L")}` : "";
  },
});

function shape(tag, attributes, ...children) {
  const element = document.createElementNS("http://www.w3.org/2000/svg", tag);
  for (const [name, value] of Object.entries(attributes))
    element.setAttribute(
      name,
      typeof value === "number" ? Number(value.toFixed(2)) : value,
    );
  element.append(...children);
  return element;
}

const rule = (x1, y1, x2, y2) =>
  shape("line", { x1, y1, x2, y2, stroke: FIGURE_FAINT });

function label(x, y, text, look = {}) {
  const {
    anchor = "middle",
    bold = false,
    color = FIGURE_INK,
    size = 14,
  } = look;
  return shape(
    "text",
    {
      x,
      y,
      fill: color,
      "text-anchor": anchor,
      "font-size": size,
      "font-weight": bold ? 700 : 400,
    },
    String(text),
  );
}

const pathOf = (points, toX, toY) =>
  `M${points.map(([x, y]) => `${toX(x).toFixed(2)} ${toY(y).toFixed(1)}`).join("L")}`;
