// Parts of an SVG, for figures to save and for the plots.
//
// component.py puts this file after shared.js.

// Dark on white, whatever colors the app has.
const PAPER = {
  ink: "#1c1b19",
  faint: "#6b675e",
  grid: "#e9e7e1",
  line: "#858994",
  back: "#ffffff",
  font: "Arial, Helvetica, sans-serif",
};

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
  shape("line", { x1, y1, x2, y2, stroke: PAPER.faint });

function label(x, y, text, look = {}) {
  const {
    anchor = "middle",
    bold = false,
    color = PAPER.ink,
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

/** A whole figure on white, as text to save. */
function wholeFigure(width, height, ...children) {
  const svg = shape(
    "svg",
    {
      width,
      height,
      viewBox: `0 0 ${width} ${height}`,
      "font-family": PAPER.font,
    },
    shape("rect", { width, height, fill: PAPER.back }),
    ...children,
  );
  return new XMLSerializer().serializeToString(svg);
}
