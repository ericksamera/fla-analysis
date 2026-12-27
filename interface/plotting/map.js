// Samples or populations as points: those that are alike are close together.

const MAP = { height: 470, left: 66, right: 16, top: 14, bottom: 54 };

class MapPlot extends Plot {
  about() {
    const what = this.data.ofSamples ? "samples" : "populations";
    return `Map of ${this.data.samples.length} ${what}. Use the arrow keys to go through them.`;
  }

  hint() {
    return "Click a sample to open its traces, or drag around several to compare them.";
  }

  build(look, width) {
    const { places, axes, samples, ofSamples } = this.data;
    const { height, left, right, top, bottom } = MAP;
    const base = height - bottom;
    const range = (values) => {
      const low = Math.min(...values);
      const high = Math.max(...values);
      const pad = (high - low) * 0.06 || 0.5;
      return [low - pad, high + pad];
    };
    const [x0, x1] = range(places.map((p) => p.x));
    const [y0, y1] = range(places.map((p) => p.y));
    const toX = (v) => left + ((v - x0) / (x1 - x0)) * (width - left - right);
    const toY = (v) => base - ((v - y0) / (y1 - y0)) * (base - top);
    const line = (a, b, c, d) =>
      shape("line", { x1: a, y1: b, x2: c, y2: d, stroke: look.grid });
    const faint = { color: look.faint, size: 13 };
    const nodes = [];
    for (const v of ticks(x0, x1, Math.max(3, width / 90)))
      nodes.push(
        line(toX(v), top, toX(v), base),
        label(toX(v), base + 18, v, faint),
      );
    for (const v of ticks(y0, y1, 8))
      nodes.push(
        line(left, toY(v), width - right, toY(v)),
        label(left - 8, toY(v) + 4.5, v, { ...faint, anchor: "end" }),
      );
    nodes.push(
      label((left + width - right) / 2, height - 9, axes[0], {
        color: look.ink,
      }),
      shape(
        "g",
        { transform: `translate(15 ${(top + base) / 2}) rotate(-90)` },
        label(0, 0, axes[1] ?? "", { color: look.ink }),
      ),
    );
    this.items = [];
    this.spots = [];
    for (const place of places) {
      const x = toX(place.x);
      const y = toY(place.y);
      const groups = new Map();
      for (const i of place.samples) {
        const { group } = samples[i];
        groups.set(group, [...(groups.get(group) ?? []), i]);
      }
      let largest = 0;
      for (const [name, who] of groups) {
        const { color, symbol } = this.groupLook(name, look);
        // The area grows with the number of samples, up to a point.
        const r = Math.min(15, 5 * Math.sqrt(who.length));
        largest = Math.max(largest, r);
        const node = shape("path", {
          d: symbolPath(symbol, x, y, r),
          fill: color,
          stroke: look.back,
        });
        nodes.push(node);
        this.spots.push({ node, place, ids: who.map((i) => samples[i].id) });
        if (ofSamples) continue;
        const text = samples[who[0]].name;
        const half = wide(text, 14, look.font) / 2;
        const middle = clamp(x, left + half, width - right - half);
        nodes.push(
          label(middle, y < 34 ? y + 22 : y - 12, text, { color: look.ink }),
        );
      }
      this.items.push({ x, y, r: largest, place, samples: place.samples });
    }
    this.box = shape("rect", { class: "fl-box", visibility: "hidden" });
    nodes.push(this.box);
    return { nodes, height };
  }

  mark() {
    const lit = new Set(this.chosen());
    const { ink, back } = this.look();
    for (const { node, place, ids } of this.spots) {
      const here = this.hover?.place === place;
      const on = ids.some((id) => lit.has(id));
      node.setAttribute("opacity", lit.size && !on && !here ? FADED : 0.92);
      node.setAttribute("stroke", here || on ? ink : back);
      node.setAttribute("stroke-width", here ? 2 : 1);
    }
  }

  find(x, y) {
    return this.nearest(this.items, x, y);
  }

  click(item) {
    if (!this.data.ofSamples) return;
    const ids = (item?.samples ?? []).map((i) => this.data.samples[i].id);
    // Several samples in one place can only be compared.
    if (ids.length === 1) this.send("open", { sample: ids[0] });
    else this.pick(ids);
  }

  drag([ax, ay], [bx, by]) {
    if (!this.data.ofSamples) return;
    this.dragged = true;
    const [left, right] = [Math.min(ax, bx), Math.max(ax, bx)];
    const [top, bottom] = [Math.min(ay, by), Math.max(ay, by)];
    const box = { x: left, y: top, width: right - left, height: bottom - top };
    for (const [name, value] of Object.entries(box))
      this.box.setAttribute(name, value);
    this.box.setAttribute("visibility", "visible");
    const inside = this.items.filter(
      ({ x, y }) => x > left && x < right && y > top && y < bottom,
    );
    this.hover = null;
    this.pick(
      inside.flatMap((item) =>
        item.samples.map((i) => this.data.samples[i].id),
      ),
    );
  }

  drop() {
    this.box.setAttribute("visibility", "hidden");
  }
}
