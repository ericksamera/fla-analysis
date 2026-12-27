// A tree from left to right. A branch holds the samples in the rows after it.

const TREE = { left: 10, top: 12, bottom: 54 };

class TreePlot extends Plot {
  about() {
    const what = this.data.ofSamples ? "samples" : "populations";
    return `Tree of ${this.data.leaves.length} ${what}. Use the arrow keys to go through them.`;
  }

  hint() {
    return "Click a sample to open its traces, or a branch to compare what is on it.";
  }

  build(look, width) {
    const { leaves, branches, samples, rowHeight } = this.data;
    const { left, top, bottom } = TREE;
    const letters = clamp(Math.round(rowHeight * 0.85), 9, 13);
    const dot = Math.min(4.5, rowHeight * 0.3);
    const room = Math.min(width * 0.35, 320);
    const names = leaves.map(({ sample }) =>
      fitted(samples[sample].name, letters, room, look.font),
    );
    const right =
      dot + 14 + Math.max(...names.map((n) => wide(n, letters, look.font)));
    const longest = Math.max(...leaves.map((leaf) => leaf.x)) || 1;
    const toX = (v) => left + (v / longest) * (width - left - right);
    const toY = (row) => top + (row + 0.5) * rowHeight;
    const base = Math.round(top + leaves.length * rowHeight + 8);
    const nodes = [];

    this.branches = branches.map((branch) => {
      const x0 = toX(branch.from);
      const x = toX(branch.to);
      const y = toY(branch.row);
      const node = shape("path", {
        d: `M${x0.toFixed(1)} ${toY(branch.start).toFixed(1)}V${y.toFixed(1)}H${x.toFixed(1)}`,
        fill: "none",
        stroke: look.line,
        "stroke-width": 1.4,
      });
      nodes.push(node);
      const [first, last] = branch.samples;
      const ids = leaves
        .slice(first, last + 1)
        .map(({ sample }) => samples[sample].id);
      return { branch: true, node, x0, x, y, ids, support: branch.support };
    });
    branches.forEach(({ support, covered }, i) => {
      if (!support) return;
      const { x, y } = this.branches[i];
      nodes.push(
        label(x - (covered ? dot + 3 : 3), y - 3, support, {
          anchor: "end",
          color: look.ink,
          size: letters,
        }),
      );
    });
    this.leaves = leaves.map(({ sample, x: depth }, row) => {
      const x = toX(depth);
      const y = toY(row);
      const { id, group } = samples[sample];
      const { color, symbol } = this.groupLook(group, look);
      const node = shape("path", {
        d: symbolPath(symbol, x, y, dot),
        fill: color,
      });
      const text = label(x + dot + 5, y + letters * 0.35, names[row], {
        anchor: "start",
        color: look.ink,
        size: letters,
      });
      nodes.push(node, text);
      const end = x + dot + 8 + wide(names[row], letters, look.font);
      return { node, text, x, y, end, id, samples: [sample] };
    });
    this.rowHeight = rowHeight;

    const rule = (a, b, c, d) =>
      shape("line", { x1: a, y1: b, x2: c, y2: d, stroke: look.faint });
    nodes.push(rule(left, base, toX(longest), base));
    for (const v of ticks(0, longest, Math.max(2, (width - right) / 110)))
      nodes.push(
        rule(toX(v), base, toX(v), base + 5),
        label(toX(v), base + 20, v, { color: look.faint, size: 13 }),
      );
    nodes.push(
      label((left + toX(longest)) / 2, base + 40, "Distance", {
        color: look.ink,
      }),
    );
    this.items = this.data.ofSamples
      ? [...this.leaves, ...this.branches.filter((b) => b.ids.length > 1)]
      : this.leaves;
    return { nodes, height: base + bottom - 8 };
  }

  mark() {
    const over = this.hover;
    const lit = new Set(over?.branch ? over.ids : this.chosen());
    const { ink, line } = this.look();
    for (const { node, ids } of this.branches) {
      const on = lit.size && ids.every((id) => lit.has(id));
      node.setAttribute("stroke", on ? ink : line);
      node.setAttribute("stroke-width", on ? 2.2 : 1.4);
      node.setAttribute("opacity", lit.size && !on ? 0.45 : 1);
    }
    for (const leaf of this.leaves) {
      const on = !lit.size || lit.has(leaf.id) || leaf === over;
      leaf.node.setAttribute("opacity", on ? 1 : FADED);
      leaf.text.setAttribute("opacity", on ? 1 : 0.38);
      leaf.text.setAttribute("font-weight", leaf === over ? 700 : 400);
    }
  }

  find(x, y) {
    const half = this.rowHeight / 2;
    const leaf = this.leaves.find(
      (l) => Math.abs(l.y - y) <= half && x > l.x - 6 && x < l.end,
    );
    if (leaf || !this.data.ofSamples) return leaf ?? null;
    let found = null;
    let least = 8;
    for (const branch of this.branches) {
      const far = Math.abs(branch.y - y);
      if (x >= branch.x0 - 2 && x <= branch.x && far < least) {
        least = far;
        found = branch;
      }
    }
    return found;
  }

  /** While pointing at a branch, the bar already tells what is on it. */
  chosen() {
    return this.hover?.branch ? this.hover.ids : super.chosen();
  }

  note(ids) {
    const branch = this.branches.find(
      (b) => b.ids.length === ids.length && same(b.ids, ids),
    );
    return branch?.support ? `, in ${branch.support}% of resampled trees` : "";
  }

  click(item) {
    if (!this.data.ofSamples) return;
    if (item?.branch) this.pick(item.ids);
    else if (item) this.send("open", { sample: item.id });
    else this.pick([]);
  }
}
