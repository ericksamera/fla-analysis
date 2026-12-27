// Selecting a range of a trace, and making a marker of it.
//
// component.py puts this file after viewer.js, as one module. It adds to Viewer.

/** The usual gap between neighboring peaks of a sample: stutter is one repeat. */
export function suggestRepeat(pool, dye, low, high) {
  const votes = new Map();
  for (const sample of pool) {
    const sizes = (sample[dye] || []).filter((s) => s >= low && s <= high);
    sizes.sort((a, b) => a - b);
    for (let i = 1; i < sizes.length; i++) {
      const gap = Math.round(sizes[i] - sizes[i - 1]);
      if (gap >= 2 && gap <= 10) votes.set(gap, (votes.get(gap) || 0) + 1);
    }
  }
  // Prefer the smaller of two equally common gaps: larger ones can be multiples.
  const best = [...votes].sort((a, b) => b[1] - a[1] || a[0] - b[0])[0];
  return best ? best[0] : null;
}

Object.assign(Viewer.prototype, {
  clearRange() {
    this.range = null;
    this.closePopups(false);
  },

  closePopups(redraw = true) {
    this.el.menu.hidden = true;
    this.el.form.hidden = true;
    if (redraw) this.draw();
  },

  /** The dye with the tallest shown peak in the range, and its peaks there. */
  selected() {
    const peaks = this.visiblePeaks().filter((p) => this.inRange(p));
    const tallest = [...peaks].sort((a, b) => b.height - a.height)[0];
    return { peaks, dye: tallest ? tallest.dye : null };
  },

  /** Beside the selection, or over it where there is no room. */
  position(popup) {
    const trace = this.el.stage.getBoundingClientRect();
    const root = this.root.getBoundingClientRect();
    const room = trace.width - popup.offsetWidth - 8;
    let left = this.place(this.range[1]) + 10;
    if (left > room) left = this.place(this.range[0]) - popup.offsetWidth - 10;
    popup.style.left = `${trace.left - root.left + clamp(left, 8, Math.max(8, room))}px`;
    popup.style.top = `${trace.top - root.top + 24}px`;
  },

  openMenu() {
    const { peaks, dye } = this.selected();
    const { samples } = this.data;
    const [low, high] = this.range.map((n) => Math.round(n));
    const count = `${peaks.length} peak${peaks.length === 1 ? "" : "s"}`;
    const item = (label, key, run, about) =>
      make(
        "button",
        { type: "button", role: "menuitem", class: "fl-item", onclick: run },
        make("span", {}, label, about ? make("small", {}, about) : null),
        make("span", { class: "fl-muted" }, key),
      );
    const { menu } = this.el;
    menu.replaceChildren(
      make(
        "div",
        { class: "fl-menu-head fl-num" },
        `${low}–${high} bp · ${count}`,
      ),
      item(
        "Genotype this range…",
        "",
        () => this.openForm(),
        `Call the alleles here in ${samples.length === 1 ? "this sample" : `all ${samples.length} samples`}`,
      ),
      item("Zoom to range", "Z", () => this.zoomToRange()),
      item("Copy these peaks", "Ctrl+C", () => this.copyPeaks(peaks)),
      item("Clear selection", "Esc", () => {
        this.clearRange();
        this.renderBottom();
        this.draw();
      }),
    );
    menu.dataset.dye = dye || "";
    menu.hidden = false;
    this.position(menu);
  },

  openForm() {
    const { dyes, markers, pool, samples } = this.data;
    const { form, menu } = this.el;
    const first = menu.dataset.dye;
    menu.hidden = true;
    const field = (name, attributes = {}) =>
      make("input", { class: "fl-field", name, required: true, ...attributes });
    let number = markers.length + 1;
    while (markers.some((m) => m.name === `Marker${number}`)) number++;
    const name = field("name", { value: `Marker${number}` });
    const dye = make(
      "select",
      { class: "fl-field", name: "dye" },
      ...dyes
        .filter((d) => d.name !== "LIZ")
        .map((d) => make("option", { value: d.name }, d.name)),
    );
    if (first) dye.value = first;
    const low = field("low", {
      type: "number",
      min: 0,
      value: Math.round(this.range[0]),
    });
    const high = field("high", {
      type: "number",
      min: 0,
      value: Math.round(this.range[1]),
    });
    const repeat = field("repeat", { type: "number", min: 1, max: 20 });
    const readAs = make(
      "select",
      { class: "fl-field", name: "readAs" },
      make("option", { value: "genotype" }, "A genotype, one or two alleles"),
      make("option", { value: "peaks" }, "A peak list, any number of peaks"),
    );
    const hint = make("p", {});
    const suggest = () => {
      const found = suggestRepeat(
        pool,
        dye.value,
        Number(low.value),
        Number(high.value),
      );
      repeat.value = found ?? "";
      hint.textContent = found
        ? "The repeat length is a guess from the gaps between peaks. Check it."
        : "Type the repeat length, such as 2 for (CA)n. It could not be guessed from these peaks.";
    };
    dye.addEventListener("change", suggest);
    suggest();
    const error = make("p", { class: "fl-error", role: "alert", hidden: true });
    const label = (text, input) => make("label", {}, text, input);
    form.replaceChildren(
      make("h3", {}, "Genotype this range"),
      make(
        "p",
        {},
        `Saves it as a marker, then calls its alleles in ${samples.length === 1 ? "this sample" : `all ${samples.length} samples`}.`,
      ),
      label("Marker name", name),
      make(
        "div",
        { class: "fl-grid" },
        label("Dye", dye),
        label("From (bp)", low),
        label("To (bp)", high),
        label("Repeat (bp)", repeat),
      ),
      hint,
      label("Read as", readAs),
      error,
      make(
        "div",
        { class: "fl-end" },
        this.button("Cancel", () => this.closePopups()),
        make("button", { type: "submit", class: "fl-btn fl-main" }, "Genotype"),
      ),
    );
    form.onsubmit = (event) => {
      event.preventDefault();
      const values = {
        name: name.value.trim(),
        dye: dye.value,
        low: Number(low.value),
        high: Number(high.value),
        repeat: Number(repeat.value),
        readAs: readAs.value,
      };
      const problem = !values.name
        ? "Give the marker a name."
        : markers.some((m) => m.name === values.name)
          ? `Another marker is already called ${values.name}.`
          : values.low >= values.high
            ? "The range must go from a smaller to a larger size."
            : "";
      error.textContent = problem;
      error.hidden = !problem;
      if (!problem) this.send("genotype", values);
    };
    form.hidden = false;
    this.position(form);
    name.select();
  },
});
