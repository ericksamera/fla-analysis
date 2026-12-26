// The sample dropdown, which can also be searched.
//
// component.py puts this file after viewer.js, as one module. It adds to Viewer.

Object.assign(Viewer.prototype, {
  /** Show the samples whose name or file contains the text, all of them if empty. */
  openSamples(text = "") {
    const { sample, samples } = this.data;
    const wanted = text.trim().toLowerCase();
    const found = samples.filter((s) =>
      `${s.name}\n${s.id}`.toLowerCase().includes(wanted),
    );
    const names = samples.map((s) => s.name);
    const { options } = this.el;
    options.replaceChildren(
      ...found.map((s, i) => {
        // Samples can share a name; their files can't.
        const twin = names.indexOf(s.name) !== names.lastIndexOf(s.name);
        const row = make(
          "div",
          {
            role: "option",
            id: `fl-option-${i}`,
            class: "fl-option",
            "aria-selected": String(s.id === sample.id),
            "data-id": s.id,
            title: `${s.id}.fsa`,
          },
          make("span", {}, twin ? `${s.name} (${s.id})` : s.name),
          make(
            "span",
            { class: s.toCheck ? "fl-badge fl-warn" : "fl-muted fl-num" },
            s.note,
          ),
        );
        // Not click: the text box would lose focus, and close the list, before it.
        row.addEventListener("pointerdown", (event) => {
          event.preventDefault();
          if (event.button === 0) this.chooseSample(s.id);
        });
        row.addEventListener("pointermove", () => this.activate(i, false));
        return row;
      }),
    );
    if (!found.length)
      options.append(
        make(
          "div",
          { class: "fl-option" },
          make("span", {}, "No sample matches"),
        ),
      );
    options.hidden = false;
    this.el.sample.setAttribute("aria-expanded", "true");
    this.active = -1;
    if (found.length)
      this.activate(
        wanted
          ? 0
          : Math.max(
              0,
              found.findIndex((s) => s.id === sample.id),
            ),
      );
  },

  /** Mark one row as the one that Enter chooses. */
  activate(index, scroll = true) {
    const rows = this.el.options.querySelectorAll("[data-id]");
    if (!rows.length || index === this.active) return;
    this.active = (index + rows.length) % rows.length;
    rows.forEach((row, i) =>
      row.classList.toggle("fl-active", i === this.active),
    );
    this.el.sample.setAttribute("aria-activedescendant", rows[this.active].id);
    if (scroll) rows[this.active].scrollIntoView({ block: "nearest" });
  },

  chooseSample(id) {
    const { sample, call } = this.data;
    this.el.sample.blur(); // so that the shortcuts work again
    this.closeSamples();
    if (id !== sample.id)
      this.send("go", {
        sample: id,
        marker: call ? call.marker : null,
        standard: Boolean(this.data.standard),
      });
  },

  closeSamples() {
    this.el.options.hidden = true;
    this.el.sample.value = this.data.sample.name;
    this.el.sample.setAttribute("aria-expanded", "false");
    this.el.sample.removeAttribute("aria-activedescendant");
  },

  bindSamples() {
    const { sample, options } = this.el;
    this.listen(sample, "click", () => {
      if (!this.data || !options.hidden) return;
      sample.select();
      this.openSamples();
    });
    this.listen(sample, "input", () => this.openSamples(sample.value));
    this.listen(sample, "blur", () => this.data && this.closeSamples());
    // Dragging the list's scrollbar must not take focus from the text box.
    this.listen(options, "pointerdown", (event) => event.preventDefault());
    this.listen(options, "mousedown", (event) => event.preventDefault());
    this.listen(sample, "keydown", (event) => {
      const open = !options.hidden;
      const step = { ArrowDown: 1, ArrowUp: -1 }[event.key];
      if (step) {
        if (open) this.activate(this.active + step);
        else this.openSamples();
      } else if (event.key === "Enter" && open) {
        const row = options.querySelector(".fl-active");
        if (row) this.chooseSample(row.dataset.id);
      } else if (event.key === "Enter") this.openSamples();
      else if (event.key === "Escape" && open) {
        this.closeSamples();
        sample.blur();
      } else return;
      event.preventDefault();
      event.stopPropagation();
    });
  },
});
