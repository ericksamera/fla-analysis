// The size standard: which of its peaks is which length.
//
// component.py puts this file after viewer.js, as one module. It adds to Viewer the
// parts that are only used when Python sends `data.standard`.

const LABEL_WIDTH = 34; // px kept free for each label
const LABEL_ROW = 24; // px between rows of labels

Object.assign(Viewer.prototype, {
  /** From just before the first label to just after the last one. */
  standardHome() {
    const scans = this.data.standard.labels
      .map((label) => label.scan)
      .filter((scan) => scan !== null);
    const peaks = this.data.standard.peaks.map((peak) => peak.scan);
    const marks = scans.length > 1 ? scans : peaks;
    if (marks.length < 2) return [...this.full];
    const low = Math.min(...marks);
    const high = Math.max(...marks);
    const pad = (high - low) * 0.03;
    return [low - pad, high + pad];
  },

  standardTop() {
    const [from, to] = prefs.auto ? this.view : this.full;
    const inside = this.data.standard.peaks.filter(
      ({ scan }) => scan >= from && scan <= to,
    );
    return Math.max(100, ...inside.map((peak) => peak.height));
  },

  /** One button for each label, in rows where they would overlap. */
  placeLabels() {
    const { standard } = this.data;
    const box = this.el.peaks;
    const ends = [];
    const placed = standard.labels.filter((label) => label.scan !== null);
    box.replaceChildren(
      ...placed.map((label) => {
        const moving = this.moving && this.moving.size === label.size;
        const x = moving ? this.moving.x : this.place(label.scan);
        let row = ends.findIndex((end) => end + LABEL_WIDTH < x);
        if (row < 0) row = ends.length;
        ends[row] = x;
        const about =
          `${label.size} bp` +
          (label.error === null
            ? ""
            : `, ${Math.abs(label.error).toFixed(1)} bp from where the others put it`);
        const button = make(
          "button",
          {
            type: "button",
            class: `fl-label${label.bad ? " fl-bad" : ""}${moving ? " fl-moving" : ""}`,
            title: `${about}. Drag it onto another peak.`,
            "aria-label": `${about}. Arrow keys move it to the next peak.`,
            "data-size": label.size,
          },
          String(label.size),
        );
        button.style.left = `${x}px`;
        button.style.top = `${4 + (row % 3) * LABEL_ROW}px`;
        button.hidden = x < 0 || x > this.width;
        return button;
      }),
    );
    if (this.focusLabel) {
      box.querySelector(`[data-size="${this.focusLabel}"]`)?.focus();
      this.focusLabel = null;
    }
  },

  /** A thin line from each label down to its peak. */
  paintLabelLines(ctx, base) {
    const accent = this.ink("--st-primary-color", "#d63636");
    for (const label of this.data.standard.labels) {
      if (label.scan === null) continue;
      const moving = this.moving && this.moving.size === label.size;
      const x = moving ? this.moving.x : this.place(label.scan);
      ctx.globalAlpha = label.bad || moving ? 0.9 : 0.25;
      ctx.fillStyle = label.bad || moving ? accent : this.ink();
      ctx.fillRect(Math.round(x), 0, 1, base);
    }
    ctx.globalAlpha = 1;
  },

  nearestPeak(x) {
    const { peaks } = this.data.standard;
    const near = peaks
      .map((peak) => ({ peak, gap: Math.abs(this.place(peak.scan) - x) }))
      .sort((a, b) => a.gap - b.gap)[0];
    return near && near.gap < 40 ? near.peak.scan : null;
  },

  placeLabel(size, scan) {
    this.placing = null;
    this.send("place_label", { size, scan });
  },

  /** Label dragging. The buttons are redrawn while they move, so listen above them. */
  bindLabels() {
    const box = this.el.peaks;
    const at = (event) => event.clientX - box.getBoundingClientRect().left;
    this.listen(box, "pointerdown", (event) => {
      const button = event.target.closest(".fl-label");
      if (!button || event.button !== 0) return;
      event.preventDefault();
      box.setPointerCapture(event.pointerId);
      this.moving = {
        size: Number(button.dataset.size),
        x: at(event),
        start: at(event),
      };
    });
    this.listen(box, "pointermove", (event) => {
      if (!this.moving) return;
      this.moving.x = clamp(at(event), 0, this.width);
      this.draw();
    });
    this.listen(box, "pointerup", () => {
      const { moving } = this;
      this.moving = null;
      if (!moving) return;
      const moved = Math.abs(moving.x - moving.start) > DRAG_PX;
      const scan = this.nearestPeak(moving.x);
      const now = this.data.standard.labels.find((l) => l.size === moving.size);
      if (moved && scan !== null && scan !== now.scan)
        this.placeLabel(moving.size, scan);
      else if (moved && scan === null)
        this.say(
          "Drop the label on a peak. To take it off, use the table below.",
        );
      this.draw();
    });
    this.listen(box, "pointercancel", () => {
      this.moving = null;
      this.draw();
    });
    this.listen(box, "keydown", (event) => {
      const button = event.target.closest(".fl-label");
      const step = { ArrowLeft: -1, ArrowRight: 1 }[event.key];
      if (!button || !step) return;
      event.preventDefault();
      event.stopPropagation();
      const size = Number(button.dataset.size);
      const now = this.data.standard.labels.find((l) => l.size === size).scan;
      const scans = this.data.standard.peaks.map((peak) => peak.scan);
      const next =
        step > 0 ? scans.find((s) => s > now) : scans.findLast((s) => s < now);
      if (next === undefined) return;
      this.focusLabel = size;
      this.placeLabel(size, next);
    });
  },

  standardStatus() {
    const { standard } = this.data;
    const own = "Own sizes…";
    const select = make(
      "select",
      { class: "fl-field", "aria-label": "Size standard" },
      ...standard.names.map((name) =>
        make("option", { value: name, selected: name === standard.name }, name),
      ),
      make("option", { value: own }, own),
    );
    select.addEventListener("change", () => {
      if (select.value !== own) {
        this.send("find_labels", { name: select.value });
        return;
      }
      this.askSizes = true;
      this.renderStatus();
      this.el.status.querySelector("input")?.focus();
    });
    const parts = [
      make(
        "span",
        { class: `fl-badge ${standard.problem ? "fl-warn" : "fl-ok"}` },
        standard.problem ? "Check sizing" : "Sizing is good",
      ),
      make(
        "span",
        { class: "fl-reason" },
        this.placing
          ? `Click the peak for ${this.placing} bp.`
          : [standard.problem, `${standard.summary}.`]
              .filter(Boolean)
              .join(" "),
      ),
    ];
    if (this.askSizes) {
      const sizes = make("input", {
        class: "fl-field fl-note",
        placeholder: "50, 75, 100, 150, 200",
        "aria-label": "Sizes of your standard, in bp",
        value: standard.sizes.join(", "),
      });
      const use = () => {
        this.askSizes = false;
        this.send("find_labels", {
          name: "Own sizes",
          sizes: sizes.value
            .split(/[\s,;]+/)
            .map(Number)
            .filter((n) => n > 0),
        });
      };
      sizes.addEventListener(
        "keydown",
        (event) => event.key === "Enter" && use(),
      );
      parts.push(sizes, this.button("Find these", use));
    } else {
      parts.push(select);
    }
    parts.push(
      this.button(
        "Fill in the rest",
        () => this.send("find_labels", { keep: true }),
        {
          title: "Keep the labels that fit, and look for the others again",
        },
      ),
    );
    if (standard.changed) {
      parts.push(
        this.button("Discard changes", () => this.send("drop_sizing")),
        this.button(
          "Use for all samples",
          () => this.send("use_sizing", { all: true }),
          {
            title:
              "Also size the other samples that don't use this standard yet",
          },
        ),
        this.button("Use this sizing", () => this.send("use_sizing"), {
          class: "fl-btn fl-main",
        }),
      );
    }
    return parts;
  },

  standardTabs() {
    return [
      ["labels", "Standard peaks", () => this.labelsPanel()],
      ["sizings", "Other samples", () => this.sizingsPanel()],
    ];
  },

  labelsPanel() {
    const { labels } = this.data.standard;
    return this.table(
      [
        { name: "Size (bp)", number: true },
        { name: "Off by (bp)", number: true },
        { name: "" },
        { name: "" },
      ],
      labels.map((label) => ({
        inside: label.bad,
        cells: [
          String(label.size),
          label.error === null ? "–" : label.error.toFixed(1),
          label.scan === null
            ? "Not found"
            : label.bad
              ? "Does not line up"
              : "",
          make(
            "span",
            {},
            this.button("Place", () => {
              this.placing = label.size;
              this.renderStatus();
            }),
            label.scan === null
              ? null
              : this.button("Take off", () =>
                  this.placeLabel(label.size, null),
                ),
          ),
        ],
      })),
    );
  },

  sizingsPanel() {
    return this.table(
      [{ name: "Sample" }, { name: "Sizing" }],
      this.data.samples.map((sample) => ({
        inside: sample.id === this.data.sample.id,
        cells: [
          sample.name,
          sample.toCheck
            ? make("span", { class: "fl-badge fl-warn" }, sample.sizing)
            : sample.sizing,
        ],
        go: () => this.send("go", { sample: sample.id, standard: true }),
      })),
    );
  },
});
