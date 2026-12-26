// The tabs under the trace: peaks, markers, other samples, and why a call was made.
//
// component.py puts this file after viewer.js, as one module. It adds to Viewer.

Object.assign(Viewer.prototype, {
  tabList() {
    const { call, markers } = this.data;
    if (this.data.standard) return this.standardTabs();
    if (call) {
      return [
        ["others", "Other samples", () => this.othersPanel()],
        [
          "candidates",
          `Peaks · ${call.candidates.length}`,
          () => this.candidatesPanel(),
        ],
        ["why", "Why and history", () => this.whyPanel()],
      ];
    }
    return [
      [
        "peaks",
        `Peaks · ${this.visiblePeaks().length}`,
        () => this.peaksPanel(),
      ],
      ["markers", `Markers · ${markers.length}`, () => this.markersPanel()],
      ["file", "File details", () => this.filePanel()],
    ];
  },

  renderBottom() {
    const mode = this.data.call
      ? "call"
      : this.data.standard
        ? "standard"
        : "whole";
    const list = this.tabList();
    const current = list.find(([id]) => id === memory.tab[mode]) || list[0];
    const tabs = list.map(([id, label]) =>
      make(
        "button",
        {
          type: "button",
          role: "tab",
          class: "fl-tab",
          "aria-selected": String(id === current[0]),
          onclick: () => {
            memory.tab[mode] = id;
            prefs.open = true;
            this.renderBottom();
            this.fitWindow();
            this.draw();
          },
        },
        label,
      ),
    );
    const tools =
      current[0] === "peaks"
        ? [
            this.button("Copy", () => this.copyPeaks(this.visiblePeaks())),
            this.button("Download CSV", () => this.downloadPeaks()),
          ]
        : [];
    const toggle = this.button(
      prefs.open ? "▾" : "▴",
      () => this.togglePane(),
      {
        "aria-label": prefs.open
          ? "Hide the bottom pane"
          : "Show the bottom pane",
        "aria-expanded": String(prefs.open),
      },
    );
    this.el.tabs.replaceChildren(
      ...tabs,
      make("span", { class: "fl-spacer" }),
      ...(prefs.open ? tools : []),
      toggle,
    );
    const scroll = this.el.panel.scrollTop;
    this.el.panel.replaceChildren(...[current[2]()].flat());
    this.el.panel.scrollTop = scroll;
  },

  table(columns, rows) {
    const cell = (tag, column, content) =>
      make(tag, { class: column.number ? "fl-num" : null }, content);
    return make(
      "table",
      { class: "fl-table" },
      make(
        "thead",
        {},
        make("tr", {}, ...columns.map((c) => cell("th", c, c.name))),
      ),
      make(
        "tbody",
        {},
        ...rows.map(({ cells, go, inside }) => {
          const row = make("tr", {
            "data-go": Boolean(go),
            class: inside ? "fl-in" : null,
          });
          row.append(
            ...cells.map((content, i) => cell("td", columns[i], content)),
          );
          if (go) row.addEventListener("click", go);
          return row;
        }),
      ),
    );
  },

  swatch(dye) {
    const line = make("span", { class: "fl-swatch" });
    line.style.background = this.dye(dye);
    return make("span", {}, line, ` ${dye}`);
  },

  visiblePeaks() {
    return this.data.peaks
      .filter((p) => !prefs.off.includes(p.dye))
      .sort((a, b) => a.size - b.size);
  },

  inRange(peak) {
    return (
      this.range && peak.size >= this.range[0] && peak.size <= this.range[1]
    );
  },

  peaksPanel() {
    const peaks = this.visiblePeaks();
    if (!peaks.length) {
      return make(
        "p",
        { class: "fl-text" },
        "No peaks above the minimum height in the dyes that are shown.",
      );
    }
    return this.table(
      [
        { name: "Dye" },
        { name: "Size (bp)", number: true },
        { name: "Height", number: true },
        { name: "Marker" },
      ],
      peaks.map((p) => ({
        cells: [
          this.swatch(p.dye),
          p.size.toFixed(2),
          whole(p.height) + (p.saturated ? " (saturated)" : ""),
          p.marker || "–",
        ],
        inside: this.inRange(p),
        go: () => this.setView(p.size - 12, p.size + 12),
      })),
    );
  },

  markersPanel() {
    const { markers, sample } = this.data;
    if (!markers.length) {
      return make(
        "p",
        { class: "fl-text" },
        "No markers yet. You don't need any to look at peaks. To call genotypes, select a range in the trace, or add a marker list with +.",
      );
    }
    return this.table(
      [
        { name: "Marker" },
        { name: "Dye" },
        { name: "Range (bp)" },
        { name: "Genotype" },
        { name: "Status" },
      ],
      markers.map((m) => ({
        cells: [
          m.name,
          this.swatch(m.dye),
          `${m.low}–${m.high}`,
          m.genotype || "–",
          m.toCheck
            ? make("span", { class: "fl-badge fl-warn" }, "To check")
            : m.status,
        ],
        go: m.status
          ? () => this.send("go", { sample: sample.id, marker: m.name })
          : null,
      })),
    );
  },

  filePanel() {
    const { sample, trace } = this.data;
    const sizes = !trace
      ? "No trace data"
      : trace.sized
        ? `Sized from ${this.full[0].toFixed(0)} to ${this.full[1].toFixed(0)} bp`
        : "No sizes";
    const shift = sample.sizeShift;
    return make(
      "div",
      { class: "fl-text" },
      make("p", {}, `File: ${sample.file}`),
      make("p", {}, `Population: ${sample.population}`),
      sample.pool ? make("p", {}, `Pool: ${sample.pool}`) : null,
      sample.well
        ? make(
            "p",
            {},
            `Well: ${sample.well}${sample.plate ? `, ${sample.plate}` : ""}`,
          )
        : null,
      make("p", {}, sizes),
      sample.sizing ? make("p", {}, `Size standard: ${sample.sizing}`) : null,
      shift
        ? make(
            "p",
            {},
            `Moved by ${shift > 0 ? "+" : ""}${shift.toFixed(2)} bp to line up with the other samples`,
          )
        : null,
      trace
        ? this.button("Open the size standard", () => this.openStandard())
        : null,
    );
  },

  othersPanel() {
    const { others, call } = this.data;
    if (!others.length) {
      return make(
        "p",
        { class: "fl-text" },
        "No other sample has a clear call here to compare with yet.",
      );
    }
    return others.map((other) =>
      make(
        "div",
        { class: "fl-other" },
        make("canvas", { "aria-hidden": "true" }),
        make(
          "button",
          {
            type: "button",
            title: "Open this sample",
            onclick: () =>
              this.send("go", { sample: other.id, marker: call.marker }),
          },
          `${other.name} `,
          make("span", { class: "fl-num" }, other.genotype),
        ),
      ),
    );
  },

  candidatesPanel() {
    const { call } = this.data;
    const ploidy = this.most();
    const example =
      ploidy === 1 ? "98" : ploidy === 2 ? "98/100" : "98/100/104";
    const tallest = Math.max(1, ...call.candidates.map((c) => c.height));
    const typed = make("input", {
      class: "fl-field",
      placeholder: example,
      "aria-label": "Type allele sizes",
    });
    const problem = make(
      "span",
      { class: "fl-muted" },
      "Press Enter to choose them.",
    );
    typed.addEventListener("keydown", (event) => {
      if (event.key !== "Enter") return;
      const parts = typed.value.split(/[\s/,;]+/).filter(Boolean);
      const alleles = [...new Set(parts.map(Number))];
      if (
        !parts.length ||
        parts.length > ploidy ||
        !alleles.every((n) => Number.isInteger(n) && n > 0)
      ) {
        const number = { 1: "one whole size", 2: "one or two whole sizes" };
        problem.textContent = `Type ${number[ploidy] || "whole sizes"}, such as ${example}.`;
        return;
      }
      this.picks = alleles;
      this.renderStatus();
      this.renderBottom();
      this.draw();
    });
    return [
      this.table(
        [
          { name: "Allele" },
          { name: "Measured (bp)", number: true },
          { name: "Height", number: true },
          { name: "Of tallest", number: true },
          { name: "" },
        ],
        call.candidates.map((c) => ({
          cells: [
            (this.picks.includes(c.allele) ? "● " : "○ ") + c.allele,
            c.size.toFixed(2),
            whole(c.height),
            `${Math.round((c.height / tallest) * 100)}%`,
            c.ignored ? `Not used: ${c.ignored}` : "",
          ],
          inside: this.picks.includes(c.allele),
          go: () => this.togglePick(c.allele),
        })),
      ),
      make(
        "div",
        { class: "fl-row" },
        make("span", {}, "Or type sizes"),
        typed,
        problem,
      ),
    ];
  },

  whyPanel() {
    const { call, sample } = this.data;
    const note = make("input", {
      class: "fl-field fl-note",
      placeholder: "Optional",
      value: this.note,
    });
    note.addEventListener("input", () => (this.note = note.value));
    const row = make(
      "div",
      { class: "fl-row" },
      make("label", {}, "Reason for your decision ", note),
    );
    if (call.reviewed) {
      row.append(
        this.button("Reset to automatic", () =>
          this.send("reset", { sample: sample.id, marker: call.marker }),
        ),
      );
    }
    const text = (alleles) => alleles.join("/") || "no call";
    const history = [...call.history]
      .reverse()
      .map((entry) =>
        make(
          "li",
          {},
          `${entry.time.slice(0, 16).replace("T", " ")} UTC, ${entry.reviewer || "unnamed reviewer"}: ${entry.action}, ` +
            `${text(entry.from)} to ${text(entry.to)}${entry.note ? `. ${entry.note}` : ""}`,
        ),
      );
    return [
      row,
      make(
        "div",
        { class: "fl-text", style: "padding-top: 4px" },
        make(
          "p",
          {},
          `Called automatically as ${call.automatic}, confidence ${call.confidence.toFixed(2)}.`,
        ),
        make("ul", {}, ...call.reasons.map((reason) => make("li", {}, reason))),
        history.length ? make("p", {}, "History") : null,
        history.length ? make("ul", {}, ...history) : null,
      ),
    ];
  },
});
