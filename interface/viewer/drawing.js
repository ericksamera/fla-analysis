// What the trace viewer draws: the trace, its peaks, the overview and other samples.
//
// component.py puts this file after viewer.js, as one module. It adds to Viewer.

const AXIS = 26; // px under the trace

const HEADROOM = 40; // px above the tallest peak, for its label

Object.assign(Viewer.prototype, {
  paintAll() {
    this.drawMain();
    this.drawOverview();
    this.drawOthers();
  },

  drawMain() {
    const { ctx, width, height } = this.prepare(this.el.canvas);
    this.width = width;
    this.height = height;
    this.paint(ctx, width, height);
    if (this.data.standard) this.placeLabels();
    else this.placePeakButtons();
  },

  paint(ctx, width, height) {
    const { trace, call, minHeight } = this.data;
    const font = getComputedStyle(this.root).fontFamily;
    const text = this.ink();
    const back = this.ink("--st-background-color", "#ffffff");
    const accent = this.ink("--st-primary-color", "#d63636");
    ctx.fillStyle = back;
    ctx.fillRect(0, 0, width, height);
    ctx.font = `13px ${font}`;
    if (!trace) {
      ctx.fillStyle = text;
      ctx.fillText("This sample has no trace data.", 16, 28);
      return;
    }
    const base = height - AXIS;
    const top = this.scaleTop() / this.gain;
    const toX = (size) => this.place(size);
    const rows =
      this.calling || !trace.sized
        ? []
        : this.lanes().map(({ lane }) => lane + 1);
    this.roof = this.data.standard ? 52 : Math.max(0, ...rows) * LANE;
    const room = Math.max(20, base - HEADROOM - this.roof);
    const toY = (signal) => base - 1 - (signal / top) * room;
    this.toY = toY;
    const [from, to] = this.view;

    ctx.save();
    ctx.beginPath();
    ctx.rect(0, 0, width, base);
    ctx.clip();

    if (this.calling) {
      // Shade what lies outside the marker, and draw its bins.
      ctx.globalAlpha = 0.05;
      ctx.fillStyle = text;
      ctx.fillRect(0, 0, toX(call.low), base);
      ctx.fillRect(toX(call.high), 0, width, base);
      ctx.globalAlpha = 0.08;
      ctx.strokeStyle = text;
      ctx.lineWidth = 1;
      for (const bin of call.bins) {
        ctx.beginPath();
        ctx.moveTo(Math.round(toX(bin.x)) + 0.5, 0);
        ctx.lineTo(Math.round(toX(bin.x)) + 0.5, base);
        ctx.stroke();
      }
    } else if (trace.sized) {
      // A bar for each marker, in lanes, because ranges of different dyes overlap.
      ctx.font = `600 12px ${font}`;
      for (const { marker, lane } of this.lanes()) {
        const left = Math.max(toX(marker.low), 0);
        const wide = Math.min(toX(marker.high), width) - left;
        ctx.fillStyle = this.dye(marker.dye);
        ctx.globalAlpha = 0.14;
        ctx.fillRect(left, lane * LANE + 2, wide, LANE - 3);
        ctx.globalAlpha = 1;
        ctx.fillRect(left, lane * LANE + 2, 2, LANE - 3);
        ctx.save();
        ctx.beginPath();
        ctx.rect(left, 0, wide, base);
        ctx.clip();
        ctx.fillText(marker.name, left + 6, lane * LANE + 14);
        ctx.restore();
      }
    }
    if (this.range) {
      const left = toX(this.range[0]);
      const right = toX(this.range[1]);
      ctx.globalAlpha = 0.1;
      ctx.fillStyle = accent;
      ctx.fillRect(left, 0, right - left, base);
      ctx.globalAlpha = 1;
      ctx.fillRect(left, 0, 1, base);
      ctx.fillRect(right, 0, 1, base);
    }

    if (this.data.standard) this.paintLabelLines(ctx, base);

    // Height lines, and the minimum height.
    ctx.font = `12px ${font}`;
    const step = niceStep(toHeight(0), Math.max(2, Math.floor(base / 90)));
    function toHeight(px) {
      return ((base - 1 - px) / room) * top;
    }
    for (let h = step; toY(h) > this.roof + 18; h += step) {
      ctx.globalAlpha = 0.07;
      ctx.fillStyle = text;
      ctx.fillRect(0, Math.round(toY(h)), width, 1);
      ctx.globalAlpha = 0.7;
      ctx.fillText(whole(h), 8, toY(h) - 4);
    }
    ctx.globalAlpha = 0.6;
    ctx.strokeStyle = text;
    ctx.setLineDash([4, 4]);
    ctx.beginPath();
    ctx.moveTo(0, Math.round(toY(minHeight)) + 0.5);
    ctx.lineTo(width, Math.round(toY(minHeight)) + 0.5);
    ctx.stroke();
    ctx.setLineDash([]);
    ctx.globalAlpha = 1;

    ctx.lineJoin = "round";
    if (this.calling) {
      ctx.fillStyle = this.dye(call.dye);
      for (const { size } of this.pickedPeaks())
        this.fillPeak(ctx, trace.x, trace.y[call.dye] || [], size, toX, toY);
    }
    for (const dye of this.shownDyes()) {
      if (!trace.y[dye]) continue;
      const faint = this.calling && dye !== call.dye;
      ctx.globalAlpha = faint ? 0.55 : 1;
      ctx.setLineDash(faint ? [3, 3] : []);
      ctx.lineWidth = faint ? 1 : 1.5;
      ctx.strokeStyle = this.dye(dye);
      this.drawLine(ctx, trace.x, trace.y[dye], toX, toY, from, to, width);
    }
    ctx.setLineDash([]);
    ctx.globalAlpha = 1;
    if (this.calling) this.paintCandidates(ctx, toX, toY, back, font);
    else this.paintLabels(ctx, toX, toY, back, font);
    ctx.restore();
    this.paintAxis(ctx, width, base, toX, font);
  },

  /** The candidates that are chosen as alleles. */
  pickedPeaks() {
    return this.data.call.candidates.filter((candidate) =>
      this.picks.includes(candidate.allele),
    );
  },

  /** Dots to choose from. Peaks taller than the view stay at its top edge. */
  paintCandidates(ctx, toX, toY, back, font) {
    const { call } = this.data;
    ctx.textAlign = "center";
    for (const candidate of call.candidates) {
      const picked = this.picks.includes(candidate.allele);
      const x = toX(candidate.size);
      const y = Math.max(toY(candidate.height), 26);
      const color = candidate.ignored ? "#858994" : this.dye(call.dye);
      ctx.beginPath();
      ctx.arc(x, y, picked ? 6.5 : 5, 0, Math.PI * 2);
      ctx.fillStyle = picked ? color : back;
      ctx.fill();
      ctx.lineWidth = 2;
      ctx.strokeStyle = color;
      ctx.stroke();
      ctx.font = `${picked ? 700 : 400} 14px ${font}`;
      ctx.fillStyle = this.ink();
      ctx.fillText(candidate.allele, x, y - 11);
    }
    ctx.textAlign = "start";
  },

  /** Sizes above the peaks, tallest first, leaving out those that would overlap. */
  labeledPeaks(toX, toY, widthOf, roof) {
    const found = [];
    const peaks = this.data.peaks
      .filter(
        (p) =>
          !prefs.off.includes(p.dye) &&
          p.size >= this.view[0] &&
          p.size <= this.view[1],
      )
      .sort((a, b) => b.height - a.height);
    for (const peak of peaks) {
      const label = peak.size.toFixed(1);
      const half = widthOf(label) / 2 + 3;
      const x = toX(peak.size);
      const y = Math.max(toY(peak.height) - 6, roof);
      const free = found.every(
        (other) =>
          Math.abs(x - other.x) > half + other.half ||
          Math.abs(y - other.y) > 16,
      );
      if (free) found.push({ label, x, y, half, dye: peak.dye });
    }
    return found;
  },

  paintLabels(ctx, toX, toY, back, font) {
    ctx.font = `600 13px ${font}`;
    ctx.textAlign = "center";
    const widthOf = (text) => ctx.measureText(text).width;
    for (const peak of this.labeledPeaks(toX, toY, widthOf, this.roof + 14)) {
      // Lines of other peaks must not run through the number.
      ctx.fillStyle = back;
      ctx.globalAlpha = 0.88;
      ctx.fillRect(peak.x - peak.half, peak.y - 12, peak.half * 2, 15);
      ctx.globalAlpha = 1;
      ctx.fillStyle = this.dye(peak.dye);
      ctx.fillText(peak.label, peak.x, peak.y);
    }
    ctx.textAlign = "start";
  },

  /** Where names go under the trace: at the bins, or else at round sizes. */
  axisMarks(toX, most) {
    const { call } = this.data;
    if (this.calling && call.bins.length)
      return call.bins.map((bin) => [toX(bin.x), String(bin.name)]);
    const [from, to] = this.view;
    const step = niceStep(to - from, most);
    const marks = [];
    for (let s = Math.ceil(from / step) * step; s <= to; s += step)
      marks.push([toX(s), String(Number(s.toFixed(2)))]);
    return marks;
  },

  paintAxis(ctx, width, base, toX, font) {
    const { call, trace } = this.data;
    ctx.fillStyle = this.ink();
    ctx.globalAlpha = 0.05;
    ctx.fillRect(0, base, width, AXIS);
    ctx.globalAlpha = 0.25;
    ctx.fillRect(0, base, width, 1);
    ctx.globalAlpha = 0.8;
    ctx.font = `13px ${font}`;
    ctx.textAlign = "center";
    let free = 0;
    for (const [x, label] of this.axisMarks(toX, width / 90)) {
      const half = ctx.measureText(label).width / 2;
      if (x - half < free || x + half > width) continue;
      ctx.fillText(label, x, base + 17);
      free = x + half + 14;
    }
    ctx.textAlign = "end";
    if (free < width - 70) {
      ctx.globalAlpha = 0.6;
      const unit = !trace.sized
        ? "scan"
        : this.calling && call.bins.length
          ? "allele"
          : "bp";
      ctx.fillText(unit, width - 8, base + 17);
    }
    ctx.textAlign = "start";
    ctx.globalAlpha = 1;
  },

  placePeakButtons() {
    const { call } = this.data;
    const candidates = this.calling ? call.candidates : [];
    const box = this.el.peaks;
    while (box.children.length > candidates.length) box.lastChild.remove();
    while (box.children.length < candidates.length) {
      const button = make("button", { type: "button", class: "fl-peak" });
      button.addEventListener("click", () =>
        this.togglePick(Number(button.dataset.allele)),
      );
      box.append(button);
    }
    candidates.forEach((candidate, i) => {
      const button = box.children[i];
      const x = this.place(candidate.size);
      button.hidden = x < 0 || x > this.width;
      button.style.left = `${x}px`;
      button.style.top = `${Math.max(this.toY(candidate.height), 26)}px`;
      button.dataset.allele = candidate.allele;
      button.setAttribute(
        "aria-pressed",
        String(this.picks.includes(candidate.allele)),
      );
      const about =
        `${candidate.allele}: measured ${candidate.size.toFixed(2)} bp, height ${whole(candidate.height)}` +
        (candidate.ignored ? `. Not used: ${candidate.ignored}` : "");
      button.setAttribute("aria-label", about);
      button.title = about;
    });
  },

  drawOverview() {
    const { ctx, width, height } = this.prepare(this.el.overview);
    const { trace, call } = this.data;
    if (!trace) return;
    const [first, last] = this.full;
    const toX = (size) => ((size - first) / (last - first)) * width;
    const dyes = this.calling ? [call.dye] : this.shownDyes();
    let top = this.data.standard ? this.standardTop() : this.lowestTop();
    const start = last > PRIMER_END * 1.2 ? firstAt(trace.x, PRIMER_END) : 0;
    // The leftover primer would hide the peaks of a size standard.
    for (const dye of this.data.standard ? [] : dyes) {
      const y = trace.y[dye] || [];
      for (let i = start; i < y.length; i++) if (y[i] > top) top = y[i];
    }
    ctx.lineWidth = 1;
    for (const dye of dyes) {
      if (!trace.y[dye]) continue;
      ctx.strokeStyle = this.dye(dye);
      const toY = (signal) =>
        height - 2 - (Math.min(signal, top) / top) * (height - 8);
      this.drawLine(ctx, trace.x, trace.y[dye], toX, toY, first, last, width);
    }
    ctx.strokeStyle = this.ink("--st-primary-color", "#d63636");
    ctx.lineWidth = 2;
    const left = toX(this.view[0]);
    const box = Math.max(6, toX(this.view[1]) - left);
    ctx.strokeRect(
      clamp(left, 1, width - 7),
      1,
      Math.min(box, width - 2),
      height - 2,
    );
  },

  drawOthers() {
    this.el.panel.querySelectorAll(".fl-other canvas").forEach((canvas, i) => {
      const other = this.data.others[i];
      const { ctx, width, height } = this.prepare(canvas);
      const toX = (size) =>
        ((size - this.view[0]) / (this.view[1] - this.view[0])) * width;
      ctx.fillStyle = this.ink();
      ctx.globalAlpha = 0.08;
      for (const bin of this.data.call.bins)
        ctx.fillRect(Math.round(toX(bin.x)), 0, 1, height);
      ctx.globalAlpha = 0.9;
      ctx.strokeStyle = this.dye(this.data.call.dye);
      ctx.lineWidth = 1.25;
      const top = Math.max(100, other.top || Math.max(...other.y));
      const toY = (signal) => height - 3 - (signal / top) * (height - 14);
      ctx.fillStyle = ctx.strokeStyle;
      for (const { name, x } of this.data.call.bins)
        if (other.alleles.includes(name))
          this.fillPeak(ctx, other.x, other.y, x, toX, toY);
      this.drawLine(ctx, other.x, other.y, toX, toY, ...this.view, width);
    });
  },
});
