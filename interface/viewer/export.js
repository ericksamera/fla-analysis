// Copying peaks, and saving them or the trace as a file.
//
// component.py puts this file after viewer.js, as one module. It adds to Viewer.

Object.assign(Viewer.prototype, {
  copyPeaks(peaks) {
    const rows = [
      ["Dye", "Size (bp)", "Height"],
      ...peaks.map((p) => [p.dye, p.size.toFixed(2), p.height]),
    ];
    const text = rows.map((row) => row.join("\t")).join("\n");
    const done = (message) => this.say(message);
    if (!navigator.clipboard) {
      done("This browser does not allow copying here. Use Download CSV.");
      return;
    }
    navigator.clipboard.writeText(text).then(
      () => done(`${peaks.length} peak${peaks.length === 1 ? "" : "s"} copied`),
      () => done("The browser did not allow copying. Use Download CSV."),
    );
  },

  /** A short message over the trace. */
  say(message) {
    const { tip } = this.el;
    tip.textContent = message;
    tip.style.left = "8px";
    tip.style.top = "8px";
    tip.hidden = false;
    window.clearTimeout(this.quiet);
    this.quiet = window.setTimeout(() => (tip.hidden = true), 2500);
  },

  save(blob, name) {
    const link = make("a", {
      href: URL.createObjectURL(blob),
      download: name.replace(/[^\w.-]+/g, "_"),
    });
    link.click();
    window.setTimeout(() => URL.revokeObjectURL(link.href), 10000);
  },

  downloadPeaks() {
    const { sample } = this.data;
    const quote = (value) =>
      /[",\n]/.test(value) ? `"${value.replaceAll('"', '""')}"` : value;
    const rows = [["Sample", "Dye", "Size (bp)", "Height", "Marker"]];
    for (const p of this.visiblePeaks())
      rows.push([
        sample.name,
        p.dye,
        p.size.toFixed(2),
        String(p.height),
        p.marker,
      ]);
    const text = rows.map((row) => row.map(quote).join(",")).join("\r\n");
    this.save(
      new Blob([text], { type: "text/csv" }),
      `${sample.name}_peaks.csv`,
    );
  },

  exportFigure() {
    const { sample, call } = this.data;
    const scale = 3;
    const title = 30;
    const canvas = make("canvas");
    canvas.width = this.width * scale;
    canvas.height = (this.height + title) * scale;
    const ctx = canvas.getContext("2d");
    ctx.scale(scale, scale);
    ctx.fillStyle = this.ink("--st-background-color", "#ffffff");
    ctx.fillRect(0, 0, this.width, title);
    ctx.translate(0, title);
    this.paint(ctx, this.width, this.height);
    ctx.fillStyle = this.ink();
    ctx.font = `600 15px ${getComputedStyle(this.root).fontFamily}`;
    const name = call
      ? `${sample.name} ${call.marker} ${this.chosen().join("/") || "no call"}`
      : sample.name;
    ctx.fillText(name, 8, -10);
    canvas.toBlob((blob) => blob && this.save(blob, `${name}.png`));
    this.draw();
  },
});
