// Copying peaks, and saving them as a file.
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
    saveFile(
      new Blob([text], { type: "text/csv" }),
      `${sample.name}_peaks.csv`,
    );
  },
});
