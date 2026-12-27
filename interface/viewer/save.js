// Saving files, and figures as PNG or SVG.
//
// component.py puts this file after shared.js, for the trace viewer and for the
// "Export figure" button of the Results page.

const FIGURE_SCALE = 3; // PNG pixels for each px, about 300 dpi over a page's width
const FIGURE_KINDS = [
  ["png", "PNG", "For slides and documents"],
  ["svg", "SVG", "Sharp at any size, for papers"],
];

function saveFile(blob, name) {
  const link = make("a", {
    href: URL.createObjectURL(blob),
    download: name.replace(/[^\w.-]+/g, "_"),
  });
  link.click();
  window.setTimeout(() => URL.revokeObjectURL(link.href), 10000);
}

/** Save an SVG as it is, or drawn as a PNG. Its size must be in px. */
async function saveFigure(svg, name, kind) {
  const blob = new Blob([svg], { type: "image/svg+xml;charset=utf-8" });
  if (kind === "svg") {
    saveFile(blob, `${name}.svg`);
    return;
  }
  const address = URL.createObjectURL(blob);
  const image = new Image();
  image.src = address;
  await image.decode();
  const canvas = make("canvas", {
    width: image.width * FIGURE_SCALE,
    height: image.height * FIGURE_SCALE,
  });
  const ctx = canvas.getContext("2d");
  ctx.drawImage(image, 0, 0, canvas.width, canvas.height);
  URL.revokeObjectURL(address);
  canvas.toBlob((png) => png && saveFile(png, `${name}.png`), "image/png");
}

/**
 * Let a button open a menu to choose what to save.
 *
 * `figure` gives the SVG and a name when something is chosen. Returns what undoes it.
 */
function figureMenu(button, menu, figure) {
  const show = (open) => {
    menu.hidden = !open;
    button.setAttribute("aria-expanded", String(open));
  };
  menu.replaceChildren(
    ...FIGURE_KINDS.map(([kind, label, about]) =>
      make(
        "button",
        {
          type: "button",
          role: "menuitem",
          class: "fl-item",
          onclick: () => {
            show(false);
            const { svg, name } = figure();
            saveFigure(svg, name, kind);
          },
        },
        make("span", {}, label, make("small", {}, about)),
      ),
    ),
  );
  show(false);
  const toggle = () => show(menu.hidden);
  const away = (event) => {
    if (!menu.contains(event.target) && !button.contains(event.target))
      show(false);
  };
  const escape = (event) => {
    if (event.key === "Escape") show(false);
  };
  button.addEventListener("click", toggle);
  document.addEventListener("pointerdown", away);
  document.addEventListener("keydown", escape);
  return () => {
    button.removeEventListener("click", toggle);
    document.removeEventListener("pointerdown", away);
    document.removeEventListener("keydown", escape);
  };
}
