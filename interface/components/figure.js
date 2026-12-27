// "Export figure" on the Results page. Python draws the figure, see figure_svg.py.
//
// figure.py puts this file after shared.js and save.js of the viewer, as one module.

export default function ({ data, parentElement }) {
  const button = make(
    "button",
    { type: "button", class: "fl-btn fl-tall", "aria-haspopup": "menu" },
    "Export figure",
  );
  const menu = make("div", { class: "fl-menu fl-save", role: "menu" });
  const root = make("div", { class: "fl-tv" }, button, menu);
  // Streamlit keeps the styles in here too, so only take out an earlier button.
  parentElement.querySelector(":scope > .fl-tv")?.remove();
  parentElement.append(root);
  const stop = figureMenu(button, menu, () => data);
  return () => {
    stop();
    root.remove();
  };
}
