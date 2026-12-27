// The list of papers to cite, each beside the method it is for. Data from cite.py.

function make(tag, attributes = {}, ...children) {
  const element = document.createElement(tag);
  for (const [name, value] of Object.entries(attributes))
    element.setAttribute(name, value);
  element.append(...children);
  return element;
}

/** A button that puts text on the clipboard, and says so on itself for a while. */
function copyButton(label, text, attributes) {
  const button = make("button", { type: "button", ...attributes }, label);
  const say = (message) => {
    button.textContent = message;
    window.setTimeout(() => (button.textContent = label), 2000);
  };
  button.addEventListener("click", () => {
    if (!navigator.clipboard) say("Not allowed here");
    else
      navigator.clipboard.writeText(text).then(
        () => say("Copied"),
        () => say("Not allowed here"),
      );
  });
  return button;
}

/** The reference with its journal or book title in italics, and its link below. */
function paper({ text, link, italic, short }) {
  const body = link ? text.replace(link, "").trim() : text;
  const at = italic ? body.indexOf(italic) : -1;
  const parts =
    at < 0
      ? [body]
      : [
          body.slice(0, at),
          make("em", {}, italic),
          body.slice(at + italic.length),
        ];
  const words = make("p", {}, ...parts);
  if (link) {
    const name = link
      .replace("https://doi.org/", "doi:")
      .replace("https://", "");
    const address = { href: link, target: "_blank", rel: "noopener" };
    words.append(make("br"), make("a", address, name));
  }
  const about = { class: "ref-copy", "aria-label": `Copy ${short}` };
  return make(
    "div",
    { class: "ref-paper" },
    words,
    copyButton("Copy", text, about),
  );
}

function saveText(text, name) {
  const address = URL.createObjectURL(
    new Blob([text], { type: "application/x-bibtex" }),
  );
  make("a", { href: address, download: name }).click();
  window.setTimeout(() => URL.revokeObjectURL(address), 10000);
}

export default function ({ data, parentElement }) {
  const list = make("div", { class: "ref-list", tabindex: "0" });
  for (const { title, methods } of data.groups) {
    if (title) list.append(make("h4", {}, title));
    for (const { name, references } of methods)
      list.append(
        make(
          "div",
          { class: "ref-method" },
          make("strong", {}, name),
          make("div", {}, ...references.map(paper)),
        ),
      );
  }
  const save = make(
    "button",
    { type: "button", class: "ref-button" },
    "Save for Zotero or EndNote",
  );
  save.addEventListener("click", () =>
    saveText(data.bibtex, "fla_references.bib"),
  );
  const copy = { class: "ref-button ref-main" };
  const root = make(
    "div",
    { class: "ref-root" },
    list,
    make(
      "div",
      { class: "ref-end" },
      copyButton("Copy the whole list", data.list, copy),
      save,
    ),
  );
  // Streamlit keeps the styles in here too, so only take out an earlier list.
  parentElement.querySelector(":scope > .ref-root")?.remove();
  parentElement.append(root);
  return () => root.remove();
}
