"""What to cite for the results on screen."""

import streamlit as st

from fla_pipeline.references import (
    FLARE,
    METHODS,
    PROGRAMS,
    Method,
    as_bibtex,
    reference_list,
)


def shown(key: str) -> None:
    """Note that a method is behind something on the page. See METHODS for the keys."""
    st.session_state.setdefault("methods_shown", {})[key] = True


def start_over() -> None:
    """Before a page is drawn, because it may show other methods this time."""
    st.session_state["methods_shown"] = {}


@st.dialog("How to cite", width="large")
def cite_dialog() -> None:
    everything = st.toggle(
        "Every method in FLAre", help="Otherwise only those behind the current results"
    )
    used = st.session_state.get("methods_shown", {})
    methods = [m for key, m in METHODS.items() if everything or key in used]
    st.markdown(f"- **FLAre** · [Samera {FLARE.year}]({FLARE.link})")
    _list(methods)
    if everything:
        st.markdown("**If you use the exported files in**")
        _list(list(PROGRAMS.values()))
        methods += PROGRAMS.values()
    references = reference_list(methods)
    st.markdown("**Reference list**")
    st.code("\n\n".join(r.text for r in references), language=None, wrap_lines=True)
    with st.container(horizontal=True, vertical_alignment="center"):
        st.download_button(
            "Save for Zotero or EndNote (BibTeX)",
            as_bibtex(references),
            file_name="fla_references.bib",
            mime="application/x-bibtex",
            icon=":material/download:",
            on_click="ignore",
        )
        st.caption("Journals differ in style, so let your reference manager format it.")


def _list(methods: list[Method]) -> None:
    lines = []
    for method in methods:
        papers = ", ".join(
            f"[{r.short}]({r.link})" if r.link else r.short for r in method.references
        )
        lines.append(f"- {method.name} · {papers}")
    st.markdown("\n".join(lines))
