"""What to cite for the results on screen."""

from pathlib import Path
from typing import Any

import streamlit as st

from fla_pipeline.references import (
    FLARE,
    GROUPS,
    METHODS,
    PROGRAMS,
    Method,
    Reference,
    as_bibtex,
    reference_list,
)

_HERE = Path(__file__).parent
_references = st.components.v2.component(
    "flare_references",
    css=(_HERE / "references.css").read_text(encoding="utf-8"),
    js=(_HERE / "references.js").read_text(encoding="utf-8"),
    isolate_styles=False,
)


def shown(key: str) -> None:
    """Note that a method is behind something on the page. See METHODS for the keys."""
    st.session_state.setdefault("methods_shown", {})[key] = True


def start_over() -> None:
    """Before a page is drawn, because it may show other methods this time."""
    st.session_state["methods_shown"] = {}


@st.dialog("How to cite", width="large")
def cite_dialog() -> None:
    with st.container(horizontal=True, vertical_alignment="center"):
        st.caption("What is behind the results you have open.")
        everything = st.toggle("Every method in FLAre")
    shown_now = set(st.session_state.get("methods_shown", {}))
    _references(
        key="references", data=citations(shown_now, everything), width="stretch"
    )


def citations(used: set[str], everything: bool = False) -> dict[str, Any]:
    """Each method with its papers, and all of them as one list and as BibTeX."""
    groups = {"": [Method("FLAre", (FLARE,))]}
    for group in GROUPS:
        found = [m for key, m in METHODS.items() if key in used and m.group == group]
        if found:
            groups[group] = found
    if everything:
        others = [m for key, m in METHODS.items() if key not in used]
        if others:
            groups["Not in these results"] = others
        groups["If you use the exported files in"] = list(PROGRAMS.values())
    references = reference_list(m for found in groups.values() for m in found)
    return {
        "groups": [
            {
                "title": title,
                "methods": [
                    {"name": m.name, "references": [_parts(r) for r in m.references]}
                    for m in found
                ],
            }
            for title, found in groups.items()
        ],
        "list": "\n\n".join(r.text for r in references),
        "bibtex": as_bibtex(references),
    }


def _parts(reference: Reference) -> dict[str, str]:
    return {
        "text": reference.text,
        "link": reference.link,
        "italic": reference.in_italics,
        "short": reference.short,
    }
