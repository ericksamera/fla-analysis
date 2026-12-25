import streamlit as st
from streamlit.navigation.page import StreamlitPage

from interface.components.files import (
    add_files_dialog,
    clear_dialog,
    export_dialog,
    save_project_button,
)
from interface.session import initialize_session_state, project, show_notices

st.set_page_config(page_title="FLAre", page_icon="🔥", layout="wide")

OLDEST_STREAMLIT = (1, 68)  # as in pyproject.toml

# The trace viewer fills the window down to 12 px above its bottom (FILL_GAP in
# viewer.js), so Streamlit's padding is trimmed to match. The left side puts the
# rail's icons under the logo. These are Streamlit's own test ids, not a public
# API: check this still applies after a Streamlit upgrade.
LAYOUT = """
<style>
[data-testid='stMainBlockContainer'] {padding: 68px 24px 12px 8px}
</style>
"""


def rail() -> None:
    """Session tools beside every page, as icons with tooltips."""
    has_files = bool(project().samples)
    if st.button(
        "", icon=":material/add:", help="Add files", type="tertiary", key="rail_add"
    ):
        add_files_dialog()
    if has_files:
        save_project_button()
        if st.button(
            "",
            icon=":material/download:",
            help="Export peaks and genotypes",
            type="tertiary",
            key="rail_export",
        ):
            export_dialog()
    if st.button(
        "",
        icon=":material/delete_sweep:",
        help="Clear session",
        type="tertiary",
        key="rail_clear",
        disabled=not (has_files or project().markers),
    ):
        clear_dialog()


def needs_update() -> bool:
    """Installing new code does not update Streamlit, so say what to do instead."""
    installed = tuple(map(int, st.__version__.split(".")[:2]))
    if installed >= OLDEST_STREAMLIT:
        return False
    st.error(
        f"FLAre needs Streamlit {'.'.join(map(str, OLDEST_STREAMLIT))} or newer, and "
        f"this is {st.__version__}. Stop the app, then run this in its folder:"
    )
    st.code("pip install -r requirements.txt", language="bash")
    return True


def main() -> None:
    if needs_update():
        return
    initialize_session_state()

    def page(name: str, icon: str, shown: bool = True) -> StreamlitPage:
        # Hidden pages stay registered, so a reload of one is not "Page not found".
        return st.Page(
            f"interface/pages/{name}.py",
            title=name.capitalize(),
            icon=f":material/{icon}:",
            visibility="visible" if shown else "hidden",
        )

    has_files = bool(project().samples)
    has_markers = bool(project().markers)
    traces = page("traces", "insights")
    current_page = st.navigation(
        [
            traces,
            page("samples", "table_view", has_files),
            page("markers", "straighten", has_files or has_markers),
            page("results", "scatter_plot", bool(project().called_samples)),
        ],
        position="top",
    )
    # An empty session has only the start page, also after clearing or reloading.
    empty = not (has_files or has_markers) and current_page.url_path != ""
    if st.session_state.pop("open_traces", False) or empty:
        st.switch_page(traces)

    st.logo("🔥", size="large")
    st.html(LAYOUT)
    with st.container(horizontal=True, gap="small"):
        with st.container(width=44, gap="xsmall", horizontal_alignment="center"):
            rail()
        with st.container():
            show_notices()
            current_page.run()


if __name__ == "__main__":
    main()
