import streamlit as st
from streamlit.navigation.page import StreamlitPage

from interface.components.autosave import autosave
from interface.components.files import (
    add_files_dialog,
    clear_dialog,
    example_note,
    export_dialog,
    open_dialog,
    rail_save,
)
from interface.session import initialize_session_state, project, show_notices

st.set_page_config(page_title="FLAre", page_icon="🔥", layout="wide")

OLDEST_STREAMLIT = (1, 68)  # as in pyproject.toml

# The trace viewer fills the window down to 12 px above its bottom (FILL_GAP in
# shared.js), so Streamlit's padding is trimmed to match. The left side puts the
# rail's icons under the logo. These are Streamlit's own test ids, not a public
# API: check this still applies after a Streamlit upgrade.
LAYOUT = """
<style>
[data-testid='stMainBlockContainer'] {padding: 68px 24px 12px 8px}
div:has(> .st-key-rail) {position: sticky; top: 68px; align-self: flex-start}
.st-key-rail button {width: 52px; min-height: 46px; padding: 4px 0}
.st-key-rail button > div, .st-key-rail button > div > span
  {display: flex; flex-direction: column; align-items: center; gap: 1px}
.st-key-rail button p {font-size: 12px}
/* Fields that would be cut off go to a second row. */
.st-key-marker-fields [data-testid='stHorizontalBlock'] {flex-wrap: wrap}
.st-key-marker-fields [data-testid='stColumn'] {min-width: 118px}
.st-key-marker-fields [data-testid='stColumn']:is(:nth-child(6), :nth-child(8))
  {min-width: 172px}
/* Two columns of results that go below each other in a narrow window. */
[class*='st-key-beside-'] > [data-testid='stLayoutWrapper'] > [data-testid='stHorizontalBlock']
  {flex-wrap: wrap}
[class*='st-key-beside-'] [data-testid='stColumn'] {min-width: min(100%, 460px)}
/* Beside the pages' names, if the window is wide enough for both. */
@media (min-width: 1000px) {
  div:has(> .st-key-example-note) {position: fixed; top: 10px; right: 64px;
    width: auto; z-index: 1000000}
  .st-key-example-note {flex-wrap: nowrap}
}
</style>
"""


def rail() -> None:
    """Session tools beside every page."""
    has_files = bool(project().samples)

    def tool(label: str, icon: str, about: str, disabled: bool = False) -> bool:
        return st.button(
            label,
            icon=f":material/{icon}:",
            help=about,
            type="tertiary",
            key=f"rail_{label.lower()}",
            disabled=disabled,
        )

    if tool("Add", "add", "Add .fsa files or a marker list"):
        add_files_dialog()
    if tool("Open", "folder_open", "Open a saved project"):
        open_dialog()
    if has_files:
        rail_save()
        if tool("Export", "download", "Peaks, genotypes and files for other programs"):
            export_dialog()
    if tool(
        "Clear",
        "delete_sweep",
        "Clear session",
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
        with st.container(
            width=52, gap="xsmall", horizontal_alignment="center", key="rail"
        ):
            rail()
        with st.container():
            example_note()
            show_notices()
            current_page.run()
    # The start page talks to the browser itself.
    if project().samples:
        autosave()


if __name__ == "__main__":
    main()
