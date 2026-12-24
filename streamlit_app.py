import streamlit as st
from streamlit.navigation.page import StreamlitPage

from fla_pipeline.config.version import __COMMENT__, __VERSION__
from interface.components.session_controls import (
    session_export_button,
    session_import_button,
    session_restart_button,
    unsaved_reviews_notice,
)
from interface.session import (
    initialize_session_state,
    normalize_session_state,
    show_import_warnings,
)

st.set_page_config(
    page_title="FLAre | FLA reporter",
    page_icon=":fire:",
    layout="wide",
    initial_sidebar_state="expanded",
)


def main() -> None:
    initialize_session_state()
    normalize_session_state()

    with st.sidebar:
        st.caption("Session Options")
        col_export, col_import, col_reset = st.columns([2, 2, 1], border=False)
        with col_import:
            session_export_button()
        with col_export:
            session_import_button()

        with col_reset:
            session_restart_button()
        unsaved_reviews_notice()

    def page(name: str, title: str, icon: str) -> StreamlitPage:
        return st.Page(
            f"interface/pages/{name}.py", title=title, icon=f":material/{icon}:"
        )

    samples = st.session_state.samples
    pages = [
        page("home", "Home", "info"),
        page("setup", "Experiment Setup", "file_present"),
    ]
    results_page = None
    if samples:
        pages.append(page("metadata", "Sample Metadata Editor", "view_list"))
        pages.append(page("peak_viewer", "Peak Viewer", "insights"))
    if any(sample.marker_results for sample in samples.values()):
        results_page = page("review", "Results & Review", "fact_check")
        pages += [results_page, page("analysis", "Analysis", "analytics")]

    current_page = st.navigation({"Analysis Tools": pages})
    if st.session_state.pop("open_results", False) and results_page is not None:
        st.switch_page(results_page)
    show_import_warnings()
    current_page.run()

    st.divider()
    st.caption(
        f"[fla-analysis v {__VERSION__}{': ' + __COMMENT__ if __COMMENT__ else ''}](https://github.com/ericksamera/fla-analysis) | Developed by Erick Samera ([@ericksamera](https://github.com/ericksamera))"
    )


if __name__ == "__main__":
    main()
