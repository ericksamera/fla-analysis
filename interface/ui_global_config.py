# interface/ui_global_config.py

import streamlit as st
from fla_pipeline.config.global_config import GlobalConfig

PLOIDY_LABELS = {
    1: "Haploid (n)",
    2: "Diploid (2n)",
}


def instantiate_global_config():
    if "config" not in st.session_state or st.session_state.config is None:
        st.session_state.config = GlobalConfig()


def global_config_ui():
    cfg = st.session_state.config
    # Older sessions may have been saved with a polyploid setting. Ask for a
    # choice instead of silently analyzing them as diploid.
    ploidy_supported = cfg.ploidy in PLOIDY_LABELS
    if not ploidy_supported:
        st.warning(
            f"This session uses ploidy {cfg.ploidy}, but polyploid genotype calling "
            "is not implemented. Choose haploid or diploid to continue."
        )

    with st.expander("Advanced options", expanded=not ploidy_supported):
        col1, _ = st.columns([3, 5])

        with col1:
            options = list(PLOIDY_LABELS.values())
            selected_label = st.radio(
                "Ploidy",
                options=options,
                index=(
                    options.index(PLOIDY_LABELS[cfg.ploidy])
                    if ploidy_supported
                    else None
                ),
                horizontal=True,
            )

        if selected_label is not None:
            cfg.ploidy = {v: k for k, v in PLOIDY_LABELS.items()}[selected_label]

        cfg.diploid_strategy = "haploid" if cfg.ploidy == 1 else "probabilistic"

        cfg.min_peak_height = st.number_input(
            "Minimum Peak Height",
            value=1000 if not cfg.min_peak_height else cfg.min_peak_height,
        )

        st.session_state.config = cfg

    if not ploidy_supported and cfg.ploidy in PLOIDY_LABELS:
        st.rerun()  # refresh the Run button, which is drawn before this section
