import streamlit as st

from fla_pipeline.models.call import genotype_text
from fla_pipeline.models.genotype import GenotypeResult
from fla_pipeline.models.sample import Sample
from interface.plotting.channel_traces import (
    make_per_channel_figure,
    make_total_trace_figure,
)
from interface.session import project


def choose_sample() -> Sample:
    samples = project().samples
    ids = list(samples)
    # Widget state is dropped when leaving the page, so keep a copy.
    if st.session_state.get("viewer_sample") not in samples:
        previous = st.session_state.get("selected_sample")
        st.session_state["viewer_sample"] = previous if previous in samples else ids[0]

    def step(offset: int) -> None:
        index = ids.index(st.session_state["viewer_sample"]) + offset
        st.session_state["viewer_sample"] = ids[index % len(ids)]

    with st.container(horizontal=True, vertical_alignment="bottom"):
        selected = st.selectbox("Select Sample", ids, key="viewer_sample")
        st.button("Previous", shortcut="Left", on_click=step, args=(-1,))
        st.button("Next", shortcut="Right", on_click=step, args=(1,))
    st.session_state["selected_sample"] = selected
    return samples[selected]


def genotypes_sidebar(results: dict[str, GenotypeResult]) -> None:
    dyes = {m.marker: m.channel for m in project().markers}
    with st.sidebar:
        st.dataframe(
            [
                {
                    "Marker": name,
                    "Dye": dyes.get(name, "—"),
                    "Genotype": genotype_text(result.alleles, "-"),
                    "Conf.": round(result.confidence, 3),
                }
                for name, result in results.items()
            ],
            width="stretch",
            hide_index=True,
        )
        marker = st.selectbox("Select Marker", list(results))
        with st.container(height=200, border=False):
            for flag in results[marker].qc_flags or ["No QC flags."]:
                st.caption(f":material/info: {flag}")


def run() -> None:
    if not project().samples:
        st.warning("No samples found. Please upload files first.")
        return
    sample = choose_sample()
    if sample.marker_results:
        genotypes_sidebar(sample.marker_results)
    if sample.trace is None:
        st.info("No FSA trace data available for this sample.")
        return

    markers, config = project().markers, project().config
    st.plotly_chart(make_total_trace_figure(sample, markers, config), width="stretch")
    # Only the chosen channel is drawn; drawing all of them slows every click.
    channel = st.pills("Show one channel", list(sample.trace.channels))
    if channel is not None:
        figure = make_per_channel_figure(channel, sample, markers, config)
        st.plotly_chart(figure, width="stretch")


run()
