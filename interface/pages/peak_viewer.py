import streamlit as st

from fla_pipeline.config import GlobalConfig
from fla_pipeline.models.sample import Sample
from interface.plotting.channel_traces import (
    make_per_channel_figure,
    make_total_trace_figure,
)


class PeakVisualizerApp:
    def __init__(self):
        self.config = st.session_state.config or GlobalConfig()

    def render(self):

        if not st.session_state.samples:
            st.warning("No samples found. Please upload files first.")
            return

        sample_ids = list(st.session_state.samples.keys())
        if st.session_state.get("viewer_sample") not in sample_ids:
            previous = st.session_state.get("selected_sample")
            st.session_state["viewer_sample"] = (
                previous if previous in sample_ids else sample_ids[0]
            )

        def step(offset: int) -> None:
            index = sample_ids.index(st.session_state["viewer_sample"]) + offset
            st.session_state["viewer_sample"] = sample_ids[index % len(sample_ids)]

        with st.container(horizontal=True, vertical_alignment="bottom"):
            selected = st.selectbox("Select Sample", sample_ids, key="viewer_sample")
            st.button("Previous", shortcut="Left", on_click=step, args=(-1,))
            st.button("Next", shortcut="Right", on_click=step, args=(1,))
        st.session_state.selected_sample = selected
        self.sample: Sample = st.session_state.samples[selected]

        self._init_sidebar()
        if self.sample.fsa_data is None:
            st.info("No FSA trace data available for this sample.")
            return
        self._plot_total_trace()
        self._plot_per_channel()

    def _init_sidebar(self):
        if not self.sample.marker_results:
            return

        results = self.sample.marker_results
        icon_map = {
            "were removed": ":material/filter_alt:",
            "but within": ":material/auto_fix_normal:",
            "homozygous": ":material/mode:",
        }

        self._display_genotyping()

        with st.sidebar:
            marker_list = list(results.keys())
            marker_selected = st.selectbox("Select Marker", marker_list)
            self._display_qc(
                marker_selected, results[marker_selected].qc_flags, icon_map
            )

    def _display_qc(self, marker: str, flags: list[str], icon_map: dict):
        with st.container(height=200, border=False):
            if not flags:
                st.success("No QC flags!", icon=":material/check_circle_outline:")
                return
            for flag in flags:
                icon = next(
                    (icon for substr, icon in icon_map.items() if substr in flag),
                    ":material/info:",
                )
                st.caption(f"{icon} {flag}")

    def _display_genotyping(self):
        with st.sidebar:
            with st.container(border=False):
                table_data = []
                marker_configs = {m.marker: m for m in st.session_state.marker_list}

                for marker_name, result in (self.sample.marker_results or {}).items():
                    mcfg = marker_configs.get(marker_name)
                    table_data.append(
                        {
                            "Marker": marker_name,
                            "Dye": mcfg.channel if mcfg is not None else "—",
                            "Genotype": (
                                "/".join(map(str, result.alleles))
                                if result.alleles
                                else "-"
                            ),
                            "Conf.": round(result.confidence, 3),
                        }
                    )

                st.dataframe(table_data, width="stretch", hide_index=True)

    def _plot_total_trace(self):
        fig = make_total_trace_figure(
            self.sample,
            st.session_state.marker_list,
            self.config,
        )
        st.plotly_chart(fig, width="stretch")

    def _plot_per_channel(self):
        fsa_data = self.sample.fsa_data
        if fsa_data is None:
            return
        channels = fsa_data["channels"]

        # Only the chosen channel is drawn; drawing all of them slows every click.
        ch = st.pills("Show one channel", list(channels), key="viewer_channel")
        if ch is None:
            return
        fig = make_per_channel_figure(
            ch,
            self.sample,
            st.session_state.marker_list,
            self.config,
        )
        st.plotly_chart(fig, width="stretch")


# Streamlit entrypoint
def run():
    PeakVisualizerApp().render()


run()
