import pandas as pd
import streamlit as st

from interface.session import project


def population_groups() -> list[str]:
    """Groups the user added, plus any already given to a sample."""
    added = st.session_state.setdefault("population_groups", ["Pop1", "Pop2"])
    return list(dict.fromkeys([*added, *project().populations, "Unknown"]))


def add_population_group() -> None:
    name = st.session_state["new_group_name"].strip()
    if name and name not in population_groups():
        st.session_state["population_groups"].append(name)
        st.toast(f"Added group: {name}", icon="✨")
    st.session_state["new_group_name"] = ""


def groups_section() -> None:
    in_use = set(project().populations)
    selection = st.pills("Population Groups", population_groups(), key="group_pills")
    if selection in in_use:
        st.caption(f"{selection} is used by samples, so it can't be removed.")
    elif selection in st.session_state["population_groups"]:
        if st.button(f"Remove {selection}", icon=":material/delete:"):
            st.session_state["population_groups"].remove(selection)
            st.rerun()
    st.text_input(
        "New group name",
        key="new_group_name",
        on_change=add_population_group,
        label_visibility="collapsed",
        placeholder="Type name + Enter to add",
    )


def samples_section() -> None:
    samples = project().samples
    edited = st.data_editor(
        pd.DataFrame(
            [
                {
                    "Filename": f"{sample_id}.fsa",
                    "Sample Name": sample.name,
                    "Population": sample.population,
                }
                for sample_id, sample in samples.items()
            ]
        ),
        disabled=["Filename"],
        column_config={
            "Population": st.column_config.SelectboxColumn(
                options=population_groups(), required=True
            )
        },
        width="stretch",
        hide_index=True,
    )
    if st.button("💾 Save Metadata Changes"):
        for sample, row in zip(samples.values(), edited.to_dict("records")):
            for field in ("Sample Name", "Population"):
                if pd.notna(row[field]):
                    sample.metadata[field] = row[field]
        st.success("Metadata updated.")


def run() -> None:
    st.title("Sample Metadata Editor")
    if not project().samples:
        st.warning("No samples found. Please upload files first.")
        return
    with st.expander("Extra options", expanded=True):
        groups_section()
    samples_section()


run()
