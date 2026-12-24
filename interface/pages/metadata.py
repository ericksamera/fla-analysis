import pandas as pd
import streamlit as st


def run():

    def add_population_group():
        new_group = st.session_state.get("new_group_name", "").strip()
        if not new_group:
            return

        group_list = st.session_state.setdefault("population_groups", [])
        if new_group not in group_list:
            group_list.append(new_group)
            st.toast(f"Added group: {new_group}", icon="✨")

        st.session_state["new_group_name"] = ""

    st.title("Sample Metadata Editor")

    if not st.session_state.samples:
        st.warning("No samples found. Please upload files first.")
        return

    with st.expander("Extra options", expanded=True):
        st.session_state.setdefault("population_groups", ["Pop1", "Pop2", "Unknown"])

        left, right = st.columns([3, 2])

        with left:
            selection = st.pills(
                label="Population Groups",
                options=st.session_state["population_groups"],
                selection_mode="single",
                key="group_pills",
            )
            if selection and st.button(f"Remove {selection}", icon=":material/delete:"):
                st.session_state["population_groups"].remove(selection)
                st.toast(f"Removed group: {selection}", icon="🗑️")
                st.rerun()
            st.text_input(
                "New group name",
                key="new_group_name",
                on_change=add_population_group,
                label_visibility="collapsed",
                placeholder="Type name + Enter to add",
            )

        with right:
            pass

    # Aggregate sample metadata
    rows = []

    for sample in st.session_state.samples.values():
        sid = sample.sample_id
        meta = sample.metadata.copy()

        meta.setdefault("Sample Name", sid.split("_")[0])
        meta.setdefault("Population", "Unknown")

        rows.append(
            {
                "UID": sample.sample_uid,
                "Filename": sid + ".fsa",
                "Sample Name": meta.get("Sample Name", sid.split("_")[0]),
                "Population": meta.get("Population", "Unknown"),
            }
        )

    df = pd.DataFrame(rows)

    # --- Dynamic dropdown for population field ---
    pop_options = st.session_state.get("population_groups", []) or ["Unknown"]
    column_config = {
        "Population": st.column_config.SelectboxColumn(
            label="Population", options=pop_options, required=True
        )
    }

    column_order = ["Filename", "Sample Name", "Population"]
    edited = st.data_editor(
        df,
        column_order=column_order,
        disabled=["Filename"],
        column_config=column_config,
        width="stretch",
        hide_index=True,
    )

    if st.button("💾 Save Metadata Changes"):
        for _, row in edited.iterrows():
            uid = row["UID"]
            for s in st.session_state.samples.values():
                if s.sample_uid == uid:
                    s.metadata.update(
                        {
                            key: row[key]
                            for key in ("Sample Name", "Population")
                            if pd.notna(row[key])
                        }
                    )
                    break
        st.success("Metadata updated.")


run()
