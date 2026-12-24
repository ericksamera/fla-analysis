import streamlit as st


def run():
    st.title("Welcome to Erick's FLA reporter `FLAre`")
    st.markdown("""
        This app is designed for visualizing and analyzing **Fragment Length Analysis (FLA)** data.

        **Features:**
        - Upload `.fsa` trace files
        - Set marker bin ranges and repeat units
        - Automatically call diploid genotypes with QC
        - Review only the doubtful calls, with every correction recorded
        - Visualize peaks and genotype results
        - Explore population structure (PCoA, FST, Hardy-Weinberg)

        **Next step:** Go to the **Experiment Setup** page to begin.
        """)


run()
