"""Results for each population: its diversity, and how far it is from the others."""

import numpy as np
import pandas as pd
import streamlit as st

from fla_pipeline.analysis.allele_counts import AlleleCounts, population_names
from fla_pipeline.analysis.distance import population_distances
from fla_pipeline.analysis.diversity import diversity
from fla_pipeline.analysis.fst_analysis import fst
from fla_pipeline.config.distance_config import PopulationMetric
from fla_pipeline.models.call import Call
from interface.components.cite import shown
from interface.components.closeness import choose_metric
from interface.plotting.population_plots import with_symbol

METRICS: dict[PopulationMetric, str] = {
    "nei_1983": "Nei (1983)",
    "nei_1972": "Nei (1972)",
    "fst": "FST",
}
ABOUT_METRIC: dict[PopulationMetric, str] = {
    "nei_1983": "Nei (1983) usually finds the right branches with microsatellites.",
    "nei_1972": "Nei (1972) is the standard distance, which grows with time.",
    "fst": "FST is the share of variety that lies between two populations.",
}
NONE = "–"
DIGITS = {
    "Samples": 0,
    "Alleles per marker": 1,
    "Allelic richness": 1,
    "Alleles found only here": 0,
}


def number(value: float | None, digits: int = 2) -> str:
    return NONE if value is None or not np.isfinite(value) else f"{value:.{digits}f}"


def population_columns(populations: list[str]) -> dict:
    return {
        name: st.column_config.Column(with_symbol(name, populations), alignment="right")
        for name in populations
    }


def population_tab(calls: list[Call], counts: list[AlleleCounts]) -> None:
    with st.container(key="beside-populations"):
        left, right = st.columns(2, gap="large")
    with left:
        diversity_section(calls)
    with right:
        distance_section(calls)
        fst_section(counts)


def diversity_section(calls: list[Call]) -> None:
    st.markdown("**Diversity in each population**")
    result = diversity(calls)
    shown("expected")
    shown("richness")
    table = result.table.T.astype(float)
    st.dataframe(
        pd.DataFrame(
            {
                population: [
                    number(value, DIGITS.get(str(row), 2))
                    for row, value in table[population].items()
                ]
                for population in table
            },
            index=table.index,
        ),
        column_config=population_columns(list(map(str, table))),
    )
    st.caption(
        "Averages over markers. Allelic richness is the number of alleles expected in "
        f"{result.richness_copies} allele copies from each population, so populations "
        "of different sizes can be compared. An FIS above 0 means fewer heterozygotes "
        "than expected."
    )


def distance_section(calls: list[Call]) -> None:
    populations = population_names(calls)
    if len(populations) < 2:
        st.markdown("**Distance between populations**")
        one_population()
        return
    with st.container(horizontal=True, vertical_alignment="center"):
        st.markdown("**Distance between populations**", width="stretch")
        metric = choose_metric("table", METRICS, "population_metric")
    shown(metric)
    matrix = population_distances(calls, metric).matrix.to_numpy()
    st.dataframe(
        distance_table(matrix, populations),
        column_config=population_columns(populations),
    )
    st.caption(f"{closest_and_furthest(matrix, populations)} {ABOUT_METRIC[metric]}")


def one_population() -> None:
    st.info("All samples are in one population.")
    st.page_link("interface/pages/samples.py", label="Name populations in Samples")


def distance_table(
    matrix: np.ndarray, populations: list[str]
) -> "pd.io.formats.style.Styler":
    """Each pair once, in a stronger blue the further apart it is."""
    known = matrix[np.isfinite(matrix)]
    most = known.max() or 1.0

    def blue(value: float) -> str:
        share = max(0.0, value) / most if np.isfinite(value) else 0.0
        return f"background-color: rgba(126, 162, 255, {0.4 * share:.2f})"

    index = [with_symbol(name, populations) for name in populations]
    pairs = np.tril(np.ones(matrix.shape, dtype=bool), -1)
    styles = pd.DataFrame("", index=index, columns=populations)
    texts = styles.copy()
    for row, column in zip(*np.nonzero(pairs)):
        value = float(matrix[row, column])
        texts.iloc[row, column] = number(value, 3)
        styles.iloc[row, column] = blue(value)
    return texts.style.apply(lambda _: styles, axis=None)


def closest_and_furthest(matrix: np.ndarray, populations: list[str]) -> str:
    """In words, if there is more than one pair to compare."""
    pairs = {
        (populations[a], populations[b]): float(matrix[a, b])
        for a, b in zip(*np.triu_indices(len(populations), 1))
        if np.isfinite(matrix[a, b])
    }
    if len(set(pairs.values())) < 2:
        return ""
    close, far = min(pairs, key=pairs.__getitem__), max(pairs, key=pairs.__getitem__)
    return (
        f"Stronger blue means further apart. {' and '.join(close)} are the closest, "
        f"{' and '.join(far)} the furthest apart."
    )


def fst_section(counts: list[AlleleCounts]) -> None:
    overall = fst(counts)
    if overall is None:
        return
    shown("fst")
    st.metric("FST over all markers", f"{overall:.3f}", border=True)
    st.caption("Weir and Cockerham. 0 means the populations don't differ.")
