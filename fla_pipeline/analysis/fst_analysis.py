from collections import Counter, defaultdict

import pandas as pd

from fla_pipeline.models.call import Call


def _heterozygosity(frequencies: dict[int, float]) -> float:
    return 1 - sum(f**2 for f in frequencies.values())


def calculate_fst_per_marker(calls: list[Call]) -> pd.DataFrame:
    """
    Calculates per-marker FST using the classic Nei 1973 definition:
    FST = (HT - HS) / HT
    where:
      - HT is total expected heterozygosity (global allele frequencies)
      - HS is mean expected heterozygosity within subpopulations
    Every population counts equally, however many samples it has.
    """
    alleles: dict[str, dict[str, list[int]]] = defaultdict(lambda: defaultdict(list))
    for call in calls:
        # Failed calls and haploid genotypes cannot contribute.
        if len(call.alleles) == 2:
            alleles[call.marker][call.population] += call.alleles

    results = []
    for marker, by_population in sorted(alleles.items()):
        frequencies = [
            {a: n / len(found) for a, n in Counter(found).items()}
            for _, found in sorted(by_population.items())
        ]
        overall: dict[int, float] = defaultdict(float)
        for population in frequencies:
            for allele, frequency in population.items():
                overall[allele] += frequency / len(frequencies)

        ht = _heterozygosity(overall)
        hs = sum(map(_heterozygosity, frequencies)) / len(frequencies)
        fst = (ht - hs) / ht if ht > 0 else 0.0
        results.append({"Marker": marker, "FST": fst, "HT": ht, "HS": hs})

    return pd.DataFrame(results, columns=["Marker", "FST", "HT", "HS"]).sort_values(
        "FST", ascending=False
    )
