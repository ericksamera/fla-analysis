import math
from collections import Counter

import pandas as pd


def compute_hwe_stats(genotype_df: pd.DataFrame, marker_configs: dict) -> list[dict]:
    """
    Computes per-marker allele frequencies and HWE test results.
    Returns a list of dictionaries with marker, frequencies, and p-value (if available).
    """
    results = []

    for marker in sorted(marker_configs.keys()):
        sub_df = genotype_df[genotype_df["Marker"] == marker]
        # Failed calls and haploid genotypes cannot contribute to the test.
        pairs = [str(g).split("/") for g in sub_df["Genotype"]]
        genotypes = [tuple(sorted(pair)) for pair in pairs if len(pair) == 2]
        alleles = [allele for pair in genotypes for allele in pair]

        if not alleles:
            continue

        allele_counts = Counter(alleles)
        total_alleles = sum(allele_counts.values())
        freqs = {
            allele: count / total_alleles for allele, count in allele_counts.items()
        }
        sorted_alleles = sorted(freqs.items(), key=lambda x: -x[1])

        entry = {
            "marker": marker,
            "allele_frequencies": {a: round(f, 4) for a, f in sorted_alleles},
            "p_value": None,
            "hwe_tested": False,
            "hwe_message": "",
        }

        if len(allele_counts) == 2:
            alleles_sorted = sorted(allele_counts)
            p = freqs[alleles_sorted[0]]
            q = freqs[alleles_sorted[1]]
            expected = {
                (alleles_sorted[0], alleles_sorted[0]): p**2 * len(genotypes),
                (alleles_sorted[1], alleles_sorted[1]): q**2 * len(genotypes),
                (alleles_sorted[0], alleles_sorted[1]): 2 * p * q * len(genotypes),
            }

            observed = Counter(genotypes)
            observed_counts = [observed.get(g, 0) for g in expected]
            expected_counts = list(expected.values())

            if all(e >= 1 for e in expected_counts):
                # One allele frequency is estimated from the data, leaving 1 df.
                statistic = sum(
                    (observed - expected) ** 2 / expected
                    for observed, expected in zip(observed_counts, expected_counts)
                )
                pval = math.erfc(math.sqrt(statistic / 2))
                entry["p_value"] = round(pval, 4)
                entry["hwe_tested"] = True
            else:
                entry["hwe_message"] = "HWE test skipped (expected counts too low)."
        else:
            entry["hwe_message"] = "HWE test only available for biallelic markers."

        results.append(entry)

    return results
