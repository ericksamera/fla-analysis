"""Made-up genotypes with the answers R gives for them.

hierfstat 0.5 (wc, basic.stats, allelic.richness, genet.dist), adegenet 2.1
(dist.genpop) and ape 5 (nj, hclust, cophenetic).
"""

from fla_pipeline.models.call import Call
from fla_pipeline.models.genotype import GenotypeResult

GENOTYPES = """
n1 North 100/102 150/153 200/200
n2 North 100/100 150/150 200/204
n3 North 102/104 153/156 204/204
n4 North 100/104 150/156 -
n5 North 100/102 156/156 200/208
n6 North 102/102 150/153 200/204
r1 River 104/106 150/150 204/208
r2 River 106/106 153/153 208/208
r3 River 102/106 150/153 208/212
r4 River 104/104 - 204/212
r5 River 106/108 150/159 208/208
i1 Island 108/108 159/159 212/212
i2 Island 106/108 156/159 200/212
i3 Island 108/110 159/162 208/212
i4 Island 110/110 159/159 212/212
c1 Coast 100/110 150/162 200/204
c2 Coast 102/110 153/153 204/204
c3 Coast 100/102 150/153 200/212
c4 Coast 100/100 162/162 200/204
"""
MARKERS = ["M1", "M2", "M3"]


def reference_calls() -> list[Call]:
    calls = []
    for line in GENOTYPES.split("\n"):
        if line:
            name, population, *genotypes = line.split()
            for marker, text in zip(MARKERS, genotypes):
                alleles = [] if text == "-" else [int(a) for a in text.split("/")]
                result = GenotypeResult(marker, alleles)
                calls.append(Call(name, name, population, marker, result))
    return calls
