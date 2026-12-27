"""What to cite for each method, and FLAre itself.

The details of every paper were compared with its record in a registry, such as Crossref.
Do the same for one you add: a wrong DOI ends up in other people's papers.
"""

from collections.abc import Iterable, Sequence
from dataclasses import dataclass

from fla_pipeline.config.version import __VERSION__, RELEASED

HOME = "https://github.com/ericksamera/fla-analysis"


@dataclass(frozen=True)
class Reference:
    key: str  # for BibTeX
    authors: tuple[str, ...]  # as "Family, A. B."
    year: int
    title: str
    source: str  # journal, or publisher of a book
    volume: str = ""
    pages: str = ""
    doi: str = ""
    kind: str = "article"  # or "book" or "software", as BibTeX names them

    @property
    def link(self) -> str:
        if self.kind == "software":
            return HOME
        return f"https://doi.org/{self.doi}" if self.doi else ""

    @property
    def in_italics(self) -> str:
        """The part of `text` that is usually in italics."""
        return {"article": self.source, "book": self.title}.get(self.kind, "")

    @property
    def text(self) -> str:
        """For a reference list."""
        names = list(self.authors)
        who = names[0] if len(names) == 1 else f"{', '.join(names[:-1])} & {names[-1]}"
        where = ", ".join(part for part in (self.source, self.volume) if part)
        pages = f", {self.pages.replace('-', '–')}" if self.pages else ""
        parts = f"{who} ({self.year}). {self.title}. {where}{pages}."
        return f"{parts} {self.link}".strip()

    @property
    def short(self) -> str:
        """For the running text, such as "Bruvo et al. 2004"."""
        names = [author.split(",")[0] for author in self.authors]
        who = " & ".join(names) if len(names) < 3 else f"{names[0]} et al."
        return f"{who} {self.year}"


@dataclass(frozen=True)
class Method:
    name: str  # as in the app
    references: tuple[Reference, ...]
    group: str = ""  # the part of the results it belongs to


FLARE = Reference(
    "flare",
    ("Samera, G. J.",),
    int(RELEASED[:4]),
    f"FLAre: fragment length analysis reporter for microsatellites (version {__VERSION__})",
    "Computer software",
    kind="software",
)
BRUVO = Reference(
    "bruvo2004",
    (
        "Bruvo, R.",
        "Michiels, N. K.",
        "D’Souza, T. G.",
        "Schulenburg, H.",
    ),
    2004,
    "A simple method for the calculation of microsatellite genotype distances "
    "irrespective of ploidy level",
    "Molecular Ecology",
    volume="13",
    pages="2101-2106",
    doi="10.1111/j.1365-294X.2004.02209.x",
)
BOWCOCK = Reference(
    "bowcock1994",
    (
        "Bowcock, A. M.",
        "Ruiz-Linares, A.",
        "Tomfohrde, J.",
        "Minch, E.",
        "Kidd, J. R.",
        "Cavalli-Sforza, L. L.",
    ),
    1994,
    "High resolution of human evolutionary trees with polymorphic " "microsatellites",
    "Nature",
    volume="368",
    pages="455-457",
    doi="10.1038/368455a0",
)
NEI_1972 = Reference(
    "nei1972",
    ("Nei, M.",),
    1972,
    "Genetic distance between populations",
    "The American Naturalist",
    volume="106",
    pages="283-292",
    doi="10.1086/282771",
)
NEI_1983 = Reference(
    "nei1983",
    (
        "Nei, M.",
        "Tajima, F.",
        "Tateno, Y.",
    ),
    1983,
    "Accuracy of estimated phylogenetic trees from molecular data. II. Gene "
    "frequency data",
    "Journal of Molecular Evolution",
    volume="19",
    pages="153-170",
    doi="10.1007/BF02300753",
)
NEI_1987 = Reference(
    "nei1987",
    ("Nei, M.",),
    1987,
    "Molecular evolutionary genetics",
    "Columbia University Press",
    doi="10.7312/nei-92038",
    kind="book",
)
WEIR = Reference(
    "weir1984",
    (
        "Weir, B. S.",
        "Cockerham, C. C.",
    ),
    1984,
    "Estimating F-statistics for the analysis of population structure",
    "Evolution",
    volume="38",
    pages="1358-1370",
    doi="10.1111/j.1558-5646.1984.tb05657.x",
)
JACCARD = Reference(
    "jaccard1912",
    ("Jaccard, P.",),
    1912,
    "The distribution of the flora in the alpine zone",
    "New Phytologist",
    volume="11",
    pages="37-50",
    doi="10.1111/j.1469-8137.1912.tb05611.x",
)
GOWER = Reference(
    "gower1966",
    ("Gower, J. C.",),
    1966,
    "Some distance properties of latent root and vector methods used in "
    "multivariate analysis",
    "Biometrika",
    volume="53",
    pages="325-338",
    doi="10.1093/biomet/53.3-4.325",
)
SAITOU = Reference(
    "saitou1987",
    (
        "Saitou, N.",
        "Nei, M.",
    ),
    1987,
    "The neighbor-joining method: a new method for reconstructing phylogenetic "
    "trees",
    "Molecular Biology and Evolution",
    volume="4",
    pages="406-425",
    doi="10.1093/oxfordjournals.molbev.a040454",
)
SOKAL = Reference(
    "sokal1958",
    (
        "Sokal, R. R.",
        "Michener, C. D.",
    ),
    1958,
    "A statistical method for evaluating systematic relationships",
    "University of Kansas Science Bulletin",
    volume="38",
    pages="1409-1438",
)
FELSENSTEIN = Reference(
    "felsenstein1985",
    ("Felsenstein, J.",),
    1985,
    "Confidence limits on phylogenies: an approach using the bootstrap",
    "Evolution",
    volume="39",
    pages="783-791",
    doi="10.1111/j.1558-5646.1985.tb00420.x",
)
HURLBERT = Reference(
    "hurlbert1971",
    ("Hurlbert, S. H.",),
    1971,
    "The nonconcept of species diversity: a critique and alternative parameters",
    "Ecology",
    volume="52",
    pages="577-586",
    doi="10.2307/1934145",
)
MOUSADIK = Reference(
    "elmousadik1996",
    (
        "El Mousadik, A.",
        "Petit, R. J.",
    ),
    1996,
    "High level of genetic differentiation for allelic richness among "
    "populations of the argan tree [Argania spinosa (L.) Skeels] endemic to "
    "Morocco",
    "Theoretical and Applied Genetics",
    volume="92",
    pages="832-839",
    doi="10.1007/BF00221895",
)
GUO = Reference(
    "guo1992",
    (
        "Guo, S. W.",
        "Thompson, E. A.",
    ),
    1992,
    "Performing the exact test of Hardy-Weinberg proportion for multiple " "alleles",
    "Biometrics",
    volume="48",
    pages="361-372",
    doi="10.2307/2532296",
)
HOLM = Reference(
    "holm1979",
    ("Holm, S.",),
    1979,
    "A simple sequentially rejective multiple test procedure",
    "Scandinavian Journal of Statistics",
    volume="6",
    pages="65-70",
)
OOSTERHOUT = Reference(
    "vanoosterhout2004",
    (
        "van Oosterhout, C.",
        "Hutchinson, W. F.",
        "Wills, D. P. M.",
        "Shipley, P.",
    ),
    2004,
    "MICRO-CHECKER: software for identifying and correcting genotyping errors "
    "in microsatellite data",
    "Molecular Ecology Notes",
    volume="4",
    pages="535-538",
    doi="10.1111/j.1471-8286.2004.00684.x",
)
KALINOWSKI = Reference(
    "kalinowski2006",
    (
        "Kalinowski, S. T.",
        "Taper, M. L.",
    ),
    2006,
    "Maximum likelihood estimation of the frequency of null alleles at "
    "microsatellite loci",
    "Conservation Genetics",
    volume="7",
    pages="991-995",
    doi="10.1007/s10592-006-9134-9",
)
WAITS = Reference(
    "waits2001",
    (
        "Waits, L. P.",
        "Luikart, G.",
        "Taberlet, P.",
    ),
    2001,
    "Estimating the probability of identity among genotypes in natural "
    "populations: cautions and guidelines",
    "Molecular Ecology",
    volume="10",
    pages="249-256",
    doi="10.1046/j.1365-294X.2001.01185.x",
)
GENALEX = Reference(
    "peakall2012",
    (
        "Peakall, R.",
        "Smouse, P. E.",
    ),
    2012,
    "GenAlEx 6.5: genetic analysis in Excel. Population genetic software for "
    "teaching and research—an update",
    "Bioinformatics",
    volume="28",
    pages="2537-2539",
    doi="10.1093/bioinformatics/bts460",
)
GENEPOP = Reference(
    "rousset2008",
    ("Rousset, F.",),
    2008,
    "GENEPOP’007: a complete re-implementation of the GENEPOP software for "
    "Windows and Linux",
    "Molecular Ecology Resources",
    volume="8",
    pages="103-106",
    doi="10.1111/j.1471-8286.2007.01931.x",
)
STRUCTURE = Reference(
    "pritchard2000",
    (
        "Pritchard, J. K.",
        "Stephens, M.",
        "Donnelly, P.",
    ),
    2000,
    "Inference of population structure using multilocus genotype data",
    "Genetics",
    volume="155",
    pages="945-959",
    doi="10.1093/genetics/155.2.945",
)

# By the names that settings use for them, where they have one.
GROUPS = MAP, DIVERSITY, TESTS = "Map and tree", "Diversity", "Tests and differences"
METHODS: dict[str, Method] = {
    "bruvo": Method("Bruvo distance between samples", (BRUVO,), MAP),
    "shared_alleles": Method("Shared alleles between samples", (BOWCOCK,), MAP),
    "nei_1983": Method("Nei (1983) distance between populations", (NEI_1983,), MAP),
    "nei_1972": Method("Nei (1972) distance between populations", (NEI_1972,), MAP),
    "fst": Method("FST between populations", (WEIR,), TESTS),
    "shared_peaks": Method("Samples by shared peaks (Jaccard)", (JACCARD,), MAP),
    "map": Method("Map of distances (principal coordinates)", (GOWER,), MAP),
    "nj": Method("Neighbor joining tree", (SAITOU,), MAP),
    "upgma": Method("UPGMA tree", (SOKAL,), MAP),
    "support": Method("Branch support by resampling markers", (FELSENSTEIN,), MAP),
    "expected": Method("Expected heterozygosity and FIS", (NEI_1987,), DIVERSITY),
    "richness": Method(
        "Allelic richness (rarefaction)", (HURLBERT, MOUSADIK), DIVERSITY
    ),
    "hwe": Method("Hardy-Weinberg exact test", (GUO,), TESTS),
    "holm": Method("Correction for the number of tests", (HOLM,), TESTS),
    "marker_check": Method("Marker check", (OOSTERHOUT, KALINOWSKI), TESTS),
    "matches": Method("Matches by chance", (WAITS,), TESTS),
}
# Files for these can be exported. They only need citing by those who use them.
PROGRAMS: dict[str, Method] = {
    "GenAlEx": Method("GenAlEx", (GENALEX,)),
    "Genepop": Method("Genepop", (GENEPOP,)),
    "STRUCTURE": Method("STRUCTURE", (STRUCTURE,)),
}


def reference_list(methods: Iterable[Method]) -> list[Reference]:
    """FLAre and each paper once, by author."""
    found = {r.key: r for method in methods for r in method.references}
    return sorted([FLARE, *found.values()], key=lambda r: (r.text.casefold(), r.year))


def as_bibtex(references: Sequence[Reference]) -> str:
    """For Zotero, EndNote, Mendeley or LaTeX."""
    entries = []
    for r in references:
        source = {"article": "journal", "book": "publisher"}.get(r.kind, "note")
        fields = {
            "author": " and ".join(r.authors),
            "title": "{" + r.title + "}",
            source: r.source,
            "year": str(r.year),
            "volume": r.volume,
            "pages": r.pages.replace("-", "--"),
            "doi": r.doi,
            "url": r.link,
        }
        lines = [f"  {name} = {{{value}}}," for name, value in fields.items() if value]
        entries.append("\n".join([f"@{r.kind}{{{r.key},", *lines, "}"]))
    return "\n\n".join(entries) + "\n"
