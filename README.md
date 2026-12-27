# FLAre: fragment length analysis reporter for microsatellites

[![Checks](https://img.shields.io/github/actions/workflow/status/ericksamera/fla-analysis/checks.yml?branch=main&label=checks)](https://github.com/ericksamera/fla-analysis/actions/workflows/checks.yml)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25683676.svg)](https://doi.org/10.5281/zenodo.25683676)
[![Python 3.11 or newer](https://img.shields.io/badge/python-%3E%3D%203.11-blue)](https://www.python.org)
[![License: MIT](https://img.shields.io/badge/license-MIT-yellow.svg)](LICENSE)

FLAre turns `.fsa` files from a fragment analysis run into microsatellite genotypes, and shows
you which ones need a second look. Then it compares your samples and populations. It runs in
your browser, and there is no code to write.

**[Try it online](https://fla-analysis.streamlit.app)**, with nothing to install.

![A trace in FLAre, with the markers above its peaks and a table of peaks below](docs/traces.png)

## What it's for

- **Population genetics:** how diverse populations are, and how they differ.
- **Telling samples apart:** cultivars, clones, or samples that may be the same individual.
- **Trying out primers:** look at the peaks before you have any markers set up.

It is made for diploids. For a polyploid, or a marker you can't read as two alleles, FLAre can
list the peaks instead and compare samples by the ones they share.

## What it does

**Looks at traces.** Zoom, switch dyes and see the size and height of every peak. Drag across a
marker's peaks once to call it in every sample.

**Calls genotypes.** FLAre learns how much each marker stutters and where its alleles usually
are. If a file has no sizes, or they don't fit its size standard, it works them out from GeneScan
500 LIZ, 600 LIZ or your own list.

**Shows what to check.** Doubtful calls say why they are doubtful, next to samples that are clear.
There is also a check for null alleles, stutter and dropout, and one for repeats, controls and
blanks.

**Compares samples and populations.** Maps (PCoA), trees, allele frequencies, F<sub>ST</sub>,
Hardy-Weinberg tests and samples with the same genotype. **Cite** lists the papers behind each
method.

**Exports.** Tables, figures as PNG or SVG, and files for GenAlEx, STRUCTURE and Genepop.

| Compare one marker in all samples                                  | See which samples are alike                                          |
| ------------------------------------------------------------------ | -------------------------------------------------------------------- |
| ![The gallery, with samples grouped by genotype](docs/gallery.png) | ![A map of samples, with the genotypes of one of them](docs/map.png) |

## Get started

Use it [online](https://fla-analysis.streamlit.app), or run it on your own computer. For that you
need Python 3.11 or newer.

```bash
git clone https://github.com/ericksamera/fla-analysis.git
cd fla-analysis
pip install -r requirements.txt
streamlit run streamlit_app.py
```

Press **Try an example** to look around with made-up samples, or drop in your own `.fsa` files.

**Save** downloads your project as a ZIP file, which **Open** reads on any computer. Unsaved work
stays in your browser for 14 days, and your files are not stored on the server.

### Naming your files

Name them `Sample_Pool`, such as `BBM-003_POOL1`. Files of the same sample in several pools are
then joined. Names with `NTC`, `Blank` or `Control`, or ending in `-rep2`, are recognized too.
What the instrument adds at the end, like the well, does no harm.

### Without the app

To call one file from the command line:

```bash
pip install .
fla-call sample.fsa --markers markers.json --output result.json
```

## Can I trust the numbers?

The statistics give the same answers as the R packages hierfstat, adegenet, ape and poppr on a
test dataset, and that is checked after every change. As with any software that calls genotypes,
look through the doubtful ones yourself before you use the results.

## Citing FLAre

> Samera, G. J. (2026). FLAre: fragment length analysis reporter for microsatellites (version 3.0.0).
> Computer software, Zenodo. https://doi.org/10.5281/zenodo.25683676

Say which version you used. This DOI is for all of them, and Zenodo lists one for each. **Cite** in
the app gives you this together with the papers behind your results. What changed in each version is
in the [list of changes](CHANGELOG.md).

## Working on the code

See [CONTRIBUTING.md](CONTRIBUTING.md) for how the code is organized, the checks, and how to host
your own copy. FLAre is free to use and change under the [MIT license](LICENSE).
