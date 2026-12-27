# FLAre: fragment length analysis reporter for microsatellites

FLAre calls microsatellite genotypes from `.fsa` fragment analysis files, queues the
doubtful calls for review, and summarizes population structure.

## Run it

```bash
pip install -r requirements.txt   # Python 3.11 or newer
streamlit run streamlit_app.py
```

For one file, without the app (a much smaller install):

```bash
pip install .
fla-call sample.fsa --markers markers.json --output result.json
```

Sizes in a `.fsa` file are used if they fit its size standard. Otherwise FLAre sizes the
file itself from GeneScan 500 LIZ, 600 LIZ or your own list of sizes.

## Projects

**Save** downloads the project as a ZIP file, which **Open** reads on any computer. Unsaved
work is also kept in the browser it was made in, for 14 days. The server stores nothing.

## Hosting it on Streamlit Community Cloud

1. Push this repository to GitHub.
2. On [share.streamlit.io](https://share.streamlit.io), create an app from it with
   `streamlit_app.py` as the main file. Under advanced settings, choose Python 3.13.

Every push to that branch updates the app. That restarts it, as does sleeping when nobody
uses it, but people can then continue from what their browser kept. A file takes about
0.5 MB of memory while someone has it open.

## File names

Name samples `Sample_Pool`, such as `BBM-003_POOL1`. What the instrument adds behind it, like
the well and time, does no harm. Everything before the first `_` is the sample, so files
of one sample in several pools are joined by it. `NTC` or `Blank`, `Control` and an
ending like `-rep2` are recognized. Markers and populations are not in file names: they
are in the marker table and the sample list, which the project keeps for the next plate.

## How the code is organized

`fla_pipeline/` does the analysis and never imports Streamlit. `interface/` is the app.

| To change...                                      | Look in                             |
| ------------------------------------------------- | ----------------------------------- |
| Settings, their defaults and allowed ranges       | `fla_pipeline/config/`              |
| File loading, peak detection, binning, saturation | `fla_pipeline/core/`                |
| How peaks become a genotype, and its confidence   | `fla_pipeline/calling/`             |
| Recognizing the size standard                     | `core/size_standard.py`             |
| Telling dye spikes from DNA                       | `core/spikes.py`                    |
| Lining up samples whose sizes are off             | `core/sizing.py`                    |
| Which peaks a peak list holds                     | `calling/peak_list.py`              |
| Comparing samples by shared peaks                 | `analysis/shared_peaks.py`          |
| Reasons to send a call to review                  | `calling/doubts.py`                 |
| Repeats, controls and blanks                      | `fla_pipeline/repeats.py`           |
| Marker pools, and joining the files of a sample   | `fla_pipeline/pools.py`             |
| The sample list and the table of all markers      | `sample_list.py`, `marker_table.py` |
| Where bins are and what alleles are called        | `core/ladder.py`                    |
| How much a marker usually stutters                | `core/stutter.py`                   |
| The order of the steps                            | `fla_pipeline/pipeline.py`          |
| Manual review rules and history                   | `fla_pipeline/review.py`            |
| Distances between samples and populations         | `analysis/distance.py`              |
| Marker check, and the calls behind its warnings   | `marker_check.py`, `suspects.py`    |
| Trees and branch support                          | `analysis/tree.py`                  |
| Samples with the same genotype                    | `matches.py`                        |
| Which papers to cite for each method              | `fla_pipeline/references.py`        |
| Diversity, HWE, FST                               | `fla_pipeline/analysis/`            |
| Tables and export formats                         | `fla_pipeline/export/`              |
| The start page, and the picture on it             | `traces.py`, `start_picture.py`     |
| The example on the start page                     | `fla_pipeline/example.py`           |
| A project: calling, renaming, saving, loading     | `fla_pipeline/project.py`           |
| The parts of the Markers page                     | `marker_suggest.py`, `bins.py`      |
| The tabs of the Results page                      | `results.py`, `*_results.py`        |
| A screen                                          | `interface/pages/`                  |
| The trace viewer: its toolbar and shortcuts       | `interface/viewer/viewer.js`        |
| What the trace viewer draws                       | `interface/viewer/drawing.js`       |
| Exported figures of traces                        | `interface/viewer/figure.js`        |
| The tabs under a trace                            | `interface/viewer/panels.js`        |
| Selecting a range, and making a marker of it      | `interface/viewer/selection.js`     |
| The gallery                                       | `gallery.py`, `gallery.js`          |
| What the trace viewer and the gallery share       | `interface/viewer/shared.js`        |
| Which alleles are far from the usual ones         | `analysis/standouts.py`             |
| Suggesting a range and repeat length              | `analysis/suggest.py`               |
| The size standard view                            | `interface/viewer/standard.js`      |
| What the trace viewer is given, and can change    | `payload.py`, `actions.py`          |
| Opening, saving and exporting files               | `interface/components/`             |
| What a project file and an autosave hold          | `fla_pipeline/project_file.py`      |
| Keeping unsaved work in the browser               | `autosave.py`, `autosave.js`        |
| What a map, tree or plot of peaks is given        | `interface/plotting/*.py`           |
| Drawing those plots, on screen and for a figure   | `interface/plotting/*.js`           |
| What the app remembers between clicks             | `interface/session.py`              |

The trace viewer keeps zoom, dyes and chosen peaks in the browser. Anything that changes
the project comes back to Python as one action, such as `review` or `genotype`. There is
no build step: edit a `.js` or `.css` file and restart the app.

The other plots work the same way. Python says what is in a plot and `plot.js` holds what they
share, such as the legend, the card and **Export figure**. A new one needs its own class, a line in
`kinds.js` and a function in Python that gives it its data.

The marker check follows Micro-Checker. In simulations with 48 samples, fewer than 1 in 20 sets of ten
good markers had a false warning, and about 9 in 10 markers with 20% null alleles were found.

Numbers behind the calling rules are named at the top of the file that uses them, such as
`calling/evaluator.py`. Only what someone may want to change is a setting.

To add an export format, subclass `ExporterBase` and list it in `export/__init__.py`. Statistics
and exports take the `Call` objects from `Project.analysis_calls()`, which leaves out
doubtful calls, so every result is based on the same ones.

The statistics were compared with R (hierfstat, adegenet, ape and poppr). The answers R
gives for a small dataset are in `tests/reference.py`, `test_analysis.py` and
`test_tree.py`, so a change that moves a number fails a test.

If a change can alter genotypes, raise `CALLING_RULES` in `pipeline.py`. Saved projects
will then ask to be called again.

## Citing

**Cite** on the Results page lists the papers behind the results on screen, and saves them
for Zotero or EndNote. To cite FLAre itself, see `CITATION.cff`. When you release a new
version, change it there and in `fla_pipeline/config/version.py`, and say what changed in
`CHANGELOG.md`.

## Before committing

```bash
pip install -r requirements-dev.txt
black . && ruff check --fix . && mypy . && pytest
```

`tests/browser` opens the app in a real browser to check what Python can't see, such as pointing
at a plot or dragging a box. Those tests are skipped until you run `playwright install chromium`
once. GitHub always runs them.

The accent color is `primaryColor` in `.streamlit/config.toml`, and the colors of the
dyes are in `interface/colors.py`.

Dependencies are listed in `pyproject.toml`. The two `requirements` files pin exact
versions so everyone gets the same results. To change or update them, edit
`pyproject.toml` if needed, then rebuild both with [uv](https://docs.astral.sh/uv/):

```bash
uv pip compile pyproject.toml --universal --upgrade --extra app -o requirements.txt
uv pip compile pyproject.toml --universal --upgrade --extra app --extra dev -o requirements-dev.txt
```
