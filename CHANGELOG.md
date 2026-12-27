# Changes

The first number goes up when the same files can give different genotypes. Projects saved by
an older version then ask to be called again. Reviews are kept.

## 3.0.0 (2026-12-27)

Genotypes can differ from 2.1.0:

- Each marker's usual stutter is learned from its samples, instead of one limit for all.
- Peaks 1 bp apart can be read as one allele, two, or sent to review.
- Sizes are worked out from the size standard if those in a file are missing or don't fit.
- Samples whose sizes are off are lined up with the others.
- Alleles far from the usual ones of a marker are sent to review.

New:

- A gallery of one marker in all samples, to compare traces and accept calls together.
- A suggested range and repeat length for a marker, and a warning if they look wrong.
- An example to try, made up of 42 samples.
- A marker check for null alleles, stutter and dropout.
- Trees, more distances, allelic richness, and what to cite for each.
- Point at a sample in a map, tree or plot of peaks to see its genotype or trace, and select
  several there to compare their traces.
- Samples with the same genotype, with how likely that is by chance.
- Figures of traces, maps and trees as PNG or SVG, dark on white and with labeled axes.
- Marker pools, repeated samples, controls and blanks.
- Projects are saved as ZIP files, and unsaved work is kept in the browser.

Gone:

- Settings that could only be changed by editing a file, and two older calling methods.
