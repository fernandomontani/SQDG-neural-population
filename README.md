## What this release changes

`SQDG_all_figures.m` accompanies the second revision of the manuscript and was
reworked in response to the referee reports. Two requests drove the changes:

**Compare at matched realised rate, not at matched threshold.** Input skewness
displaces the operating point, so the realised rate `rbar = E[K]/n` no longer
equals the threshold parameter `mu`. The script now computes `rbar` from
Eq. (11), inverts it numerically to place the SQDG and the DG at the *same*
mean activity, and splits every reported difference exactly into a mean-shift
term and a shape term. Every figure axis states which of the two quantities it
plots.

**Remove the Fisher-information analysis.** The routine that computed it is
gone, together with its figures. Where a sensitivity measure is needed, the
script computes the ordinary signal-detection discriminability `d'`.

## Reproducing the paper

```
SQDG_all_figures          % all 22 figures, as FigN.eps and FigN.pdf
report_manuscript_numbers % every number quoted in the paper
```

`report_manuscript_numbers.m` prints ten labelled blocks `[A]`–`[J]` covering the
realised rates, the cumulant decomposition, the `rbar = 1/2` test, the pairwise
output correlations, the illustrative regimes, `d'`, the saddle-point law
against the exact finite-`n` law, the departure of `rbar` from `mu`, the
complexity against both DG baselines, and the last column of Table 1 computed
two ways. It writes the same text to a file, so every figure in the paper can be
traced to the lines that produce it.

Both files run unmodified under MATLAB (Statistics and Machine Learning Toolbox)
and under GNU Octave with the `statistics` package.
