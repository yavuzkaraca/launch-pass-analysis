# Launch–Pass Analysis

This repository contains the analysis code and generated statistical tables for the study on perceptual disambiguation in an ambiguous launch–pass motion display.

The repository allows readers to inspect the exact analysis steps used to produce the results reported in the manuscript. Raw experimental data are not included due to participant privacy restrictions.

## Contents

**launch_pass_analysis.R**
Main R script performing all statistical analyses.

**/out/**
Automatically generated output tables used to produce the reported statistics. These include:

* ANOVA results for the main analyses
* Simple-effects ANOVAs
* Post-hoc comparisons (Bonferroni corrected)
* Condition means
* Within-subject summaries
* Additional exploratory analyses

## Reproducibility

All analyses reported in the manuscript were generated using the script `launch_pass_analysis.R`. The original dataset cannot be publicly shared. The repository therefore provides the full analysis pipeline and all generated result tables for transparency.

## Acknowledgements

I am grateful to Dr. rer. nat. Elisabeth Hein for sharing her original analysis workflow, which served as a methodological reference for the statistical procedures used in the analysis.

