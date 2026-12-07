# CHB gut microbial fermentation pathway analysis

This repository contains the code, public-data inputs, and derived outputs for a reproducible metagenomic pathway analysis of biopsy-stratified chronic hepatitis B (CHB) with two external public-data comparisons.

The analysis asks whether a selected fermentation-related MetaCyc pathway composite differs by biopsy-defined histologic injury in CHB, and whether the same finalized pathway definitions show concordant behaviour in public NAFLD fibrosis and cirrhosis datasets.

## Contents

- `analysis/module_definitions.tsv`: MetaCyc pathway definitions used in all cohorts.
- `data/prjdb36442/`: CHB pathway abundance matrix and sample manifest.
- `data/loombar2017/`: processed LoombaR_2017 pathway abundance matrix and metadata.
- `data/qinn2014/`: processed QinN_2014 pathway abundance matrix and metadata.
- `scripts/`: analysis and figure/table scripts.
- `outputs/`: rebuilt figures, tables, and analysis results.

The repository uses processed pathway-abundance matrices rather than raw sequencing reads. This keeps the analysis lightweight and reproducible on a standard computer.

## Archived releases

Version 1.0.0 is archived at Zenodo: https://doi.org/10.5281/zenodo.21388009

Version 1.0.1 synchronizes the reproducibility outputs with the manuscript tables and figure files: https://doi.org/10.5281/zenodo.21392599

Version 1.0.2 synchronizes the submission-facing figure layout and supplementary workbook labels with the reproducibility script outputs: https://doi.org/10.5281/zenodo.21394167

Version 1.0.3 refines figure-label spacing and synchronizes the final submission-facing figure outputs with the reproducibility scripts.

Version 1.0.4 removes in-figure explanatory text from the cohort contrast figure and keeps the explanation in the figure legend and manuscript text.

Version 1.0.5 documents pathway-resource versions and multiplicity wording in the supplementary statistical-methods table: https://doi.org/10.5281/zenodo.21395890

Version 1.0.6 adds sensitivity analyses for CHB profiling metrics and cirrhosis covariates. It corrects the community-level HUMAnN output fractions in the previous workbook, which mixed community and taxon-stratified rows. This correction does not change the pathway scores or unadjusted contrasts. The release is archived at https://doi.org/10.5281/zenodo.24918981.

## Reproduce the analysis

Use Python 3.9–3.12 and install the listed dependencies:

```bash
python3 -m pip install -r requirements.txt
```

Run the full workflow:

```bash
bash scripts/run_all.sh
```

The command rebuilds:

- `outputs/results/`: cohort-specific module scores, effect estimates, leave-one-out analyses, pathway-member summaries, and random-module calibrations.
- `outputs/figures/`: main figures and supplementary figure.
- `outputs/tables/`: main tables and supplementary workbook.
- `outputs/sensitivity/`: CHB technical models and CLR sensitivity, and cirrhosis covariate models and summaries.

## Additional sensitivity analyses

To run just these analyses from the repository root:

```bash
python3 -m pip install -r requirements-sensitivity.txt

python3 scripts/aom_chb_technical_sensitivity.py \
  data/prjdb36442/merged_pathabundance.tsv.gz \
  data/prjdb36442/sample_manifest.tsv \
  data/prjdb36442/chb_processed_reads.tsv \
  outputs/sensitivity

python3 scripts/aom_qin_covariate_sensitivity.py \
  data/qinn2014 outputs/sensitivity
```

The CHB script writes `chb_qc.tsv`, `chb_technical_models.tsv`, and `chb_clr_grid.tsv` for the community-level pathway fractions, covariate models, and centred log-ratio sensitivity analyses. The accompanying read counts are MetaPhlAn processed-read counts, not HUMAnN mapping rates.

The cirrhosis script writes `qin_adjustment.tsv` and `qin_covariates.tsv`. It compares unadjusted and age-, sex- and BMI-adjusted estimates in the same participants, including the comparison restricted to HBV-coded cases and the analysis omitting one case with discordant diagnosis fields.

The matched-set analyses use the pathway identifier to order tied matching characteristics and to order the sampling pools. For the NAFLD six-pathway definition (five available members), the absolute matched-set empirical P value is 0.112577 under this implementation. The matched-set procedure holds the observed group labels fixed; its P value is not a label-permutation test.

## Data sources

- PRJDB36442: public CHB shotgun metagenomic pathway profiles and sample grouping reported by the source study.
- LoombaR_2017 / PRJNA373901: processed pathway abundance and metadata from curatedMetagenomicData.
- QinN_2014 / PRJEB6337 / ERP005860: processed pathway abundance and metadata from curatedMetagenomicData.

## Interpretation

The CHB cohort is a discovery analysis based on a small biopsy-stratified public dataset. The NAFLD comparison is unadjusted because age category is fully collinear with fibrosis group in the exported metadata and sex, BMI, and diabetes are unavailable. The cirrhosis cohort is used as contextual evidence rather than as a direct histologic replication.

## License

Code is released under the MIT License. Public datasets remain governed by their original data-source terms.
