# SurvSig changelog

## v2.0.0 · 2026-12-15

- **Gene Set Finder** starts with the full reference cohort and all measured genes. Its subtype filters are independent of the sidebar. **Copy sidebar selection** copies filters once when cohorts match. Both selectors show counts before subtype filtering.
- **Custom list** can contain more candidates than the active gene limit. The limit still applies to K and transferred genes. **Variance filter** now defaults to off for component-based rankings. To repeat earlier runs, check the variance source and percentile.
- Fixed loss of applied Finder genes when changing clustering or dimensionality reduction. Reapply Finder settings after changing reference samples, candidates or ranking method.
- The sidebar shows the gene limit for the selected sample count. Help explains why the limit decreases above 2,500 samples. The selection rules are unchanged.
- **Clustering** remains the default. Choose **Annotation** to group selected samples by an existing field. Samples marked `(Missing)` remain visible and are excluded from comparisons by that field. Switching back restores applied clustering settings.
- Updated the illustrated guide, header, tabs and footer. The legacy ZIP exporter detects changed CSV content even when file size and timestamps stay unchanged.
- SurvSig v2.0.0 is released under the GNU General Public License, version 3 or later ([GPL-3.0-or-later](LICENSE)). The [citation file](CITATION.cff) lists the software authors and recommends the 2025 paper as the primary reference.

## Public source through 14 December 2026 · [e3e0524](https://github.com/HCEMM/SurvSig/commit/e3e05244e2c1fe99ff39a9d3bc7bbe50933de790)

The eight-tab Python application added TileSig heatmaps, saved sessions and downloadable analysis settings. Several changes can affect comparisons with earlier runs.

| Area | What to check when repeating an analysis |
|---|---|
| PanCancer | Select tumor types explicitly. All 33 types include 10,205 expression samples. The selected matrix allows up to 3,000 distinct genes and 7,500,000 values, giving 734 genes at full size. |
| Clustering | In the 81-sample George-SCLC demo, UMAP defaults changed from 4 to 15 neighbors and from 0 to 0.1 minimum distance. The DynamicTreeCut minimum changed from 2 to 5 samples. These settings can change assignments. |
| Missing data | Clustering excludes genes with incomplete expression. Z-scoring also excludes constant genes. Finder offers **Preserve samples** by default and **Legacy complete samples** for earlier workflows. |
| Survival | The application preserves fractional follow-up months and corrects the TCGA PFI time and event mapping. Single Gene derives cutoffs from all finite expression values. ssGSEA uses finite scores with valid endpoints. Survival tests require a valid endpoint in both views. |
| Cutoff selection | **Automatic (Log-rank)** scans the 10th–90th percentiles by default, in steps of 1 percentage point for up to 1,000 observations and 5 above that. Report the grid and treat the selected split as exploratory. **Elbow** selects cutoffs or Finder gene counts from the ranked curve without testing survival differences. |

## 2025 publication

[Nemes et al. (2025)](https://doi.org/10.1016/j.csbj.2025.06.010) described gene signature analysis in lung neuroendocrine neoplasms, including clustering, ssGSEA, gene selection and survival analysis. For earlier workflows, consult the [Python/R source](https://github.com/HCEMM/SurvSig/tree/codex/legacy-survsig) and record the exact gene list. The NE50 demo uses BSN and SEZ6 where Supplementary Table S1 lists PROX1 and NKX2-1.
