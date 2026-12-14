# SurvSig performance

## Scoring 30,000 sample–gene set pairs

We measured the ssGSEA scoring step on the same local machine before and after optimizing the Python implementation. The input consisted of the first 5,000 TCGA PanCancer samples, a background of 19,878 genes and a list of 1,200 genes. Each sample received six scores, one for each of five gene sets and one for **All Genes**.

| Operation | Earlier implementation | Optimized implementation |
| --- | ---: | ---: |
| First calculation | 19.973 s (one run) | 6.216 s (median of three runs) |
| Reuse of cached scores | 3.82 ms (median of five) | 3.47 ms (median of five) |

The two arrays of normalized enrichment scores had the same SHA-256 digest across all 30,000 values. The optimized implementation processes 256 samples per block with GSEApy 1.3.2 and normalizes across blocks.

These measurements cover scoring alone. The comparison is between two development builds of the Python scorer. It does not measure the older Python/R application, the TileSig renderer or public website latency.

## Opening a view and revisiting it

In a separate test, we measured one Streamlit session on Linux with Python 3.12.3, Streamlit 1.68.0 and a populated local cohort cache. The test selected 5,000 samples across nine TCGA cancer types and uploaded five groups of 240 genes. Each row shows two server-side actions in that session. Network transfer and browser rendering are excluded.

| Action | First visit or application | Repeat with unchanged inputs |
| --- | ---: | ---: |
| Open ssGSEA | 7.11 s | 0.15 s |
| Apply ssGSEA survival grouping | 2.76 s | 0.54 s |
| Apply Single Gene survival grouping | 1.11 s | 0.19 s |

To run the **session test** on your own machine, complete the [local setup](local-setup.md) with the prepared TCGA data and gene dictionary. From the repository root, run the [benchmark](../scripts/benchmark_large_data.py) in the activated environment.

```bash
export OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=2 NUMBA_NUM_THREADS=4
python -B scripts/benchmark_large_data.py
```

Add `--all-samples` to test all 10,205 samples with 734 genes split across five groups. The script expects the same cohort version and selected sample count. It measures the current build only. Hardware, cache state and concurrent sessions affect timings.

## Comparing log-rank scans and Elbow cutoffs

For **Automatic (Log-rank)**, the default percentile step increases from 1 to 5 when more than 1,000 observations are available for cutoff selection. For a 10th–90th percentile search this changes the number of candidate cutoffs from 81 to 17. It can change both the selected cutoff and the adjusted p-value. Use the same input, endpoint, range and **Step** for comparisons, then choose **Apply grouping**.

**Elbow (Distribution)** looks for stable changes in slope in ordered NES or expression values. Each group needs at least five samples and at least 10% of the profile. SurvSig reuses the calculated bends when you switch modes or apply a preview with unchanged input values. This method has no percentile step or scan-adjusted p-value. Record the chosen mode and applied cutoffs separately from the minimal session file.
