<p align="center">
  <a href="https://survsig.hcemm.eu/"><img src="assets/style_items/surv_sig_logo.svg" width="370" alt="SurvSig at HCEMM"></a>
</p>

<h1 align="center">SurvSig</h1>
<p align="center"><strong>Explore gene expression signatures, tumor subtypes and survival.</strong></p>
<p align="center">
  🚀 <a href="https://survsig.hcemm.eu/"><strong>Open SurvSig</strong></a>
  &nbsp; · &nbsp; 📖 <a href="https://doi.org/10.1016/j.csbj.2025.06.010">Read the paper</a>
  &nbsp; · &nbsp; 🔬 <a href="https://epigen.hcemm.eu/">About our research group</a>
  &nbsp; · &nbsp; 🤖 <a href="docs/ai-help.md">AI help</a>
</p>
<p align="center">Free to use · No registration · Runs in your browser · <a href="CHANGELOG.md">v2.0.0</a></p>

SurvSig helps researchers ask whether a gene signature separates tumor samples into groups and how those groups relate to clinical features and survival. Explore **eight lung tumor datasets** covering SCLC, LCNEC, carcinoids and mixed histologies, or choose from **33 TCGA cancer types**. Start with one gene, bring a gene list or discover a signature in the selected cohort.

## ✨ What’s new

- 🏷️ **Group samples by annotation.** Use a clinical or molecular label to compare known groups. Switch back to clustering to recover your applied method and advanced settings.
- 🧩 **Choose a reference for Gene Set Finder.** Rank all measured genes or supply a candidate list. Filter the reference independently or copy your sidebar filters once.
- 🌐 **Full TCGA PanCancer.** Explore all **10,205 samples across 33 cancer types**. Filter the cohort to work with more genes. The sidebar shows your [current gene limit](#-working-with-pancancer).
- 📐 **Elbow selection in three tabs.** Use the shape of the ranked curve to choose how many genes to keep in **Gene Set Finder** or where to split samples in **ssGSEA** and **Single Gene**. [Try it with the demo](#-choosing-an-elbow).
- ⚡ **Faster ssGSEA scoring.** In a local test with 5,000 TCGA samples and 1,200 genes, scoring took **6.22 s**, down from 19.97 s. All 30,000 normalized scores matched. [Benchmark details](docs/performance.md)
- 🎨 **Heatmaps powered by [TileSig](https://github.com/HCEMM/TileSig).** Adjust annotation angles, label sizes, legends and aspect ratio in Clustering and ssGSEA Survival. Export the result as PNG or PDF.
- 📊 **More ways to explore clinical data.** Follow sample groups in a Sankey diagram, rank associations, compare adjusted survival curves or inspect individual follow-up times.
- 💾 **Save and resume.** Download a small session file to restore the cohort, filters, genes and available cluster assignments. Export result tables separately.

## 🚀 Try the NE50 demo

1. Open [SurvSig](https://survsig.hcemm.eu/). Select **Neuroendocrine Lung Neoplasms** and **George-SCLC** in the sidebar.
2. Click **Start NE50 demo**. In **Clustering**, compare the 50-gene heatmap with the Kaplan–Meier curves. The example has 81 expression samples and 77 with overall survival data.
3. Open **Statistics** to compare cluster annotations, or **ssGSEA** to see how each gene set scores across samples. Search **Help** for illustrated examples.

To use your own genes, choose **My list** and paste symbols or upload a TXT, CSV, TSV, XLSX or XLS file. Check **Genes Handling** for aliases, duplicates and missing genes before interpreting the plots.

## 🧭 Choose an analysis

| Tab | What you can do |
| --- | --- |
| 🤖 **Clustering** | Cluster samples or group them by an annotation, inspect a heatmap and explore survival across groups. |
| 📊 **Statistics** | Test associations with clinical variables, fit Cox models and examine adjusted survival estimates. |
| 📈 **ssGSEA** | Score gene sets once, then switch between **Compare** and **Survival**. |
| 🔬 **Single Gene** | Compare expression, inspect gene correlations and explore survival across expression groups. |
| 🧭 **Ontology** | Test enrichment with GO, Reactome, KEGG MEDICUS or [custom GMT sets](survsig_remastered/guide/example.gmt). |
| 🧬 **Genes Handling** | Review gene mapping and inspect the list used for analysis. |
| 🧩 **Gene Set Finder** | Rank candidate genes by expression patterns or clinical groups. |
| 📖 **Help** | Search the illustrated guide for workflows, methods and troubleshooting. |

Find the study reference beside the dataset selector. Classic KEGG Pathways requires a separate local reference. KEGG Mapper is also available.

### Compare known sample groups

In the NE50 demo, open **Sample clustering → Group samples by** and choose **Annotation**. Select **NAPY** under **Sample annotation**. Check **Group sizes**, then compare the colors in the scatter plot with the groups in the heatmap. Samples marked `(Missing)` stay visible and are excluded from comparisons by that field. Choose **Clustering** to return to the applied clustering settings.

### Find genes in a reference cohort

**Gene Set Finder** starts with the full reference cohort and all measured genes. Use **Finder subtype selection** to narrow the reference. For the same cohort, **Copy sidebar selection** copies the current filters once. Later sidebar edits leave the reference unchanged.

Under **Candidate genes**, choose **Custom list** to restrict the ranking. **Variance filter** starts off. Apply the Finder settings before transferring genes. Changes to the analysis projection or clustering preserve the applied list. If the reference samples, candidates or ranking change, apply the new settings before using the ranking again.

## 🌐 Working with PanCancer

Choose **TCGA** under **Collection**. **PanCancer** opens with an empty selection. Pick one or more **Loaded tumor types** or click **Select all tumor types**. Clustering draws the heatmap automatically and adds a survival plot when the groups have sufficient follow-up data.

**Choose samples first.** The selected matrix can contain up to 7,500,000 values and 3,000 distinct genes. With 5,000 samples you can use 1,500 genes. With all 10,205 samples you can use 734. If the list is too long, SurvSig keeps your input while you adjust the list or sample filters. [See the limits and local settings](docs/local-setup.md#sample-and-gene-limits).

## 📐 Choosing an elbow

An elbow marks a change in slope along an ordered curve. The meaning of that point depends on what you ranked.

| Where | What the elbow selects | How to use it |
| --- | --- | --- |
| [Gene Set Finder](survsig_remastered/guide/images/finder-plot.jpg) | The number of top-ranked genes to keep (K) before further filtering. | Choose **Automatic (Elbow)** under **Gene number selection**. In manual mode, click **Use suggested K** to preview the change. Confirm with **Apply Finder settings**. |
| [ssGSEA → Survival](survsig_remastered/guide/images/elbow.jpg) | Cutoffs on ordered normalized enrichment scores (NES) for samples with a valid survival endpoint. | In the NE50 demo, choose **NON-NE GENES** and select **Elbow (Distribution)** under **Separation method**. |
| [Single Gene → Survival](survsig_remastered/guide/images/single-elbow.jpg) | Cutoffs on all finite expression values in the selection. Only samples with a valid endpoint enter the survival plot. | Try **ASCL1** in George-SCLC and select **Elbow (Distribution)**. |

In either Survival view, choose **Lower elbow**, **Upper elbow** or **Both elbows**. Preview the group sizes, then click **Apply grouping**. In the NE50 example, **Both elbows** splits the 77 eligible NON-NE GENES scores into 8 Low, 61 Intermediate and 8 High. If a bend is unclear, try an available single elbow or set the cutoff manually.

**Elbow (Distribution)** uses the values on the curve without testing survival differences. **Automatic (Log-rank)** compares survival across candidate cutoffs. Treat both analyses as exploratory. Search **Help** for `Elbow` to see the illustrated steps.

## 💻 Run locally

The [hosted application](https://survsig.hcemm.eu/) includes the prepared cohorts. This repository contains the Python source, tests and illustrated guide. Clinical records, expression matrices and database indexes are not included.

To try the same heatmap renderer on **synthetic data**, use Python 3.12 on Linux.

```bash
git clone --depth 1 https://github.com/HCEMM/SurvSig.git
cd SurvSig
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements-tested.txt
python -m examples.tilesig_heatmap
```

Open `example-output/heatmap.png` or `example-output/heatmap.pdf`. The [example](examples/tilesig_heatmap.py) runs without cohort files. Run the tests with `python -m pytest -q`.

For the full dashboard, follow the [local setup guide](docs/local-setup.md) to configure your authorized study data, then run `python run_local.py`. The [previous Python/R version](https://github.com/HCEMM/SurvSig/tree/codex/legacy-survsig) remains available for earlier workflows.

## 🤖 AI help for your own project

Use the [three ready-to-copy prompts](docs/ai-help.md) to set up SurvSig locally, add a cohort or adapt a component for another research tool. Share only synthetic examples and column descriptions with your coding assistant.

To try a [small interactive template](examples/cohort_template.py) with six simulated samples, run this command in the environment above.

```bash
python -m streamlit run examples/cohort_template.py --server.address 127.0.0.1
```

Select **A** under **Group** to see how three samples with expression data can have just two follow-up records.

## 📚 Cite SurvSig

Please cite the original study when using SurvSig. The [citation file](CITATION.cff) includes the complete author list.

Nemes K, et al. [SurvSig: Harnessing gene expression signatures to uncover heterogeneity in lung neuroendocrine neoplasms](https://doi.org/10.1016/j.csbj.2025.06.010). *Computational and Structural Biotechnology Journal*. 2025, 27, 2574–2583.

**Software authors** · Kolos Nemes and Lőrinc S. Pongor. Report the software version or commit and cite the cohorts and reference databases you use. Record the filters, endpoint and grouping method. For Elbow, record the applied K or the mode and cutoffs. For a log-rank scan, include the percentile range and step. A saved session may contain sample identifiers. Keep it private.

## 📄 License

Copyright © 2025 Kolos Nemes, Lőrinc S. Pongor and HCEMM.

You may redistribute and modify SurvSig under the [GNU General Public License](LICENSE) as published by the Free Software Foundation, either version 3 or, at your option, any later version (`GPL-3.0-or-later`). SurvSig is provided without warranty. Third-party software, cohort data and reference databases retain their own terms.
