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
<p align="center">Free to use · No registration · Runs in your browser</p>

SurvSig helps researchers ask whether a gene signature separates tumor samples into groups and how those groups relate to clinical features and survival. Explore **eight lung tumor datasets** covering SCLC, LCNEC, carcinoids and mixed histologies, or choose from **33 TCGA cancer types**. Start with one gene, bring a gene list or discover a signature in the selected cohort.

## ✨ What’s new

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
| 🤖 **Clustering** | Group samples and genes, inspect an annotated heatmap and explore survival by cluster. |
| 📊 **Statistics** | Test associations with clinical variables, fit Cox models and examine adjusted survival estimates. |
| 📈 **ssGSEA** | Score gene sets once, then switch between **Compare** and **Survival**. |
| 🔬 **Single Gene** | Compare expression, inspect gene correlations and explore survival across expression groups. |
| 🧭 **Ontology** | Test enrichment with GO, Reactome, KEGG MEDICUS or [custom GMT sets](survsig_remastered/guide/example.gmt). |
| 🧬 **Genes Handling** | Review gene mapping and inspect the list used for analysis. |
| 🧩 **Gene Set Finder** | Rank candidate genes by expression patterns or clinical groups. |
| 📖 **Help** | Search the illustrated guide for workflows, methods and troubleshooting. |

Find the study reference beside the dataset selector. Classic KEGG Pathways requires a separate local reference. KEGG Mapper is also available.

**TCGA PanCancer** opens with no tumor types selected. Choose individual types or use **Select all tumor types** to include all 10,205 samples. The full cohort supports up to 734 genes. The sidebar updates the [gene limit](docs/local-setup.md#sample-and-gene-limits) as you filter samples. Clustering draws the heatmap and survival plot automatically when the selected groups support them.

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

Nemes K, et al. [SurvSig: Harnessing gene expression signatures to uncover heterogeneity in lung neuroendocrine neoplasms](https://doi.org/10.1016/j.csbj.2025.06.010). *Computational and Structural Biotechnology Journal*. 2025, 27, 2574–2583.

Please also cite the cohort and reference databases you use. Report the filters, endpoint and grouping settings, including the percentile step for automatic cutoffs. A saved session may contain sample identifiers. Keep it private.

## 📄 License

See the [repository license](LICENSE) for terms of use, including its non-commercial use and citation requirements.
