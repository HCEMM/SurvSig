# Run SurvSig locally

For immediate access to the prepared cohorts, open [SurvSig](https://survsig.hcemm.eu/) and choose **Start NE50 demo**. The public repository includes the dashboard code, interface graphics, illustrated Help and a synthetic heatmap example. **You supply the prepared study data and annotation indexes for a local dashboard.** Use only data you are authorized to process.

## 1. Install the tested Python environment

Run these commands from the repository root in a Linux shell with Python 3.12 and virtual environment support. Use the same shell for the remaining steps.

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements-tested.txt
python -m pip check
```

You can test the [TileSig example](../examples/tilesig_heatmap.py) without any study files.

```bash
python -m examples.tilesig_heatmap
```

For static Plotly exports, install Chrome or Chromium on the machine running SurvSig. If the browser is outside the search path, set `BROWSER_PATH` to its executable.

## 2. Keep data and runtime files separate

Choose a private location outside the checkout. The example uses a fresh directory owned by the account running the application. The work directory must be outside the data root. SurvSig creates symbolic links there to `source_data` and `style_items`. Use a new work directory if you switch data roots.

```bash
umask 077
base="$HOME/survsig-local"
export SURVSIG_LEGACY_ROOT="$base/data"
export SURVSIG_WORK_DIR="$base/work"
export SURVSIG_COHORT_CACHE_DIR="$base/cohort-cache"
export SURVSIG_ONTOLOGY_DIR="$base/ontology"
mkdir -p "$SURVSIG_LEGACY_ROOT" "$SURVSIG_WORK_DIR" \
  "$SURVSIG_COHORT_CACHE_DIR" "$SURVSIG_ONTOLOGY_DIR"
cp -R assets/style_items "$SURVSIG_LEGACY_ROOT/"
```

`SURVSIG_LEGACY_ROOT` is the input directory for the dashboard. It needs no legacy application code. The app needs read access to these inputs and write access to its work and cohort cache directories. The cohort cache must belong to the running account and must not be writable by other users. Keep work files, uploads and caches out of version control.

## 3. Supply the cohorts

Place the prepared files under the data root, preserving their relative paths. The following command lists the expected layout for a full installation using the [release file list](../scripts/prepare_release.py). It reads no patient records.

```bash
python - <<'PY'
import os
from pathlib import Path
from scripts.prepare_release import data_files

root = Path(os.environ["SURVSIG_LEGACY_ROOT"])
for source, _ in data_files(root):
    print(source.relative_to(root))
PY
```

The [lung cohort loader](../survsig_remastered/lung.py) and [TCGA loader](../survsig_remastered/tcga.py) define the file formats, sample identifiers and clinical columns. The `source_data/` directory holds expression matrices, clinical annotations, the gene dictionary `approved_symbols_sep.txt` and the demo list `NE50-signatures.csv`. The full collection also uses `TCGA_prep/` and `Carcinoid_Alcala_pan_sample/`. A gene list uploaded in the browser selects genes within a prepared cohort.

## 4. Build the Ontology indexes

Build only the databases you plan to use. The [offline builder](../scripts/build_ontology_reference.py) reads local files and records source checksums and release information in `SURVSIG_ONTOLOGY_DIR`. Supply a human HGNC complete set for each build. Use a matching GO basic ontology and human UniProt GAF release.

```bash
refs="$base/reference-inputs"
hgnc="$refs/hgnc_complete_set.txt"
python scripts/build_ontology_reference.py go --hgnc "$hgnc" \
  --obo "$refs/go-basic.obo" --gaf "$refs/goa_human.gaf.gz"
```

For the other databases, set the release variables below to the actual versions of your input files. Adjust the filenames to match your local copies.

```bash
python scripts/build_ontology_reference.py reactome --hgnc "$hgnc" \
  --tsv "$refs/NCBI2Reactome_All_Levels.txt" --release "$REACTOME_RELEASE"
python scripts/build_ontology_reference.py medicus --hgnc "$hgnc" \
  --gmt "$refs/kegg_medicus.entrez.gmt" --release "$MEDICUS_RELEASE"
python scripts/build_ontology_reference.py kegg --hgnc "$hgnc" \
  --tsv "$refs/kegg.tsv" --release "$KEGG_RELEASE"
```

- **Reactome** uses the six-column, headerless all-levels file.
- **KEGG MEDICUS** uses the MSigDB human C2 CP KEGG MEDICUS Entrez GMT.
- **Classic KEGG** requires an authorized human pathway table with the headers `pathway_id`, `name` and `entrez_id`. Use identifiers such as `hsa00010`.
- **Custom gene sets** reuse the HGNC dictionary from an installed human reference. Upload a [sample GMT](../survsig_remastered/guide/example.gmt) in the Ontology tab to try this option.

## 5. Start the dashboard

```bash
python run_local.py
```

Open [127.0.0.1:8501](http://127.0.0.1:8501/) in your browser. To use a different local port, run `python run_local.py --port 8502`. To verify the demo, select **George-SCLC**, leave the default sample filters in place and click **Start NE50 demo**. For the published example, Clustering shows 81 samples and 50 genes.

### Sample and gene limits

Choose your samples first. The sidebar counts every sample remaining after global filters, including samples without survival data. The default limit is 10,205 samples. The selected expression matrix can contain up to 7,500,000 values and 3,000 distinct genes. Multiple names that map to the same gene share one row.

| Selected samples | Maximum genes |
| ---: | ---: |
| 2,500 or fewer | 3,000 |
| 5,000 | 1,500 |
| 10,000 | 750 |
| 10,205 | 734 |

In **My list**, you can supply up to 3,000 distinct names across uploaded and typed input. If the mapped list exceeds the current limit, shorten it or adjust the sample filters. SurvSig keeps your input while you make changes. The same matrix limit applies to Finder transfers and restored sessions.

In **Gene Set Finder → Candidate genes → Custom list**, the ranking can start from a longer list of up to 100,000 entries including repeats. The limit in the table applies to K and the genes transferred to the analysis. **Finder subtype selection** controls the reference independently. **Copy sidebar selection** copies the current subtype filters once when the cohorts match.

Above 2,000 selected samples or 1,000 selected genes, the analysis tab shows a warning that calculations and plots may take longer. The warning leaves the selection unchanged.

In Gene Set Finder, the suggested elbow comes from the full ranking. If it exceeds the active cohort's gene limit, automatic selection reduces K to keep tied scores together. If even the highest scoring group exceeds the limit, choose K manually or narrow the cohort. Check the applied K and the final number of genes sent to the analysis.

To set a different sample limit, use `SURVSIG_MAX_SAMPLES` or the local launcher's `--max-samples` option. The command-line option takes precedence. A value of `0` removes only the sample limit.
