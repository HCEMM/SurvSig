# AI help for local SurvSig projects

Pick a task below and paste its prompt into a coding assistant with access to a **clean copy of this repository**. Use invented sample IDs and values. Keep private data, session files, credentials and caches outside the checkout and the assistant’s context. Review any suggested changes before running them.

## 1. Run SurvSig locally

Start with the [local setup guide](local-setup.md). The two examples need no study files. The full dashboard expects prepared cohorts and reference files.

```text
Help me run HCEMM/SurvSig locally on [operating system]. First inspect
README.md, docs/local-setup.md, requirements-tested.txt and run_local.py.
Check my Python version and propose commands for an isolated environment.
Start with the synthetic TileSig example and the Streamlit cohort template
on localhost. Tell me what output to expect and how to stop the server.
For the full dashboard, list missing inputs by filename only. Do not read
my study files, download substitute data or change the system Python.
```

**Check your setup.** The [heatmap example](../examples/tilesig_heatmap.py) produces a PNG and PDF. The [interactive example](../examples/cohort_template.py) starts with six expression samples and five follow-up records.

## 2. Add a cohort to a local copy

A gene list selects genes in an existing cohort. A new cohort needs a loader. Start by adapting the example’s `example_cohort()` function. Describe the data using a schema like this one.

| Input | Example structure |
| --- | --- |
| Expression | Unique genes in rows, unique samples in columns. Document the units and any normalization or log transform. |
| Annotations | One row per sample, indexed in expression column order. Example filter field `Group` with values `A` and `B`. |
| Overall survival | A subset of the samples with complete follow-up. Columns `Time` in months and `Status` coded 1 for event and 0 for censored. |

```text
Design a local loader for [study name] using only synthetic rows and the
following schema [column names, units, event codes, missing-value codes].
Inspect CohortData and select_subtypes in survsig_remastered/cohort.py.
First show how my fields map to these objects. Flag ambiguous event codes,
duplicate IDs, unmatched samples and unclear expression transformations.
Do not guess them. Keep samples without follow-up available for expression
analysis. Test alignment with shuffled metadata, validate complete endpoints,
and test a subtype filter. Show the expected counts at each step.
Then propose the smallest changes needed to register this as a distinct
cohort in the dashboard. Include its source citation, supported endpoints,
Finder defaults, cache invalidation and saved-session validation. Keep
the existing studies and numerical defaults unchanged.
```

**Check the integration.** For a lung study, trace the source definitions and field renaming in [lung.py](../survsig_remastered/lung.py) and the [loader tests](../tests/test_lung.py). For another collection, plan its own routing in [cohort.py](../survsig_remastered/cohort.py) and [selection.py](../survsig_remastered/selection.py). Check [study references](../survsig_remastered/cohort_references.py), [Finder defaults](../survsig_remastered/finder_dataset.py), [cache inputs](../survsig_remastered/cohort_cache.py) and [session loading](../survsig_remastered/session_data.py). Verify counts against the source study and confirm event coding with the data owner.

## 3. Reuse a component as a template

```text
I want a small research app that [describe the question]. Read LICENSE
and inspect examples/cohort_template.py and examples/tilesig_heatmap.py.
Build a separate example using only synthetic data. Reuse the smallest
relevant SurvSig functions, keep data loading separate from plotting, and
explain the input and output of each function. Preserve attribution.
Include a localhost command, an expected result and one automated test.
Leave the original dashboard unchanged and flag any assumptions for review.
```

**Check before sharing.** Run `python -m pytest -q`. Review the [GPL terms](../LICENSE) before redistributing code. See [CITATION.cff](../CITATION.cff) for the suggested citation. Verify that only intended source files and synthetic examples appear in your Git changes.

[Back to SurvSig](../README.md)
