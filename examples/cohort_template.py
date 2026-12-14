"""Small Streamlit example using SurvSig cohort selection on synthetic data."""

import pandas as pd
import streamlit as st

from survsig_remastered.cohort import CohortData, select_subtypes


def example_cohort() -> CohortData:
    """Replace this function with a private loader when adapting the example."""
    samples = ["S01", "S02", "S03", "S04", "S05", "S06"]
    expression = pd.DataFrame(
        [[2.3, 5.2, 1.4, 3.8, 4.1, 2.7], [3.1, 2.6, 4.7, 5.5, 1.8, 2.4]],
        index=["GENE_A", "GENE_B"],
        columns=samples,
    )
    annotations = pd.DataFrame({"Group": ["A", "B", "A", "B", "A", "B"]}, index=samples)
    # S03 has expression but no recorded follow-up. Keep it in the cohort.
    survival = pd.DataFrame(
        {"Time": [10, 22, 8, 17, 24], "Status": [1, 0, 0, 1, 0]},
        index=["S01", "S02", "S04", "S05", "S06"],
    )
    return CohortData("Synthetic", expression, annotations, survival, "OS", ("Group",))


def main():
    st.set_page_config(page_title="SurvSig cohort example")
    st.title("Explore a synthetic cohort")
    st.caption("Simulated expression and follow-up data for testing a local workflow.")
    data = example_cohort()
    groups = st.multiselect("Group", data.annotations["Group"].unique(), placeholder="All groups")
    subset = select_subtypes(data, {"Group": groups})
    left, right = st.columns(2)
    left.metric("Expression samples", subset.expression.shape[1])
    right.metric("Samples with follow-up", len(subset.survival))
    gene = st.selectbox("Gene", subset.expression.index)
    values = subset.expression.loc[gene].rename("Expression").to_frame()
    st.bar_chart(values.join(subset.annotations["Group"]), y="Expression", color="Group")
    st.caption("Follow-up time is in months. Status 1 means an event and 0 means censoring.")
    st.dataframe(subset.annotations.join(subset.survival))


if __name__ == "__main__":
    main()
