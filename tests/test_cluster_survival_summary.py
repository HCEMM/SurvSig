import pandas as pd

from survsig_remastered.cluster_survival_summary import survival_tables


def test_unestimable_cox_hr_keeps_cluster_sizes_and_logrank_output():
    rows = pd.DataFrame(
        {"Time": [1.0, 3.0, 2.0, 4.0], "Status": [0, 0, 0, 0], "Cluster": ["S1", "S1", "S2", "S2"]}
    )

    summary, pairwise = survival_tables(rows)

    assert summary["Cluster_Size"].tolist() == [2, 2]
    assert pairwise["Comparison"].tolist() == ["S1 vs S2"]
    assert pairwise["p-value"].tolist() == [1.0]
    assert pairwise["HR"].isna().all()
