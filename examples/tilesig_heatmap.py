"""Run from the repository root with python -m examples.tilesig_heatmap."""

from pathlib import Path

import numpy as np
import pandas as pd

from survsig_remastered.expression_heatmap import prepare_expression_inputs, render_expression_heatmap


def main():
    """Draw a toy signature with known groups, without reading any study data."""
    rng = np.random.default_rng(42)
    genes = pd.Index([f"Gene {n:02d}" for n in range(1, 25)])
    samples = pd.Index([f"Sample {n:02d}" for n in range(1, 49)])
    rows = pd.Series(np.repeat(["G1", "G2"], 12), index=genes)
    columns = pd.Series(np.repeat(["S1", "S2", "S3"], 16), index=samples)
    # Opposite shifts in S1 and S3. The middle group has no shift.
    shift = np.outer(rows.map({"G1": 1, "G2": -1}), columns.map({"S1": 1, "S2": 0, "S3": -1}))
    values = pd.DataFrame(shift + rng.normal(0, 0.6, shift.shape), index=genes, columns=samples)
    inputs = prepare_expression_inputs(
        values,
        rows,
        columns,
        columns.to_frame("Cluster"),
        {"Cluster": {"S1": "#007CB9", "S2": "#33AB94", "S3": "#FF3131"}},
        gene_colors={"G1": "#47478F", "G2": "#E49C31"},
    )
    out = Path("example-output")
    out.mkdir(exist_ok=True)
    render_expression_heatmap(
        inputs,
        percentiles=(2, 50, 98),
        colors=("#13467F", "#74BCDF", "#FFFFFF", "#FA9187", "#A10C32"),
        name="Simulated",
        show_row_dendrogram=True,
        show_column_dendrogram=True,
        png_path=out / "heatmap.png",
        pdf_path=out / "heatmap.pdf",
    )
    print("Created example-output/heatmap.png and example-output/heatmap.pdf")


if __name__ == "__main__":
    main()
