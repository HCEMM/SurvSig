import pandas as pd


def test_legacy_chi_square_reads_one_category_count_on_modern_numpy():
    from survsig_remastered.legacy_chi_square import _category_count

    category = pd.DataFrame({"Group": ["High", "Low", "High"]})
    assert _category_count(category.nunique().unique()) == 2


def test_legacy_chi_square_colorbar_preserves_title_style_on_modern_plotly():
    from survsig_remastered.legacy_chi_square import _imshow

    figure = _imshow([[0.01, 0.02]])
    figure.update_layout(
        coloraxis_colorbar={"titlefont": {"family": "Arial", "size": 16}, "tickvals": [0, 0.03]},
        plot_bgcolor="lightgrey",
    )

    assert figure.layout.coloraxis.colorbar.title.font.family == "Arial"
    assert figure.layout.coloraxis.colorbar.title.font.size == 16
    assert list(figure.layout.coloraxis.colorbar.tickvals) == [0, 0.03]
    assert figure.layout.plot_bgcolor == "lightgrey"
