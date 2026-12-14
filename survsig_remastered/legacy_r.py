"""Use the legacy survival and enrichment scripts with scoped R conversion."""

from types import SimpleNamespace

from .expression_heatmap import _bind


def _run_plot(name, *args, **kwargs):
    from rpy2 import robjects
    from rpy2.rinterface_lib import openrlib
    from rpy2.robjects import conversion, default_converter, pandas2ri
    from Scripts import rpy2_heatmap_plots

    # Each source function already enters its own converter context.
    scoped_pandas = SimpleNamespace(converter=pandas2ri.converter, activate=lambda: None)
    plot = _bind(getattr(rpy2_heatmap_plots, name), pandas2ri=scoped_pandas)
    with openrlib.rlock, conversion.localconverter(default_converter):
        if name != "multi_var":
            return plot(*args, **kwargs)

        # ggforest can open the default graphics device before writing its exports.
        original = robjects.r("options()[c('device', 'bitmapType')]")
        robjects.r(
            "options(device = function(...) grDevices::pdf("
            "file = tempfile(fileext = '.pdf'), ...), bitmapType = 'cairo')"
        )
        try:
            return plot(*args, **kwargs)
        finally:
            robjects.r["options"](original)


def surv_plot(*args, **kwargs):
    return _run_plot("surv_plot", *args, **kwargs)


def multi_var(*args, **kwargs):
    return _run_plot("multi_var", *args, **kwargs)


def gene_ont_all_cluster_kegg(*args, **kwargs):
    return _run_plot("gene_ont_all_cluster_kegg", *args, **kwargs)


def gene_ont_all_gl_kegg(*args, **kwargs):
    return _run_plot("gene_ont_all_gl_kegg", *args, **kwargs)


def gene_ont_all_cluster_go(*args, **kwargs):
    return _run_plot("gene_ont_all_cluster_go", *args, **kwargs)


def gene_ont_all_gl_go(*args, **kwargs):
    return _run_plot("gene_ont_all_gl_go", *args, **kwargs)


def legacy_r_fragment(fragment, *plot_names, **dependencies):
    import streamlit as st

    plots = {name: globals()[name] for name in plot_names}
    return st.fragment(_bind(fragment.__wrapped__, **plots, **dependencies))
