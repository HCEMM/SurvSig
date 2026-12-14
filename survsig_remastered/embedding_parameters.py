"""Defaults and form controls for sample and gene dimension reduction."""

import streamlit as st


NO_REDUCTION = "--no dimensionality reduction--"
_METRICS = (
    "euclidean", "manhattan", "chebyshev", "minkowski", "canberra",
    "braycurtis", "mahalanobis", "cosine", "correlation",
)
_PCA_SOLVERS = ("auto", "full", "covariance_eigh", "arpack", "randomized")
_NMF_INITIALIZATIONS = ("nndsvda", "nndsvd", "nndsvdar", "random")


def embedding_method_options(shape: tuple[int, int], *, gene: bool = False) -> tuple[str, ...]:
    """Keep the original method choices for each input role."""
    observations, features = shape
    methods = (NO_REDUCTION, "UMAP", "t-SNE", "PCA", "MDS", "NMF", "NMF Clustering", "PHATE", "Correlation")
    if observations < 2:
        return (NO_REDUCTION,)
    unavailable = set()
    if gene or min(shape) < 4:
        unavailable.add("NMF Clustering")
    if min(shape) < 2:
        unavailable.add("PCA")
    if not gene and features < 4:
        unavailable.add("Correlation")
    if observations < 3:
        unavailable.add("UMAP")
    if observations < 4:
        unavailable.add("PHATE")
    return tuple(method for method in methods if method not in unavailable)


def embedding_defaults(
    method: str, shape: tuple[int, int], dimensions: int, *, original: bool = False, gene: bool = False,
) -> dict:
    """Resolve estimator bounds. Historical values remain available for reproducing prior runs."""
    observations, features = shape
    rank = min(observations, features)
    # Original SurvSig used 3 up to 60, then floor(5% of the axis) on both axes.
    neighbors = max(3, observations // 20)
    if method == "UMAP":
        return {
            "n_neighbors": min(neighbors if original else 15, observations - 1),
            "min_dist": 0.0 if original else 0.1, "metric": "euclidean",
            "init": "spectral" if observations > dimensions + 1 else "random", "spread": 1.0,
            "n_epochs": None,
        }
    if method == "t-SNE":
        perplexity = max(5, observations // 2) if original else min(30, max(2, (observations - 1) // 3))
        return {
            "perplexity": min(perplexity, observations - 1),
            "learning_rate": "auto", "max_iter": 1000, "metric": "euclidean",
            "init": "random" if rank < dimensions or (original and not gene) else "pca",
            "early_exaggeration": 12.0, "angle": 0.5,
        }
    if method == "PHATE":
        return {
            "knn": min(neighbors if original else 5, observations - 2),
            "n_pca": min(neighbors if original else 100, features, observations - 1),
            "decay": 40, "knn_dist": "euclidean", "t": "auto",
        }
    if method == "PCA":
        return {"svd_solver": "auto", "whiten": False, "tol": 0.1 if original else 0.0}
    if method == "MDS":
        return {"metric": True, "max_iter": 1000 if original else 300, "eps": 1e-4, "n_init": 4 if original else 1}
    if method == "NMF":
        kl = original and gene
        random_init = rank < dimensions or (original and not gene and features < 4)
        return {
            "max_iter": 250 if original else 300, "tol": 1e-5 if original else 1e-4,
            "init": "random" if random_init else "nndsvda",
            "beta_loss": "kullback-leibler" if kl else "frobenius",
            "solver": "mu" if kl else "cd", "shuffle": False, "alpha_W": 0.0,
        }
    if method == "NMF Clustering":
        return {"max_iter": 100, "trials": 50 if original else 10, "penalty": 0.01}
    if method == "Correlation":
        return {"method": "Spearman"}
    if method == NO_REDUCTION:
        return {}
    raise ValueError(f"Unknown dimension reduction method {method!r}.")


def _bounded_int(panel, label, key, *, minimum, maximum, default):
    previous = st.session_state.get(key)
    if previous is not None and not minimum <= previous <= maximum:
        del st.session_state[key]
        default = min(maximum, max(minimum, previous))
    return panel.number_input(label, min_value=minimum, max_value=maximum, value=default, key=key)


def _choice(panel, label, key, options, default):
    previous = st.session_state.get(key)
    if previous is not None and previous not in options:
        del st.session_state[key]
    return panel.selectbox(label, options, index=options.index(default), key=key)


def _update_umap_defaults(observations, neighbor_key, distance_key):
    marker = f"_embedding_umap_defaults_v2:{neighbor_key}"
    if st.session_state.get(marker):
        return
    legacy_neighbors = 3 if observations <= 60 else observations // 20
    if st.session_state.get(neighbor_key) == legacy_neighbors and st.session_state.get(distance_key) == 0.0:
        del st.session_state[neighbor_key]
        del st.session_state[distance_key]
    st.session_state[marker] = True


def render_embedding_parameters(panel, method: str, shape: tuple[int, int], dimensions: int, *, gene=False, replay=None) -> dict:
    """Render the method's available controls in an existing Streamlit form."""
    observations, features = shape
    defaults = embedding_defaults(method, shape, dimensions)
    if not defaults:
        return {}

    def field(name):
        return replay(name) if replay is not None else panel

    def key(sample, genes=None):
        return (genes or f"{sample}_gene") if gene else sample

    def choose(label, name, options, parameter, gene_key=None):
        if replay is not None:
            return field(parameter).selectbox(label, options, key=key(name, gene_key))
        return _choice(panel, label, key(name, gene_key), options, defaults[parameter])

    def integer(label, name, minimum, maximum, parameter, gene_key=None):
        if replay is not None:
            return field(parameter).number_input(label, minimum, maximum, defaults[parameter], key=key(name, gene_key))
        return _bounded_int(
            panel, label, key(name, gene_key), minimum=minimum, maximum=maximum, default=defaults[parameter],
        )

    if replay is None:
        panel.subheader(f"{method} settings")
    if method == "UMAP":
        if replay is None:
            _update_umap_defaults(observations, key("umap_neigh", "umap_gene_neigh"), key("umap_md", "gene_umap"))
        init_options = ("spectral", "random") if defaults["init"] == "spectral" else ("random",)
        neighbors = integer("Neighbors", "umap_neigh", 2, observations - 1, "n_neighbors", "umap_gene_neigh")
        distance = field("min_dist").number_input(
            "Minimum distance", 0.0, 1.0, defaults["min_dist"], step=0.01, key=key("umap_md", "gene_umap"),
        )
        metric = choose("Distance metric", "umap_metr", _METRICS, "metric")
        init = choose("Initialization", "umap_init", init_options, "init")
        spread = field("spread").number_input(
            "Spread", 0.01, 10.0, defaults["spread"], step=0.05, key=key("umap_spread"),
        )
        epochs = field("n_epochs").number_input(
            "Epochs", 0, 2000, 0, step=50, key=key("umap_epochs"), help="Use 0 for automatic epochs.",
        )
        return dict(n_neighbors=neighbors, min_dist=distance, metric=metric, init=init, spread=spread, n_epochs=epochs or None)

    if method == "t-SNE":
        init_options = ("random", "pca") if min(shape) >= dimensions else ("random",)
        perplexity = integer("Perplexity", "perp", 1, observations - 1, "perplexity")
        automatic_rate = field("automatic_rate").toggle("Automatic learning rate", value=True, key=key("tsne_lr_auto", "tsne_lr_auto_gene"))
        rate = field("learning_rate").number_input(
            "Manual learning rate", 10, 1000, 50, key=key("lr_ts", "lr_ts_gene"),
            help="Used when automatic learning rate is off.",
        )
        iterations = integer("Iterations", "niter_ts", 250, 2000, "max_iter", "niter_gene")
        metric = choose(
            "Distance metric", "tsne_sb", ("euclidean", "cosine", "cityblock", "manhattan"), "metric", "tsne_sb_genes",
        )
        init = choose("Initialization", "tsne_init", init_options, "init")
        exaggeration = field("early_exaggeration").number_input(
            "Early exaggeration", 1.0, 50.0, defaults["early_exaggeration"], step=0.5, key=key("tsne_exaggeration"),
        )
        angle = field("angle").number_input("Barnes–Hut angle", 0.0, 1.0, defaults["angle"], step=0.05, key=key("tsne_angle"))
        return dict(
            perplexity=perplexity, learning_rate="auto" if automatic_rate else rate, max_iter=iterations,
            metric=metric, init=init, early_exaggeration=exaggeration, angle=angle,
        )

    if method == "PCA":
        rank = min(observations, features)
        solvers = _PCA_SOLVERS if dimensions < rank else tuple(s for s in _PCA_SOLVERS if s != "arpack")
        solver = choose("SVD solver", "svd_solver", solvers, "svd_solver")
        whiten = choose("Whiten", "white", (True, False), "whiten")
        tolerance = field("tol").number_input(
            "ARPACK tolerance", 0.0, 1.0, defaults["tol"], step=0.001, format="%.4f", key=key("pca_tol"),
        )
        return dict(svd_solver=solver, whiten=whiten, tol=tolerance)

    if method == "MDS":
        metric = choose("Metric MDS", "mtrc_mds", (True, False), "metric")
        iterations = integer("Maximum iterations", "mds_mi", 200, 1000, "max_iter", "mi_gene")
        epsilon = field("eps").select_slider(
            "Convergence tolerance", options=(1e-5, 5e-5, 1e-4, 5e-4, 1e-3, 5e-3, 0.01, 0.05),
            value=defaults["eps"], key=key("eps"),
        )
        starts = integer("Random starts", "mds_n_init", 1, 16, "n_init")
        return dict(metric=metric, max_iter=iterations, eps=epsilon, n_init=starts)

    if method == "NMF":
        init_options = _NMF_INITIALIZATIONS if min(shape) >= dimensions else ("random",)
        iterations = integer("Maximum iterations", "mit", 200, 1000, "max_iter")
        tolerance = field("tol").select_slider(
            "Convergence tolerance", options=(1e-5, 5e-5, 1e-4, 5e-4, 1e-3, 5e-3, 0.01, 0.05, 0.1, 0.5),
            value=defaults["tol"], key=key("nmf_tol"),
        )
        init = choose("Initialization", "i_alg_df", init_options, "init")
        loss = choose("Beta loss", "b_loss", ("kullback-leibler", "frobenius"), "beta_loss")
        solver = choose("Numerical solver", "nmf_solver", ("cd", "mu"), "solver")
        shuffle = choose("Shuffle coordinates", "nmf_shuffle", (True, False), "shuffle")
        regularization = field("alpha_W").number_input(
            "Regularization", 0.0, 10.0, defaults["alpha_W"], step=0.01, key=key("nmf_alpha"),
            help="Applies to both factors. Kullback–Leibler loss uses multiplicative updates. Shuffle applies to coordinate descent.",
        )
        return dict(max_iter=iterations, tol=tolerance, init=init, beta_loss=loss, solver=solver, shuffle=shuffle, alpha_W=regularization)

    if method == "PHATE":
        neighbors = integer("Neighbors", "phate_neigsh", 2, observations - 2, "knn", "phate_neigh_gene")
        n_pca = integer("Principal components", "phate_npca", 1, min(features, observations - 1), "n_pca")
        decay = integer("Kernel decay", "phate_decay", 1, 100, "decay")
        metric = choose("Distance metric", "phate_metric", ("euclidean", "cosine", "manhattan"), "knn_dist")
        diffusion = field("t").number_input(
            "Diffusion steps", 0, 1000, 0, key=key("phate_diffusion"), help="Use 0 for automatic diffusion steps.",
        )
        return dict(knn=neighbors, n_pca=n_pca, decay=decay, knn_dist=metric, t=diffusion or "auto")

    if method == "NMF Clustering":
        iterations = integer("Iterations", "iter_con", 5, 500, "max_iter")
        trials = integer("Trials", "tri_nmf", 1, 100, "trials")
        penalty = field("penalty").number_input("Penalty", 0.01, 1.0, defaults["penalty"], step=0.01, key=key("nmf_lamb"))
        return dict(max_iter=iterations, trials=trials, penalty=penalty)

    return {"method": choose("Correlation method", "corr_sample", ("Spearman", "Pearson"), "method", "corr_gene")}
