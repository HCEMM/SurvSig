"""Advanced parameter controls for sample and gene clustering."""


EUCLIDEAN_LINKAGES = frozenset(("ward", "centroid", "median"))
_CONVERGENCE = (1e-5, 5e-5, 1e-4, 5e-4, 1e-3, 5e-3, 0.01, 0.05, 0.1, 0.5, 1.0)
_REGULARIZATION = (1e-3, 1e-4, 1e-5, 1e-6, 1e-7)
_TREE_METRICS = (
    "braycurtis", "canberra", "chebyshev", "cityblock", "correlation",
    "cosine", "euclidean", "matching", "minkowski", "seuclidean", "sqeuclidean",
)


def render_clustering_parameters(panel, method: str, size: int, *, gene: bool = False, replay=None) -> dict:
    """Render the full method form so dependent choices can be applied together."""

    # Replay validates the same choices and bounds without mounting any widgets.
    def field(name):
        return replay(name) if replay is not None else panel

    def key(sample, genes=None):
        return (genes or f"{sample}_genes") if gene else sample

    def select(parameter, label, options, sample_key, gene_key=None, **settings):
        return field(parameter).selectbox(label, options, key=key(sample_key, gene_key), **settings)

    def number(parameter, label, sample_key, gene_key=None, **settings):
        return field(parameter).number_input(label, key=key(sample_key, gene_key), **settings)

    def metric(linkage, options, name):
        if linkage in EUCLIDEAN_LINKAGES:
            return select(
                "metric", "Distance metric", ("euclidean",), f"{name}_euclidean", disabled=True,
                help=f"{linkage.capitalize()} linkage requires Euclidean distance. "
                     "Apply a different linkage to choose another metric.",
            )
        return select("metric", "Distance metric", options, name, index=options.index("euclidean"))

    if replay is None:
        panel.subheader(f"{method} settings", anchor=False)
    half_size = max(2, size // 2)

    if method == "K-means":
        return {
            "init": select("init", "Initialization", ("random", "k-means++"), "km_init", index=1),
            "tol": number("tol", "Relative tolerance", "km_tol", min_value=1e-4, max_value=1.0,
                          value=1e-4, step=1e-4, format="%.4f"),
            "max_iter": number("max_iter", "Maximum iterations", "km_max_iter", min_value=1, max_value=2000,
                               value=300),
            "algorithm": select("algorithm", "Algorithm", ("lloyd", "elkan"), "km_algorithm", "gene_kmeans"),
            "n_init": number("n_init", "Initialization runs", "km_n_init", min_value=0, max_value=50,
                             value=10,
                             help="Use 0 for scikit-learn's automatic number of runs."),
        }

    if method == "Gaussian Mixture Model":
        return {
            "init_params": select(
                "init_params", "Initialization", ("kmeans", "k-means++", "random", "random_from_data"),
                "in_met_gmm", index=1,
            ),
            "covariance_type": select(
                "covariance_type", "Covariance type", ("full", "tied", "diag", "spherical"), "cov_typ", "cov_typ_gene",
            ),
            "tol": field("tol").select_slider(
                "Convergence threshold", options=_CONVERGENCE, value=1e-3, key=key("tol_gmm_ss"),
            ),
            "reg_covar": field("reg_covar").select_slider(
                "Covariance regularization", options=_REGULARIZATION,
                value=1e-6, key=key("reg_covar_gmm"),
            ),
            "max_iter": number("max_iter", "Maximum iterations", "gmm_max_iter", min_value=1, max_value=2000,
                               value=100),
            "n_init": number("n_init", "Initialization runs", "gmm_n_init", min_value=0, max_value=50,
                             value=3, help="Use 0 for one run per cluster."),
        }

    if method == "Agglomerative Clustering":
        linkage = select("linkage", "Linkage", ("ward", "complete", "average", "single"), "link_hc")
        return {
            "linkage": linkage,
            "metric": metric(linkage, ("euclidean", "l1", "l2", "manhattan", "cosine"), "metric_hc"),
        }

    if method == "Self-Organizing Map":
        return {
            "neighborhood_function": select(
                "neighborhood_function", "Neighborhood function", ("gaussian", "mexican_hat", "bubble", "triangle"), "neg_som",
            ),
            "sigma": field("sigma").slider(
                "Initial neighborhood radius", min_value=0.1, max_value=50.0, value=1.5,
                step=0.1, key=key("sig_som"),
            ),
            "learning_rate": field("learning_rate").slider(
                "Learning rate", min_value=0.1, max_value=5.0, value=0.5,
                key=key("lr_som", "lr_som_gene"),
            ),
            "updates": number("updates", "Training updates", "som_epo", min_value=1, max_value=2000,
                              value=min(2000, max(500, size))),
            "activation_distance": select(
                "activation_distance", "Activation distance", ("euclidean", "cosine", "manhattan", "chebyshev"),
                "act_dist_s", "act_dist_gene",
            ),
            "topology": select("topology", "Map topology", ("rectangular", "hexagonal"), "tplgy_s", "tplgy_gene"),
            "shuffle": field("shuffle").toggle(
                "Shuffle training order", value=True, key=key("som_shuffle"),
                help="Use the analysis random seed to shuffle training observations.",
            ),
        }

    if method == "DynamicTreeCut":
        linkage = select(
            "linkage", "Linkage", ("single", "complete", "average", "weighted", "centroid", "median", "ward"),
            "link_dct", index=6,
        )
        return {
            "linkage": linkage,
            "metric": metric(linkage, _TREE_METRICS, "dct_dist_2"),
            "min_cluster_size": number(
                "min_cluster_size", "Minimum cluster size", "min_clust", "min_clust_gene",
                min_value=2, max_value=half_size, value=min(5, max(2, size // 5)),
            ),
            "deep_split": number(
                "deep_split", "Branch splitting sensitivity", "dtc_deep_split", min_value=0, max_value=4, value=1,
                help="Higher values favor splitting smaller branches.",
            ),
            "pam_stage": field("pam_stage").toggle(
                "Assign additional points to clusters", value=True, key=key("dtc_pam_stage"),
                help="Use the PAM stage of DynamicTreeCut after cutting the tree.",
            ),
        }

    if method == "HDBSCAN":
        minimum = min(5, max(2, size // 4))
        return {
            "alpha": number("alpha", "Robust single-linkage alpha", "alfa_dtc", min_value=0.1,
                            max_value=5.0, value=1.0, step=0.1),
            "metric": select(
                "metric", "Distance metric",
                ("braycurtis", "canberra", "chebyshev", "cityblock", "euclidean", "haversine",
                 "hamming", "infinity", "l1", "l2", "manhattan", "matching"),
                "hdb_metric_2d", index=4, help="Haversine requires two coordinates in radians.",
            ),
            "min_cluster_size": number("min_cluster_size", "Minimum cluster size", "mcs_key", min_value=2,
                                       max_value=half_size, value=minimum),
            "min_samples": number(
                "min_samples", "Minimum samples for density estimation", "min_sam_", "min_sam_genes",
                min_value=2, max_value=half_size, value=minimum,
            ),
            "cluster_selection_epsilon": number(
                "cluster_selection_epsilon", "Cluster selection epsilon", "eps_slider", "eps_slider_gene", min_value=0.0,
                max_value=float(half_size), value=0.0, step=0.1,
                help="Use 0 to disable distance-based merging.",
            ),
            "cluster_selection_method": select(
                "cluster_selection_method", "Cluster selection method", ("eom", "leaf"), "clust_sel", "clust_sel_gene",
            ),
            "max_cluster_size": number(
                "max_cluster_size", "Maximum cluster size", "hdb_max_cluster_size", min_value=0, max_value=size,
                value=0, help="For EOM only. Set to 0 for no limit.",
            ),
            "allow_single_cluster": field("allow_single_cluster").toggle(
                "Allow one cluster", value=False, key=key("hdb_allow_single"),
                help="The expression heatmap still requires at least two sample clusters.",
            ),
        }

    if method == "OPTICS":
        return {
            "min_samples": number(
                "min_samples", "Minimum samples for density estimation", "ms_optics",
                min_value=2, max_value=half_size, value=min(5, half_size),
            ),
            "metric": select(
                "metric", "Distance metric",
                ("minkowski", "cityblock", "cosine", "euclidean", "l1", "l2", "manhattan",
                 "braycurtis", "canberra", "chebyshev", "correlation", "sqeuclidean"),
                "metric_opt", index=3,
            ),
            "cluster_method": select("cluster_method", "Cluster extraction", ("xi", "dbscan"), "clust_met", "clust_met_gene"),
            "xi": number("xi", "Xi steepness", "optics_xi", min_value=0.0, max_value=1.0, value=0.05,
                         step=0.01, help="Applies to Xi extraction."),
            "min_cluster_size": number(
                "min_cluster_size", "Minimum cluster size", "optics_min_cluster_size", min_value=0, max_value=size,
                value=0, help="For Xi extraction only. Use 0 to match the minimum samples.",
            ),
            "eps": number("eps", "DBSCAN epsilon", "eps_opt", min_value=0.0, max_value=float(size),
                          value=1.0, step=0.1, help="Applies to DBSCAN extraction."),
            "max_eps": number(
                "max_eps", "Maximum reachability distance", "optics_max_eps", min_value=0.0, value=0.0,
                step=0.1, help="Use 0 for no distance limit.",
            ),
        }

    raise ValueError(f"Unknown clustering method: {method}")
