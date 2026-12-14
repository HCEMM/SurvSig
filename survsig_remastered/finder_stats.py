"""Clinical Finder rankings and classifiers trained on the same reference split."""

from __future__ import annotations

import re
import warnings
from dataclasses import replace
from math import ceil, nextafter

import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist
from scipy.stats import kruskal, mannwhitneyu
from sklearn.decomposition import PCA
from sklearn.exceptions import ConvergenceWarning
from sklearn.feature_selection import f_classif
from sklearn.metrics import balanced_accuracy_score, confusion_matrix
from sklearn.model_selection import train_test_split
from sklearn.naive_bayes import CategoricalNB
from sklearn.neighbors import NearestCentroid
from sklearn.neural_network import MLPClassifier
from sklearn.preprocessing import KBinsDiscretizer, StandardScaler
from statsmodels.stats.multitest import multipletests

from .cohort import CohortData
from .correlation import scan_block_size
from .finder_core import (
    BINNED,
    KRUSKAL,
    MANN,
    FinderCache,
    FinderOptions,
    FinderResult,
    fingerprint,
    score_selection,
)
from .large_data import MAX_GENES

_DEFAULT_DETAILS = {
    "George-LCNEC": "Molecular_Subtypes",
    "Fernandez-Carcinoid": "cluster_LNET",
    "Alcala-Carcinoid": "Histopathology",
    "TCGA": "Cancer Type",
}
_MIN_GROUP_SIZE = 3
_NON_GROUP = re.compile(
    r"\b(id|identifier|barcode|accession|uuid|time|days?|months?|survival|survial|surv|"
    r"mortality|censor|os|pfs|dfs|rfs|dss|dfi|pfi)\b|^(status|relapse status|age|sample|patient)$|"
    r"(sample|case|patient|subject|donor)(id| number)\b"
)


def _clinical_labels(values: pd.Series) -> pd.Series:
    normalized = values.astype("string").str.strip()
    return normalized.mask(normalized.str.casefold().isin({"", "na", "nan"}))


def clinical_groups(values: pd.Series) -> pd.Series:
    counts = _clinical_labels(values).value_counts(sort=False)
    return counts[counts >= _MIN_GROUP_SIZE]


def clinical_metadata(source: CohortData, *, detail: str | None = None) -> pd.DataFrame:
    fields = source.subtype_fields if source.cohort == "TCGA" else source.annotations.columns
    metadata = {}
    for field in fields:
        if detail is not None and field != detail:
            continue
        name = re.sub("[^a-z0-9]+", " ", field.lower()).strip()
        if _NON_GROUP.search(name):
            continue
        values = source.annotations[field]
        if (field not in source.subtype_fields and pd.api.types.is_numeric_dtype(values)
                and values.nunique() > 8):
            continue
        metadata[field] = _clinical_labels(values)
    event = f"{source.endpoint} Status (event)"
    if source.cohort != "TCGA" and not source.survival.empty and detail in (None, event):
        metadata[event] = _clinical_labels(source.survival.Status)
    return pd.DataFrame(metadata, index=source.expression.columns)


def clinical_fields(source: CohortData) -> dict[str, pd.Series]:
    result = {}
    for field, labels in clinical_metadata(source).items():
        counts = labels.value_counts(sort=False)
        valid = counts[counts >= _MIN_GROUP_SIZE]
        if len(valid) >= 2:
            result[field] = valid
    return result


def clinical_default(source: CohortData, fields) -> str:
    default = _DEFAULT_DETAILS.get(source.cohort, "NE")
    if default in fields:
        return default
    if source.cohort == "TCGA":
        return list(fields)[-1]
    return next((field for field in source.subtype_fields if field in fields), next(iter(fields)))


def _blocks(expression, genes, samples):
    """Read only the required rectangle, in bounded gene blocks."""
    rows = expression.index.get_indexer(genes)
    columns = expression.columns.get_indexer(samples)
    if (rows < 0).any() or (columns < 0).any():
        raise ValueError("Reference sample or gene identifiers have changed.")
    block = scan_block_size(len(samples))
    values = expression.to_numpy(copy=False)
    full_rows = genes.equals(expression.index)
    full_columns = samples.equals(expression.columns)
    for start in range(0, len(rows), block):
        span = slice(start, start + block)
        if full_columns:
            data = values[span] if full_rows else values[rows[span]]
        elif full_rows:
            data = values[span, columns]
        else:
            data = values[np.ix_(rows[span], columns)]
        yield span, data


def _sample_coverage(expression, samples):
    counts = np.zeros(len(samples), dtype=int)
    for _, values in _blocks(expression, expression.index, samples):
        counts += np.isfinite(values).sum(axis=0)
    return pd.Series(counts, index=samples)


def _variation(expression, genes, samples, *, sd=False):
    """Sample SD for ranking, sample variance and completeness for balancing."""
    statistic = np.full(len(genes), np.nan)
    complete = np.zeros(len(genes), dtype=bool)
    for span, values in _blocks(expression, genes, samples):
        finite = np.isfinite(values)
        complete[span] = finite.all(axis=1)
        if not finite.all():
            values = np.where(finite, values, np.nan)
        frame = pd.DataFrame(values.T)
        statistic[span] = (frame.std() if sd else frame.var()).values
    return pd.Series(statistic, index=genes), complete


def _representatives(expression, labels, genes, opts):
    if genes.empty:
        raise ValueError("No complete projection genes. Disable balancing or change the candidates.")
    points = expression.loc[genes, labels.index].to_numpy().T
    if opts.balance_components is not None:
        if not 1 <= opts.balance_components <= min(points.shape):
            raise ValueError(f"Balancing PCA needs at most {min(points.shape)} components.")
        points = PCA(n_components=opts.balance_components, random_state=opts.seed).fit_transform(points)
    if opts.distance == "Pearson" and points.shape[1] < 2:
        raise ValueError("Pearson distance needs at least two genes or PCA components.")
    sizes = labels.value_counts()
    minimum = sizes.min()
    chosen = []
    for group, size in sizes.items():
        positions = np.flatnonzero(labels.eq(group))
        if size > minimum:
            subset = points[positions]
            if opts.representative == "Centroid":
                center = subset.mean(axis=0, keepdims=True)
            else:
                totals = np.empty(size)
                step = scan_block_size(size)
                for start in range(0, size, step):
                    part = slice(start, start + step)
                    totals[part] = cdist(subset[part], subset).sum(axis=1)
                medoid = totals.argmin()
                center = subset[medoid:medoid + 1]
            if opts.distance == "Euclidean":
                distances = cdist(subset, center).ravel()
            else:
                with np.errstate(invalid="ignore", divide="ignore"):
                    distances = 1 - np.array([np.corrcoef(p, center[0])[0, 1] for p in subset])
                if not np.isfinite(distances).all():
                    raise ValueError("Undefined Pearson distance. Use Euclidean or change the projection.")
            positions = positions[np.argsort(distances)[:minimum]]
        chosen.extend(positions)
    return labels.index.take(chosen)


def _balance(expression, labels, genes, opts):
    variances, complete = _variation(expression, genes, labels.index)
    projection = variances[complete].dropna()
    if len(projection) > opts.balance_top:
        projection = projection.nlargest(opts.balance_top)
    samples = _representatives(expression, labels, projection.index, opts)
    return samples, variances, len(projection)


def _split(labels, seed):
    groups = labels.nunique()
    return train_test_split(
        labels.index, test_size=max(ceil(len(labels) * 0.2), groups), random_state=seed,
        stratify=labels,
    )


def _transform(training, binned, test=None):
    scaler = StandardScaler()
    train = scaler.fit_transform(training)
    held = scaler.transform(test) if test is not None else None
    if binned:
        bins = KBinsDiscretizer(n_bins=10, encode="ordinal", strategy="uniform")
        train = bins.fit_transform(train)
        if held is not None:
            held = bins.transform(held)
    return train, held


def _f_scores(rows, groups, binned):
    """Score only complete training features, keeping exact within-class constants explicit."""
    scores = np.full(len(rows), np.nan)
    eligible = np.flatnonzero(np.isfinite(rows).all(axis=1) & (rows.min(axis=1) != rows.max(axis=1)))
    if len(eligible):
        # Match the original sample-major training layout and scaler reduction order.
        values, _ = _transform(np.ascontiguousarray(rows[eligible].T), binned)
        with warnings.catch_warnings(), np.errstate(invalid="ignore", divide="ignore"):
            warnings.filterwarnings("ignore", message="Features .* are constant")
            f, _ = f_classif(values, groups)
        # Numerical cancellation can return a negative or very large F for zero within-class SS.
        perfect = np.logical_and.reduce([np.ptp(values[groups == g], axis=0) == 0 for g in np.unique(groups)])
        f[perfect & (np.ptp(values, axis=0) > 0)] = np.inf
        scores[eligible] = f
    return scores


def _u_test(a, b):
    """SciPy auto can choose asymptotic for every row if *any* row has ties."""
    if min(a.shape[1], b.shape[1]) > 8:
        return mannwhitneyu(a, b, axis=1, alternative="two-sided")
    pooled = np.sort(np.concatenate((a, b), axis=1), axis=1)
    ties = (np.diff(pooled, axis=1) == 0).any(axis=1)
    u, p = np.empty(len(a)), np.empty(len(a))
    for mask, method in ((ties, "asymptotic"), (~ties, "exact")):
        if mask.any():
            u[mask], p[mask] = mannwhitneyu(
                a[mask], b[mask], axis=1, method=method, alternative="two-sided",
            )
    return u, p


def _rank_scores(values, positions, method):
    """Group rows by finite counts to batch the tests without padding or imputation."""
    arrays = [values[:, pos] for pos in positions]
    counts = np.stack([np.isfinite(x).sum(axis=1) for x in arrays], axis=1)
    enough = (counts >= _MIN_GROUP_SIZE).all(axis=1)
    stat = np.full(len(values), np.nan)
    p = np.full(len(values), np.nan)
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message="All-NaN slice encountered")
        medians = [np.nanmedian(x, axis=1) for x in arrays]
        constant = np.nanmin(values, axis=1) == np.nanmax(values, axis=1)
    valid = np.flatnonzero(enough & ~constant)
    if len(valid):
        if np.isfinite(values).all():
            batches = [valid]
        else:
            combinations, ids = np.unique(counts[valid], axis=0, return_inverse=True)
            batches = [valid[ids == i] for i in range(len(combinations))]
        for indices in batches:
            samples = []
            for group in arrays:
                block = group[indices]
                if not np.isfinite(block).all():
                    block = block[np.isfinite(block)].reshape(len(block), -1)
                samples.append(block)
            if method == KRUSKAL:
                stat[indices], p[indices] = kruskal(*samples, axis=1)
            else:
                stat[indices], p[indices] = _u_test(*samples)
    return stat, p, medians, enough, constant


def _statistics(expression, genes, labels, opts):
    rank_test = opts.method in (KRUSKAL, MANN)
    groups = labels.to_numpy(dtype=str)
    positions = [np.flatnonzero(groups == g) for g in opts.groups]
    n = len(genes)
    scores, p = np.full(n, np.nan), np.full(n, np.nan)
    reasons = np.full(n, "", dtype=object)
    counts = np.zeros((len(positions), n), dtype=int)
    medians = np.full((len(positions), n), np.nan)
    for span, values in _blocks(expression, genes, labels.index):
        finite = np.isfinite(values)
        if not finite.all():
            values = np.where(finite, values, np.nan)
        counts[:, span] = [finite[:, pos].sum(axis=1) for pos in positions]
        if rank_test:
            stat, pv, med, enough, constant = _rank_scores(values, positions, opts.method)
            scores[span], p[span], medians[:, span] = stat, pv, med
            reasons[span] = np.select(
                [~enough, constant, ~np.isfinite(pv)],
                ["Fewer than three measurements in a group", "Constant expression", "Undefined p-value"],
                default="",
            )
        else:
            scores[span] = _f_scores(values, groups, opts.f_ranking == BINNED)
            reasons[span] = np.select(
                [~finite.all(axis=1), np.isnan(scores[span])],
                ["Incomplete training measurements", "Constant or undefined training F"],
                default="",
            )
    table = pd.DataFrame({"Score": scores, "N": counts.sum(axis=0), "Reason": reasons}, index=genes)
    if rank_test:
        table["P"] = p
    else:
        table["Perfect separation"] = np.isposinf(scores)
    for i, group in enumerate(opts.groups):
        table[f"N · {group}"] = counts[i]
        if rank_test:
            table[f"Median · {group}"] = medians[i]
    if rank_test and len(opts.groups) == 2:
        table["Difference"] = medians[0] - medians[1]
    return table


def _check_groups(labels, groups):
    sizes = labels.value_counts().reindex(groups, fill_value=0)
    if (sizes < _MIN_GROUP_SIZE).any():
        observed = ", ".join(f"{g} ({n})" for g, n in sizes.items())
        raise ValueError(f"Each selected group needs at least three usable samples. Found {observed}.")


def _raw_result(expression, metadata, opts, cache, source_key):
    rank_test = opts.method in (KRUSKAL, MANN)
    counts, notices = [], []
    details = {}
    groups = opts.groups
    if len(groups) == 2:
        details.update({"Group A": groups[0], "Group B": groups[1]})
        if rank_test:
            details["Difference definition"] = "Median A minus median B"
            if opts.method == MANN:
                details["U statistic for"] = groups[0]

    def record(stage, labels):
        counts.extend((stage, g, int(labels.eq(g).sum())) for g in groups)

    labels = metadata.dropna()
    chosen = labels[labels.isin(groups)]
    counts.extend([
        ("Reference", "", len(metadata)), ("Missing label", "", metadata.isna().sum()),
        ("Other groups", "", len(labels) - len(chosen)),
    ])
    record("Selected groups", chosen)
    _check_groups(chosen, groups)
    # Kruskal's SD ranking intentionally includes other labelled groups.
    reference = labels if opts.method == KRUSKAL and opts.top is not None else chosen
    coverage = _sample_coverage(expression, reference.index)
    measured = coverage.loc[chosen.index]
    counts.extend([
        ("Unmeasured in candidates", "", measured.eq(0).sum()),
        ("Partially measured", "", measured.between(1, len(expression) - 1).sum()),
    ])
    if opts.legacy:
        counts.append(("Excluded by complete-sample rule", "", measured.lt(len(expression)).sum()))
        reference = reference[coverage == len(expression)]
    elif opts.balance or rank_test:
        reference = reference[coverage > 0]
    chosen = reference[reference.isin(groups)]
    record("Before balancing", chosen)
    _check_groups(chosen, groups)

    genes = expression.index
    excluded = pd.Series("Outside SD prefilter", index=genes)
    if rank_test and opts.top is not None:
        sd, _ = _variation(expression, genes, reference.index, sd=True)
        excluded[sd.isna()] = "Fewer than two measurements for SD"
        genes = sd.dropna().sort_values(ascending=False).head(opts.top).index
        details.update({"SD reference samples": len(reference), "SD ddof": 1})
    details["After prefilter"] = len(genes)

    if opts.balance:
        balance_key = fingerprint(
            source_key, "balance", tuple(genes), tuple(chosen.index), tuple(chosen),
            opts.balance_top, opts.balance_components, opts.representative, opts.distance,
            opts.seed if opts.balance_components else None,
        ) if source_key else None
        samples, variance, projected = cache.get_or_compute(
            balance_key, lambda: _balance(expression, chosen, genes, opts),
        )
        chosen = chosen.loc[samples]
        details["Projection genes"] = projected
        if opts.distance == "Pearson" and (opts.balance_components or projected) == 2:
            notices.append("Pearson distances in two dimensions often tie. Try more components or Euclidean.")
        if opts.keep_genes is not None:
            excluded.loc[genes] = "Excluded by balancing variance reduction"
            genes = variance.dropna().nlargest(opts.keep_genes).index
        record("After balancing", chosen)
        _check_groups(chosen, groups)

    held = None
    if rank_test:
        record("Rank test", chosen)
    else:
        train, held = _split(chosen, opts.seed)
        record("Held out", chosen.loc[held])
        # Do not let a missing test measurement influence the training split.
        train = train[measured.loc[train].to_numpy() > 0]
        chosen = chosen.loc[train]
        if (chosen.value_counts().reindex(groups, fill_value=0) < 1).any() or len(train) <= len(groups):
            raise ValueError("Too few measured training samples for ANOVA F.")
        record("Training", chosen)
        details.update({"Training samples": len(train), "Held out": len(held), "Scaler": "StandardScaler"})
        if opts.f_ranking == BINNED:
            details["Bins"] = "10 uniform, ordinal"

    table = _statistics(expression, genes, chosen, opts)
    omitted = expression.index.difference(genes, sort=False)
    if len(omitted):
        table = table.reindex(genes.append(omitted))
        table.loc[omitted, "Reason"] = excluded.loc[omitted]
    if rank_test and opts.top is not None:
        table["Prefilter SD"] = sd
    n = table.loc[genes, "N"]
    counts.extend([
        ("Genes without measurements in ranking samples", "", n.eq(0).sum()),
        ("Partially measured genes in ranking samples", "", n.between(1, len(chosen) - 1).sum()),
    ])
    details["Genes considered"] = len(genes)
    if not rank_test:
        # K and the classifier can change independently of this cached training ranking.
        table = _ordered_f(table, genes, opts.legacy)
    return FinderResult(
        table, genes, chosen.index, pd.DataFrame(counts, columns=["Stage", "Group", "Count"]),
        details, tuple(notices), held_out=held,
    )


def _rank_tests(table, opts, cache, key, details, *, max_genes=MAX_GENES):
    if opts.correction not in ("fdr_bh", "fdr_by", "bonferroni", "holm"):
        raise ValueError("Unknown multiple testing correction.")
    if opts.alpha not in (0.001, 0.01, 0.05):
        raise ValueError("Choose alpha 0.001, 0.01 or 0.05.")
    valid = table.P.dropna()
    table["Adjusted P"] = np.nan
    if len(valid):
        # The four supported methods produce adjusted p-values independent of alpha.
        adjusted = cache.get_or_compute(
            (key, opts.correction) if key else None,
            lambda: multipletests(valid.to_numpy(), method=opts.correction)[1],
        )
        table.loc[valid.index, "Adjusted P"] = adjusted
    ordered = table["Adjusted P"].dropna().sort_values(kind="stable").index
    significant = table["Adjusted P"] <= opts.alpha
    table["Significant"] = significant
    table.loc[table.P.notna() & ~significant, "Reason"] = "Above adjusted p-value threshold"
    passing = significant.copy()
    if len(opts.groups) == 2 and opts.direction != "Both":
        if opts.direction not in ("Higher in A", "Higher in B"):
            raise ValueError("Unknown median difference direction.")
        passing &= table.Difference > 0 if opts.direction == "Higher in A" else table.Difference < 0
        table.loc[significant & ~passing, "Reason"] = "Excluded by median difference direction"
    m = int(passing.sum())
    k = min(m, max_genes, opts.count if opts.count is not None else max(1, (m - 1) // 2))
    details.update({"Tested genes": len(valid), "Significant in direction": m, "K": k})
    return ordered, ordered[passing.loc[ordered]][:k]


def _ordered_f(table, genes, legacy):
    # SelectKBest uses a stable ascending sort and takes the last K indices.
    scores = table.loc[genes, "Score"]
    scores = scores.fillna(-np.inf) if legacy else scores.dropna()
    ordered = scores.sort_values(kind="stable").index[::-1]
    table["Rank"] = pd.Series(np.arange(1, len(ordered) + 1), index=ordered, dtype="Int64")
    return table.sort_values("Rank", kind="stable")


def _rank_f(table, genes, opts, details, *, max_genes=MAX_GENES):
    if "Rank" not in table:  # standalone compatibility API
        table = _ordered_f(table, genes, opts.legacy)
    descending = table.Score.iloc[:table.Rank.count()]
    ordered = descending.index
    n = len(ordered)
    default = 1000 if n >= 2500 else max(5, n // 2)
    details.update(score_selection(descending.to_numpy(dtype=float), opts, max_genes,
                                   opts.count if opts.count is not None else default))
    k = details["Applied K"]
    details["K"] = k
    selected = genes[genes.isin(ordered[:k])]
    table.loc[selected, "Reason"] = ""
    return ordered, selected


def _inputs(source, opts, source_key):
    if opts.balance:
        if opts.representative not in ("Centroid", "Medoid") or opts.distance not in ("Euclidean", "Pearson"):
            raise ValueError("Choose a supported representative and distance for balancing.")
        if opts.balance_top < 1 or (opts.keep_genes is not None and opts.keep_genes < 1):
            raise ValueError("Balancing requires at least one candidate gene.")
    if not opts.clinical or len(set(opts.groups)) != len(opts.groups) or not 2 <= len(opts.groups) <= 8:
        raise ValueError("Choose a clinical method and two to eight distinct groups.")
    if opts.method == MANN and len(opts.groups) != 2:
        raise ValueError("Mann–Whitney U requires exactly two groups.")
    if opts.elbow and not opts.f_ranking:
        raise ValueError("Elbow selection requires a score ranking.")
    if opts.count is not None and not 1 <= opts.count <= MAX_GENES:
        raise ValueError(f"Choose between 1 and {MAX_GENES} genes.")
    if opts.top is not None and opts.method in (MANN, KRUSKAL) and not 1 <= opts.top <= 10000:
        raise ValueError("Choose 1 to 10,000 genes for SD prefiltering.")
    metadata = clinical_metadata(source, detail=opts.field)
    if opts.field not in metadata or source.expression.empty:
        raise ValueError("Select an available clinical field and nonempty expression data.")
    labels = metadata[opts.field]
    key = fingerprint(source_key, "clinical", opts.field, opts.groups, tuple(labels)) if source_key else None
    return labels, key


def _ranking_key(base, options):
    # K and the fitted classifier do not participate in feature scoring.
    rank_test = options.method in (KRUSKAL, MANN)
    return fingerprint(
        base, "raw-with-rank-v3", options.f_ranking or options.method, options.legacy, options.top if rank_test else None,
        options.seed if not rank_test or (options.balance and options.balance_components) else None,
        (options.balance_top, options.balance_components, options.representative, options.distance,
         options.keep_genes) if options.balance else None,
    ) if base else None


def clinical_result(
    source: CohortData, options: FinderOptions, cache: FinderCache, source_key: bytes | None,
    *, max_genes: int = MAX_GENES,
) -> FinderResult:
    labels, base = _inputs(source, options, source_key)
    key = _ranking_key(base, options)
    raw = cache.get_or_compute(
        key, lambda: _raw_result(source.expression, labels, options, cache, source_key),
    )
    table, details = raw.table, raw.details
    if options.method in (KRUSKAL, MANN):
        ordered, selected = _rank_tests(table, options, cache, key, details, max_genes=max_genes)
        table["Rank"] = pd.Series(np.arange(1, len(ordered) + 1), index=ordered, dtype="Int64")
        table = table.sort_values("Rank", kind="stable")
        hits = details["Significant in direction"]
        if hits > max_genes and len(selected) == max_genes:
            notice = (f"{hits:,} genes met the criteria. The active cohort allows the top {max_genes:,} "
                      "genes for transfer. The full ranking is available in the results.")
            raw = replace(raw, warnings=(*raw.warnings, notice))
    else:
        ordered, selected = _rank_f(table, raw.genes, options, details, max_genes=max_genes)
    details["Eligible genes"] = len(ordered)
    table["Selected"] = table.index.isin(selected)
    table.loc[~table.Selected & table.Reason.eq(""), "Reason"] = "Outside top K"
    table = table.rename_axis("Gene").reset_index()
    return replace(raw, table=table, genes=selected)


def _classifier(model, opts, size):
    if model == "Nearest Centroid":
        return NearestCentroid()
    if model == "Categorical Naive Bayes":
        return CategoricalNB()
    fraction = 0.1
    if ceil(size * fraction) < len(opts.groups):
        fraction = nextafter(len(opts.groups) / size, 0.0)
    return MLPClassifier(
        random_state=opts.seed, solver="adam", max_iter=1000, early_stopping=True,
        validation_fraction=fraction, hidden_layer_sizes=(100, 100), activation="relu",
    )


def _evaluate(source, labels, opts, model, selected):
    # Balancing and complete-sample filtering can change both membership and order.
    # Never reconstruct the test set by splitting the original annotation column.
    train, held, genes = selected.samples, selected.held_out, selected.genes
    if held is None or not len(genes) or len(train.intersection(held)) or not train.is_unique or not held.is_unique:
        raise ValueError("Model evaluation needs selected genes and disjoint, unique sample IDs.")
    y_train = labels.loc[train]
    if (y_train.value_counts().reindex(opts.groups, fill_value=0) < 2).any():
        raise ValueError("At least two training samples per group are needed for model evaluation.")
    x_test = source.expression.loc[genes, held].T
    usable = x_test.index[np.isfinite(x_test.to_numpy()).all(axis=1)]
    truth = labels.loc[usable]
    if not set(opts.groups).issubset(truth):
        raise ValueError("Every group needs a measured test sample on all selected genes.")
    x_train, x_test = _transform(
        np.ascontiguousarray(source.expression.loc[genes, train].T), opts.f_ranking == BINNED,
        x_test.loc[usable].to_numpy(),
    )
    classifier = _classifier(model, opts, len(train))
    with warnings.catch_warnings():
        warnings.simplefilter("error", ConvergenceWarning)
        try:
            classifier.fit(x_train, y_train.to_numpy(dtype=str))
            predicted = classifier.predict(x_test)
        except ConvergenceWarning as exc:
            raise ValueError("The classifier did not converge.") from exc
    groups = list(opts.groups)
    matrix = confusion_matrix(truth, predicted, labels=groups)
    confusion = pd.DataFrame(
        matrix, index=pd.Index(groups, name="Observed"), columns=[f"Predicted · {g}" for g in groups],
    )
    scope = "Single split within reference"
    if opts.legacy:
        scope += " · complete samples"
    if opts.balance:
        scope += " · balanced before splitting, descriptive only"
    metrics = pd.DataFrame({
        "Model": model, "Scope": scope, "Group": groups,
        "Training": [y_train.eq(g).sum() for g in groups],
        "Held out": [labels.loc[held].eq(g).sum() for g in groups],
        "Usable test": [truth.eq(g).sum() for g in groups],
        "Balanced accuracy": balanced_accuracy_score(truth, predicted),
        "Genes": ",".join(map(str, genes)),
    })
    return metrics, confusion


def evaluate_model(
    source: CohortData, options: FinderOptions, cache: FinderCache, source_key: bytes | None, model: str,
    *, selected: FinderResult | None = None,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    if not options.classifier and (options.legacy or options.balance):
        raise ValueError("Evaluation requires Preserve samples without balancing.")
    if model not in options.available_models:
        raise ValueError("The model must match the ANOVA F selection method.")
    labels, base = _inputs(source, options, source_key)
    if options.elbow and selected is None:
        selected = clinical_result(source, options, cache, source_key)
    count = len(selected.genes) if selected is not None else options.count
    key = fingerprint(_ranking_key(base, options), "model", model, count) if base else None

    def evaluate():
        reference = selected if selected is not None else clinical_result(source, options, cache, source_key)
        return _evaluate(source, labels, options, model, reference)
    return cache.get_or_compute(key, evaluate)
