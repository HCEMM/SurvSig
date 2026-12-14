"""Sample admission, selected matrix size and independent display budgets."""
import os

DEFAULT_SAMPLE_LIMIT = 10_205
LIMIT_ENV = "SURVSIG_MAX_SAMPLES"
MAX_GENES = 3_000
MAX_MATRIX_VALUES = 7_500_000

# Advisory only. These thresholds never change admission, plotting or analysis.
WARN_SAMPLES = 2_000
WARN_GENES = 1_000

INTERACTIVE_POINT_LIMIT = 1_000_000
SVG_POINT_LIMIT = 2_000
# The consensus heatmap is square in the sample count, independent of scatter points.
INTERACTIVE_CONSENSUS_LIMIT = 2_000
FINE_CUTOFF_LIMIT = 1_000


def sample_limit() -> int:
    """Zero is an explicit operator opt-out. A typo cannot silently disable the cap."""
    raw = os.environ.get(LIMIT_ENV, "")
    try:
        value = int(raw)
    except ValueError:
        return DEFAULT_SAMPLE_LIMIT
    return value if value >= 0 else DEFAULT_SAMPLE_LIMIT


def over_limit(count: int) -> bool:
    limit = sample_limit()
    return 0 < limit < count


def gene_limit(sample_count: int) -> int:
    """Budget the selected genes against all filtered samples, before endpoint exclusions."""
    if sample_count < 0:
        raise ValueError("Sample count cannot be negative.")
    return min(MAX_GENES, MAX_MATRIX_VALUES // sample_count) if sample_count else MAX_GENES


def workload_notice(sample_count: int, gene_count: int = 0) -> str | None:
    """Describe large selections using the filtered cohort and the applied gene list."""
    if sample_count <= 0 or over_limit(sample_count) or gene_count > gene_limit(sample_count):
        return None
    counts = []
    if sample_count > WARN_SAMPLES:
        counts.append(f"**{sample_count:,} samples**")
    if gene_count > WARN_GENES:
        counts.append(f"**{gene_count:,} genes**")
    if not counts:
        return None
    return f"With {' and '.join(counts)} selected, calculations and plots may take longer."


def gene_limit_message(sample_count: int, gene_count: int) -> str:
    maximum = gene_limit(sample_count)
    return (
        f"{sample_count:,} selected samples × {gene_count:,} genes = {sample_count * gene_count:,} values. "
        f"Choose at most {maximum:,} genes for these samples. "
        f"Each selection allows up to {MAX_GENES:,} genes and {MAX_MATRIX_VALUES:,} values. "
        "No samples or genes were removed automatically."
    )


def check_gene_count(sample_count: int, gene_count: int) -> None:
    if gene_count > gene_limit(sample_count):
        raise ValueError(gene_limit_message(sample_count, gene_count))


def check_saved_count(count: int) -> None:
    if over_limit(count):
        raise ValueError(
            f"This session selects {count:,} samples. This installation allows {sample_limit():,}. "
            "Narrow the selection in the original installation and save it again, "
            "or restore it on an installation with a higher limit."
        )


def use_static(point_count: int) -> bool:
    """The threshold applies to rendered observations, never to the statistical sample."""
    return point_count > INTERACTIVE_POINT_LIMIT


def use_webgl(point_count: int) -> bool:
    """Keep large point layers interactive without one SVG node per observation."""
    return SVG_POINT_LIMIT < point_count <= INTERACTIVE_POINT_LIMIT
