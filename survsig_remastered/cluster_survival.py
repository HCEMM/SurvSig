"""Python renderer for the Clustering tab's existing Kaplan–Meier export."""

from contextlib import ExitStack
from dataclasses import dataclass
from decimal import Decimal
from io import BytesIO
from itertools import count
from math import ceil, comb, exp, floor, log, log10, sqrt
from pathlib import Path
from tempfile import TemporaryDirectory
from threading import Lock
from warnings import catch_warnings, simplefilter

import numpy as np
import pandas as pd
from scipy.optimize import brentq
from scipy.special import logsumexp
from scipy.stats import norm

_PREVIEW_SIZE = 12
_PREVIEW_DPI = 150
_LEGACY_PDF_SIZE = 14
_RENDER_LOCK = Lock()
DEFAULT_CENSOR_SIZE = 8.0


@dataclass(frozen=True, eq=False)
class ClusterSurvivalPlot:
    groups: tuple[str, ...]
    colors: tuple[str, ...]
    ticks: np.ndarray
    curves: tuple[tuple[np.ndarray, ...], ...]
    annotation: str
    time_unit: str
    endpoint: str | None = None
    curve_width: float = 1.8
    censor_size: float = DEFAULT_CENSOR_SIZE
    p_position: str = "Top right"
    hr_position: str = "Top right"
    show_axis_ticks: bool = True
    sample_group_label: str | None = None


def _read_columns(path, names):
    sep = "," if Path(path).suffix.lower() == ".csv" else "\t"
    frame = pd.read_csv(
        path, sep=sep, dtype="string", keep_default_na=False, na_values=["", "NA"]
    )
    frame = frame.iloc[:, : len(names)].set_axis(names, axis=1)
    return frame.dropna()


def read_survival_data(path):
    """Read normalized Time, Status and Cluster values indexed by sample ID."""
    frame = _read_columns(path, ["sample", "Time", "Status", "Cluster"])
    return normalize_survival_rows(frame.set_index("sample"))


def normalize_survival_rows(rows: pd.DataFrame) -> pd.DataFrame:
    """Keep complete clustered observations and normalize event codes and ties."""
    frame = rows[["Time", "Status", "Cluster"]].rename(columns=str.lower)
    sample_ids = frame.index.astype("string")
    frame["cluster"] = frame["cluster"].astype("string")
    frame = frame.loc[
        sample_ids.notna() & ~sample_ids.isin(["", "NA"])
        & frame["cluster"].notna() & ~frame["cluster"].isin(["", "NA"])
        & frame[["time", "status"]].notna().all(axis=1)
        & ~frame[["time", "status"]].isin(["", "NA"]).any(axis=1)
    ].copy()
    frame.index = frame.index.astype("string").rename("sample")
    frame[["time", "status"]] = frame[["time", "status"]].apply(
        pd.to_numeric, errors="coerce"
    )
    # Surv accepts a 1/2 event code as well as the app's normalized 0/1 code.
    status_max = frame["status"].max()
    if pd.notna(status_max) and status_max == 2:
        frame["status"] -= 1
    frame = frame.loc[np.isfinite(frame["time"]) & frame["status"].isin([0, 1])].copy()
    if frame.empty:
        raise ValueError("No clustered samples have complete survival data.")
    # survival::aeqSurv coalesces floating-point near ties for all downstream fits.
    times = np.sort(frame["time"].unique().astype(float))
    gap = sqrt(np.finfo(float).eps) * max(1.0, np.mean(np.abs(times)))
    unique_times = times[np.r_[True, np.diff(times) > gap]]
    frame["time"] = unique_times[
        np.searchsorted(unique_times, frame["time"], side="right") - 1
    ]
    frame["status"] = frame["status"].astype(int)
    return frame.rename(columns=str.capitalize)


def _default_colors(groups):
    import cv2
    from matplotlib.colors import to_hex

    hue = np.deg2rad(15 + np.arange(len(groups)) * 360 / len(groups))
    luv = np.column_stack((np.full_like(hue, 65), 100 * np.cos(hue), 100 * np.sin(hue)))
    rgb = cv2.cvtColor(luv.astype(np.float32)[None], cv2.COLOR_Luv2RGB)[0]
    return dict(zip(groups, map(to_hex, rgb), strict=True))


def _time_ticks(maximum):
    """Use the extended Wilkinson label score from R scales for [0, maximum]."""
    if maximum <= 0:
        return np.array([0.0])
    if maximum < 100 * np.finfo(float).eps or maximum > sqrt(np.finfo(float).max):
        return np.linspace(0, maximum, 5)
    scale = floor(log10(maximum))
    base = 10.0**scale
    extent = maximum / base
    preferred = (1, 5, 2, 2.5, 4, 3)
    best_score = -2.0
    best = np.linspace(0, maximum, 5)
    for jump in count(1):
        if 0.25 * (2 - jump) + 0.75 < best_score:
            break
        for index, value in enumerate(preferred):
            simplicity = 1 - index / (len(preferred) - 1) - jump
            simplicity_max = simplicity + 1
            if 0.25 * simplicity_max + 0.75 < best_score:
                break
            for size in count(2):
                density_max = 2 - max(1, (size - 1) / 4)
                if 0.25 * (simplicity_max + 1) + 0.5 * density_max < best_score:
                    break
                power = ceil(log10(extent / ((size + 1) * jump * value)))
                for exponent in count(power):
                    step = jump * value * 10**exponent
                    span = step * (size - 1)
                    coverage_max = 1 - max(0, span - extent) ** 2 / (0.04 * extent**2)
                    bound = (
                        0.25 * simplicity_max
                        + 0.2 * coverage_max
                        + 0.5 * density_max
                        + 0.05
                    )
                    if bound < best_score:
                        break
                    first_start = (floor(extent / step) - size + 1) * jump
                    for start in range(first_start, 1):
                        low = start * step / jump
                        high = low + span
                        includes_zero = start % jump == 0 and high >= 0
                        coverage = 1 - ((extent - high) ** 2 + low**2) / (
                            0.02 * extent**2
                        )
                        density_ratio = (
                            (size - 1) * (max(high, extent) - min(low, 0)) / (4 * span)
                        )
                        density = 2 - max(density_ratio, 1 / density_ratio)
                        score = (
                            0.25 * (simplicity + includes_zero)
                            + 0.2 * coverage
                            + 0.5 * density
                            + 0.05
                        )
                        if score > best_score:
                            best_score = score
                            actual_step = jump * value * 10.0 ** (scale + exponent)
                            best = start * actual_step / jump + actual_step * np.arange(
                                size
                            )
    return best


def _curve(group, ticks):
    from lifelines import KaplanMeierFitter

    model = KaplanMeierFitter().fit(group["time"], event_observed=group["status"])
    curve = model.survival_function_.iloc[:, 0]
    time = curve.index.to_numpy(dtype=float)
    probability = curve.to_numpy(dtype=float)
    censored = model.event_table.index[model.event_table["censored"].gt(0)].to_numpy(
        dtype=float
    )
    counts = len(group) - np.searchsorted(np.sort(group["time"]), ticks)
    return (
        time,
        probability,
        censored,
        curve.loc[censored].to_numpy(dtype=float),
        counts,
    )


def _cox_wald(frame):
    """Log hazard ratio and Wald standard error for the two-group legacy fit."""
    ordered = sorted(frame["cluster"].unique())
    covariate = frame["cluster"].eq(ordered[1]).to_numpy(dtype=int)
    if len(frame) >= 25:
        from lifelines import CoxPHFitter
        from lifelines.exceptions import ConvergenceWarning

        data = frame[["time", "status"]].astype(float).assign(group=covariate)
        with catch_warnings():
            simplefilter("ignore", ConvergenceWarning)
            fit = CoxPHFitter().fit(
                data,
                duration_col="time",
                event_col="status",
                fit_options={"precision": 1e-10, "r_precision": 1e-11},
            )
        return float(fit.params_["group"]), float(fit.standard_errors_["group"])

    # For one binary covariate, the exact denominator counts ties by the
    # number of events in the second group (conditional logistic likelihood).
    time = frame["time"].to_numpy(dtype=float)
    events = frame["status"].to_numpy(dtype=bool)
    terms = []
    for moment in np.unique(time[events]):
        deaths = (time == moment) & events
        at_risk = time >= moment
        count_b = int(covariate[at_risk].sum())
        count_a = int(at_risk.sum()) - count_b
        total_deaths = int(deaths.sum())
        cases = np.arange(
            max(0, total_deaths - count_a), min(count_b, total_deaths) + 1
        )
        log_choices = np.array(
            [log(comb(count_b, k) * comb(count_a, total_deaths - k)) for k in cases]
        )
        terms.append((covariate[deaths].sum(), cases, log_choices))

    def score_information(beta):
        score = information = 0.0
        for observed, cases, log_choices in terms:
            terms_at_beta = log_choices + cases * beta
            weights = np.exp(terms_at_beta - logsumexp(terms_at_beta))
            expected = weights @ cases
            score += observed - expected
            information += weights @ (cases - expected) ** 2
        return score, information

    beta = brentq(lambda value: score_information(value)[0], -45.0, 45.0)
    information = score_information(beta)[1]
    if information < 1e-12:
        raise ValueError("Cox information is zero for this sample split.")
    return beta, 1 / sqrt(information)


def _plot_annotation(frame, groups, *, logrank_label="logrank p"):
    from lifelines.exceptions import ConvergenceError
    from lifelines.statistics import multivariate_logrank_test

    def format_p(p):
        return f"{p:.2e}" if p < 0.01 else f"{p:.2f}"

    if len(groups) < 2:
        return ""
    if len(groups) == 2:
        try:
            beta, se = _cox_wald(frame)
            p = format_p(2 * norm.sf(abs(beta) / se))
            # _cox_wald codes the second sorted group as 1. The plot displays
            # HR >= 1, so a negative coefficient reverses that comparison.
            first, second = sorted(groups)
            numerator, reference = (second, first) if beta >= 0 else (first, second)
            hr_label = f"HR ({numerator} vs {reference})"
            beta = abs(beta)
            delta = norm.ppf(0.975) * se
            center = format(Decimal(f"{exp(beta):.2g}"), "f")
            return f"{hr_label} = {center} ({exp(beta - delta):.2f}-{exp(beta + delta):.2f})\nCox Wald p = {p}"
        except (
            ConvergenceError,
            ValueError,
            ZeroDivisionError,
            OverflowError,
            np.linalg.LinAlgError,
        ):
            return "HR = NA (NA-NA)\nCox Wald p = NA"
    test = multivariate_logrank_test(frame["time"], frame["cluster"], frame["status"])
    return f"{logrank_label} = {format_p(test.p_value)}"


def _legend(figure, groups, colors, center, title="Cluster", *, line_width=1.6, mark_size=5):
    from matplotlib.lines import Line2D
    from matplotlib.offsetbox import (
        AnchoredOffsetbox,
        DrawingArea,
        HPacker,
        TextArea,
        VPacker,
    )

    rows = ceil(len(groups) / 5)
    columns = []
    for start in range(0, len(groups), rows):
        entries = []
        for group in groups[start : start + rows]:
            key = DrawingArea(12, 12, 0, 0)
            key.add_artist(Line2D([0, 11], [6, 6], lw=line_width, color=colors[group]))
            if mark_size:
                key.add_artist(Line2D([5.5], [6], marker="+", ms=mark_size, mew=0.65, color=colors[group]))
            entries.append(
                HPacker(
                    children=[key, TextArea(group, textprops={"size": 18})],
                    pad=0,
                    sep=4,
                    align="center",
                )
            )
        columns.append(VPacker(children=entries, pad=0, sep=4, align="left"))
    heading = TextArea(title, textprops={"size": 20, "weight": "bold"})
    content = HPacker(children=[heading, *columns], pad=0, sep=8, align="center")
    box = AnchoredOffsetbox(
        loc="upper center",
        child=content,
        frameon=False,
        pad=0,
        borderpad=0,
        bbox_to_anchor=(center, 1 - 17 / (72 * figure.get_figheight())),
        bbox_transform=figure.transFigure,
    )
    figure.add_artist(box)
    return rows


def _draw_statistics(axis, annotation, p_position, hr_position):
    """Keep the original two-line block when HR and p share a corner."""
    hr, _, p = annotation.rpartition("\n")
    labels = ((annotation, p_position),) if p_position == hr_position else ((hr, hr_position), (p, p_position))
    for text, corner in labels:
        if text:
            vertical, horizontal = corner.lower().split()
            axis.text(
                int(horizontal == "right"), int(vertical == "top"), text,
                transform=axis.transAxes, ha=horizontal, va=vertical, fontsize=17, fontweight="bold",
            )


def _figure(size, groups, colors, ticks, curves, annotation, time_unit, endpoint=None,
            curve_width=1.8, censor_size=DEFAULT_CENSOR_SIZE, p_position="Top right", hr_position="Top right",
            show_axis_ticks=True, sample_group_label=None):
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure
    from matplotlib.ticker import FormatStrFormatter, FuncFormatter

    figure = Figure(figsize=(size, size), facecolor="white")
    FigureCanvasAgg(figure)
    points = 72 * size
    # Leave space for the full Intermediate row label on the ssGSEA risk axis.
    left = 73.5 / points
    if endpoint:
        left = (152 if "Intermediate" in groups else 90) / points
    elif sample_group_label:
        # A subtype name can be much wider than S1 on the risk table.
        from matplotlib.font_manager import FontProperties

        renderer = figure.canvas.get_renderer()
        font = FontProperties(size=18)
        longest = max(renderer.get_text_width_height_descent(g, font, False)[0] for g in groups)
        left = max(left, min(0.42, (60 + longest * 72 / figure.dpi) / points))
    width = 1 - left - 10 / points
    title = "Group" if endpoint else "Cluster"
    if sample_group_label:
        title = sample_group_label if len(sample_group_label) <= 14 else "Group"
    # Keep the original legend proportions relative to the main plot.
    legend_rows = _legend(figure, groups, colors, left + width / 2, title,
                          line_width=1.6 * (curve_width / 1.8), mark_size=5 * (censor_size / DEFAULT_CENSOR_SIZE))
    top = 1 - (58 + 22 * (legend_rows - 1)) / points
    main_bottom = 0.25 + 54 / points
    risk_bottom = 52 / points
    risk_top = main_bottom - 88 / points
    main = figure.add_axes((left, main_bottom, width, top - main_bottom))
    risk = figure.add_axes(
        (left, risk_bottom, width, risk_top - risk_bottom), sharex=main
    )

    for row, (group, curve) in enumerate(zip(groups, curves, strict=True)):
        times, survival, censor, censor_surv, counts = curve
        color = colors[group]
        if times[0] == 0 and survival[0] < 1:
            # Keep the vertical drop from 1 when an event occurs at time zero.
            times = np.r_[0, times]
            survival = np.r_[1, survival]
        main.step(times, survival, where="post", color=color, linewidth=curve_width)
        if censor_size:
            main.plot(
                censor, censor_surv, linestyle="None", marker="+",
                ms=censor_size, mew=1.2, color=color,
            )
        for time, n_risk in zip(ticks, counts, strict=True):
            risk.text(
                time,
                row,
                str(n_risk),
                color="black",
                fontsize=12.8,
                ha="center",
                va="center",
            )

    for axis, font_size in ((main, 18), (risk, 15)):
        axis.spines[["right", "top"]].set_visible(False)
        axis.spines[["bottom", "left"]].set_linewidth(1.65)
        axis.tick_params(labelsize=font_size, width=0.9, length=3.0, pad=3.5)
        if not show_axis_ticks:
            axis.tick_params(left=False, right=False, top=False, bottom=False)
        axis.set_xlabel(
            f"Time in {time_unit}",
            color="black",
            fontsize=20,
            fontweight="bold",
            labelpad=1,
        )
    main.set_ylabel(
        f"{endpoint} probability" if endpoint else "Survival Probability",
        color="black",
        fontsize=20,
        fontweight="bold",
        labelpad=2,
    )
    main.set_yticks(np.arange(5) / 4)
    main.yaxis.set_major_formatter(FormatStrFormatter("%.2f"))
    # Reserve both annotation lines above even an entirely censored curve.
    main.set_ylim(-0.05, 1.12 if len(groups) == 2 else 1.05)
    _draw_statistics(main, annotation, p_position, hr_position)
    risk.set_title(
        "Number at risk", loc="left", fontsize=18, fontweight="normal", pad=8
    )
    risk.set_ylabel(
        title, color="black", fontsize=20, fontweight="bold", labelpad=20
    )
    risk.set_yticks(np.arange(len(groups)), labels=groups)
    risk.set_ylim(len(groups) - 0.5, -0.5)
    for label in risk.get_yticklabels():
        label.set_color(colors[label.get_text()])
    main.set_xticks(ticks)
    main.xaxis.set_major_formatter(FuncFormatter(lambda value, _: f"{value:g}"))
    last_tick = float(ticks[-1])
    if endpoint:
        last_tick = max(last_tick, max(curve[0][-1] for curve in curves))
    padding = 0.05 * (last_tick or 1)
    main.set_xlim(-padding, last_tick + padding)
    main.tick_params(labelbottom=True)
    return figure


def render_cluster_survival(
    survival_path, cluster_colors, png_path, pdf_path, *, time_unit="Months"
):
    """Export the Kaplan–Meier plot and at-risk table from the existing files."""
    rows = read_survival_data(survival_path)
    colors = None
    if cluster_colors:
        palette = _read_columns(cluster_colors, ["cluster", "color"])
        colors = dict(zip(palette["cluster"], palette["color"], strict=True))
    render_cluster_survival_rows(rows, colors, png_path, pdf_path, time_unit=time_unit)


def render_cluster_survival_rows(
    rows: pd.DataFrame, colors: dict[str, str] | None, png_path, pdf_path, *, time_unit="Months",
) -> None:
    """Export both historical devices from the normalized survival rows."""
    plot = prepare_cluster_survival_plot(rows, colors, time_unit=time_unit)
    _stage_survival_outputs(plot, png_path, pdf_path)


def prepare_cluster_survival_plot(
    rows: pd.DataFrame, colors: dict[str, str] | None, *, time_unit: str = "Months",
    endpoint: str | None = None,
) -> ClusterSurvivalPlot:
    """Compute immutable plot data without retaining normalized rows or fit objects."""
    frame = rows.rename(columns=str.lower)
    groups = sorted(
        frame["cluster"].unique(), key=lambda label: (label.casefold(), label.swapcase()),
    )
    if not groups:
        raise ValueError("No clustered samples have complete survival data.")
    if not colors:
        colors = _default_colors(groups)
    else:
        if endpoint:
            groups = [group for group in colors if group in groups]
        else:
            groups = [group for group in groups if group in colors]
        frame = frame.loc[frame["cluster"].isin(groups)]
    if frame.empty:
        raise ValueError("No complete survival records match the cluster colors.")

    ticks = _time_ticks(float(frame["time"].max()))
    grouped = frame.groupby("cluster", observed=True)
    curves = tuple(_curve(grouped.get_group(group), ticks) for group in groups)
    ticks.setflags(write=False)
    for curve in curves:
        for values in curve:
            values.setflags(write=False)
    return ClusterSurvivalPlot(
        tuple(groups), tuple(colors[group] for group in groups), ticks, curves,
        _plot_annotation(frame, groups, logrank_label="Log-rank p" if endpoint else "logrank p"),
        time_unit, endpoint,
    )


def render_cluster_survival_preview(plot: ClusterSurvivalPlot, png_path: str | Path) -> None:
    """Write the historical 1800-pixel preview atomically."""
    _stage_survival_outputs(plot, png_path)


def cluster_survival_png(plot: ClusterSurvivalPlot) -> bytes:
    """Render the standard preview directly into memory."""
    with BytesIO() as data:
        _write_survival_figure(plot, data, size=_PREVIEW_SIZE, image_format="png", dpi=_PREVIEW_DPI)
        return data.getvalue()


def cluster_survival_pdf(plot: ClusterSurvivalPlot) -> bytes:
    """Render a vector PDF with the same figure geometry as the preview."""
    with BytesIO() as data:
        _write_survival_figure(plot, data, size=_PREVIEW_SIZE, image_format="pdf")
        return data.getvalue()


def _write_survival_figure(plot, output, *, size, image_format, **save_options) -> None:
    from matplotlib import rc_context

    # Deferred downloads can render concurrently with other previews. The
    # rc settings are process-wide and must cover both figure creation and save.
    with _RENDER_LOCK, rc_context({
        "font.family": ["Arial", "Liberation Sans", "DejaVu Sans"],
        "pdf.fonttype": 42,
    }):
        _figure(
            size, plot.groups, dict(zip(plot.groups, plot.colors, strict=True)),
            plot.ticks, plot.curves, plot.annotation, plot.time_unit, plot.endpoint,
            plot.curve_width, plot.censor_size, plot.p_position, plot.hr_position, plot.show_axis_ticks,
            plot.sample_group_label,
        ).savefig(output, format=image_format, **save_options)


def _stage_survival_outputs(plot, png_path, pdf_path=None) -> None:
    devices = [(png_path, _PREVIEW_SIZE, "png", {"dpi": _PREVIEW_DPI})]
    if pdf_path is not None:
        devices.append((pdf_path, _LEGACY_PDF_SIZE, "pdf", {}))
    with ExitStack() as staging:
        pending = []
        for path, size, image_format, save_options in devices:
            destination = Path(path)
            destination.parent.mkdir(parents=True, exist_ok=True)
            folder = staging.enter_context(
                TemporaryDirectory(prefix=".survival-", dir=destination.parent)
            )
            staged = Path(folder) / destination.name
            pending.append((staged, destination))
            _write_survival_figure(plot, staged, size=size, image_format=image_format, **save_options)
        for staged, destination in pending:
            staged.replace(destination)
