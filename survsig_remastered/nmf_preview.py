"""Compact previews and full-resolution downloads for large NMF matrices."""

from functools import partial
from io import BytesIO
from pathlib import Path
from time import monotonic

import numpy as np
import pandas as pd
import streamlit as st
from PIL import Image, ImageColor, ImageDraw, ImageFont

from .cache_policy import ML_CACHE_TTL_SECONDS
from .plot_download import render_plot_downloads


_PREVIEW = 1024
_BAND = 128


def _palette(colors, steps):
    stops = [ImageColor.getrgb(color) for color in colors]
    rgb = np.array([np.interp(np.linspace(0, 1, steps + 1), [0, .5, 1], channel)
                    for channel in zip(*stops, strict=True)]).T
    return np.rint(rgb).astype(np.uint8).ravel().tolist() + [255, 255, 255, 0, 47, 92]


def _raster(matrix, names, colors, trials, *, preview):
    """Keep the original order and map each i/trials to a distinct palette index."""
    from matplotlib import get_data_path

    values = matrix
    if preview and len(matrix) > _PREVIEW:
        import cv2

        values = cv2.resize(matrix, (_PREVIEW, _PREVIEW), interpolation=cv2.INTER_AREA)
    n = len(values)
    steps = 200 if preview else trials  # 1–100 trials in the clustering controls
    white, ink = steps + 1, steps + 2
    size = max(12, n // 72)
    font = ImageFont.truetype(str(Path(get_data_path()) / "fonts/ttf/DejaVuSans.ttf"), size)
    ticks = np.linspace(0, n - 1, 7, dtype=int)
    labels = [str(names[round(i * (len(names) - 1) / (n - 1))]) for i in ticks]
    width = max(round(font.getlength(name)) for name in labels)
    left = width + size
    top = 3 * size
    # One indexed byte per cell. Do not expand the full matrix to RGB or float copies.
    image = Image.new("P", (left + n + 10 * size, top + n + width + size), white)
    image.putpalette(_palette(colors, steps))
    for row in range(0, n, _BAND):
        indexes = np.rint(values[row:row + _BAND] * steps).astype(np.uint8)
        image.paste(Image.frombytes("P", (n, len(indexes)), indexes.tobytes()), (left, top + row))
    draw = ImageDraw.Draw(image)
    draw.text((left, size), "NMF consensus matrix", fill=ink, font=font)
    for i, label in zip(ticks, labels, strict=True):
        draw.text((left - size // 2, top + i), label, fill=ink, font=font, anchor="rm")
        # Vertical labels fit long TCGA barcodes and remain inside the bounds.
        text = Image.new("P", (width + size, 2 * size), white)
        ImageDraw.Draw(text).text((width + size // 2, size), label, fill=ink, font=font, anchor="rm")
        image.paste(text.transpose(Image.Transpose.ROTATE_90), (left + i - size, top + n))
    x, y = left + n + 2 * size, top + 2 * size
    draw.text((x, top), "Similarity", fill=ink, font=font)
    height = n // 3
    for i in range(height + 1):
        draw.line((x, y + i, x + size, y + i), fill=round(steps * (1 - i / height)))
    for fraction in (0, .5, 1):
        draw.text((x + 2 * size, y + height * (1 - fraction)), f"{fraction:g}", anchor="lm", fill=ink, font=font)
    return image


def image_bytes(matrix, names, colors, trials, *, preview=False, pdf=False):
    image = _raster(matrix, names, colors, trials, preview=preview)
    with BytesIO() as data:
        if pdf:
            from reportlab.lib.utils import ImageReader
            from reportlab.pdfgen.canvas import Canvas

            scale = 720 / image.width
            canvas = Canvas(data, pagesize=(720, image.height * scale))
            for y in range(0, image.height, _BAND):
                end = min(image.height, y + _BAND)
                band = image.crop((0, y, image.width, end)).convert("RGB")
                canvas.drawImage(ImageReader(band), 0, (image.height - end) * scale, 720, band.height * scale)
            canvas.save()
        else:
            image.save(data, format="PNG", compress_level=3)
        return data.getvalue()


def _order(names):
    table = pd.DataFrame({"Position": np.arange(1, len(names) + 1), "Sample": names})
    return table.to_csv(index=False).encode()


def show_large_consensus(panel, model, colors, filename):
    matrix = model.consensus_matrix_h["sim1"]
    names = tuple(model.consensus_column_ids["sim1"])
    render = partial(image_bytes, matrix, names, tuple(colors), model.trials)
    key = "_nmf_consensus_plot"
    averaged = len(matrix) > 2048
    revision = model.generation, tuple(colors), averaged
    cached = st.session_state.get(key)
    if cached is None or cached[0] != revision or monotonic() - cached[3] >= ML_CACHE_TTL_SECONDS:
        cached = revision, render(preview=averaged), None, monotonic()
        st.session_state[key] = cached
    # Pass the exact width to avoid Streamlit's automatic resampling above 1460px.
    with Image.open(BytesIO(cached[1])) as preview:
        panel.image(cached[1], width=preview.width, alt="NMF consensus matrix")
    note = "Preview shows local averages. PNG and PDF retain every cell." if averaged else (
        "Static view. The preview, PNG and PDF retain every cell."
    )
    panel.caption(note + " Both axes follow the sample order in the CSV.")
    stem = Path(filename)
    with panel:
        render_plot_downloads(
            {"Download PNG": stem.with_suffix(".png"), "Download PDF": filename,
             "Download Sample order (CSV)": stem.with_name("nmf_sample_order.csv")},
            key="nmf-consensus",
            render_on_download={"Download PNG": render if averaged else lambda: cached[1],
                                "Download PDF": partial(render, pdf=True),
                                "Download Sample order (CSV)": partial(_order, names)},
        )
