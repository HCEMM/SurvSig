"""On-demand, illustrated guide shared with the empty Clustering screen."""

import json
from base64 import b64encode
from functools import lru_cache
from pathlib import Path

import streamlit as st

from .cohort_references import guide_references
from .results_export import SURVSIG_DOI
from .ui import bundled_text

GUIDE = Path(__file__).resolve().with_name("guide")
HELP_LABEL = "Help"
TABS_KEY = "main_analysis_tabs"
_MANUAL_KEY = "_survsig_manual"
_TARGET = "_requested_guide_topic"
_NEXT_IMAGE = "_requested_guide_image"


@lru_cache(maxsize=2)
def _read_catalogue(path: Path, revision: int) -> dict:
    """Share only the two bundled catalogues. Refresh them when their files change."""
    return json.loads(path.read_text(encoding="utf-8"))


def _catalogue(filename: str) -> dict:
    path = GUIDE / filename
    return _read_catalogue(path, path.stat().st_mtime_ns)


def topics() -> dict:
    return _catalogue("topics.json")


def guide_component(name: str):
    """Keep the two isolated components independent of the legacy application CSS."""

    def source(filename: str) -> str:
        return bundled_text(GUIDE / filename)

    citation = source("citation.html").format(doi=SURVSIG_DOI)
    return st.components.v2.component(
        f"survsig_{name}",
        html=source(f"{name}.html").replace("<!-- citation -->", citation),
        css=source("common.css") + source(f"{name}.css"),
        js=source("common.js") + source(f"{name}.js"),
    )


def request_topic(topic: str) -> None:
    # Called by the welcome widget before Streamlit builds the next tab bar.
    if isinstance(topic, str) and topic in topics():
        st.session_state[_TARGET] = topic
        st.session_state[TABS_KEY] = HELP_LABEL


def _request_image() -> None:
    st.session_state[_NEXT_IMAGE] = st.session_state[_MANUAL_KEY].image


@lru_cache(maxsize=8)
def _encoded_image(path: Path, revision: tuple[int, int, int]) -> str:
    return "data:image/jpeg;base64," + b64encode(path.read_bytes()).decode("ascii")


def _photo(name: str, frames: dict) -> dict | None:
    # A browser event can only name one of the packaged example illustrations.
    if not isinstance(name, str) or name not in frames:
        return None
    try:
        path = GUIDE / "images" / f"{name}.jpg"
        info = path.stat()
        url = _encoded_image(path, (info.st_mtime_ns, info.st_ctime_ns, info.st_size))
    except OSError:
        return {"name": name, "url": None}
    return {"name": name, "url": url}


@st.fragment
def _manual(topic: str) -> None:
    # New illustrations only rerun this fragment. Searches and zoom stay in the browser.
    frames = _catalogue("frames.json")
    chapters = topics()
    first = chapters[topic]["sections"][0]["image"]
    image = st.session_state.pop(_NEXT_IMAGE, first)
    guide_component("manual")(
        key=_MANUAL_KEY,
        data={"topic": topic, "topics": chapters, "frames": frames, "photo": _photo(image, frames),
              "studies": guide_references()},
        on_image_change=_request_image,
    )


def render_help() -> None:
    topic = st.session_state.pop(_TARGET, "demo")
    _manual(topic)
