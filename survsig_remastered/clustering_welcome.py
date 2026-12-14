"""Workflow shortcuts for Clustering when the active gene list is empty."""

import streamlit as st

from .help_view import guide_component, request_topic, topics
from .selection import start_demo

_KEY = "_survsig_welcome"


def _open_guide() -> None:
    request_topic(st.session_state[_KEY].topic)


def render_clustering_welcome(*, demo_active: bool = False) -> None:
    cards = {
        key: {field: topic[field] for field in ("title", "question", "icon", "color")}
        for key, topic in topics().items() if key != "demo"
    }
    guide_component("welcome")(
        key=_KEY,
        data={"cards": cards, "demoActive": demo_active},
        on_topic_change=_open_guide,
        on_demo_change=start_demo,
    )
