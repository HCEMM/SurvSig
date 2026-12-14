"""Show the original SurvSig logo, then fade out when the shine finishes."""

from collections.abc import Callable
from pathlib import Path

import streamlit as st

_COMPONENT_KEY = "_survsig_landing"
_COMPLETE = "_landing_animation_shown"

_LANDING_STYLE = """
<style>
.stApp:has(.st-key-landing-screen) :is(
    [data-testid="stHeader"], [data-testid="stSidebar"],
    [data-testid="stExpandSidebarButton"], [data-testid="stStatusWidget"]
) {
    visibility: hidden;
}
.stApp .intro-overlay {
    inset: 0;
    overflow: hidden;
    pointer-events: none;
    animation: none;
}
.stApp .intro-overlay .logo-container {
    width: min(750px, 90vw, 135dvh);
    height: auto;
    line-height: 0;
}
.stApp .intro-overlay .shine {
    animation-play-state: paused;
}
.stApp .intro-overlay[data-landing-phase] .shine {
    animation-play-state: running;
}
.stApp .intro-overlay[data-landing-phase="fade"] {
    animation: fadeOut 450ms ease-out forwards;
}
@media (prefers-reduced-motion: reduce) {
    .stApp .intro-overlay { display: none; }
}
</style>
"""

_landing_complete = st.components.v2.component(
    "survsig_landing_complete",
    js="""
    export default function({ setTriggerValue }) {
        const motion = window.matchMedia("(prefers-reduced-motion: reduce)");
        let overlay = null;
        const observer = new MutationObserver(startShine);

        function startShine() {
            const nextOverlay = document.querySelector(".intro-overlay");
            if (!nextOverlay || nextOverlay === overlay) return;
            overlay = nextOverlay;
            overlay.dataset.landingPhase = "shine";
        }

        function finish() {
            cleanup();
            setTriggerValue("finished", true);
        }

        function onAnimationEnd(event) {
            if (!overlay || !overlay.contains(event.target)) return;
            if (event.animationName === "shine" && event.target.matches(".shine")) {
                overlay.dataset.landingPhase = "fade";
            } else if (event.animationName === "fadeOut" && event.target === overlay
                       && overlay.dataset.landingPhase === "fade") {
                finish();
            }
        }

        function onMotionChange(event) {
            if (event.matches) finish();
        }

        function cleanup() {
            observer.disconnect();
            document.removeEventListener("animationend", onAnimationEnd);
            motion.removeEventListener("change", onMotionChange);
            window.clearTimeout(fallback);
        }

        document.addEventListener("animationend", onAnimationEnd);
        motion.addEventListener("change", onMotionChange);
        // Continue if the browser cannot play the CSS animation.
        const fallback = window.setTimeout(finish, 8000);
        if (motion.matches) {
            finish();
        } else {
            observer.observe(document.body, { childList: true, subtree: true });
            startShine();
        }
        return cleanup;
    }
    """,
)


def _finish_landing() -> None:
    if st.session_state[_COMPONENT_KEY].finished is True:
        st.session_state[_COMPLETE] = True


def wait_for_landing(landing_animation: Callable[[], None]) -> None:
    if st.session_state.get(_COMPLETE):
        return
    with st.container(key="landing-screen"):
        st.html(_LANDING_STYLE)
        landing_animation()
        _landing_complete(key=_COMPONENT_KEY, on_finished_change=_finish_landing)
    st.stop()


def landing_animation():
    """The original SurvSig logo and shine, bundled with the Python application."""
    from .ui import bundled_text

    st.markdown(bundled_text(Path(__file__).with_name("landing.html")), unsafe_allow_html=True)
