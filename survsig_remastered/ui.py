"""Small, shared presentation helpers for the Streamlit workspace."""

from datetime import date
from functools import lru_cache
from html import escape
from pathlib import Path

import streamlit as st

PRIVACY_URL = "https://www.hcemm.eu/cookies-privacy-policy/"


@lru_cache(maxsize=12)
def _load_text(path: Path, revision: tuple[int, int, int]) -> str:
    return path.read_text(encoding="utf-8")


def bundled_text(path: Path) -> str:
    """Cache only packaged UI files. Atomic replacement and edits both invalidate."""
    info = path.stat()
    return _load_text(path, (info.st_mtime_ns, info.st_ctime_ns, info.st_size))


def render_shell() -> None:
    st.html(f'<style>{bundled_text(Path(__file__).with_name("survsig.css"))}</style>')
    st.logo(
        "style_items/surv_sig_logo.svg", size="large",
        link="https://epigen.hcemm.eu/", icon_image="style_items/favicon.svg",
    )
    # Dismiss locally, without rerunning the analyses or setting a tracking cookie.
    st.html(f"""
        <input type="checkbox" class="checkbox-cb" aria-label="Accept cookies" id="checkbox-cb">
        <aside class="cookie-bar" aria-label="Cookies">
          <span>We use cookies to enhance your browsing experience.
          <a href="{PRIVACY_URL}" target="_blank" rel="noopener">Privacy Policy</a></span>
          <label for="checkbox-cb" class="close-cb">Accept</label>
        </aside>
    """)


def render_footer() -> None:
    st.html(f"""
        <footer class="ss-footer">
          <span>© {date.today().year} SurvSig</span>
          <span aria-hidden="true">•</span>
          <span>HCEMM Cancer Genom Core Group</span>
          <span aria-hidden="true">—</span>
          <span>Designed by Kolos Nemes</span>
          <a href="{PRIVACY_URL}" target="_blank" rel="noopener noreferrer">Privacy</a>
        </footer>
    """)


def sidebar_section(label: str, icon: str) -> None:
    st.sidebar.html(
        '<h2 class="ss-section">'
        f'<span aria-hidden="true">{escape(icon)}</span>{escape(label)}</h2>'
    )
