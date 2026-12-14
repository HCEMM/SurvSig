"""Small test inputs that also work without the hosted cohort bundle."""

import pytest


@pytest.fixture
def symbol_dictionary(tmp_path, monkeypatch):
    """Provide only the approved names used by import and Finder tests."""
    data = tmp_path / "source_data"
    data.mkdir()
    (data / "approved_symbols_sep.txt").write_text(
        "approved_symbol,previous_symbol_1,alias_symbol_1\n"
        "ASCL1,,\nTP53,,P53\nMYC,,\nINSM1,,\nRB1,,\n",
        encoding="utf-8",
    )
    monkeypatch.chdir(tmp_path)
