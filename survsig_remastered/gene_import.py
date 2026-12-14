"""Read gene tables once per session and preserve identifier text and row order."""

from csv import reader
from dataclasses import dataclass
from functools import lru_cache
from hashlib import sha256
from io import BytesIO, TextIOWrapper
from itertools import islice
from pathlib import Path
from time import monotonic
from zipfile import BadZipFile

import pandas as pd
import streamlit as st

from .cache_policy import ML_CACHE_TTL_SECONDS
from .large_data import MAX_GENES

MAX_GENE_ENTRIES = 100_000  # The audit keeps each occurrence, including duplicates.
MAX_GENE_UPLOAD_MB = 10
MAX_GENE_UPLOAD_BYTES = MAX_GENE_UPLOAD_MB * 1_000_000
_EXCEL_ENGINES = {"xlsx": "openpyxl", "xls": "xlrd"}
GENE_LIST_FILE_TYPES = ("txt", "csv", "tsv", *_EXCEL_ENGINES)
_GENE_HEADERS = {
    "gene", "genes", "gene id", "gene name", "gene names", "gene symbol",
    "gene symbols", "genesymbol", "geneid", "id", "names", "samples", "symbol",
}
_GROUP_HEADERS = ("class", "cluster", "group")
_DELIMITERS = {"Comma": ",", "Semicolon": ";", "Tab": "\t", "Free text": None}
_HEADERS = ("Auto", "First row", "No header")
_PARSER_VERSION = 2
_MAX_TABLE_BYTES = 8 * 1024**2  # One table each for the main list and Finder.
_EMPTY = "The uploaded gene list is empty."

GENE_SEPARATORS = str.maketrans(
    dict.fromkeys(
        " ,\"'/()_:;[]{}&@#><%!+*?`~^|\\$€£¥₹§©®™±µ·÷×"
        "¡¿°ªºßäöüÄÖÜáéíóúàèìòùâêîôûãñõçøåœÁÉÍÓÚÀÈÌÒÙÂÊÎÔÛÃÑÕÇØÅŒ",
        " ",
    )
)


def check_gene_entries(count):
    if count > MAX_GENE_ENTRIES:
        raise ValueError(f"Use up to {MAX_GENE_ENTRIES:,} gene entries including repeats. "
                         "Remove duplicate rows or split the list.")


def split_entries(text, used=0):
    """Limit allocation before a large, single-line input can expand into millions of tokens."""
    parts = text.split(None, max(0, MAX_GENE_ENTRIES - used))
    check_gene_entries(used + len(parts))
    return parts


def gene_tokens(*sources: str) -> list[str]:
    return split_entries(" ".join(sources).translate(GENE_SEPARATORS).upper())


def combine_gene_names(*sources: str) -> list[str]:
    genes = list(dict.fromkeys(gene_tokens(*sources)))
    if len(genes) > MAX_GENES:
        raise ValueError(f"Select up to {MAX_GENES:,} genes. The list contains {len(genes):,}.")
    return genes


def group_columns(rows: pd.DataFrame) -> list[str]:
    return [
        column for column in rows.columns[1:]
        if any(word in str(column).casefold() for word in _GROUP_HEADERS)
    ]


def _gene_header(column):
    return len(column) <= 128 and " ".join(column.casefold().replace("_", " ").split()) in _GENE_HEADERS


def _is_header(header):
    if any(_gene_header(name) for name in header):
        return True
    # GroupA can be a data label. Require a recognisable column name.
    for column in header:
        if len(column) > 128:
            continue
        words = column.casefold().replace("_", " ").replace("-", " ").split()
        if any(word in (*_GROUP_HEADERS, "classes", "clusters", "groups") for word in words) and (
            len(words) == 1 or any(word in {"gene", "id", "name", "label", "assignment"} for word in words)
        ):
            return True
    return False


def _suggest_gene_column(rows):
    columns = list(rows)
    if len(columns) == 1 or not rows.attrs["has_header"]:
        return columns[0]
    matches = [column for column in columns if _gene_header(column)]
    symbols = [column for column in matches if "symbol" in column.casefold()]
    genes = [column for column in matches if "gene" in column.casefold()]
    choices = symbols or genes or matches
    if choices:
        return choices[0] if len(choices) == 1 else None
    # Legacy tables frequently have arbitrary first-column names next to Cluster.
    non_groups = [column for column in columns if not any(w in column.casefold() for w in _GROUP_HEADERS)]
    if len(non_groups) == 1:
        return non_groups[0]
    return columns[0] if group_columns(rows) and columns[0] in non_groups else None


def _detect_delimiter(first, suffix):
    default = "Tab" if suffix == "tsv" else "Comma"
    candidates = {key: next(reader([first], delimiter=sep)) for key, sep in _DELIMITERS.items() if sep}
    detected = max(candidates, key=lambda key: (len(candidates[key]), key == default))
    fields = candidates[detected]
    if suffix == "txt" and (len(fields) == 1 or not _is_header(fields)):
        return "Free text"
    return detected


def _text_content(content, suffix, delimiter):
    with TextIOWrapper(BytesIO(content), encoding="utf-8-sig") as lines:
        for leading, line in enumerate(lines):
            if line.strip():
                break
        else:
            raise ValueError(_EMPTY)
        if delimiter == "Auto":
            # Bound CSV dialect detection even for long, single-line pasted lists.
            delimiter = _detect_delimiter(line.rstrip("\n")[:8192], suffix)
        if delimiter == "Free text":
            lines.seek(0)
            # Read at most one optional header plus one overflow row. Never silently truncate.
            entries = ((i, line.rstrip("\n")) for i, line in enumerate(lines) if line.strip())
            values = dict(islice(entries, MAX_GENE_ENTRIES + 2))
            check_gene_entries(len(values) - 1)
            return pd.DataFrame({0: values}), delimiter
        check_gene_entries(line.count(_DELIMITERS[delimiter]) + 1)

    # Preserve source row numbers for the mapping report, including empty lines.
    rows = pd.read_csv(
        BytesIO(content), sep=_DELIMITERS[delimiter], header=None,
        dtype=str, keep_default_na=False, encoding="utf-8-sig",
        skiprows=leading, skip_blank_lines=False, nrows=MAX_GENE_ENTRIES + 2,
    )
    check_gene_entries(len(rows) - 1)
    rows.index += leading
    return rows.loc[rows.ne("").any(axis=1)], delimiter


def _excel_content(content, engine, sheet):
    from openpyxl.utils.exceptions import InvalidFileException
    from xlrd.biffh import XLRDError

    try:
        with pd.ExcelFile(BytesIO(content), engine=engine) as workbook:
            names = tuple(workbook.sheet_names)
            rows = workbook.parse(sheet_name=sheet, header=None, dtype=str, keep_default_na=False,
                                  nrows=MAX_GENE_ENTRIES + 2).fillna("")
    except (BadZipFile, InvalidFileException, KeyError, OSError, SyntaxError, ValueError, XLRDError) as error:
        raise ValueError("Cannot read the Excel gene list. Save it as a valid XLSX or XLS workbook.") from error
    check_gene_entries(len(rows) - 1)
    return rows.loc[rows.ne("").any(axis=1)], names


def _file_type(content, filename):
    if len(content) > MAX_GENE_UPLOAD_BYTES:
        raise ValueError(f"The uploaded gene list exceeds the {MAX_GENE_UPLOAD_MB} MB limit.")
    suffix = Path(filename).suffix.lower().removeprefix(".")
    if suffix not in GENE_LIST_FILE_TYPES:
        raise ValueError("Upload a TXT, CSV, TSV, XLSX or XLS gene list.")
    return suffix


def read_gene_list(content: bytes, filename: str, *, delimiter="Auto", header="Auto", sheet=0) -> pd.DataFrame:
    """Parse a user file. Columns stay in source order for the preview and selector."""
    suffix = _file_type(content, filename)
    sheets = ()
    if suffix in _EXCEL_ENGINES:
        rows, sheets = _excel_content(content, _EXCEL_ENGINES[suffix], sheet)
    else:
        try:
            rows, delimiter = _text_content(content, suffix, delimiter)
        except UnicodeDecodeError:
            raise ValueError("Save the gene list as UTF-8 text or upload an Excel file.") from None
        except pd.errors.EmptyDataError:
            raise ValueError(_EMPTY) from None
        except pd.errors.ParserError:
            raise ValueError("Check the delimiter and the number of fields in each row.") from None
    if rows.empty:
        raise ValueError(_EMPTY)
    fields = rows.iloc[0].str.strip().tolist()
    has_header = _is_header(fields) if header == "Auto" else header == "First row"
    columns = ["Gene", *(f"Column {i + 1}" for i in range(1, rows.shape[1]))]
    if has_header:
        columns = [field or f"Column {i + 1}" for i, field in enumerate(fields)]
        if len(set(map(str.casefold, columns))) != len(columns):
            raise ValueError("Use unique column names in the uploaded gene list.")
        rows = rows.iloc[1:]
    check_gene_entries(len(rows))
    if rows.empty:
        raise ValueError(_EMPTY)
    rows = rows.set_axis(columns, axis=1, copy=False)
    rows.attrs.update(sheets=sheets, delimiter=delimiter, has_header=has_header)
    return rows


@dataclass
class _Upload:
    """Keep the original input separately from the expiring parsed table."""

    name: str
    content: bytes
    identity: tuple
    delimiter: str = "Auto"
    header: str = "Auto"
    sheet: int = 0
    sheets: tuple = ()
    column: str | None = None
    cached: tuple | None = None
    upload_id: str | None = None

    def parse(self):
        key = self.delimiter, self.header, self.sheet
        if self.cached is not None:
            previous, created, rows = self.cached
            if previous == key and monotonic() - created < ML_CACHE_TTL_SECONDS:
                return rows
            self.cached = None
        rows = read_gene_list(self.content, self.name, delimiter=self.delimiter, header=self.header, sheet=self.sheet)
        self.sheets = rows.attrs["sheets"]
        if rows.memory_usage(index=True, deep=True).sum() <= _MAX_TABLE_BYTES:
            self.cached = (key, monotonic(), rows)
        return rows


def clear_gene_upload(slot):
    """Clear one source, leaving manual text and the other upload untouched."""
    for field in ("source", "delimiter", "header", "sheet", "column"):
        st.session_state.pop(f"gene-import:{slot}:{field}", None)


def _source(uploaded, slot):
    key = f"gene-import:{slot}:source"
    stored = st.session_state.get(key)
    if uploaded is None:
        return stored
    # Streamlit assigns an immutable file ID for a single upload. Keep the
    # content hash as the durable identity across replacements and renames.
    upload_id = getattr(uploaded, "file_id", None)
    if (upload_id and stored is not None and stored.upload_id == upload_id
            and stored.name == uploaded.name and stored.identity[0] == _PARSER_VERSION):
        return stored
    content = uploaded.getvalue()
    try:
        suffix = _file_type(content, uploaded.name)
    except ValueError:
        clear_gene_upload(slot)
        raise
    identity = (_PARSER_VERSION, suffix, sha256(content).digest())
    if stored is None or stored.identity != identity:
        clear_gene_upload(slot)
        stored = _Upload(uploaded.name, content, identity)
        st.session_state[key] = stored
    else:
        stored.name = uploaded.name
    stored.upload_id = upload_id
    return stored


@lru_cache(maxsize=1)
def _demo(path, revision):
    content = path.read_bytes()
    return read_gene_list(content, path.name), sha256(content).hexdigest()


def _worksheet(panel, key, source):
    selected = panel.selectbox("Worksheet", source.sheets, index=source.sheet, key=key)
    source.sheet = source.sheets.index(selected)


def _preview(panel, rows, name):
    form = "First row as header" if rows.attrs["has_header"] else "No header"
    if not rows.attrs["sheets"]:
        form += f" · {rows.attrs['delimiter']}"
    panel.caption(f"{name} · {len(rows):,} rows · {form}")
    panel.dataframe(rows.head(5), hide_index=True, width="stretch")


def load_gene_upload(uploaded, *, slot: str, visible: bool, demo: bool = False) -> tuple[pd.DataFrame | None, str]:
    """Get the current source, with the selected gene column first even while the tab is hidden."""
    if demo:
        path = Path("source_data/NE50-signatures.csv").resolve()
        stat = path.stat()
        rows, revision = _demo(path, (stat.st_mtime_ns, stat.st_ctime_ns, stat.st_size))
        if visible:
            _preview(st.expander("Input and columns"), rows, path.name)
        return rows, revision

    source = _source(uploaded, slot)
    if source is None:
        return None, ""
    key = f"gene-import:{slot}:"
    excel = source.identity[1] in _EXCEL_ENGINES
    if visible:
        if uploaded is None:
            st.caption(f"Using the retained upload {source.name}. Upload a new file to replace it.")
            st.button("Clear retained upload", key=key + "clear", on_click=clear_gene_upload, args=(slot,))
        panel = st.expander("Input and columns", expanded=True, key=key + "preview")
        controls = panel.grid(3, min_column_width=145)
        if excel:
            sheet_control = controls.cell()
            if source.sheets:
                _worksheet(sheet_control, key + "sheet", source)
        else:
            separators = ("Auto", *_DELIMITERS)
            source.delimiter = controls.cell().selectbox(
                "Delimiter", separators, index=separators.index(source.delimiter), key=key + "delimiter",
            )
        source.header = controls.cell().selectbox(
            "Header", _HEADERS, index=_HEADERS.index(source.header), key=key + "header",
        )

    first_sheet = excel and not source.sheets
    try:
        rows = source.parse()
    except ValueError as error:
        # Keep sheet selection available even when the first sheet is blank.
        if visible and first_sheet and str(error) == _EMPTY:
            with pd.ExcelFile(BytesIO(source.content), engine=_EXCEL_ENGINES[source.identity[1]]) as book:
                source.sheets = tuple(book.sheet_names)
            _worksheet(sheet_control, key + "sheet", source)
        raise

    options = list(rows)
    if source.column not in options:
        source.column = _suggest_gene_column(rows)
    if visible:
        if first_sheet:
            _worksheet(sheet_control, key + "sheet", source)
        source.column = controls.cell().selectbox(
            "Gene column", options, index=options.index(source.column) if source.column else None,
            placeholder="Choose a gene column", key=key + "column",
        )
        _preview(panel, rows, source.name)
        if len(options) > 1 and not rows.attrs["has_header"]:
            panel.caption("Check the selected gene column and header against the preview.")
    if source.column is None:
        raise ValueError("Choose the gene column in Input and columns before using this table.")
    if source.column != options[0]:
        rows = rows.copy(deep=False)
        rows.insert(0, source.column, rows.pop(source.column))
    selection = source.identity, source.delimiter, source.header, source.sheet, source.column
    return rows, sha256(repr(selection).encode()).hexdigest()
