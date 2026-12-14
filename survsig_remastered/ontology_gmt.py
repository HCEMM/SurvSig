"""Read MSigDB KEGG MEDICUS releases and private GMT collections in memory."""

import re
from collections.abc import Mapping
from dataclasses import dataclass
from io import BytesIO, TextIOWrapper

MAX_BYTES = 10 * 1024**2
MAX_SETS = 10_000
MAX_MEMBERS = 1_000_000
_MAX_PER_SET = 100_000
_ENTREZ = re.compile(r"[1-9][0-9]{0,11}")
_SYMBOL = re.compile(r"[A-Za-z0-9._@#-]{1,128}")
_MEDICUS = re.compile(r"KEGG_MEDICUS_[A-Z0-9]+(?:_[A-Z0-9]+)*")
_GROUPS = {"REFERENCE": "Reference", "VARIANT": "Variant", "PATHOGEN": "Pathogen",
           "ENV_FACTOR": "Environmental factor"}
_LOWER = frozenset("TO OF IN BY THE FOR AND FROM SIGNALING PATHWAY".split())


@dataclass(frozen=True)
class GeneSets:
    names: dict[str, str]
    members: dict[str, set[str]]
    counts: dict[str, int]


def _label(term: str, row: int, medicus: bool) -> str:
    # Set names appear in plots, tables and CSV. Ignore the GMT description,
    # which is often an external link and can contain arbitrary user content.
    if not term or len(term) > 256 or not term.isprintable():
        raise ValueError(f"Use a nonempty set name up to 256 characters at GMT row {row}.")
    if not medicus:
        if (term[0] in "=+-@＝＋－＠" or any(c in term for c in "<>`$")
                or "://" in term or "](" in term or "%{" in term):
            raise ValueError(f"Use a plain text set name without formulas, links or markup at GMT row {row}.")
        return term
    if not _MEDICUS.fullmatch(term):
        raise ValueError(f"Expected a KEGG_MEDICUS_ identifier at GMT row {row}.")
    body = term.removeprefix("KEGG_MEDICUS_")
    prefix = ""
    for key, group in _GROUPS.items():
        if body.startswith(key + "_"):
            body = body[len(key) + 1:]
            prefix = group + " · "
            break
    return prefix + " ".join(word.lower() if word in _LOWER else word for word in body.split("_"))


def parse_gmt(payload: bytes, symbols: Mapping[str, tuple[str, ...]], *, id_type: str,
              medicus: bool = False) -> GeneSets:
    """Map exact HGNC symbols or numeric IDs, retaining original MSigDB memberships.

    Counts for mapped and unmapped refer to input gene fields, including repeats.
    Each distinct set–Entrez pair contributes only once after mapping.
    """
    if id_type not in ("symbols", "entrez"):
        raise ValueError("Choose the GMT identifier format, HGNC symbols or Entrez IDs.")
    if medicus and id_type != "entrez":
        raise ValueError("The KEGG MEDICUS reference requires an Entrez GMT file.")
    if len(payload) > MAX_BYTES:
        raise ValueError("The GMT file exceeds the 10 MiB upload limit.")
    numeric = id_type == "entrez"
    # Reuse the HGNC strings for repeated IDs. The official MEDICUS snapshot
    # retains original pairs, irrespective of the selected HGNC revision.
    known = {gid: (gid,) for ids in symbols.values() for gid in ids} if numeric and not medicus else {}
    seen = set()
    names, members = {}, {}
    fields = mapped = duplicates = pairs = 0
    try:
        with TextIOWrapper(BytesIO(payload), encoding="utf-8-sig") as lines:
            for row, line in enumerate(lines, 1):
                if "\t" not in line and not line.strip():
                    continue
                if len(seen) >= MAX_SETS:
                    raise ValueError(f"Use up to {MAX_SETS:,} gene sets per GMT file.")
                # Count delimiters before splitting a potentially very wide row.
                width = line.count("\t") - 1
                if width < 1:
                    raise ValueError("Expected a name, description and at least one gene separated by tabs "
                                     f"at GMT row {row}.")
                if width > _MAX_PER_SET:
                    raise ValueError(f"Use at most {_MAX_PER_SET:,} genes at GMT row {row}.")
                fields += width
                if fields > MAX_MEMBERS:
                    raise ValueError(f"The GMT limit is {MAX_MEMBERS:,} gene entries including repeats.")
                values = line.split("\t")
                term = values[0].strip()
                name = _label(term, row, medicus)
                if term in seen:
                    raise ValueError(f"Duplicate gene set name at GMT row {row}. Each name must be unique.")
                seen.add(term)
                group = set()
                for token in values[2:]:
                    gene = token.strip()
                    if numeric:
                        if not _ENTREZ.fullmatch(gene):
                            raise ValueError(f"Expected a positive numeric Entrez ID at GMT row {row}.")
                        ids = (gene,) if medicus else known.get(gene)
                    else:
                        if not _SYMBOL.fullmatch(gene) or gene.isnumeric():
                            raise ValueError(f"Use one HGNC symbol per field at GMT row {row}. "
                                             "For numeric genes choose Entrez IDs.")
                        ids = symbols.get(gene)
                    if not ids:
                        continue
                    mapped += 1
                    for gid in ids:
                        if gid in group:
                            duplicates += 1
                        else:
                            group.add(gid)
                if not group:
                    continue
                pairs += len(group)
                if pairs > MAX_MEMBERS:
                    raise ValueError(f"The GMT limit is {MAX_MEMBERS:,} distinct set–Entrez pairs.")
                names[term] = name
                members[term] = group
    except UnicodeDecodeError:
        raise ValueError("Save the GMT file as UTF-8 tab-separated text.") from None
    if not seen:
        raise ValueError("The GMT file is empty.")
    if not members:
        raise ValueError("No GMT genes matched the human HGNC reference. Check the identifier format.")
    return GeneSets(names, members, {
        "input_sets": len(seen), "empty_sets": len(seen) - len(names), "mapped": mapped,
        "unmapped": fields - mapped, "duplicate_pairs": duplicates,
    })
