"""Versioned, data-only application sessions. No Python objects or cache files."""

import json
import struct
import zlib
from datetime import datetime, timezone
from hashlib import sha256
from zipfile import ZIP_DEFLATED, ZIP_STORED, BadZipFile, ZipFile

import numpy as np

SESSION_FILE = "SurvSig_session.json"
SCHEMA_VERSION = 1
MAX_JSON = 16 * 1024**2
MAX_UPLOAD_MB = 500
_FORMAT = "SurvSig Remastered"


def _scalar(value):
    if isinstance(value, np.generic):
        return value.item()
    raise TypeError("Unexpected value in the saved analysis.")


def _canonical(obj):
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), ensure_ascii=False,
                      allow_nan=False, default=_scalar).encode("utf-8")


def assignment_versions(software, axis):
    """Keep provenance per fitted axis while remaining compatible with v1 string maps."""
    from .clustering_record import _software

    return {name: software.get(f"{axis}/{name}", software.get(name, "unknown")) for name in _software()}


def encode(cohort, selection, clustering, *, origins=None):
    """Called on download only, also when the file is part of an export ZIP."""
    from .clustering_record import _software

    software = dict(_software())
    for axis, versions in (origins or {}).items():
        if clustering and clustering[axis]["assignments"] and versions != _software():
            software.update({f"{axis}/{name}": value for name, value in versions.items()})
    document = {
        "application": _FORMAT, "schema_version": SCHEMA_VERSION,
        "created_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "software": software, "cohort": cohort, "selection": selection, "clustering": clustering,
    }
    # This detects accidental edits. The loader still validates all untrusted fields.
    document["sha256"] = sha256(_canonical(document)).hexdigest()
    encoded = _canonical(document)
    if len(encoded) > MAX_JSON:
        raise ValueError("This session exceeds the 16 MiB JSON limit.")
    return encoded


def _unique(items):
    obj = dict(items)
    if len(obj) != len(items):
        raise ValueError("The session contains repeated JSON fields.")
    return obj


def _read(upload):
    upload.seek(0, 2)
    size = upload.tell()
    upload.seek(0)
    if not upload.name.lower().endswith(".zip"):
        if not upload.name.lower().endswith(".json") or size > MAX_JSON:
            raise ValueError("Choose a SurvSig JSON file up to 16 MiB or a results ZIP.")
        return upload.read()
    if size > MAX_UPLOAD_MB * 1024**2:
        raise ValueError("Use the standalone session JSON for a large ZIP.")
    # Never extract the archive or read expression matrices, plots or CSV members.
    with ZipFile(upload) as archive:
        matches = [f for f in archive.infolist() if f.filename == SESSION_FILE]
        if len(matches) != 1:
            raise ValueError(f"Expected one {SESSION_FILE} at the root of the ZIP. "
                             "Export again with Include session file enabled.")
        member = matches[0]
        if (member.file_size > MAX_JSON or member.compress_type not in (ZIP_STORED, ZIP_DEFLATED)
                or member.flag_bits & 1):
            raise ValueError("Unsupported or oversized session in this ZIP.")
        with archive.open(member) as file:
            content = file.read(MAX_JSON + 1)
            if len(content) != member.file_size:
                raise ValueError("Incomplete session file.")
            return content


def decode(upload):
    """Only parse JSON from an upload. Caller validates the dataset before applying."""
    from . import cluster_session, session_genes
    from .session_data import validate_cohort

    try:
        raw = _read(upload)
        document = json.loads(raw.decode("utf-8-sig"), object_pairs_hook=_unique)
        if not isinstance(document, dict) or document.get("application") != _FORMAT:
            raise ValueError("Choose a SurvSig Remastered session.")
        version = document.get("schema_version")
        if type(version) is not int or version != SCHEMA_VERSION:
            raise ValueError("This SurvSig session version is not supported.")
        check = document.pop("sha256", None)
        if not isinstance(check, str) or sha256(_canonical(document)).hexdigest() != check:
            raise ValueError("The session checksum does not match. Choose the original file.")
        if set(document) != {"application", "schema_version", "created_utc", "software",
                            "cohort", "selection", "clustering"}:
            raise ValueError("Unexpected session fields.")
        try:
            stamp = datetime.fromisoformat(document["created_utc"])
        except ValueError as exc:
            raise ValueError("Invalid session timestamp.") from exc
        if stamp.tzinfo is None or stamp.utcoffset() != timezone.utc.utcoffset(None):
            raise ValueError("Expected a UTC timestamp.")
        versions = document["software"]
        if (not isinstance(versions, dict) or len(versions) > 160 or not all(
                isinstance(s, str) and len(s) <= 128 and s[:1].isalnum()
                and all(c.isalnum() or c in ".+-_!" for c in s) for s in versions.values())):
            raise ValueError("Invalid software versions.")
        cohort, selection, clusters = document["cohort"], document["selection"], document["clustering"]
        validate_cohort(cohort)
        session_genes.validate(selection)
        if clusters is not None:
            cluster_session.validate(clusters)
            if (not set(clusters["genes"]["ids"]).issubset(selection["genes"])
                    or len(clusters["samples"]["ids"]) > cohort["sample_count"]
                    or clusters["uploaded"] != bool(selection["groups"])):
                raise ValueError("Cluster assignments do not match the saved selection.")
            if clusters["uploaded"] and clusters["cluster_genes"] and any(
                selection["groups"].get(gene) != label for gene, label in clusters["genes"]["assignments"]
            ):
                raise ValueError("The uploaded gene groups and saved cluster assignments disagree.")
        return document
    except (BadZipFile, zlib.error, struct.error, EOFError, json.JSONDecodeError,
            RecursionError, UnicodeError, KeyError, TypeError, AttributeError,
            IndexError, OverflowError, RuntimeError, OSError) as exc:
        raise ValueError("Invalid session file. Choose a SurvSig JSON or a ZIP that includes it.") from exc
    finally:
        upload.seek(0)
