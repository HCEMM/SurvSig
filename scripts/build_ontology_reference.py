"""Install a local human GO, Reactome or authorized KEGG reference, offline.

Use the same SURVSIG_ONTOLOGY_DIR as the application (default .ontology-cache).
GO requires a matching go-basic OBO and HUMAN-uniprot GAF, both optionally
gzipped. Supply --release for the archive release if different from the OBO date.
Reactome requires the six-column NCBI2Reactome_All_Levels.txt file, without a header.
KEGG requires a curated, licensed TSV with pathway_id, name and entrez_id columns.
MEDICUS requires the MSigDB human C2 CP KEGG_MEDICUS Entrez GMT.
No application session or cohort is accessed.
"""

import argparse
import csv
import gzip
import json
import re
import sys
from collections import Counter, defaultdict
from graphlib import TopologicalSorter
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from survsig_remastered import ontology_reference as reference

BRANCH = {"biological_process": "BP", "molecular_function": "MF", "cellular_component": "CC"}
ASPECT = {"P": "BP", "F": "MF", "C": "CC"}
GENE_ID = re.compile("[1-9][0-9]*")
GO_ID = re.compile("GO:[0-9]{7}")
REACTOME_ID = re.compile("R-HSA-[1-9][0-9]*")
NCBI_ACCESSION = re.compile(r"[A-Z]{1,4}_?[0-9]+(?:\.[0-9]+)?")


def open_text(path):
    reader = gzip.open if path.suffix == ".gz" else open
    return reader(path, "rt", encoding="utf-8-sig", newline="")


def read_hgnc(path, counts, *, map_accessions):
    symbols, accessions = defaultdict(set), defaultdict(set)
    last_modified = ""
    with open_text(path) as handle:
        for record in csv.DictReader(handle, delimiter="\t"):
            if record["status"] != "Approved":
                continue
            counts["hgnc_approved"] += 1
            last_modified = max(last_modified, record.get("date_modified", ""))
            gene = record["entrez_id"]
            if gene == "":
                continue
            if not gene or not GENE_ID.fullmatch(gene) or not record["symbol"]:
                raise ValueError("Invalid HGNC symbol or Entrez ID")
            symbols[record["symbol"]].add(gene)
            if not map_accessions:
                continue
            for db, column in (("UniProtKB", "uniprot_ids"), ("RNAcentral", "rna_central_id")):
                for accession in record.get(column, "").split("|"):
                    if accession:
                        accessions[db, accession].add(gene)
    if not symbols:
        raise ValueError("No approved HGNC symbols mapped to Entrez")
    counts["hgnc_mapped_symbols"] = len(symbols)
    counts["hgnc_multi_id_symbols"] = sum(len(ids) > 1 for ids in symbols.values())
    return symbols, accessions, last_modified


def read_obo(path):
    """Parse only the hierarchy edges used by this index."""
    names, branches, parents, aliases, obsolete = {}, {}, {}, {}, set()
    version = ""
    block = None

    def add_term(fields):
        term = fields["id"][0]
        if not GO_ID.fullmatch(term) or term in names or term in obsolete:
            raise ValueError(f"Invalid or duplicate GO term {term}")
        for alias in fields["alt_id"]:
            if alias in aliases:
                raise ValueError(f"Duplicate alternative GO ID {alias}")
            aliases[alias] = term
        if "true" in fields["is_obsolete"]:
            obsolete.add(term)
            return
        names[term] = fields["name"][0]
        branches[term] = BRANCH[fields["namespace"][0]]
        parents[term] = {edge.split()[0] for edge in fields["is_a"]}
        for edge in fields["relationship"]:
            kind, parent, *_ = edge.split()
            if kind == "part_of":
                parents[term].add(parent)

    with open_text(path) as handle:
        for line in handle:
            if line.startswith("["):
                if block is not None:
                    add_term(block)
                block = defaultdict(list) if line.strip() == "[Term]" else None
                continue
            key, _, value = line.rstrip().partition(": ")
            if key == "data-version":
                version = value.rsplit("/", 1)[-1]
            elif block is not None and key in (
                "id",
                "name",
                "namespace",
                "is_a",
                "relationship",
                "alt_id",
                "is_obsolete",
            ):
                block[key].append(value)
    if block is not None:
        add_term(block)
    if not version or not names or aliases.keys() & names.keys():
        raise ValueError("Missing or ambiguous GO ontology version or terms")
    for term, edges in parents.items():
        parents[term] = {aliases.get(edge, edge) for edge in edges}
        if any(branches.get(edge) != branches[term] for edge in parents[term]):
            raise ValueError(f"Unresolved or cross-aspect parent of {term}")
    return version, names, branches, parents, aliases, obsolete


def read_go(args, symbols, accessions, meta):
    version, names, branches, parents, aliases, obsolete = read_obo(args.obo)
    counts = meta["counts"]
    removed = Counter()
    direct = defaultdict(set)
    headers = {}
    with open_text(args.gaf) as handle:
        for line_number, line in enumerate(handle, 1):
            if line.startswith("!"):
                key, _, value = line[1:].strip().partition(": ")
                headers.setdefault(key, value)
                continue
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) != 17:
                raise ValueError(f"Invalid GAF row {line_number}")
            db, accession, symbol, relation, term = fields[:5]
            counts["gaf_rows"] += 1
            if fields[12].split("|")[0] != "taxon:9606":
                counts["other_taxon"] += 1
                continue
            if "NOT" in relation.split("|"):
                counts["negative"] += 1
                continue
            if term in aliases:
                counts["alternate_id"] += 1
                term = aliases[term]
            if term in obsolete:
                removed[term] += 1
                continue
            if term not in names or branches[term] != ASPECT.get(fields[8]):
                raise ValueError(
                    f"Unresolved term or wrong aspect at GAF row {line_number}: {term}"
                )
            if db == "RNAcentral":
                accession = accession.removesuffix("_9606")
            genes = accessions.get((db, accession))
            if not genes and db == "UniProtKB":
                genes = symbols.get(symbol)
                if genes:
                    counts["exact_symbol_fallback"] += 1
            if not genes:
                counts[f"unmapped_{db}"] += 1
                continue
            counts["multi_id_rows"] += len(genes) > 1
            direct[term].update(genes)
    if not headers.get("date-generated") or version not in headers.get("go-version", "").split("/"):
        raise ValueError("GAF and OBO releases must match and identify the generation date")
    counts["obsolete"] = dict(removed)
    counts["direct_pairs"] = sum(map(len, direct.values()))
    meta["release"] = args.release or version
    meta["sources"]["obo"]["data_version"] = version
    meta["sources"]["gaf"]["generated"] = headers["date-generated"]
    meta["sources"]["gaf"]["go_version"] = headers["go-version"]
    meta["annotation"] = (
        "Human GAF, exclude NOT, canonicalize alt_id, skip obsolete, propagate is_a and "
        "part_of within aspect, unique term/Entrez pairs"
    )
    meta["mapping"] += (
        ". GAF: all exact UniProtKB or RNAcentral (without _9606) matches, "
        "approved symbol fallback for missing UniProtKB only. No aliases or complex expansion"
    )
    # Each child contributes to its parents once, after all descendants are known.
    for term in reversed(list(TopologicalSorter(parents).static_order())):
        if term in direct:
            for parent in parents[term]:
                direct[parent].update(direct[term])
    return names, branches, direct


def read_reactome(args, meta):
    """Stream all pathway levels. Source rows already include ancestor pathways."""
    names, members = {}, defaultdict(set)
    counts = meta["counts"]
    with open_text(args.tsv) as handle:
        for line_number, line in enumerate(handle, 1):
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) != 6:
                raise ValueError(f"Expected six Reactome columns at row {line_number}")
            gene, term, _, name, _, species = fields
            if species != "Homo sapiens":
                if term.startswith("R-HSA-") or not species:
                    raise ValueError(f"Inconsistent Reactome species at row {line_number}")
                counts["other_taxon"] += 1
                continue
            counts["human_rows"] += 1
            name = name.strip()
            if not REACTOME_ID.fullmatch(term) or not name:
                raise ValueError(f"Invalid human Reactome pathway at row {line_number}")
            if not GENE_ID.fullmatch(gene):
                # The NCBI file also contains nucleotide accessions, e.g. NC_004718.3.
                if not NCBI_ACCESSION.fullmatch(gene):
                    raise ValueError(f"Invalid NCBI identifier at row {line_number}")
                counts["non_entrez"] += 1
                continue
            if names.setdefault(term, name) != name:
                raise ValueError(f"Conflicting pathway names for {term}")
            genes = members[term]
            counts["duplicate_pairs"] += gene in genes
            genes.add(gene)
    meta["release"] = args.release
    meta["annotation"] = "Reactome all levels, Homo sapiens R-HSA pathways, unique pathway/Entrez pairs"
    return names, dict.fromkeys(names, "REACTOME"), members


def read_kegg(args, meta):
    names, members = {}, defaultdict(set)
    with open_text(args.tsv) as handle:
        for record in csv.DictReader(handle, delimiter="\t"):
            term, name, gene = (record[key] for key in ("pathway_id", "name", "entrez_id"))
            if (
                not re.fullmatch("hsa[0-9]{5}", term)
                or not GENE_ID.fullmatch(gene)
                or not name
                or not name.strip()
            ):
                raise ValueError("Expected hsaNNNNN, pathway name and numeric Entrez ID")
            if names.setdefault(term, name) != name:
                raise ValueError(f"Conflicting pathway names for {term}")
            members[term].add(gene)
    meta["release"] = args.release
    meta["annotation"] = "Local hsa pathways, unique pathway/Entrez pairs, no propagation"
    return names, dict.fromkeys(names, "KEGG"), members


def read_medicus(args, symbols, meta):
    from survsig_remastered.ontology_gmt import parse_gmt

    data = parse_gmt(args.gmt.read_bytes(), symbols, id_type="entrez", medicus=True)
    if args.expected_sets is not None and len(data.members) != args.expected_sets:
        raise ValueError(f"Expected {args.expected_sets} MEDICUS sets, found {len(data.members)}")
    meta["counts"].update(data.counts)
    meta["release"] = args.release
    meta["annotation"] = reference.MEDICUS_CREDIT
    meta["license"] = reference.MEDICUS_LICENSE
    return data.names, dict.fromkeys(data.members, "MEDICUS"), data.members


def write_json(path, data):
    path.write_text(json.dumps(data, sort_keys=True, ensure_ascii=False), encoding="utf-8")


def write_index(directory, aspect, names, branches, members):
    terms = sorted(term for term in members if branches[term] == aspect)
    if not terms:
        raise ValueError(f"No mapped {aspect} annotations, aborting update")
    genes, matrix = reference.membership_index(terms, members)
    write_json(
        directory / f"{aspect}.json",
        {
            "gene_ids": genes,
            "term_ids": terms,
            "names": [names[t] for t in terms],
        },
    )
    for part in ("indices", "indptr", "data"):
        np.save(directory / f"{aspect}.{part}.npy", getattr(matrix, part))
    return {"terms": len(terms), "genes": len(genes), "pairs": int(matrix.nnz)}


_INPUTS = {
    "go": ("hgnc", "obo", "gaf"),
    "reactome": ("hgnc", "tsv"),
    "medicus": ("hgnc", "gmt"),
    "kegg": ("hgnc", "tsv"),
}


def install(args):
    db = args.database.upper()
    aspects = reference.GO_ASPECTS if db == "GO" else (db,)
    keys = _INPUTS[args.database]
    sources = {}
    for key in keys:
        path = getattr(args, key)
        sources[key] = {
            "source": getattr(args, key + "_source") or path.name,
            "bytes": path.stat().st_size,
            "sha256": reference.sha256_file(path),
        }
        expected = getattr(args, key + "_sha256")
        if expected is not None and sources[key]["sha256"] != expected.lower():
            raise ValueError(f"SHA-256 mismatch for {key}")
    counts = Counter()
    symbols, accessions, date = read_hgnc(args.hgnc, counts, map_accessions=db == "GO")
    sources["hgnc"]["latest_modified_row"] = date
    meta = {
        "index_version": reference.INDEX_VERSION,
        "taxon": 9606,
        "sources": sources,
        "counts": counts,
        "mapping": "Approved exact HGNC symbols to all distinct Entrez IDs",
    }
    if db == "GO":
        data = read_go(args, symbols, accessions, meta)
    elif db == "REACTOME":
        data = read_reactome(args, meta)
    elif db == "MEDICUS":
        data = read_medicus(args, symbols, meta)
    else:
        data = read_kegg(args, meta)
    if not meta["release"].strip():
        raise ValueError("Missing release")
    for key in keys:
        if reference.sha256_file(getattr(args, key)) != sources[key]["sha256"]:
            raise ValueError(f"Input changed during build: {key}")
    root = reference.reference_directory()
    root.mkdir(mode=0o700, parents=True, exist_ok=True)
    with TemporaryDirectory(dir=root) as work:
        staging = Path(work) / "index"
        staging.mkdir()
        write_json(staging / "symbols.json", {k: sorted(v, key=int) for k, v in symbols.items()})
        meta["aspects"] = {a: write_index(staging, a, *data) for a in aspects}
        meta["files"] = {p.name: reference.sha256_file(p) for p in staging.iterdir()}
        write_json(staging / "manifest.json", meta)
        revision = reference.sha256_file(staging / "manifest.json")
        directory = root / revision
        if not directory.exists():
            staging.rename(directory)
        # Reopen through the actual reader before the one atomic pointer change.
        for aspect in aspects:
            reference._snapshot(directory, revision, aspect)
            reference._read(directory, revision, aspect)
        pointer = Path(work) / "current"
        pointer.write_text(revision + "\n")
        pointer.replace(root / f"{db}.current")
    print(f"{db} {meta['release']} ({revision})")
    print(json.dumps(meta["aspects"], indent=2))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="database", required=True)
    for database, inputs in _INPUTS.items():
        command = commands.add_parser(database)
        command.add_argument("--release", required=database != "go")
        if database == "medicus":
            command.add_argument("--expected-sets", type=int, help="Check the published release count")
        for key in inputs:
            command.add_argument(f"--{key}", type=Path, required=True)
            command.add_argument(f"--{key}-source", help="Provenance URL or label, never fetched")
            command.add_argument(
                f"--{key}-sha256", help="Reject input if the pinned digest differs"
            )
    args = parser.parse_args()
    try:
        install(args)
    except (OSError, EOFError, ValueError, IndexError, KeyError, TypeError, csv.Error) as exc:
        parser.error(f"Cannot install reference: {exc}")


if __name__ == "__main__":
    main()
