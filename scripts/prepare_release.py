"""Build a local, self-contained SurvSig directory. Never include a user's runtime workspace."""
import argparse
from hashlib import file_digest
from pathlib import Path
import shutil
import sys
from tempfile import TemporaryDirectory

PROJECT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(PROJECT))


def data_files(root):
    from survsig_remastered.lung import LUNG_COHORTS, lung_source_paths
    from survsig_remastered.tcga import tcga_source_paths

    files = set(tcga_source_paths(root))
    for cohort in LUNG_COHORTS:
        files.update(lung_source_paths(root, cohort))
    for name in ("NE50-signatures.csv", "approved_symbols_sep.txt"):
        files.add(root / "source_data" / name)
    for name in ("favicon.svg", "surv_sig_logo.svg", "error.svg"):
        files.add(root / "style_items" / name)
    for source in sorted(files):
        yield source, Path("assets") / source.relative_to(root)


def references():
    from survsig_remastered.ontology_reference import GO_ASPECTS, reference_directory, reference_revision

    root = reference_directory()
    for db in ("GO", "REACTOME", "MEDICUS"):
        chosen = GO_ASPECTS if db == "GO" else (db,)
        versions = {reference_revision(aspect) for aspect in chosen}
        version, = versions
        pointer = root / f"{db}.current"
        if pointer.read_text().strip() != version:
            raise RuntimeError(f"{db} was updated during packaging. Retry with a consistent release.")
        yield pointer, Path(".ontology-cache") / pointer.name
        directory = root / version
        names = {"manifest.json", "symbols.json"}
        for label in chosen:
            names.update(f"{label}.{ext}" for ext in ("json", "data.npy", "indices.npy", "indptr.npy"))
        for name in sorted(names):
            yield directory / name, Path(".ontology-cache") / version / name


def code_files():
    for name in ("app.py", "run_local.py", "README.md", "LICENSE", "CITATION.cff", "CHANGELOG.md", "requirements.txt", "requirements-tested.txt",
                 ".streamlit/config.toml"):
        yield PROJECT / name, Path(name)
    for folder, suffixes in (
        ("survsig_remastered", (".py", ".html", ".js", ".css", ".jpg", ".json", ".gmt")),
        ("examples", (".py",)),
        ("tests", (".py",)), ("scripts", (".py", ".cjs")), ("docs", (".md", ".json")),
    ):
        for path in sorted((PROJECT / folder).rglob("*")):
            if path.suffix in suffixes and path.is_file() and not path.is_symlink():
                yield path, path.relative_to(PROJECT)
    for path in sorted((PROJECT / "docs" / "qa").glob("*.png")):
        if path.is_file() and not path.is_symlink():
            yield path, path.relative_to(PROJECT)


def build(destination, root):
    if destination.exists():
        raise FileExistsError("Choose a new release path. Existing installations are left intact.")
    destination.parent.mkdir(exist_ok=True, parents=True)
    with TemporaryDirectory(dir=destination.parent) as temp:
        staging = Path(temp) / "release"
        staging.mkdir(mode=0o700)
        files = list(code_files())
        if root:
            files.extend(data_files(root))
            files.extend(references())
        else:
            for name in ("favicon.svg", "surv_sig_logo.svg", "error.svg"):
                relative = Path("assets/style_items") / name
                files.append((PROJECT / relative, relative))
        with (staging / "SHA256SUMS").open("w") as checks:
            for src, relative in files:
                target = staging / relative
                target.parent.mkdir(exist_ok=True, parents=True)
                shutil.copyfile(src, target)
                with target.open("rb") as copy:
                    checks.write(f"{file_digest(copy, 'sha256').hexdigest()}  {relative}\n")
        staging.rename(destination)
    return len(files)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("destination", type=Path)
    parser.add_argument("--assets", type=Path, help="Local cohort and logo root. Omit for a code-only copy.")
    args = parser.parse_args()
    print(f"Prepared {build(args.destination.resolve(), args.assets)} files in {args.destination}")
