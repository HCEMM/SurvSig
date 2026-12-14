from pathlib import Path


def prepare_runtime(work_dir: Path, legacy_root: Path) -> None:
    """Expose the legacy read assets and keep all new results in the working directory."""
    work_dir = work_dir.resolve()
    legacy_root = legacy_root.resolve()
    if work_dir.is_relative_to(legacy_root):
        raise ValueError("The Remastered working directory must be outside the original SurvSig.")

    shared_assets = ("source_data", "style_items")
    for name in shared_assets:
        if not (legacy_root / name).is_dir():
            raise FileNotFoundError(f"SurvSig assets directory is missing: {legacy_root / name}")

    results = work_dir / "result_data"
    if results.is_symlink():
        raise ValueError(f"Choose a working directory with a local result_data folder: {work_dir}")

    work_dir.mkdir(parents=True, exist_ok=True)
    for name in shared_assets:
        target = legacy_root / name
        link = work_dir / name
        try:
            link.symlink_to(target, target_is_directory=True)
        except FileExistsError:
            if not (link.is_symlink() and link.resolve() == target):
                raise ValueError(f"{link} already exists and does not point to {target}.") from None
    results.mkdir(exist_ok=True)
