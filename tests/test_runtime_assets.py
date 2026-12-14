import pytest

from survsig_remastered.runtime import prepare_runtime


@pytest.fixture
def legacy(tmp_path):
    legacy = tmp_path / "SurvSig"
    for folder in ("source_data", "style_items"):
        (legacy / folder).mkdir(parents=True)
    return legacy


def test_runtime_reuses_original_assets_and_owns_results_without_videos(tmp_path, legacy):
    work = tmp_path / "Remastered"
    (legacy / "style_items" / "favicon.svg").write_text("<svg/>")

    prepare_runtime(work, legacy)
    prepare_runtime(work, legacy)

    assert (work / "style_items" / "favicon.svg").read_text() == "<svg/>"
    assert (work / "source_data").resolve() == legacy / "source_data"
    assert not (work / "videos").is_symlink()
    assert not (work / "videos").exists()
    assert (work / "result_data").is_dir()
    assert not (legacy / "result_data").exists()


def test_runtime_ignores_preexisting_video_link(tmp_path, legacy):
    work = tmp_path / "Remastered"
    work.mkdir()
    video_link = work / "videos"
    video_link.symlink_to(legacy / "videos", target_is_directory=True)

    prepare_runtime(work, legacy)

    assert video_link.is_symlink()
    assert video_link.readlink() == legacy / "videos"
    assert not (legacy / "videos").exists()


def test_runtime_leaves_existing_asset_path_in_place(tmp_path, legacy):
    work = tmp_path / "Remastered"
    (work / "style_items").mkdir(parents=True)
    (work / "style_items" / "custom.txt").write_text("keep")

    with pytest.raises(ValueError, match="style_items"):
        prepare_runtime(work, legacy)
    assert (work / "style_items" / "custom.txt").read_text() == "keep"
