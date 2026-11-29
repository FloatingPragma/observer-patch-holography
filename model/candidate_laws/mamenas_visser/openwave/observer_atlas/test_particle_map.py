"""Check that every Atlas target has a source-backed mapping."""

from model.candidate_laws.mamenas_visser.openwave.observer_atlas.serve import (
    catalogue,
    has_zip,
)


def test_particle_map_resolves_all_targets_and_sources():
    data = catalogue()
    targets = [target for group in data["particleMap"] for target in group["targets"]]
    assert sorted(targets) == sorted(row["id"] for row in data["particles"])
    for group in data["particleMap"]:
        assert group["candidate"] and group["measurement"] and group["premise"]
        assert group["sources"]
        assert all(key in data["sourceTitles"] for key in group["sources"])


def test_unfetched_lfs_pointer_is_not_a_download(tmp_path):
    archive = tmp_path / "BUNDLE.zip"
    archive.write_text("version https://git-lfs.github.com/spec/v1\n")
    assert not has_zip(archive)
