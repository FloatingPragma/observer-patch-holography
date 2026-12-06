"""Unit checks for the release-tag URL rewrite in bump_paper_release.py."""

from __future__ import annotations

import importlib.util
import pathlib
from urllib.parse import urlsplit


def _load():
    path = pathlib.Path(__file__).resolve().parent / "bump_paper_release.py"
    spec = importlib.util.spec_from_file_location("bump_paper_release", path)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module


def test_rewrite_release_urls_changes_blob_and_tree_tags_only() -> None:
    module = _load()
    text = (
        "\\url{https://github.com/FloatingPragma/observer-patch-holography/blob/r2052/docs/BASIS.md}\n"
        "\\url{https://github.com/FloatingPragma/observer-patch-holography/tree/r2052/model}\n"
        "release r2052 was deposited; https://github.com/FloatingPragma/observer-patch-holography/releases/tag/r2052\n"
        "\\url{https://github.com/FloatingPragma/observer-patch-holography/blob/r2051/README.md}\n"
    )
    out = module.rewrite_release_urls(text, "r2052", "r2053")
    assert "blob/r2053/docs/BASIS.md" in out
    assert "tree/r2053/model" in out
    assert "release r2052 was deposited" in out
    assert "releases/tag/r2052" in out
    assert "blob/r2051/README.md" in out
    assert "r2052/" not in out.replace("releases/tag/r2052", "")


def test_plan_release_url_rewrites_skips_archive(tmp_path: pathlib.Path) -> None:
    module = _load()
    (tmp_path / "paper" / "archive").mkdir(parents=True)
    live = tmp_path / "paper" / "live.tex"
    live.write_text("blob/r2052/a blob/r2052/b", encoding="utf-8")
    live.write_text(
        "https://github.com/FloatingPragma/observer-patch-holography/blob/r2052/a "
        "https://github.com/FloatingPragma/observer-patch-holography/blob/r2052/b",
        encoding="utf-8",
    )
    (tmp_path / "paper" / "archive" / "old.tex").write_text(
        "https://github.com/FloatingPragma/observer-patch-holography/blob/r2052/c", encoding="utf-8"
    )
    plan = module.plan_release_url_rewrites(tmp_path, "r2052", "r2053")
    assert plan == {live: 2}


def test_root_citations_retag_only_the_exact_release(tmp_path: pathlib.Path) -> None:
    module = _load()
    base = "https://github.com/FloatingPragma/observer-patch-holography/tree/"
    suffixes = ("", "?tab=readme", "#readme", "/model", "0", "-rc1", ".1")
    before = [rf"\url{{{base}r2052{suffix}}}" for suffix in suffixes]
    # Parse URL paths independently to identify the release segment.
    expected = []
    for citation in before:
        url = citation.removeprefix(r"\url{").removesuffix("}")
        parts = urlsplit(url)
        segments = parts.path.split("/")
        if segments[4] == "r2052":
            segments[4] = "r2053"
        updated = parts._replace(path="/".join(segments)).geturl()
        expected.append(rf"\url{{{updated}}}")
    live = tmp_path / "paper" / "live.tex"
    live.parent.mkdir()
    live.write_text("\n".join(before), encoding="utf-8")
    assert module.plan_release_url_rewrites(tmp_path, "r2052", "r2053") == {live: 4}
    module.retag_urls_only(tmp_path, "r2052", "r2053", dry_run=False)
    assert live.read_text(encoding="utf-8").splitlines() == expected
