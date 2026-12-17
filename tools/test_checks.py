"""The repository checks find what they are there to find."""
from __future__ import annotations

from pathlib import Path

import check_custody
import check_lean_library
import check_links


def test_links_outside_code_must_lead_to_a_file(tmp_path: Path) -> None:
    (tmp_path / "here.md").write_text("x", encoding="utf-8")
    text = "[a](here.md#part) [b](gone.md) [c](https://example.org/x)\n```\n[d](gone-too.md)\n```\n<img src=\"lost.png\">"
    assert check_links.broken(text, tmp_path, tmp_path) == ["gone.md", "lost.png"]


def test_lean_admissions_and_axioms_are_found_outside_comments(tmp_path: Path) -> None:
    source = tmp_path / "A.lean"
    source.write_text("-- sorry\n/-- axiom -/\ntheorem a : True := by sorry\naxiom b : False\n"
                      "theorem c : True := by native_decide\n", encoding="utf-8")
    assert check_lean_library.findings([source], tmp_path) == [
        "A.lean:3: admission", "A.lean:4: axiom", "A.lean:5: compiled evaluation"]


def test_a_module_outside_every_library_is_reported(tmp_path: Path) -> None:
    (tmp_path / "lakefile.lean").write_text("lean_lib «Lib» where\n  roots := #[`Root]\n", encoding="utf-8")
    (tmp_path / "Root.lean").write_text("import Part.One\n", encoding="utf-8")
    (tmp_path / "Part").mkdir()
    (tmp_path / "Part" / "One.lean").write_text("", encoding="utf-8")
    (tmp_path / "Part" / "Two.lean").write_text("", encoding="utf-8")
    assert check_lean_library.unreached(tmp_path) == ["Part.Two"]


def test_the_page_quotes_frozen_text_word_for_word() -> None:
    row = {"id": "FZ-99", "status": "frozen_attested", "content": "a", "kill_band": "b", "comparison_protocol": "c", "content_sha256": "d"}
    assert check_custody.misquoted({"rows": [row]}, "a b c d") == []
    assert len(check_custody.misquoted({"rows": [row]}, "a b c")) == 1
    assert check_custody.misquoted({"rows": [row | {"status": "registered_pending_freeze"}]}, "") == []


def test_custody_reads_paths_out_of_prose() -> None:
    value = {"a": ["evidence/custody/x/target.md: kept", "evidence/custody/y."], "b": 3}
    assert check_custody.named_files(value) == {"evidence/custody/x/target.md", "evidence/custody/y"}
