"""The repository checks find what they are there to find."""
from __future__ import annotations

from pathlib import Path

import check_custody
import check_lean_library
import check_links
import historical_replay_checks


def test_links_outside_code_must_lead_to_a_file(tmp_path: Path) -> None:
    (tmp_path / "here.md").write_text("x", encoding="utf-8")
    text = "[a](here.md#part) [b](gone.md) [c](https://example.org/x)\n```\n[d](gone-too.md)\n```\n<img src=\"lost.png\">"
    assert check_links.broken(text, tmp_path, tmp_path) == ["gone.md", "lost.png"]


def test_historical_link_exception_only_applies_to_the_listed_source(tmp_path, monkeypatch, capsys):
    manifest = tmp_path / "historical_links.txt"
    manifest.write_text("old.md: no file at missing.md\n", encoding="utf-8")
    monkeypatch.setattr(check_links, "ROOT", tmp_path)
    monkeypatch.setattr(check_links, "HISTORICAL_LINKS", manifest)
    monkeypatch.setattr(check_links, "tracked", lambda: ["old.md", "new.md"])
    (tmp_path / "old.md").write_text("[old](missing.md)", encoding="utf-8")
    (tmp_path / "new.md").write_text("[new](missing.md)", encoding="utf-8")
    assert check_links.main() == 1
    assert capsys.readouterr().out.splitlines() == ["new.md: no file at missing.md"]


def test_edited_historical_check_runs_in_current_ci(tmp_path, monkeypatch):
    from hashlib import sha256

    path = tmp_path / "test_replay.py"
    original = b"def test_replay(): pass\n"
    path.write_bytes(original)
    checks = {path.name: sha256(original).hexdigest()}
    monkeypatch.setattr(historical_replay_checks, "ROOT", tmp_path)
    assert historical_replay_checks.is_frozen(path, checks)
    path.write_bytes(original + b"\n")
    assert not historical_replay_checks.is_frozen(path, checks)


def test_lean_admissions_and_axioms_are_found_outside_comments(tmp_path: Path) -> None:
    source = tmp_path / "A.lean"
    source.write_text("-- sorry\n/-- axiom -/\ntheorem a : True := by sorry\naxiom b : False\n"
                      "theorem c : True := by native_decide\n", encoding="utf-8")
    assert check_lean_library.findings([source], tmp_path) == [
        "A.lean:3: admission", "A.lean:4: axiom", "A.lean:5: compiled evaluation"]


def test_a_constructor_named_admit_is_no_admission(tmp_path: Path) -> None:
    source = tmp_path / "A.lean"
    source.write_text("inductive S : Prop where\n  | admit (p : True) : S\n"
                      "theorem t (s : S) : True := by\n  cases s with\n  | admit p => exact S.admit p |>.elim\n"
                      "theorem u : True := by admit\n", encoding="utf-8")
    assert check_lean_library.findings([source], tmp_path) == ["A.lean:6: admission"]


def test_a_module_outside_every_library_is_reported(tmp_path: Path) -> None:
    (tmp_path / "lakefile.lean").write_text("lean_lib «Part» where\n  globs := #[.submodules `Part]\n", encoding="utf-8")
    for folder in ("Part", "Other"):
        (tmp_path / folder).mkdir()
        (tmp_path / folder / "One.lean").write_text("", encoding="utf-8")
    assert check_lean_library.unbuilt(tmp_path) == ["Other/One.lean"]


def test_the_page_quotes_frozen_text_word_for_word() -> None:
    row = {"id": "FZ-99", "status": "frozen_attested", "content": "a", "kill_band": "b", "comparison_protocol": "c", "content_sha256": "d"}
    assert check_custody.misquoted({"rows": [row]}, "a b c d") == []
    assert len(check_custody.misquoted({"rows": [row]}, "a b c")) == 1
    assert check_custody.misquoted({"rows": [row | {"status": "registered_pending_freeze"}]}, "") == []


def test_custody_reads_paths_out_of_prose() -> None:
    value = {"a": ["evidence/custody/x/target.md: kept", "evidence/custody/y."], "b": 3}
    assert check_custody.named_files(value) == {"evidence/custody/x/target.md", "evidence/custody/y"}
