"""The CI selection of calculation tests follows the papers' \\coderef citations."""

from pathlib import Path

from tools import paper_calculation_tests as sel


def test_every_selected_test_exists_and_cited_paths_resolve():
    chosen = sel.selection()
    assert chosen and all(t.is_file() and (t.name.startswith("test_") or t.name.endswith("_test.py")) for t in chosen)
    missing = [ref for ref in sel.cited() if not (sel.CODE / ref).exists()]
    assert not missing, f"a paper cites code that is not in the tree: {missing}"


def test_a_cited_module_brings_its_own_test(tmp_path: Path):
    (tmp_path / "paper").mkdir()
    (tmp_path / "paper" / "p.tex").write_text(r"\coderef{lab/kept.py}{program} \coderef{data/README.md}{notes}")
    lab = tmp_path / "code" / "lab"; lab.mkdir(parents=True)
    (lab / "kept.py").write_text("")
    (lab / "test_kept.py").write_text("import kept\n")
    (lab / "test_other.py").write_text("import other\n")
    data = tmp_path / "code" / "data"; (data / "tests").mkdir(parents=True)
    (data / "README.md").write_text("")
    (data / "tests" / "test_any.py").write_text("")
    names = sorted(t.relative_to(tmp_path).as_posix() for t in sel.selection(tmp_path))
    assert names == ["code/data/tests/test_any.py", "code/lab/test_kept.py"]
