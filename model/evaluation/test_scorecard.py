"""Keep every active scorecard tied to the detailed OPH tests and the same release order."""
import json
import re
import sys

import pytest

from model.evaluation import evaluate, scorecard as sc


def test_shared_template_and_live_cards(monkeypatch):
    monkeypatch.setattr(sys, "argv", ["scorecard", "--check"])
    sc.main()
    sources = set()
    for card in [sc.LAWS / "SCORECARD.md", *sc.cards()]:
        text = card.read_text(encoding="utf-8")
        block = text.split(sc.HEADING + "\n")[1].split("\n## ", 1)[0]
        for link in re.findall(r"\]\(([^)]+)\)", block):
            if link.startswith("https://"):
                sources.add(link)
                continue
            file, sep, anchor = link.partition("#")
            path = (card.parent / file).resolve() if file else card
            sources.add(path.relative_to(evaluate.ROOT).as_posix() + sep + anchor)
    for source in sorted(sources):
        evaluate.check_source(source)


def test_only_unchanged_historical_reports_use_the_old_rubric(monkeypatch, tmp_path):
    archive = sc.LAWS.parent / "archived_laws"
    name = "contrast_memory_spherical_v1"
    original = (archive / name / "SCORECARD.md").read_text(encoding="utf-8")
    local = tmp_path / "candidate_laws"
    monkeypatch.setattr(sc, "LAWS", local)
    active = local / name / "SCORECARD.md"
    old = tmp_path / "archived_laws" / name / "SCORECARD.md"
    for card in (active, old):
        card.parent.mkdir(parents=True)
        card.write_bytes(original.replace("\n", "\r\n").encode())
    assert list(sc.cards()) == [active]
    with pytest.raises(ValueError, match="Expected one common"):
        sc.check_card(active.read_text(encoding="utf-8"))
    old.write_text(original + "Changed\n", encoding="utf-8")
    assert list(sc.cards()) == [active, old]
    with pytest.raises(ValueError, match="Expected one common"):
        sc.check_card(old.read_text(encoding="utf-8"), archived=True)


def test_lean_links_land_on_the_named_declarations():
    for key, _, sources in sc.requirements():
        if key not in sc.OPH:
            continue
        links = re.findall(r"\[`([^`]+)`\]\((\.\./\.\./Lean/[^)]+\.lean)#L(\d+)\)", sources)
        assert links and len(links) == sources.count(".lean#L"), key
        for name, file, number in links:
            line = (sc.LAWS / file).read_text(encoding="utf-8").splitlines()[int(number) - 1]
            assert re.search(r"\b(theorem|lemma|def|structure|abbrev|class|inductive)\s+"
                             + re.escape(name) + r"(?=[\s(:{]|$)", line), (key, file, number, name, line)


def test_duet_report_matches_source():
    from model.candidate_laws.duet import evaluate_law

    law = sc.LAWS.parent / "archived_laws" / "duet"
    assert evaluate_law.LAW == law
    assessment = json.loads((law / "assessment.json").read_text(encoding="utf-8"))
    report = json.loads((law / "EVALUATION.json").read_text(encoding="utf-8"))
    assert report["oph"] == assessment["oph"]
    assert report["requirements"] == assessment["groups"]
    assert sc.section(report["oph"], archived=True) in (law / "SCORECARD.md").read_text(encoding="utf-8")
    for path, rendered in evaluate_law.outputs(report).items():
        assert path.read_text(encoding="utf-8") == rendered


def test_new_card_starts_open_and_never_overwrites_existing_work(monkeypatch, tmp_path):
    (tmp_path / "REQUIREMENTS.md").write_bytes((sc.LAWS / "REQUIREMENTS.md").read_bytes())
    monkeypatch.setattr(sc, "LAWS", tmp_path)
    law = tmp_path / "example"
    law.mkdir()
    monkeypatch.setattr(sys, "argv", ["scorecard", "--new", law.name])
    sc.main()
    text = (law / "SCORECARD.md").read_text(encoding="utf-8")
    sc.check_card(text)
    assert text.count(" | Open | ") == len(sc.OPH)
    assert text.count(" | Deferred | ") == len(sc.OPENWAVE)
    with pytest.raises(FileExistsError):
        sc.main()


def test_extra_table_and_missing_row_cannot_go_unnoticed(monkeypatch, tmp_path):
    text = (sc.LAWS / "REQUIREMENTS.md").read_text(encoding="utf-8")
    monkeypatch.setattr(sc, "LAWS", tmp_path)
    for bad in (text + "\n| More | Tests |\n|---|---|\n", text.replace("OW-12", "OW-11"),
                text.replace("OPH-04", "OPH-99"), text.replace(".lean#L", ".lean#"),
                text.replace(".tex#L", ".tex#"), text.replace("MODELS.md", "README.md")):
        (tmp_path / "REQUIREMENTS.md").write_text(bad)
        with pytest.raises(ValueError):
            sc.requirements()


def test_sync_changes_the_wording_only(monkeypatch, tmp_path):
    req = tmp_path / "REQUIREMENTS.md"
    req.write_bytes((sc.LAWS / req.name).read_bytes())
    monkeypatch.setattr(sc, "LAWS", tmp_path)
    law = tmp_path / "example"
    law.mkdir()
    path = law / "SCORECARD.md"
    note = "[Record](record.md) with an unresolved direction"
    original = sc.template("Example").replace(" | Open |  |", f" | Partial | {note} |", 1)
    path.write_text(original)
    req.write_text(req.read_text().replace("Screen and observers", "Observers and screen"))
    monkeypatch.setattr(sys, "argv", ["scorecard", "--sync"])
    sc.main()
    expected = original.replace("Screen and observers", "Observers and screen")
    assert expected != original
    assert path.read_text() == expected
    sc.main()
    assert path.read_text() == expected
    assert (tmp_path / path.name).read_text() == sc.template()


def test_stale_or_missing_requirement_is_rejected():
    card = sc.template("Example")
    for stale in (card.replace("Born probabilities", "Born sampler"),
                  card.replace("511 keV", "512 keV"),
                  card.replace("OPH-05", "OPH-06"),
                  card.replace(" | Deferred | ", " | Closed | ")):
        with pytest.raises(ValueError):
            sc.check_card(stale)


@pytest.mark.parametrize("key", sc.OPH)
def test_no_substitution_between_requirements(key):
    assessment = {k: ["Closed", "[Proof](proof.md)"] for k in sc.OPH}
    ready = sc.section(assessment)
    assert "Assess all 31" in ready and "Deferred" not in ready
    sc.check_card(ready)
    for status in ("Conditional", "Partial", "Open"):
        assessment[key][0] = status
        assert sc.section(assessment).count(" | Deferred | ") == 31
        with pytest.raises(ValueError, match="premature"):
            sc.section({**assessment, "OW-01": ["Closed", "[Proof](proof.md)"]})
    assessment[key] = ["Closed", "No evidence."]
    with pytest.raises(ValueError, match="link"):
        sc.section(assessment)
