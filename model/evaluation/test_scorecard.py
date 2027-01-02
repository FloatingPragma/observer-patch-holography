"""Check live scorecards and the original requirements of archived assessments."""
from hashlib import sha256
import json
import re
import sys

import pytest

from model.evaluation import evaluate, scorecard as sc


def test_shared_template_and_live_cards(monkeypatch):
    monkeypatch.setattr(sys, "argv", ["scorecard", "--check"])
    sc.main()
    proof_map = re.search(r"\[OPH proof map\]\(([^)]+)\)", (sc.LAWS / "REQUIREMENTS.md").read_text())[1]
    paper, line = proof_map.split("#L")
    assert (sc.LAWS / paper).read_text().splitlines()[int(line) - 1] == r"\section*{Where to check each step}"
    assert f"[paper’s proof map]({proof_map})" in sc.template()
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


def test_new_card_starts_open_and_never_overwrites_existing_work(monkeypatch, tmp_path):
    (tmp_path / "REQUIREMENTS.md").write_bytes((sc.LAWS / "REQUIREMENTS.md").read_bytes())
    monkeypatch.setattr(sc, "LAWS", tmp_path)
    law = tmp_path / "example"
    law.mkdir()
    monkeypatch.setattr(sys, "argv", ["scorecard", "--new", law.name])
    sc.main()
    text = (law / "SCORECARD.md").read_text(encoding="utf-8")
    sc.check_card(text)
    assert "IT'S NEVER ABOUT THE STATE" in text
    assert "[Premise closure](../../../AGENTS.md#closing-a-physical-premise)" in text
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


def test_archived_checklist_matches_the_historical_extract():
    # Original proof-map line and table in source order, as documented in README.md.
    digest = sha256(sc.ARCHIVED_GUIDE.read_bytes()).hexdigest()
    assert digest == "c8d64c1109d5cd27fa386711570783f2be3931b633d697738ec322c5ed89cecb"


@pytest.mark.parametrize("name", ("duet", "rays", "return_vote"))
def test_archived_cards_keep_their_original_requirements(name, monkeypatch, tmp_path):
    path = sc.LAWS.parent / "archived_laws" / name / "SCORECARD.md"
    text = path.read_text(encoding="utf-8")
    monkeypatch.setattr(sc, "LAWS", tmp_path)  # No live guide in this replay.
    sc.check_card(text, archived=True)
    for changed in (text.replace("#L2395", "#L2452", 1),
                    text.replace("511 keV", "512 keV", 1),
                    text.replace(" | Deferred | ", " | Closed | ", 1)):
        assert changed != text
        with pytest.raises(ValueError):
            sc.check_card(changed, archived=True)


def test_duet_renders_the_complete_saved_evaluation():
    from model.candidate_laws.duet import evaluate_law as duet

    report = duet.LAW / "EVALUATION.json"
    card = duet.LAW / "SCORECARD.md"
    data = json.loads(report.read_bytes())
    rendered = duet.outputs(data)
    assert set(rendered) == {report, card}
    for path, text in rendered.items():
        assert path.read_bytes() == text.encode("utf-8")

    status, note = data["oph"]["A1"]
    assert status == "Partial"
    for replacement in (["Conditional", note], [status, "[Other evidence](changed.md)"]):
        data["oph"]["A1"] = replacement
        assert duet.outputs(data)[card] != rendered[card]
    data["oph"]["A1"] = [status, "Missing link"]
    with pytest.raises(ValueError, match="evidence link"):
        duet.outputs(data)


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


def test_reference_law_reviews_openwave_with_oph_premises_open(monkeypatch, tmp_path):
    assessment = {"OW-04": ("Solved", "[Native run](records.md)")}
    card = sc.section(assessment, reference_law=True)
    assert card.count(" | Solved | ") == 1
    assert card.count(" | Open | ") == len(sc.OPH) + len(sc.OPENWAVE) - 1
    assert sc.refreshed_card(card, reference_law=True) == card
    old = sc.template("Earlier reference law")
    migrated = sc.refreshed_card(old, reference_law=True)
    assert sc.FULL_HEADER in migrated
    assert migrated == old.replace(sc.section(), sc.section(reference_law=True))
    assert " | Deferred | " not in migrated
    with pytest.raises(ValueError, match="premature"):
        sc.section(assessment)
    with pytest.raises(ValueError, match="evidence link"):
        sc.section({"OW-04": ("Solved", "")}, reference_law=True)
    (tmp_path / "REQUIREMENTS.md").write_bytes((sc.LAWS / "REQUIREMENTS.md").read_bytes())
    (tmp_path / sc.REFERENCE_LAW).mkdir()
    monkeypatch.setattr(sc, "LAWS", tmp_path)
    monkeypatch.setattr(sys, "argv", ["scorecard", "--new", sc.REFERENCE_LAW])
    sc.main()
    new = (tmp_path / sc.REFERENCE_LAW / "SCORECARD.md").read_text()
    assert new.count(sc.COMPACT_HEADER) == 2 and sc.FULL_HEADER not in new
    sc.check_card(new, reference_law=True)


def test_reference_compact_card_roundtrips_without_rewriting_grades(monkeypatch, tmp_path):
    root = tmp_path / "model/candidate_laws"
    home = root / sc.REFERENCE_LAW
    home.mkdir(parents=True)
    (root / "REQUIREMENTS.md").write_bytes((sc.LAWS / "REQUIREMENTS.md").read_bytes())
    (home / "trial.md").write_text("One paid receipt.")
    monkeypatch.setattr(sc, "LAWS", root)
    text = sc.template("Official", reference_law=True)
    text = text.replace(" | Open |  |", " | Partial | [Reading](trial.md) |", 1)
    text = text.replace(" | Open |  |", " | Demonstrated | [Trial](trial.md) |", 1)
    text = text.replace("| A3 | Maximum randomness | Open |  |",
                        "| A3 | Maximum randomness | Conditional | [Premise](trial.md) |")
    text = text.replace("| OW-01 | Charge quantization | Open |  |",
                        "| OW-01 | Charge quantization | Conditional | [Premise](trial.md) |")
    text = text.replace("| OW-04 | Stability | Open |  |",
                        "| OW-04 | Stability | Solved | [Architecture proof](trial.md) |")
    assert text.count(" | Conditional | ") == 2 and text.count(" | Solved | ") == 1
    text += "\n## Supporting experiments\n\nA retained comment.\n"
    card = home / "SCORECARD.md"
    card.write_text(text)
    for flag in ("--write", "--sync", "--check"):
        monkeypatch.setattr(sys, "argv", ["scorecard", flag])
        sc.main()
        assert card.read_text() == text
    with pytest.raises(ValueError):
        sc.check_card(text)
    for invalid in (
        text.replace("OW-05", "OW-04"),
        text.replace("OW-08", "OW-80"),
        text.replace("| OPH-02", "| SWAP").replace("| OPH-03", "| OPH-02").replace("| SWAP", "| OPH-03"),
        text.replace(" | Partial | ", " | Solved | "),
        text.replace(" | Solved | ", " | Demonstrated | "),
        text.replace(" | Conditional | [Premise](trial.md) |", " | Conditional |  |"),
        text.replace(" | Solved | [Architecture proof](trial.md) |", " | Solved |  |"),
        text.replace(" | Demonstrated | ", " | Closed | "),
        text.replace("](trial.md)", "](https://example.com/paper)"),
        text.replace("](trial.md)", "](missing.json)"),
        text.replace("../REQUIREMENTS.md", "../README.md"),
        text.replace(sc.COMPACT_HEADER, sc.COMPACT_HEADER.replace("Criterion", "Name")),
    ):
        with pytest.raises(ValueError):
            sc.refreshed_card(invalid, reference_law=True)
