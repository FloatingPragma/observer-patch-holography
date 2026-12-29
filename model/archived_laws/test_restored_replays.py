"""Exercise both restored public replay entry points in the current checkout."""

import json
from hashlib import sha256
from pathlib import Path

from model.candidate_laws.interval_echo import candidate as interval_echo
from model.candidate_laws.mamenas_visser import candidate as mamenas_visser
from model.executable_model import experiment, laws


def test_archived_packages_replay_without_entering_discovery():
    archive = Path(__file__).resolve().parent
    earlier = {"duet", "folio", "interval_echo", "mamenas_visser", "unison"}
    assert earlier.isdisjoint(laws.names())
    assert (earlier | {"janus"}).isdisjoint(experiment.candidates())
    assert "janus" not in laws.names() and callable(experiment.custom("janus"))
    for name in earlier:
        assert Path(laws.load(name).__file__).resolve() == archive / name / "candidate.py"
    assert laws.load("n4_register") is mamenas_visser
    assert callable(experiment.custom("folio"))
    assert laws.load().__name__ == "model.executable_model.reference"


def test_duet_relative_and_original_imports_share_opportunities():
    from model.archived_laws.duet import candidate as archived
    from model.archived_laws.duet.candidate import Opportunity
    from model.candidate_laws.duet import candidate as original

    assert archived is original
    assert Opportunity("load", 22, 1) == original.Opportunity("load", 22, 1)


def test_interval_echo_replay(capsys):
    assert interval_echo.run([]) == 0
    report = json.loads(capsys.readouterr().out)
    assert report["verified"] is True
    assert report["failures"] == []


def test_interval_echo_clock_matches_original_deposit():
    from model.candidate_laws.interval_echo import clock

    model = Path(__file__).resolve().parents[1]
    pins = model / "experiments/seam_program/clocked_sources.json"
    key = "model/candidate_laws/interval_echo/clock.py"
    recorded = json.loads(pins.read_text(encoding="utf-8"))
    data = Path(clock.__file__).read_bytes().replace(b"\r\n", b"\n")
    assert sha256(data).hexdigest() == recorded[key]


def test_mamenas_visser_replay(capsys):
    mamenas_visser.run(["--shots", "32"])
    report = json.loads(capsys.readouterr().out)
    assert report["schema"] == "oph.n4_register.one_cell.v1"
    assert report["carrier"]["ports"] == 12
