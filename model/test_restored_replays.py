"""Exercise both restored public replay entry points in the current checkout."""

import json

from model.candidate_laws.interval_echo import candidate as interval_echo
from model.candidate_laws.mamenas_visser import candidate as mamenas_visser


def test_interval_echo_replay(capsys):
    assert interval_echo.run([]) == 0
    report = json.loads(capsys.readouterr().out)
    assert report["verified"] is True
    assert report["failures"] == []


def test_mamenas_visser_replay(capsys):
    mamenas_visser.run(["--shots", "32"])
    report = json.loads(capsys.readouterr().out)
    assert report["schema"] == "oph.n4_register.one_cell.v1"
    assert report["carrier"]["ports"] == 12
