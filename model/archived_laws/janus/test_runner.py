"""Compare the registered address export with the saved screen journals."""

import json

import pytest

from ...executable_model import carrier, experiment
from . import network, runner
from .law import RECORDS


@pytest.mark.parametrize("level,observer", [(0, 6), (1, 0)])
def test_registered_export(level, observer, capsys):
    assert "janus" not in experiment.candidates() and callable(experiment.custom("janus"))
    assert (
        experiment.run(
            [
                "janus",
                "--level",
                str(level),
                "--observer",
                str(observer),
                "--seed",
                "321",
            ]
        )
        == 0
    )
    result = json.loads(capsys.readouterr().out)["result"]
    records = result["records"]
    names = network.levels()[level][2]
    h = names.index(observer)
    assert h != observer and h == result["receipt"]["screen_home"]
    runs = json.loads((RECORDS / "books.json").read_text())["runs"]
    run = next(r for r in runs if r["n"] == len(names) and r["seed"] == 321)
    assert [rec["version"] for rec in records] == list(range(1, len(records) + 1))

    def unpack(page):
        return [page[k] for k in ("x", "q", "y", "w")]

    assert [unpack(r["reply"]) for r in records[:3]] == run["seals"][h][0]
    for record, origins in zip(records[3:], run["arrivals"][h], strict=True):
        new = record["new_seals"]
        assert sorted(names.index(item["author"]) for item in new) == origins
        for item in new:
            replies, receipts = run["seals"][names.index(item["author"])]
            assert [unpack(page) for page in item["replies"]] == replies
            assert [[unpack(p) for p in row] for row in item["receipts"]] == receipts


def test_reject_unbound_board():
    with pytest.raises(ValueError, match="contact atlas"):
        runner.run(carrier.federation(0), level=1, seed=321, observer=0)
    with pytest.raises(ValueError, match="levels 0 and 1"):
        runner.run(None, level=2, seed=321, observer=0)
