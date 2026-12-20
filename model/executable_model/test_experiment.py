"""Check CLI and record delivery only. No physical criterion is scored."""

import json
from pathlib import Path

import pytest

from model import __main__ as cli, candidate_laws
from . import experiment


def invoke(capsys, *args):
    assert cli.main(["run", *args]) == 0
    return json.loads(capsys.readouterr().out)


def test_local_example_and_output(tmp_path, capsys):
    example = Path(__file__).with_name("example.py")
    path = tmp_path / "my rule.py"
    path.write_bytes(example.read_bytes())
    sample = invoke(capsys, str(path))
    assert (sample["seed"], sample["level"], sample["observer"]) == (1990003, 0, 0)
    records = sample["result"]["records"]
    assert records and [r["version"] for r in records] == list(
        range(1, len(records) + 1)
    )
    out = tmp_path / "report.json"
    args = ["run", str(path), "--output", str(out)]
    assert cli.main(args) == 0
    assert not capsys.readouterr().out
    with pytest.raises(SystemExit, match="2"):
        cli.main(args)
    assert json.loads(out.read_text()) == sample


def test_drop_in_candidate(tmp_path, monkeypatch, capsys):
    folder = tmp_path / "local_demo"
    folder.mkdir()
    monkeypatch.setattr(experiment, "CANDIDATES", tmp_path)
    monkeypatch.setattr(
        candidate_laws, "__path__", [str(tmp_path), *candidate_laws.__path__]
    )
    (folder / "runner.py").write_text(
        "print('ran candidate')\n"
        "def run(board, *, level, seed, observer):\n"
        "    return {'records': [[board.cells, len(board.external), level, seed, observer]]}\n"
    )
    assert cli.main(["run", "--list"]) == 0
    names = capsys.readouterr()
    assert "local_demo" in names.out and "ran candidate" not in names.out + names.err
    sample = invoke(
        capsys, "local_demo", "--level", "1", "--seed", "2", "--observer", "79"
    )
    assert sample["result"]["records"] == [[80, 120, 1, 2, 79]]


@pytest.mark.parametrize(
    "extra", [["--level", "3"], ["--seed", "-1"], ["--observer", "20"]]
)
def test_bad_inputs_fail_before_import(tmp_path, extra):
    path = tmp_path / "test.py"
    path.write_text("raise AssertionError('unexpected execution')")
    with pytest.raises(SystemExit, match="2"):
        cli.main(["run", str(path), *extra])


@pytest.mark.parametrize(
    "code",
    [
        "pass",
        "def run(*a, **k): return {}",
        "def run(*a, **k): return {'records': [float('nan')]}",
    ],
)
def test_missing_or_invalid_output(tmp_path, code):
    path = tmp_path / "test.py"
    path.write_text(code)
    out = tmp_path / "result.json"
    with pytest.raises(SystemExit, match="2"):
        cli.main(["run", str(path), "--output", str(out)])
    assert not out.exists()


@pytest.mark.parametrize("name", experiment.run_unison.NAMES)
def test_matching_active_readings_and_quiet_start(name, capsys):
    def read(home, seed):
        result = invoke(capsys, name, "--observer", str(home), "--seed", str(seed))[
            "result"
        ]
        assert result["receipt"]["receiver"] == home
        assert result["receipt"]["last_repair"] == len(result["records"])
        assert result["receipt"]["engine"] == "native"
        return result

    left, right = (read(home, 1990003) for home in (11, 16))
    assert left["receipt"]["active_sha256"] == right["receipt"]["active_sha256"]
    assert left["records"]
    for a, b in zip(left["records"], right["records"], strict=True):
        x = next(e for e in a["contacts"] if e["peer"] == 16)
        y = next(e for e in b["contacts"] if e["peer"] == 11)
        assert x["before"] == y["before"][::-1] and x["after"] == y["after"][::-1]
        assert all(x[k] == y[k] for k in ("lo", "hi", "close"))
    assert read(19, 32)["records"] == []


def test_reply_matches_prior_collider_delivery(capsys):
    from ..candidate_laws.unison_reply import packet
    from ..candidate_laws.chime import sphere

    result = invoke(capsys, "unison_reply", "--observer", "16")["result"]
    _, info, tape, hand = next(x for x in packet.load() if x[0] == "1990003")
    words = sphere._codes(info)[16].reshape(-1, 3)
    for t, row in enumerate(result["records"]):
        assert row["hand"] == hand[t, 16]
        assert [e["word"] for e in row["contacts"]] == words[t].tolist()
        assert [e["peer"] for e in row["contacts"]] == tape["lab"][t, 16].tolist()
    assert len(result["records"]) == len(words)
