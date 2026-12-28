"""Public native fixtures, opposite-lane service and safely forked detector grants."""

import json

import numpy as np
import pytest

from . import Settlement, advance_reserved, prepare, reserve
from .engine import FIELDS
from .verify import FIXTURES, replay, scalar_and_ports


def test_default_model_replays_the_two_released_histories(capsys):
    from model import __main__ as cli

    assert cli.main([]) == 0
    output = capsys.readouterr().out
    rows = json.loads((FIXTURES / "release.json").read_text())["runs"]
    released = [r for r in rows if r["run"] in ("LIR-01-WHOLE-L0", "LIR-01-WHOLE-L1")]
    assert output.count("LIR-01-") == len(released) == 2
    for row in released:
        assert f"{row['run']} {row['payments']} {row['history']}" in output


def test_default_model_rejects_a_changed_history(monkeypatch, tmp_path, capsys):
    from model import __main__ as cli
    from . import verify

    data = json.loads((FIXTURES / "release.json").read_text())
    row = next(r for r in data["runs"] if r["run"] == "LIR-01-WHOLE-L0")
    row["history"] = "0" * 64
    (tmp_path / "release.json").write_text(json.dumps(data))
    monkeypatch.setattr(verify, "FIXTURES", tmp_path)
    with pytest.raises(AssertionError):
        cli.main([])
    assert "matched the released records" not in capsys.readouterr().out


def test_model_requires_both_default_runs(monkeypatch, tmp_path):
    from model import __main__ as cli
    from . import verify

    (tmp_path / "release.json").write_text('{"runs": []}')
    monkeypatch.setattr(verify, "FIXTURES", tmp_path)
    with pytest.raises(SystemExit) as error:
        cli.main([])
    assert error.value.code == 2


def test_release_and_scalar_receipts():
    rows = json.loads((FIXTURES / "release.json").read_text())["runs"]
    for row in rows[:2]:
        replay(row)
    assert scalar_and_ports()["properTurns"] == 60


def test_checkpoint_and_cli(tmp_path, capsys, monkeypatch):
    from .run import main

    path = tmp_path / "partial.npz"
    monkeypatch.setattr(
        "sys.argv",
        ["run", "--level", "0", "--pause-after", "3", "--save", str(path), "--json"],
    )
    main()
    assert json.loads(capsys.readouterr().out)["settled"] is False
    monkeypatch.setattr(
        "sys.argv", ["run", "--resume", str(path), "--reverse-work", "--json"]
    )
    main()
    result = json.loads(capsys.readouterr().out)
    assert (
        result["historyDigest"]
        == "7c7bcb2c3af39047e2954f89a9333526c9fd3d0a3e9f409d702d1488e7275fa6"
    )


def test_scheduled_grants_and_live_fork():
    opening = prepare(0)
    cold = Settlement(opening).advance()
    published = cold.fingerprint()
    # Same fixed funding admitted at the same three cuts, with early versus
    # later journal allocation. One copy is made midflight on a partial grant.
    left = reserve(cold, [0, 0, 5])
    right = reserve(cold, {0: 1})
    left.advance(limit=0)
    assert left.stock.tolist() == cold.stock.tolist()
    for bank in (left, right):
        advance_reserved(bank, [0], limit=1)
    right = reserve(right, {0: 1, 5: 1})
    for bank in (left, right):
        bank.advance()
        advance_reserved(bank, [5, 0])
        assert bank.settled and int(bank.stock[-1]) == int(cold.stock[-1]) + 3
        assert next(bank.journal(0))["stock"] == 4
        assert sum(sum(x.get("grantsSincePrevious", [])) for x in bank.journal(0)) == 2
    assert all(np.array_equal(getattr(left, k), getattr(right, k)) for k in FIELDS)
    assert left.fingerprint() == right.fingerprint() and cold.fingerprint() == published


def test_over_budget_batch_is_atomic():
    bank = reserve(Settlement(prepare(0)).advance(), [1])
    before = bank.fingerprint()
    with pytest.raises(ValueError):
        advance_reserved(bank, [1, 2])
    assert bank.fingerprint() == before and bank.remaining == {1: 1}
    with pytest.raises(ValueError):
        reserve(bank, [bank.a.sink])
    with pytest.raises(ValueError):
        reserve(bank, {1: 2**31})
