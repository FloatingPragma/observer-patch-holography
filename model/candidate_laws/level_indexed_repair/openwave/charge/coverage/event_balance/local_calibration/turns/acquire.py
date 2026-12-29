"""Make zero to three paid turns at matched holdings on the measured source arms."""

from pathlib import Path
import gzip
import json
import runpy
import sys

HERE = Path(__file__).resolve().parent
EVENT = runpy.run_path(str(HERE.parents[1] / "acquire.py"))
LAB, PROBE = EVENT["LAB"], EVENT["PROBE"]
reserve, advance, date = EVENT["reserve"], EVENT["advance"], EVENT["date"]
WORKERS = (0, 16, 10)


def available(parent, u):
    """Pay without fresh funding until the next issue is refused."""
    trial = reserve(parent, [])
    records = []
    while True:
        before = date(trial)
        code = PROBE["mounted"](trial, u)
        records.append([code, PROBE["records"](trial, before)])
        if code:
            assert code == 8
            return records


def stamp(bank, u):
    return [int(bank.credit[u]), int(bank.debit[u])]


def setup(parent, u, k):
    start_hand = int(parent.hand[u])
    destinations = [int(parent.near[u, (start_hand + j) % 3]) for j in range(3)]
    assert all(v < 38 for v in destinations)
    funds = [u] * k + destinations[k:]
    trial = reserve(parent, funds)
    before = date(trial)
    witness = [u, *destinations]
    start = [stamp(trial, h) for h in witness]
    for j, h in enumerate(funds):
        cut = int(date(trial)[h])
        advance(trial, [h], limit=0)
        assert trial.funding_log[h, cut][-1] == 1
        if j < k:
            assert PROBE["mounted"](trial, u) == 0
            assert trial.stock[u] == parent.stock[u] == 1
    assert not trial.remaining
    mounted = PROBE["records"](trial, before)
    end = [stamp(trial, h) for h in witness]
    # A fresh common probe reads the worker's ready payee after the operator
    # has left. The independently priced copies retain the earlier cut.
    probe = reserve(trial, [u])
    advance(probe, [u], limit=0)
    mark = date(probe)
    assert PROBE["mounted"](probe, u) == 0
    changed = PROBE["records"](probe, mark)
    return {
        "funding": funds,
        "witnesses": witness,
        "dates": [start, end],
        "operation": mounted,
        "probe": changed,
        "workerPrices": EVENT["price"](trial, u),
        "availability": [available(trial, h) for h in range(38)],
    }


def acquire():
    cold = LAB["native_open"](5007, False)
    shared, preparation = EVENT["prepare"](cold, [1] * 14)
    data = {"preparation": preparation, "arms": {}}
    for source in (None, 0, 1):
        base, release = EVENT["prepare"](shared, [] if source is None else [source])
        rows = {u: [setup(base, u, k) for k in range(4)] for u in WORKERS}
        data["arms"]["blank" if source is None else str(source)] = {
            "release": release,
            "prices": {u: EVENT["price"](base, u) for u in WORKERS},
            "experiments": rows,
        }
    return data


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    raw = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("All 36 compensated preparations and their priced copies match.")
