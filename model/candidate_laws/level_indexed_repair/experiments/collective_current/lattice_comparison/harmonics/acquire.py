"""Native worker 1 measurements. Two intake orders, two work traversals."""

import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[3]))
from continuation import advance_reserved, reserve  # noqa: E402
from engine import Settlement, prepare  # noqa: E402

WORKERS = range(38)


def trial(cold, j, m, reverse):
    schedule = [0] * (6 - j) + [1] * j + [0] * (4 - m) + [1] * m + [0] * 324
    bank = reserve(cold, schedule)
    before = cold.credit + cold.debit
    dates = [int(cold.credit[1])]
    for source in schedule:
        advance_reserved(bank, [source], reverse=reverse)
        assert bank.settled
        dates.append(int(bank.credit[1]))
    assert not bank.remaining
    assert len(bank.funding_log) == len(schedule) == 334
    logs = []
    for (source, version), amount in bank.funding_log.items():
        assert amount == (1,)
        logs.append([source, version])
    assert [s for s, _ in logs] == schedule
    return dict(
        grants=logs,
        credit1=dates,
        words=[bank.words(u)[before[u] :].tobytes().hex() for u in WORKERS],
    )


def panel(priority, reverse):
    a = prepare(0, placement=1, seed=5007, stock=4, reverse_priority=priority)
    assert a.fallback_collector == 19
    bank = Settlement(a).advance(reverse=reverse)
    assert bank.settled
    return dict(
        reversePriority=priority,
        near=bank.near[:38].tolist(),
        priority=bank.priority[:38].tolist(),
        initialHand=a.hand[:38].tolist(),
        initialMask=a.mask[:38].tolist(),
        opening=[bank.words(u).tobytes().hex() for u in WORKERS],
        runs=[[trial(bank, j, m, reverse) for m in range(5)] for j in range(6)],
    )


def collect():
    out = []
    for priority in (False, True):
        data = panel(priority, False)
        assert panel(priority, True) == data
        out.append(data)
    return json.dumps(out, sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    target = HERE / "books.json.gz"
    raw = collect()
    if sys.argv[1:]:
        with target.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(target.read_bytes()) == raw
    print(
        "30 schedules, 334 admissions each, both priorities and both traversals verified."
    )
