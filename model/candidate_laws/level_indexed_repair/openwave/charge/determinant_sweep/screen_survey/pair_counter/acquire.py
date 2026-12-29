"""One-lap holds and closing clock receipts at both registers of home zero."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
based = run_path(str(HERE.parent / "based.py"))
LAW = based["base_api"]["spec"]["LAW"]
mounted = run_path(
    str(
        LAW
        / "experiments/particle_identification/matter"
        / "signed/repeated_incidence/acquire.py"
    )
)["mounted"]
from continuation import advance_reserved, reserve  # noqa: E402

ARMS = ("both", "only0", "only1", "empty", "blocked", "two0", "two1")


def release(base, route, arm):
    stock = np.zeros_like(base.stock)
    hand = np.zeros_like(base.hand)
    for h, nxt in zip(route, route[1:] + route[:1], strict=True):
        for lane in (0, 1):
            u = 2 * h + lane
            stock[u] = 1
            hand[u] = base.near[u].tolist().index(2 * nxt + 1 - lane)
    if arm == "blocked":
        stock[2 * route[1] + 1] = 0
    clocks, ends = [], []
    for lane in (0, 1):
        first = 2 * route[1] + 1 - lane
        last = 2 * route[-1] + 1 - lane
        (clock,) = set(map(int, base.near[lane])) - {first, last}
        assert clock != base.sink and base.active[clock]
        stock[clock] = 1
        clocks.append(clock)
        ends.append(last)
    opening = replace(base, stock=stock, hand=hand, mask=np.zeros_like(base.mask))
    launch = {"both": (0, 1), "blocked": (0, 1), "only0": (0,), "only1": (1,)}.get(
        arm, ()
    )
    same = int(arm[-1]) if arm.startswith("two") else None
    funds = [*launch, *(clocks * 3)]
    if same is not None:
        funds.extend([ends[same]] * 6)
    bank = reserve(based["Settlement"](opening).advance(), funds)
    advance_reserved(bank, launch, limit=0)
    # Both lanes are offered service once at each successive home, even on
    # dark copies. The home registers then hold all returns through the clocks.
    for home in route:
        gates = [u for u in (2 * home, 2 * home + 1) if bank.stock[u] >= 2]
        if gates:
            assert mounted(bank, gates) == 0
    if same is not None:
        payer = ends[same]
        advance_reserved(bank, [payer] * 6, limit=0)
        assert mounted(bank, [payer] * 6) == 0
    advance_reserved(bank, clocks * 3, limit=0)
    assert mounted(bank, clocks * 3) == 0
    assert int(bank.stock.sum()) == int(stock.sum()) + len(funds)
    return [
        [int(u), bank.words(u).tobytes().hex()]
        for u in np.flatnonzero(bank.credit + bank.debit)
    ]


def acquire(level):
    base = based["prepare"](level, stock=1)
    (drain,) = np.flatnonzero(~base.active[: base.sink : 2])
    survey = based["Survey"](level, int(drain))
    rows = []
    charts = {}
    for _, ring in survey.based():
        if not ring:
            continue
        shots = {arm: release(base, ring, arm) for arm in ARMS}
        for book in shots.values():
            for u, _ in book:
                if u not in charts:
                    charts[u] = [base.near[u].tolist(), base.priority[u].tolist()]
        rows.append(shots)
    return dict(drain=int(drain), charts=charts, rows=rows)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions; --record writes a missing archive.")
    for level in (1, 2):
        data = json.dumps(
            acquire(level), separators=(",", ":"), sort_keys=True
        ).encode()
        target = HERE / f"level{level}.json.gz"
        if sys.argv[1:] and not target.exists():
            with target.open("xb") as stream:
                stream.write(gzip.compress(data, mtime=0))
        assert gzip.decompress(target.read_bytes()) == data
        print(
            "Reproduced the seven positive-clock comparisons at Level",
            level,
            flush=True,
        )
