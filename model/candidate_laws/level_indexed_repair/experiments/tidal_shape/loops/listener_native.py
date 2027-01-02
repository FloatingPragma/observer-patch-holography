"""Register the two marks at 12 and 27 from the opening and repeat in both orders."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
OLD = run_path(str(HERE / "source_native.py"))
LAB = OLD["A"]
swap = run_path(str(HERE.parents[1] / "collective_current/two_remaining/nearby.py"))[
    "swap"
]
SOURCE = json.loads(gzip.decompress((HERE / "source.json.gz").read_bytes()))


def record(
    reverse,
    priority,
    readers=(12, 27),
    shifts=(0, 1),
    *,
    transfers=None,
    arms=None,
    turn=(),
    grant_at=None,
    later=(),
):
    assert readers[0] % 2 == 0 and readers[1] % 2 == 1
    assert grant_at is not None or not later
    physical = LAB["prepare"](202, seed=1477)
    stock = np.zeros_like(physical.stock)
    stock[list(LAB["layers"](physical))] = 1
    if priority:
        physical.priority[27] = physical.priority[27, ::-1].copy()
    for v in turn:
        physical.priority[v] = physical.priority[v, ::-1].copy()
    mesh, ix = swap(
        replace(physical, stock=stock, mask=np.zeros_like(physical.mask)), *readers
    )
    assert ix[readers[0]] == 0 and ix[readers[1]] == mesh.bea
    assert all(mesh.address(ix[i]) == physical.address(i) for i in range(mesh.sink))

    def keyed(funds):
        return {int(ix[int(k)]): v for k, v in funds.items()}

    def clear(pre, funds):
        grants = keyed(funds)
        run = LAB["reserve"](pre, grants)
        LAB["advance_reserved"](run, grants, reverse=reverse)
        assert run.settled and not run.remaining
        return run

    bank = LAB["Settlement"](mesh).advance()
    bank = clear(bank, {5: 97})
    stop = bank.credit[ix[18]]
    bank = LAB["reserve"](bank, keyed({9: 1, 18: 1}))
    LAB["advance_reserved"](bank, keyed({9: 1}), limit=0)
    while bank.credit[ix[18]] == stop:
        assert not bank.settled
        bank.advance(limit=1, reverse=reverse)
    LAB["advance_reserved"](bank, keyed({18: 1}), reverse=reverse)
    assert bank.settled and not bank.remaining
    opened = clear(bank, {0: 1})
    records = {}
    for label, row in SOURCE.items():
        if arms is not None and label not in arms:
            continue
        funds = {
            u: v
            for u, v in zip(
                (5, 12, 25, 35, 27), map(int, label.split(",")), strict=True
            )
            if v
        }
        cut = clear(clear(opened, funds), {7: 1})
        for name, entry in row["start"].items():
            h = ix[int(name)]
            assert [cut.credit[h], cut.debit[h], cut.stock[h], cut.hand[h]] == entry
        start = cut.credit + cut.debit
        records[label] = {}
        purchases = (
            transfers
            if transfers is not None
            else {
                ("collar", "moved", "twice")[shift]: ((46, 14, shift),)
                for shift in shifts
            }
        )
        for which, changes in purchases.items():
            funds = {int(h): q for h, q in row["collar"]["grants"].items()}
            for payer, recipient, amount in changes:
                if payer is not None:
                    funds[payer] -= amount
                funds[recipient] += amount
            assert min(funds.values()) >= 0
            active = cut
            for home, receipt, amount in (() if grant_at is None else (grant_at, *later)):
                # Fund the response on the marked receipt, before the next service.
                assert active.credit[ix[home]] < receipt and amount > 0
                grants = keyed(funds)
                active = LAB["reserve"](active, grants)
                LAB["advance_reserved"](active, grants, limit=0)
                while active.credit[ix[home]] < receipt:
                    assert not active.settled
                    active.advance(limit=1, reverse=reverse)
                assert active.credit[ix[home]] == receipt
                funds = {home: amount}
            result = clear(active, funds)
            rows = {
                str(ix[h]): result.words(h)[start[h] :].tobytes().hex()
                for h in np.flatnonzero(result.credit + result.debit != start)
            }
            extra = {}
            for name in set(rows) - set(row["roster"]):
                u = int(name)
                h = ix[u]
                at_cut = [
                    int(v[h]) for v in (cut.credit, cut.debit, cut.stock, cut.hand)
                ]
                extra[name] = [
                    physical.near[u].tolist(),
                    physical.priority[u].tolist(),
                    at_cut,
                ]
            if which == "collar" and not priority:
                assert rows == row["collar"]["words"]
            traces = {
                str(u): result.front[
                    i, cut.credit[ix[u]] : result.credit[ix[u]]
                ].tolist()
                for i, u in enumerate(readers)
            }
            records[label][which] = dict(
                extra=extra,
                words=rows,
                front=traces,
                loss=int(result.stock[mesh.sink] - cut.stock[mesh.sink]),
            )
    return records


def measure():
    data = {}
    for priority in (False, True):
        rows = record(False, priority)
        assert rows == record(True, priority)
        for name, runs in rows.items():
            for kind, entry in runs.items():
                case = data.setdefault(name, {}).setdefault(kind, {})
                if not priority:
                    if kind == "moved":
                        case["extra"] = entry["extra"]
                        case["words"] = entry["words"]
                        case["loss"] = entry["loss"]
                    case["front"] = entry["front"]
                else:
                    earlier = (
                        SOURCE[name]["collar"]["words"]
                        if kind == "collar"
                        else case["words"]
                    )
                    assert set(entry["words"]) == set(earlier)
                    assert all(
                        entry["words"][h] == earlier[h] for h in earlier if h != "27"
                    )
                    assert entry["extra"] == case.get("extra", {})
                    case["reversed"] = dict(
                        word=entry["words"]["27"], front=entry["front"]
                    )
    return json.dumps(data, sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record writes once.")
    raw = measure()
    path = HERE / "listener.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "Both traversals agree on each of 12 preparations including reversed priority."
    )
