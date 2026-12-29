"""Range both velocity baselines on copies of a single recorded target flight."""

from collections import deque
import ctypes
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
ORIGINAL = run_path(str(HERE.parent / "acquire.py"))
whole = ORIGINAL["whole"]
from engine import FIELDS, View, native  # noqa: E402


def commission(shot, interior, watched, ids):
    funding = {ids[u]: 4 for u in interior}
    bank = whole.reserve(shot, funding)
    whole.advance_reserved(bank, funding, limit=0)
    script = np.repeat(np.array(sorted(funding), dtype=np.int32), 3)
    fields = View(*(getattr(bank, k).ctypes.data for k in FIELDS))
    assert (
        native().mounted(
            ctypes.byref(fields),
            bank.a.sink,
            bank.a.bea,
            bank.front.shape[1],
            script.ctypes.data,
            len(script),
        )
        == 0
    )
    assert all((bank.sent[i] - shot.sent[i] == 1).all() for i in funding)
    return {
        u: bank.words(ids[u])[shot.credit[ids[u]] + shot.debit[ids[u]] :]
        .tobytes()
        .hex()
        for u in watched
    }


def survey(shot, interior, watched, ids, source, dose):
    donor = {} if source is None else {ids[source]: dose}
    bank = whole.reserve(shot, donor)
    whole.advance_reserved(bank, donor, limit=0)
    stock = bank.stock.copy()
    hands = bank.hand.copy()
    inside = {ids[u] for u in interior}
    todo = deque(sorted(i for i in inside if stock[i] > 1))
    actions = []
    while todo:
        i = todo.popleft()
        while stock[i] > 1:
            k = hands[i]
            j = bank.near[i, k]
            assert j != bank.a.sink
            actions.append(i)
            stock[i] -= 1
            stock[j] += 1
            hands[i] = (k + 1) % 3
            if j in inside and stock[j] == 2:
                todo.append(j)
    if actions:
        script = np.asarray(actions, dtype=np.int32)
        fields = View(*(getattr(bank, k).ctypes.data for k in FIELDS))
        assert (
            native().mounted(
                ctypes.byref(fields),
                bank.a.sink,
                bank.a.bea,
                bank.front.shape[1],
                script.ctypes.data,
                len(script),
            )
            == 0
        )
    assert np.array_equal(bank.stock, stock) and np.array_equal(bank.hand, hands)
    return {
        u: bank.words(ids[u])[shot.credit[ids[u]] + shot.debit[ids[u]] :]
        .tobytes()
        .hex()
        for u in watched
    }


def acquire(midpoints_only=False):
    archive = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))
    incoming = ORIGINAL["G"]["entrance"]()
    result = {}
    for port in (0, 2, 4):
        line = ORIGINAL["coast"]["rail"](port)
        shot, orig = ORIGINAL["shoot"](
            incoming, line, port, "late", 8, "late", 4, False, return_bank=True
        )
        key = f"{port}/late/8/late/4/0/0"
        base = archive["trials"][key]["pages"]
        ids = {
            2 * h + lane: 2 * i + lane
            for i, h in enumerate(shot.a.names)
            for lane in (0, 1)
        }

        def address(i):
            i = int(i)
            return 2 * int(shot.a.names[i // 2]) + i % 2

        assert {
            str(address(i)): shot.words(i).tobytes().hex()
            for i in np.flatnonzero(shot.credit + shot.debit)
        } == base
        data = archive["incoming"]
        old = json.loads(
            gzip.decompress((HERE.parents[1] / "books.json.gz").read_bytes())
        )
        native = run_path(str(HERE.parents[2] / "read.py"))["follow"]
        row = old["trials"][f"1/{port}/0"]
        states, amb, *_ = native(
            row,
            {int(k): v for k, v in old["near"].items()},
            {int(k): v for k, v in old["priority"].items()},
        )
        assert len(states) == 1 and not amb
        ((_, routes),) = states
        target = routes[row["donors"].index(2027)]
        core = set(
            data["science"]
            + data["lead"]
            + list(target)
            + [line["gate"]]
            + list(line["signal"])
        )
        ends = (data["start"], data["finish"], line["gate"], line["finish"])
        for wide in (False, True):
            sites = core.copy()
            if wide:
                sites.update(data["pilots"]["8"])
                sites.update(line["pilots"][4])
            watched = sites | {v for u in sites for v in whole.chart(u)}
            assert all(u in ids and not whole.drain(u // 2) for u in watched)
            assert all(
                tuple(address(t) for t in shot.near[ids[u]]) == whole.chart(u)
                for u in sites
            )
            near = {u: whole.chart(u) for u in sites}
            priority = {
                u: [address(i) if i >= 0 else -1 for i in shot.priority[ids[u]]]
                for u in watched
            }
            if midpoints_only:
                marks = [data["science"][7], line["signal"][4]]
                assert len(data["science"]) == 15 and len(line["signal"]) == 9
                result[f"{port}/{int(wide)}"] = dict(
                    marks=marks,
                    rows={
                        str(s): survey(shot, sites, watched, ids, s, 384) for s in marks
                    },
                )
                continue
            rows = {
                str(s): survey(shot, sites, watched, ids, s, 384) for s in (None, *ends)
            }
            result[f"{port}/{int(wide)}"] = dict(
                key=key,
                ends=ends,
                near=near,
                priority=priority,
                stock={u: int(shot.stock[ids[u]]) for u in watched},
                hand={u: int(shot.hand[ids[u]]) for u in sites},
                rows=rows,
                dose=384,
                commissioning=commission(shot, sites, watched, ids),
            )
    return result


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    raw = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
