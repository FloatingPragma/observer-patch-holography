"""Pay three local order reports after the archived second pass at the occupied catcher."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
PREVIOUS = run_path(str(HERE.parent / "acquire.py"))
S, LAB, NATIVE, SHUTTER = (PREVIOUS[k] for k in ("S", "LAB", "NATIVE", "SHUTTER"))
TARGET = PREVIOUS["TARGET"]


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def acquire(radius):
    mesh, ids, _ = LAB["MOUNT"]["apparatus"](radius)
    names = {i: u for u, i in ids.items()}
    donors, sources, routes = SHUTTER["layout"](TARGET)
    active = {TARGET, *donors, *(v for path in routes for v in path)}
    active.update(v for helper, author, _, _ in sources for v in (helper, author))
    output = []
    for reverse, old in zip(
        (False, True), load(HERE.parent / "books.json.gz"), strict=True
    ):
        priority = mesh.priority.copy()
        if reverse:
            priority = np.sort(mesh.near, axis=1)
            priority[priority == mesh.sink] = -1
        hands, stock, marks = (
            np.zeros_like(v) for v in (mesh.hand, mesh.stock, mesh.mask)
        )
        stock[[ids[u] for u in active - {TARGET}]] = 1
        for u in donors:
            hands[ids[u]] = S.chart(u).index(TARGET)
        for helper, author, courier, slot in sources:
            bit = slot & -slot
            marks[ids[author]], marks[ids[helper]] = bit, slot - bit
            hands[ids[helper]] = S.chart(helper).index(author)
            hands[ids[author]] = S.chart(author).index(courier)
        bank = S.Settlement(
            replace(mesh, hand=hands, stock=stock, mask=marks, priority=priority)
        ).advance()
        assert not len(bank.tape)
        bank = S.reserve(bank, {ids[u]: 30 for u in active})

        def pay(b, u, v=None, fund=True):
            if v is not None:
                assert S.chart(u)[int(b.hand[ids[u]])] == v
            if fund:
                S.advance_reserved(b, [ids[u]], limit=0)
            assert NATIVE["mounted"](b, [ids[u]]) == 0

        def prefix(b):
            words = NATIVE["delta"](b, np.zeros_like(b.credit))
            pages = {}
            for home in words:
                entries = {
                    str(SHUTTER["PAIRS"][k]): [
                        names[(int(n) & 0xFFFFFFFF) - 1],
                        int(n) >> 32,
                    ]
                    for k, n in enumerate(b.page[ids[int(home)]])
                    if n
                }
                if entries:
                    pages[home] = entries
            funding = {
                f"{names[u]}/{j}": list(ns) for (u, j), ns in b.funding_log.items()
            }
            assert not any(
                getattr(b, k).any()
                for k in ("known", "offer", "ack", "front", "direct", "first")
            )
            return dict(
                words=words,
                pages=pages,
                funding=funding,
                collected=int(b.stock[mesh.sink]),
            )

        pay(bank, donors[2], TARGET)
        for _ in range(2):
            pay(bank, donors[2])
        for helper, author, courier, _ in sources:
            pay(bank, helper, author)
            pay(bank, author, courier)
        for u in donors:
            pay(bank, u, TARGET)
        for u in donors:
            pay(bank, TARGET, u, fund=False)
        for u in donors:
            while S.chart(u)[int(bank.hand[ids[u]])] != TARGET:
                pay(bank, u)
        assert prefix(bank) == old["ready"]
        cases = {}
        admissions = None
        live = {}

        def same_future_registers(b, stage):
            # service.c appends to tape. Compare all its other input fields,
            # including its scheduler and frontier, plus unused reservations.
            fields = sys.modules[S.Settlement.__module__].FIELDS
            snapshot = tuple(getattr(b, f).tobytes() for f in fields if f != "tape")
            snapshot += (dict(b.remaining), dict(b.funding_log))
            assert live.setdefault(stage, snapshot) == snapshot

        for name, prior in old["trials"].items():
            prepared = S.reserve(bank, [])
            for digit in name:
                pay(prepared, donors[int(digit)], TARGET)
            assert prefix(prepared) == prior[0]
            # This funding is identical before the reporter opens in every arm.
            S.advance_reserved(prepared, {ids[u]: 3 for u in donors}, limit=0)
            start = prepared.credit + prepared.debit
            assert int(prepared.stock[ids[TARGET]]) == 4
            same_future_registers(prepared, "funded")
            extra = {}
            for (u, i), amounts in prepared.funding_log.items():
                old_amounts = prior[0]["funding"].get(f"{names[u]}/{i}", [])
                assert list(amounts[: len(old_amounts)]) == old_amounts
                if len(amounts) > len(old_amounts):
                    extra[f"{names[u]}/{i}"] = list(amounts[len(old_amounts) :])
            if admissions is None:
                admissions = extra
            assert (
                extra
                == admissions
                == {
                    f"{u}/{len(bytes.fromhex(prior[0]['words'][str(u)]))}": [3]
                    for u in donors
                }
            )
            for policy in ("read", "invert", "blind"):
                b = S.reserve(prepared, [])
                # Reporter input is the actual catcher's signed journal. It is
                # never given the preparation label or any other observer's book.
                if policy != "blind":
                    word = b.words(ids[TARGET])
                    assert all(3 <= (int(z) & 7) < 6 for z in word[7:10])
                    local = [
                        names[int(priority[ids[TARGET], (int(z) & 7) - 3])]
                        for z in word[7:10]
                    ]
                    assert len(local) == 3 and set(local) == set(donors)
                for j, u in enumerate(donors):
                    # Common first two buyer issues point this donor back at the catcher.
                    for _ in range(2):
                        assert S.chart(u)[int(b.hand[ids[u]])] != TARGET
                        pay(b, u, fund=False)
                    if policy == "blind":
                        before = j != 1
                    else:
                        before = local.index(donors[(j + 1) % 3]) < local.index(
                            donors[(j + 2) % 3]
                        )
                        if policy == "invert":
                            before = not before
                    if before:
                        pay(b, TARGET, u, fund=False)
                    pay(b, u, TARGET, fund=False)
                    if not before:
                        tag = int(b.words(ids[TARGET])[-1]) & 7
                        assert tag >= 3 and priority[ids[TARGET], tag - 3] == ids[u]
                        pay(b, TARGET, u, fund=False)
                reports = NATIVE["delta"](b, start)
                at_close = b.credit + b.debit
                same_future_registers(b, "reported")
                S.advance_reserved(b, [])
                same_future_registers(b, "settled")
                assert max(b.stock[: mesh.sink]) <= 1
                assert b.funding_log == prepared.funding_log
                final = prefix(b)
                free = NATIVE["delta"](b, at_close)
                # Read both the old order and the new answers from one final book.
                site = str(TARGET)
                assert final["words"][site] == (
                    prior[0]["words"][site] + reports[site] + free[site]
                )
                cases[f"{name}/{policy}"] = dict(
                    reports=reports,
                    free=free,
                    pages=final["pages"],
                    collected=final["collected"],
                )
        # Keep the full routing dictionary for every reporter and free participant.
        visited = {
            u for row in cases.values() for k in ("reports", "free") for u in row[k]
        }
        output.append(
            dict(
                doors={
                    u: [names.get(int(v), -1) for v in mesh.near[ids[int(u)]]]
                    for u in visited
                },
                priority={
                    u: [names.get(int(v), -1) for v in priority[ids[int(u)]]]
                    for u in visited
                },
                admissions=admissions,
                cases=cases,
            )
        )
    return output


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions; --record writes a new archive.")
    a = acquire(8)
    assert a == acquire(10)
    raw = json.dumps(a, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Both collars agree on 36 reports, native controls and free continuations.")
