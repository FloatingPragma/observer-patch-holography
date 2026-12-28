"""Mount the established phase pickup at the payer of two signed shortage targets."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
PI = HERE.parents[1]
old = runpy.run_path(str(PI / "charge/vacancy_motion/signed/acquire.py"))
optical = runpy.run_path(str(PI / "photon/resonance/acquire.py"))
work_panel = runpy.run_path(str(PI / "joint/pair_line/acquire.py"))["prices"]
lab, sphere = old["lab"], old["sphere"]
times = {"dark": (), "one": (0,), "six": (0, 6, 12, 18), "thirteen": (0, 13, 26, 39)}


def prepare(bare, ids, reporters, stop, short):
    stock = np.zeros_like(bare.a.stock)
    stock[bare.a.active] = 1
    hand = np.zeros_like(bare.a.hand)
    for u, v in old["next_door"].items():
        hand[ids[u]] = sphere.chart(u).index(v)
    holes = (*old["stops"][1:], old["stops"][0] if short else old["spectator"])
    for u in holes:
        stock[ids[u]] = 0
    bank = sphere.Settlement(
        replace(bare.a, hand=hand, stock=stock, mask=np.zeros_like(bare.a.mask))
    ).advance()
    assert bank.settled and not lab["counts"](bank).any()
    captures = []
    for ix in range(stop + 1):
        frames = []
        if ix:
            bank = old["pulse"](bank, ids[old["pilots"][ix - 1]])
            frames = old["payments"](bank)
        captures.append(
            dict(
                science=frames,
                assay=lab["inventory"](bank, ids, reporters),
                prices=[lab["challenge"](bank, ids, u) for u in old["sites"]],
            )
        )
    return bank, captures


def train(start, ids, stop, program, step, reporters):
    target, driver = old["stops"][stop], old["pilots"][stop]
    clock, marker = sphere.chart(driver)[0], sphere.chart(target)[0]
    assert clock != target and marker != driver and target not in sphere.chart(clock)
    schedule = times[program]
    driver_grants = 3 * (len(schedule) - 1) + 1 if schedule else 0
    bank = sphere.reserve(start, {ids[clock]: 117, ids[driver]: driver_grants})
    before = lab["counts"](bank)

    def issue(u, n):
        assert lab["mounted"](bank, [ids[u]] * n) == 0

    responses = []
    for tick in range(40):
        if tick:
            sphere.advance_reserved(bank, {ids[clock]: 3}, limit=0)
            issue(clock, 3)
        if tick in schedule:
            n = 1 if tick == 0 else 3
            sphere.advance_reserved(bank, {ids[driver]: n}, limit=0)
            issue(driver, n)
            responses.append(int(lab["mounted"](bank, [ids[target]])))
    book = lab["delta"](bank, before)
    # Only the payer's actual local ticket book drives the phase pickup.
    count = 0
    amplitude = 0j
    for w in bytes.fromhex(book.get(str(driver), "")):
        if w >= 3 and bank.priority[ids[driver], w - 3] == ids[clock]:
            amplitude *= step
        elif w < 3 and sphere.chart(driver)[w] == target:
            amplitude += 1
            count += 1
    assert count == len(schedule)

    def report(high):
        cp = sphere.reserve(bank, {ids[driver]: 4, ids[marker]: 4})
        snap = lab["counts"](cp)
        sphere.advance_reserved(cp, {ids[driver]: 4, ids[marker]: 4}, limit=0)
        sequence = (driver, marker) if high else (marker, driver)
        assert lab["mounted"](cp, [ids[u] for u in sequence for _ in range(3)]) == 0
        return lab["delta"](cp, snap)

    local = {ids[u]: u for u in (clock, driver)}
    grants = []
    for (i, version), values in bank.funding_log.items():
        earlier = start.funding_log.get((i, version), ())
        if added := values[len(earlier) :]:
            grants.append([local[i], int(version - before[i]), list(added)])
    return dict(
        science=book,
        grants=grants,
        responses=responses,
        price=lab["challenge"](bank, ids, target),
        closing_assay=lab["inventory"](bank, ids, reporters),
        witness=work_panel(bank, ids, [marker])[str(marker)],
        reports=[
            report(x > cut) for x in (abs(amplitude) ** 2, count) for cut in (0.5, 8)
        ],
    )


def run(width, step):
    with gzip.open(PI / "joint/recurring_charge/books.json.gz") as stream:
        reporters = json.load(stream)["reporters"]
    cases = {}
    rosters = []
    for p in range(2):
        bare, ids, roster = lab["apparatus"](width, p, False, reporters)
        reverse = {i: s for s, i in ids.items()}
        for ix in (1, 2):
            target, driver = old["stops"][ix], old["pilots"][ix]
            payers = {driver, target, sphere.chart(driver)[0], sphere.chart(target)[0]}
            for u in payers | {v for s in payers for v in sphere.chart(s)}:
                doors = list(sphere.chart(u))
                priorities = [reverse[int(i)] for i in bare.priority[ids[u]] if i >= 0]
                assert set(priorities) == {v for v in doors if not sphere.drain(v // 2)}
                assert roster.setdefault(str(u), [doors, priorities]) == [
                    doors,
                    priorities,
                ]
                if u in payers:
                    assert all(
                        bare.near[ids[u], k] == ids[v] for k, v in enumerate(doors)
                    )
            for short in (0, 1):
                bank, captures = prepare(bare, ids, reporters, ix, short)
                cases[f"{p}/{ix}/{short}"] = dict(
                    captures=captures,
                    trains={
                        mode: train(bank, ids, ix, mode, step, reporters)
                        for mode in times
                    },
                )
        rosters.append(roster)
    return dict(rosters=rosters, cases=cases)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions; --record creates the archive.")
    step = optical["radial_step"]()[4]
    data = run(5, step)
    assert data == run(9, step)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("wb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "32 joint train controls; capture, paid work and four pickup reports match on widths 5/9."
    )
