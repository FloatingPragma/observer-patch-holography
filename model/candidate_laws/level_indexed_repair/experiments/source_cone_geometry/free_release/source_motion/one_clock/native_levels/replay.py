"""Run the archived chronological three-arm apparatus on two actual collector rosters."""

from collections import Counter
from dataclasses import replace
from itertools import combinations
import json
from pathlib import Path
from runpy import run_path
from unittest.mock import patch

import numpy as np

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "acquire.py"))
SUPPORT = run_path(str(HERE.parent / "support.py"))
RULE = SUPPORT["GRID"]
REFERENCE = 202
RADIUS = 18
DOSE = 192
READER = run_path(str(HERE.parent / "read.py"))


def physical(site, level):
    face, child = divmod(site // 2, 4**REFERENCE)
    assert child < 4**level
    return 2 * (face * 4**level + child) + site % 2


def transfer(opening, level, boundaries):
    """Internal names retain the archive convention while all contacts use the true sphere."""

    def enrolled(*args):
        mesh, loc, ring = opening(*args)
        homes = set(mesh.names)
        assert len({physical(2 * h, level) for h in homes}) == len(homes)
        assert mesh.names == sorted(mesh.names)
        image_names = [physical(2 * h, level) for h in mesh.names]
        assert image_names == sorted(image_names)
        n = mesh.sink
        near = np.full_like(mesh.near, n)
        active = mesh.active.copy()
        for i, h in enumerate(mesh.names):
            for lane in range(2):
                u = 2 * h + lane
                j = 2 * i + lane
                target = physical(u, level)
                active[j] = not RULE["drains"](level, target)
                if not active[j]:
                    assert mesh.stock[j] == 0
                    continue
                for k in range(3):
                    v, back = RULE["door"](REFERENCE, u, k)
                    w, b = RULE["door"](level, target, k)
                    assert (w, b) == (physical(v, level), back)
                    assert RULE["door"](level, w, b) == (target, k)
                    if RULE["drains"](level, w):
                        boundaries[u, k] = ("collector", w)
                    elif v // 2 in homes:
                        near[j, k] = loc(v)
                    else:
                        boundaries[u, k] = ("rim", w)
        priority = np.sort(near, axis=1)
        priority[priority == n] = -1
        priority[~active] = -1
        if level == REFERENCE:
            assert np.array_equal(mesh.active, active)
            assert np.array_equal(mesh.near[active], near[active])
            assert np.array_equal(mesh.priority[active], priority[active])
        return (
            replace(mesh, level=level, near=near, priority=priority, active=active),
            loc,
            ring,
        )

    return enrolled


def sends(*books):
    return Counter(
        (int(h), byte % 8)
        for book in books
        for h, tape in book.items()
        for byte in bytes.fromhex(tape)
        if byte % 8 < 3
    )


def scope(events, boundaries):
    totals = Counter()
    rim_sites = {u for (u, _), (kind, _) in boundaries.items() if kind == "rim"}
    for index, n in events.items():
        u, k = index
        assert u not in rim_sites  # All three true contacts of every issuer retained.
        if index not in boundaries:
            assert RULE["door"](REFERENCE, u, k)[0] not in rim_sites
        if index in boundaries:
            kind, target = boundaries[index]
            assert kind != "rim"
            totals[target] += n
    return totals


def check_run(level):
    # Interpose only on the initial mesh. The source creation, report/bid fork,
    # held purchases and all thirty immediate motor retirements are the original service.
    rig_factory = LAB["BASE"]["LAB"]["OLD"]["LAB"]["RIG"]
    factory = rig_factory["prepare"]
    geometry = factory.__globals__["RIG"]
    boundaries = {}

    def roster(mesh, h):
        i = 2 * mesh.names.index(h // 2) + h % 2

        def identify(j):
            return (2 * mesh.names[j // 2] + int(j % 2)) if 0 <= j < mesh.sink else None

        return {
            "doors": [identify(j) for j in mesh.near[i]],
            "incoming": [identify(j) for j in mesh.priority[i]],
        }

    def check_preparation(width):
        rig = factory(width)
        source_bank = rig["source_bank"]

        def checked(source):
            bank, book = source_bank(source)
            mesh = rig["mesh"]
            loc = rig["loc"]
            initial_issues = Counter()
            stock = {}
            hand = {}
            _, b, c = rig["homes"]
            for i, home in enumerate(mesh.names):
                for lane in range(2):
                    u = 2 * home + lane
                    j = loc(u)
                    for k, n in enumerate(bank.sent[j]):
                        if n:
                            initial_issues[u, k] = int(n)
                    if bank.stock[j]:
                        stock[str(u)] = int(bank.stock[j])
                    direction = (
                        int(bank.hand[j]) + int(u in (b, c)) + 2 * int(u == 30)
                    ) % 3
                    if direction:
                        hand[str(u)] = direction
            assert not scope(initial_issues, boundaries)
            assert {"stock": stock, "hand": hand} == json.loads(
                (HERE.parent / "opening.json").read_text()
            )
            return bank, book

        return {**rig, "source_bank": checked}

    with (
        patch.dict(rig_factory, {"prepare": check_preparation}),
        patch.dict(
            geometry,
            {
                "opening": transfer(geometry["opening"], level, boundaries),
                "roster": roster,
            },
        ),
    ):
        panel = json.loads(json.dumps(LAB["capture"](RADIUS, [DOSE])))
    archived = LAB["load"](HERE.parent / "held.json.gz")[str(RADIUS)]
    if level == REFERENCE:
        assert panel == archived
    for arm, trial in panel["trials"].items():
        assert trial["formation"] == archived["trials"][arm]["formation"]
        assert trial["opening_bids"] == archived["trials"][arm]["opening_bids"]
    all_work = {}
    for key in panel["trials"]["C3"]["continuation"]:
        totals = {}
        radii = {}
        for arm, trial in panel["trials"].items():
            shot = trial["continuation"][key]
            reference = archived["trials"][arm]["continuation"][key]
            assert {k: v for k, v in shot.items() if k != "survey"} == {
                k: v for k, v in reference.items() if k != "survey"
            }
            # Positive controls for true-collector and artificial-rim accounting on
            # every recorded source bid, resting control and paid report.
            science = [trial["formation"], shot["idle"], shot["report"]]
            for offer in trial["opening_bids"] + shot["cut_bids"]:
                science.extend(offer)
            for _, _, quotes, _ in shot["x_receipts"]:
                for offer in quotes:
                    science.extend(offer)
            assert not scope(sends(*science), boundaries)
            survey = shot["survey"]
            members = shot["members"]
            zero = sends(trial["formation"], shot["cut"], survey["zero"]["book"])
            assert not scope(zero, boundaries)
            watched = [str(h) for h in survey["watched"]]

            def local_column(item):
                return {h: item["book"].get(h, "") for h in watched}

            prices = {
                "local": {h: survey["local"][h] for h in watched},
                "blank": local_column(survey["zero"]),
                "columns": {
                    str(DOSE): {
                        h: local_column(item)
                        for h, item in survey["columns"][str(DOSE)].items()
                    }
                },
            }
            # Check the six local event words and match actual payloads on both
            # copies of each enrolled buyer's ticket before calculating its price.
            ruler = READER["RAY"]["CAL"](prices, members, panel["roster"])[DOSE]
            sums = {}
            for h in members:
                col = survey["columns"][str(DOSE)][str(h)]
                gross = sends(trial["formation"], shot["cut"], col["book"])
                losses = scope(gross, boundaries)
                assert len(shot["cut_log"]) + len(col["retired"]) == 30
                assert totals.setdefault(h, gross) == gross
                sums[h] = {
                    j: sum(gross[j, k] - zero[j, k] for k in range(3)) for j in members
                }
                all_work[level, key, h] = (gross, losses)
            edge = tuple(
                sums[a][a] + sums[b][b] - sums[a][b] - sums[b][a]
                for a, b in combinations(members[1:], 2)
            )
            assert all(
                ruler[a, b] * 3 * DOSE
                == sums[a][a] + sums[b][b] - sums[a][b] - sums[b][a]
                for a, b in combinations(members, 2)
            )
            assert radii.setdefault("edges", edge) == edge
            expected = (
                (383, 572, 573, 382, 381, 570)
                if key == "12"
                else (384, 573, 569, 381, 381, 571)
            )
            assert edge == expected
        print(
            level,
            int(key) % 1000000,
            "four-point edge numerators in X,Y,O,F order",
            radii["edges"],
            "denominator",
            3 * DOSE,
            flush=True,
        )
    return all_work, panel


def main():
    ref, baseline = check_run(REFERENCE)
    held, experiment = check_run(7)
    assert all(not loss for _, loss in ref.values())
    for (_, key, h), (gross, loss) in held.items():
        other, _ = ref[REFERENCE, key, h]
        assert gross.total() < other.total() and loss
        print(
            "Launcher",
            physical(int(key), 7),
            "buyer",
            physical(h, 7),
            "issued at Levels 7, 202",
            gross.total(),
            other.total(),
            "absorptions at physical Level 7 collectors",
            dict(sorted(loss.items())),
        )

    for arm, trial in baseline["trials"].items():
        for key, original in trial["continuation"].items():
            current = experiment["trials"][arm]["continuation"][key]
            c = str(original["members"][0])

            def tape(shot, buyer, observer):
                return bytes.fromhex(
                    shot["survey"]["columns"][str(DOSE)][buyer]["book"][observer]
                )

            old, new = (tape(shot, key, key) for shot in (original, current))
            assert baseline["roster"][key] == experiment["roster"][key]
            first = next(
                i for i, (a, b) in enumerate(zip(old, new, strict=True)) if a != b
            )
            start = original["survey"]["local"][key][1]
            credit = start + sum(raw % 8 >= 3 for raw in old[:first]) + 1

            # Same lifetime receipt ordinal at X, even when extra issues precede it.
            def next_receipt(w):
                byte = next(raw for raw in w[first:] if raw % 8 >= 3)
                return byte % 8 - 3, byte // 8

            before, after = next_receipt(old), next_receipt(new)
            expected = (
                (603, 233, (1, 7), (0, 7))
                if key == "12"
                else (764, 294, (2, 7), (1, 7))
            )
            assert (first, credit, before, after) == expected
            if arm == "C3":
                print(
                    "X",
                    physical(int(key), 7),
                    "receipt",
                    credit,
                    "from different incoming slots",
                    before[0],
                    "at 202,",
                    after[0],
                    "at 7",
                )
            if key == "12":
                # This is a second, cumulative measurement at C, made on a
                # different purchase branch. Compare issues and receipts separately.
                at_c = [tape(shot, c, c) for shot in (original, current)]
                counts = [
                    (sum(raw % 8 >= 3 for raw in w), sum(raw % 8 < 3 for raw in w))
                    for w in at_c
                ]
                assert tuple(a - b for a, b in zip(*counts, strict=True)) == (1, 1)
                print(arm, "C's own receipts/issues at 202, 7", counts)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
