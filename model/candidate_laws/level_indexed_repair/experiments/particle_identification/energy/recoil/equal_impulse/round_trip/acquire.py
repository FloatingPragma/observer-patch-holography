"""Free science, driver and clock flights in the ordinary Level 202 service."""

from copy import deepcopy
from dataclasses import replace
import gzip
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
import sphere as whole  # noqa: E402


def mount(lane, length):
    launch = 2027 ^ lane
    path = [launch, 2004 ^ lane]
    for _ in range(length - 1):
        doors = whole.chart(path[-1])
        path.append(doors[(doors.index(path[-2]) - 1) % 3])
    fork = path[-1]
    doors = whole.chart(fork)
    k = doors.index(path[-2])
    trap, driver = doors[(k - 1) % 3], doors[(k + 1) % 3]
    doors = whole.chart(launch)
    k = doors.index(path[1])
    bounce, inlet = doors[(k + 1) % 3], doors[(k - 1) % 3]
    # Pay the clock from an exterior donor at distance two. The first local
    # report will leave again by the bounce door and return on that same bond.
    source = min(set(whole.chart(inlet)) - {launch})
    inner = [source, inlet, launch, bounce, launch]
    assert len(set(path + [driver, trap, inlet, source, bounce])) == len(path) + 5
    return path, driver, trap, inner


def shoot(
    lane, length, mode, clock, flipped=False, survey_cuts=False, guide_cuts=False
):
    path, driver, trap, inner = mount(lane, length)
    source, inlet, launch, bounce, _ = inner
    fork = path[-1]
    # One-clock comparison on A itself. In the outer mode A first sends its
    # clock through this independent six-station loop. Its next paid departure
    # releases the science target. No station on the loop handles the target.
    loop = [u ^ lane for u in (2030, 2025, 1960, 1967, 1962, 2029, 2030)]
    if clock == "long":
        loop = [
            u ^ lane
            for u in (2030, 2025, 2000, 1833, 1896, 1873, 1960, 1967, 1962, 2029, 2030)
        ]
    encloses = clock in ("outer", "long")
    outer = [launch, *loop, launch]
    core = set(path + [driver, trap, source, inlet, bounce] + outer)
    assert set(path) & set(outer) == {launch}
    area = core | {v for u in core for v in whole.chart(u)}
    mesh = whole.native_map(area)
    pos = {u: 2 * mesh.names.index(u // 2) + u % 2 for u in area}
    back = {i: u for u, i in pos.items()}
    hand, stock, priority = mesh.hand.copy(), mesh.stock.copy(), mesh.priority.copy()
    if flipped:
        for i in pos.values():
            used = [int(v) for v in priority[i] if v >= 0]
            priority[i] = [*reversed(used), *([-1] * (3 - len(used)))]
    for u in area:
        assert mesh.active[pos[u]]
        for k, v in enumerate(whole.chart(u)):
            if u in core:
                assert int(mesh.near[pos[u], k]) == pos[v]
    for u in (area - core) | {trap}:
        stock[pos[u]] = 0
    for u, v in zip(path, path[1:]):
        hand[pos[u]] = whole.chart(u).index(v)
    for u, v in (
        (fork, path[-2] if mode == "preset" else trap),
        (driver, fork),
        (source, inlet),
        (inlet, launch),
        (bounce, launch),
    ):
        hand[pos[u]] = whole.chart(u).index(v)
    if encloses:
        for u, v in zip(outer[:-2], outer[1:-1]):
            hand[pos[u]] = whole.chart(u).index(v)
        assert whole.chart(inlet)[(int(hand[pos[inlet]]) + 1) % 3] == launch
        stock[pos[bounce]] = 0
    donors = (
        ([launch] if mode != "driver only" else [])
        + ([driver] if mode in ("hit", "driver only") else [])
        + ([fork] if mode == "local" else [])
        + ([source] if clock == "inner" else [])
    )
    # Outer clock has its own purchase, completed before the release admits
    # any of the science funding. Record that admission on its own prior book.
    granted = []
    if encloses:
        opening = whole.Settlement(
            replace(mesh, hand=hand, stock=stock.copy(), priority=priority)
        )
        stock[pos[launch]] += 1
        bank = whole.Settlement(
            replace(mesh, hand=hand, stock=stock, priority=priority)
        )
        while bank.debit[pos[launch]] < 1:
            bank.advance(limit=1)
        assert bank.credit[pos[launch]] == 0
        granted = [[u, int(bank.debit[pos[u]] + bank.credit[pos[u]])] for u in donors]
        bank = whole.reserve(bank, [pos[u] for u in donors])
        whole.advance_reserved(bank, [pos[u] for u in donors], limit=0)
    else:
        for u in donors:
            stock[pos[u]] += 1
        bank = whole.Settlement(
            replace(mesh, hand=hand, stock=stock, priority=priority)
        )
    stages = {}
    for _ in range(80):
        if guide_cuts:
            paid = int(bank.debit[pos[fork]])
            arrived = int(bank.sent[pos[path[-2]], whole.chart(path[-2]).index(fork)])
            if not paid and not arrived:
                stages.setdefault("initial", deepcopy(bank))
            if not arrived and paid == int(mode != "preset"):
                stages.setdefault("ready", deepcopy(bank))
            if bank.sent[pos[fork], whole.chart(fork).index(path[-2])]:
                stages.setdefault("passed", deepcopy(bank))

        # Close on a *local* scientific event: first intake from its original
        # first station, or (for shots with no reflection) clearance.
        stop = inlet if encloses else path[1]
        if bank.sent[pos[stop], whole.chart(stop).index(launch)] or bank.settled:
            break
        bank.advance(limit=1)
    else:
        raise AssertionError("Flight failed to close")
    assert not bank.stock[mesh.sink]
    pages = {
        back[int(i)]: bank.words(int(i)).tobytes().hex()
        for i in np.flatnonzero(bank.debit + bank.credit)
    }
    if guide_cuts:
        return stages, pos
    if survey_cuts:
        return opening, bank, pos
    return dict(
        donors=donors,
        granted=granted,
        pages=pages,
        path=path,
        inner=inner,
        outer=outer,
        driver=driver,
        trap=trap,
        near={u: whole.chart(u) for u in pages},
        priority={
            u: list(whole.priorities(u))[::-1] if flipped else whole.priorities(u)
            for u in pages
        },
    )


def capture():
    return {
        f"{lane}/{length}/{mode}/{clock}/{order}": shoot(
            lane, length, mode, clock, order
        )
        for lane in (0, 1)
        for length in (2, 3)
        for mode in ("hit", "solo", "preset", "local", "driver only")
        for clock in ("off", "inner", "outer", "long")
        for order in (0, 1)
    }


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    data = json.dumps(capture(), sort_keys=True, separators=(",", ":")).encode()
    archive = HERE / "books.json.gz"
    if sys.argv[1:] and not archive.exists():
        with archive.open("xb") as fp:
            fp.write(gzip.compress(data, mtime=0))
    assert gzip.decompress(archive.read_bytes()) == data
    print("Replayed all 160 Level 202 flights.")
