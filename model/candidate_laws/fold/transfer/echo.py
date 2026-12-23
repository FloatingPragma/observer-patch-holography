"""Relay a direction across two Fold seams. Stop only on the common owner's words."""

from collections import Counter
from hashlib import sha256
from pathlib import Path
import json

from .. import architecture, law, relay, run
from .service import X, Y

AB, BC = relay.AB, relay.BC
HERE = Path(__file__).with_name("echo.json")


def handoff(desk, key, sender, receiver, axis):
    target = relay.Home(receiver, X)
    s = relay.join(desk, key, target, sender)
    relay.release(desk, key, target, sender.owner, axis, s)
    assert sender.tip is None
    return target


def answer(page, home):
    key, _, history = page
    a, b = law.read(history[home])[key]
    assert a == b and abs(a[0][12]) == 53
    return a[0][12] // 53


def crossing(g, seed, parked, axis, reverse):
    a, b = g.desk[AB]
    common, c = g.desk[BC]
    assert common == b
    desk = relay.Desk(g, seed, reverse)
    retained = handoff(desk, AB, relay.Home(a, X), b, Y)
    spare = relay.Home(b, X)
    moving = spare if parked else retained
    for _ in range(128):
        outside = handoff(desk, BC, moving, c, axis)
        moving = handoff(desk, BC, outside, b, axis)
        h, u, v = [answer(page, b) for page in desk.pages[-3:]]
        if h * u * v > 0:
            break
    else:
        raise RuntimeError("Unresolved loop after 128 attempts")
    final = handoff(desk, AB, retained if parked else moving, a, Y)
    relay.release(desk, AB, final, a, X, 1, last=True)
    return run.pack(desk.pages)


def decode(first, second, returned, measured):
    return first * second * returned * measured


def inspect(pages, size):
    loops, extra = divmod(len(pages) - 5, 4)
    assert not extra and loops >= 1
    assert [row[0] for row in pages] == [AB] * 2 + [BC] * (4 * loops) + [AB] * 3
    signs = []
    for _, _, packet in pages:
        assert len(packet) == size
        a, b = packet[0][1]
        assert a == b and all(pair == (a, b) for _, pair in packet)
        assert abs(a[0][12]) == 53
        signs.append(a[0][12] // 53)
    for j in range(loops):
        _, h, u, v = signs[2 + 4 * j : 6 + 4 * j]
        assert (h * u * v > 0) == (j == loops - 1)
    return loops, decode(signs[0], signs[1], signs[-2], signs[-1])


def paired(g, seed, size, reverse):
    digest = sha256()
    results = []
    for axis in (Y, X):
        travel, parked = [
            crossing(g, seed, park, axis, reverse) for park in (False, True)
        ]
        assert travel[:-1] == parked[:-1] and travel[-1][:2] == parked[-1][:2]
        for rows in (travel, parked):
            digest.update(sha256(run.encode(rows)).digest())
            results.append(inspect(rows, size))
    # A new physical axis reuses the streams but can change the signs.
    # Match the entire prefix only within one detector setting.
    assert results[0][0] == results[1][0] and results[2][0] == results[3][0]
    return (results[0][0], results[2][0]), tuple(k for _, k in results), digest.digest()


def collect():
    records = {}
    for size, g in architecture.bind().items():
        start = 398000000 if size == 20 else 399000000
        digest = sha256()
        results = Counter()
        for seed in range(start, start + 512):
            n, c, raw = paired(g, seed, size, False)
            assert paired(g, seed, size, True) == (n, c, raw)
            results[(*n, *c)] += 1
            digest.update(raw)
        records[str(size)] = dict(
            counts=[[*k, v] for k, v in sorted(results.items())],
            digest=digest.hexdigest(),
        )
    return records


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable replay checks")
    reports = collect()
    if HERE.exists():
        assert json.loads(HERE.read_text()) == reports
    else:
        with HERE.open("x") as f:
            print(json.dumps(reports, indent=2), file=f)
    for size, report in reports.items():
        rows = report["counts"]
        print(
            size,
            report["digest"],
            max(r[0] for r in rows),
            sum(r[-1] for r in rows if r[0] == 1),
            [sum(r[-1] for r in rows if r[i] > 0) for i in range(2, 6)],
        )
