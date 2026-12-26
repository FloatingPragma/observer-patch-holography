"""Forecast the earliest complete record change, then test on both services."""

from hashlib import sha256
import json
from pathlib import Path

from ...janus_carry.trial import check, encoded, neighbours
from .. import law, transit
from . import alternate

RECORD = Path(__file__).with_name("results.json")
CASES = ((0, (57, 62), (21, 78)), (3, (13,), (7, 74)), (3, (18,), (11, 69)))
SEED = 14809000


def predict(near, launch, pulse, skip):
    """Independent calculation on undirected edges, keeping whole columns."""
    values = [[(launch >> h) & 1 for h in range(len(near))]]
    actions = []
    memory = set()
    for t in range(11):
        old = values[t]
        next_bits = values[max(0, t-1)].copy()
        different = {
            (i, j) for i, adj in enumerate(near) for j in adj if i < j and old[i] != old[j]
        }
        active = different - memory if skip else different
        memory ^= different
        for i, j in active:
            next_bits[i] ^= 1
            next_bits[j] ^= 1
        if t == 0 and pulse is not None:
            next_bits[pulse] ^= 1
        values.append(next_bits)
        actions.append((different, active))
    return values, actions


def inputs(near, actions, h, stop):
    """Inputs controlling a whole word, up to but excluding position stop."""
    edges = {tuple(sorted((h, j))) for j in near[h]}
    return [(len(all_edges & edges) % 2, active & edges)
            for all_edges, active in actions[:stop-1]]


def collect(skip):
    if not __debug__:
        raise RuntimeError("Enable assertions for settlement checks")
    run = alternate.settle if skip else law.settle
    near = neighbours(1)
    results = {}
    pages, journals = sha256(), sha256()
    for index, (sender, receivers, marks) in enumerate(CASES):
        seed = SEED + index
        readings = {}
        for arm, launch in (("empty", 0), ("marked", sum(1 << m for m in marks))):
            runs = []
            for pulse in (None, sender):
                columns, actions = predict(near, launch, pulse, skip)
                books = run(1, seed, order=seed%3, launch=launch, pulse=pulse)
                check(books, near)
                for h, log in enumerate(books):
                    assert transit.local(log) == "".join(str(v[h]) for v in columns)
                    assert transit.choices(log) == "".join(
                        "S" if bit else "L" for bit, _ in inputs(near, actions, h, 12)
                    )
                if skip and index == 0 and pulse == 0 and launch:
                    for order in range(3):
                        if order != seed%3:
                            assert books == run(1, seed, order=order, launch=launch, pulse=pulse)
                runs.append((books, actions))
                pages.update(encoded(books))
                journals.update(sha256(repr(books).encode("ascii")).digest())

            (silent, before), (loud, after) = runs
            for h in receivers:
                assert "1" not in transit.local(silent[h])
                first = transit.local(loud[h]).index("1")
                # Only launch words are copied. At fixed background they agree.
                for j in [h, *near[h]]:
                    stop = first if j == h else first-1
                    assert j != sender
                    assert inputs(near, before, j, stop) == inputs(near, after, j, stop)
                assert silent[h][:first] == loud[h][:first]
                assert any(
                    law.field(x) != law.field(y)
                    for (_, x), (_, y) in zip(silent[h][first].received,
                                              loud[h][first].received, strict=True)
                )
                assert transit.choices(loud[h])[:first] == "L"*(first-1)+"S"
                readings.setdefault(str(h), []).append(first)
            sender_reading = (transit.local(loud[sender]), transit.choices(loud[sender]))
            if arm == "empty":
                reference = sender_reading
            else:
                through = min(times[0] for times in readings.values())
                assert sender_reading[0][:through+1] == reference[0][:through+1]
                assert sender_reading[1][:through] == reference[1][:through]
        results[str(seed)] = readings
    return dict(first=SEED, count=12, readings=results, pages=pages.hexdigest(),
                journals=journals.hexdigest())


if __name__ == "__main__":
    print(json.dumps({arm: collect(arm == "alternate") for arm in ("plain", "alternate")}, indent=2))
