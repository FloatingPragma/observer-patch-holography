"""Follow each matched paid ticket and recover the three callers' radar readings."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LIVE = run_path(str(HERE.parents[1] / "read.py"))
load = LIVE["load"]
SOURCE = HERE.parents[4]
ROSTER = load(SOURCE / "late.json.gz")["2"]
CHART = {int(h): v for h, v in ROSTER["chart"].items()}
SINK = ROSTER["sink"]


def walk(book, start, vacancy, muted=False):
    """At most one moving unit between quiescent grants; local order fixes its path."""
    caller = book["caller"]
    mirrors = book["mirrors"]
    sites = [caller, *mirrors]
    pages = {int(h): bytes.fromhex(tape) for h, tape in book["words"].items()}
    pos = dict.fromkeys(CHART, 0)
    credits = dict.fromkeys(CHART, 0)
    masks = dict.fromkeys(CHART, 0)
    masks[caller] = 1
    pending = {caller: 1}
    answers = {h: 2 << i for i, h in enumerate(mirrors)}
    issued, heard, returned = {}, {}, {}
    trains = []
    for grant, finish in enumerate(book["stops"]):
        h = start if grant == 0 else caller
        legs = []
        if h == vacancy:
            assert grant > 0
            vacancy = None
        else:
            while True:
                word = pages[h][pos[h]]
                assert word % 8 < 3 and (word >> 3) & 7 == masks[h]
                v = CHART[h][0][word % 8]
                legs.append((h, v))
                pos[h] += 1
                token = masks[h]
                if h in pending:
                    bit = pending.pop(h)
                    issued[bit] = (grant, credits[h], pos[h], v)
                    masks[h] &= ~bit
                if v == SINK:
                    break
                peer = pages[v][pos[v]]
                assert peer % 8 == 3 + CHART[v][1].index(h) and peer // 8 == word // 8
                pos[v] += 1
                credits[v] += 1
                masks[v] |= token
                if token & 1 and v in answers:
                    bit = answers.pop(v)
                    heard[bit] = (grant, credits[v], pos[v], h)
                    if not muted:
                        pending[v] = bit
                        masks[v] |= bit
                if v == caller:
                    for bit in (2, 4):
                        if token & bit:
                            returned.setdefault(bit, (grant, credits[v], pos[v], h))
                if v == vacancy:
                    vacancy = None
                    break
                h = v
        assert [sum(book["start"][str(h)]) + pos[h] for h in sites] == finish
        trains.append(legs)
    assert all(pos[h] == len(tape) for h, tape in pages.items())
    assert set(heard) == {2, 4}
    if muted:
        assert not returned and set(issued) == {1}
    else:
        assert set(returned) == {2, 4} and set(issued) == {1, 2, 4}
    return issued, heard, returned, trains


def decode(key):
    donor, units, launch, step, caller = map(int, key.split("/"))
    sites = {
        (258, 0): [258, 281, 258],
        (258, 1): [258, 293, 258],
        (440, 0): [440, 429, 430],
        (440, 1): [440, 419, 440],
    }
    return donor, units, launch, step, caller, sites[launch, units][step]


def check():
    shots = {
        name: load(HERE / f"{name}.json.gz")
        for name in ("moving", "moving-mute", "reciprocal")
    }
    rows = {}
    for name, data in shots.items():
        for key, book in data.items():
            donor, units, q, step, caller, h = decode(key)
            assert book["caller"] == caller
            issued, heard, back, trains = walk(
                book, h, None if units else 276, name == "moving-mute"
            )
            if q in (258, 440) and step == 0:
                if units == 0:
                    assert (
                        len(trains[0]) == {258: 788, 440: 866}[q]
                        and trains[0][-1][1] == 276
                    )
                else:
                    assert len(trains[0]) in (9, 15) and trains[0][-1][1] == SINK
                    assert all(v != 276 for _, v in trains[0])
            if name == "moving-mute":
                full = shots["moving"][key]
                assert all(
                    bytes(b & 207 for b in bytes.fromhex(tape))
                    == bytes.fromhex(book["words"][station])
                    for station, tape in full["words"].items()
                )
                continue
            dates = [back[b][1] - issued[1][1] for b in (2, 4)]
            rows[donor, units, q, step, caller] = dates
    for q in (258, 440):
        for donor, units in ((268, 0), (268, 1), (26, 1)):
            for caller in ("moving", 276, 428):
                keys = [
                    k
                    for k in rows
                    if k[:3] == (donor, units, q)
                    and (
                        k[-1] not in (276, 428)
                        if caller == "moving"
                        else k[-1] == caller
                    )
                ]
                dates = [rows[k] for k in sorted(keys)]
                assert len(dates) == 3
                print(q, donor, units, caller, dates)
                if caller != "moving":
                    arms = [
                        shots["reciprocal"][f"{donor}/{units}/{q}/{i}/{caller}"]
                        for i in range(3)
                    ]
                    assert len({tuple(t["start"][str(caller)]) for t in arms}) == 1
                    assert (
                        len(
                            {
                                bytes(
                                    v & 239
                                    for v in bytes.fromhex(t["words"][str(caller)])
                                )
                                for t in arms
                            }
                        )
                        == 1
                    )
                if q == 258 and caller == "moving":
                    # Squared return-time difference, with the emission in
                    # the open interval after the indicated receipt.
                    span = [
                        sorted((Q(c - d) * (c + d), Q(c - d) * (c + d - 2)))
                        for d, c in dates
                    ]
                    if units:
                        assert max(span[1]) < min(span[0] + span[2])
                    else:
                        assert min(span[1]) > max(span[0] + span[2])
                if q == 258 and caller == 428:
                    contrast = [a - b for a, b in dates]
                    expected = {
                        (268, 0): [-7, -3, -7],
                        (26, 1): [-13, -14, -13],
                        (268, 1): [-12] * 3,
                    }
                    assert contrast == expected[donor, units]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
